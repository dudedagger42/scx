// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-kernel/src/geom/form_fill/rechart/chart.rs`
// (pin 08ddd4cd09), which has no upstream; with the guide loop `Source::fit` and its `FitError`
// from solidcore-ops `form_fill/rechart.rs`.
// Changes: the pin's `Tensor` is a `NurbsSurface<3>`; its exact restriction (`restricted`, by
// the pin's `pcurve::segment_guide` per row) is `NurbsSurface::restrict`; its closest point
// (`uv::project_with` from cached starts) is the certified `scx_surface::Surface::invert`,
// charged to a `Budget`, so a projection that fails is an error where the pin dropped the
// station from the first pass; `append_guides` returns the grown list (ops' form) where the
// kernel's appended to a `&mut Vec`.
//! Exact tensor restrictions and geometric qualification of a subdivision atlas. Basis
//! evaluation, differentials and closest points reuse the surface evaluator. The atlas
//! distance is sampled: it does not certify a global approximation bound.
//!
//! | pin | here |
//! |---|---|
//! | `point(degree, knots, count, controls, uv, components)` | [`point`] |
//! | `Trim`, `trim`, `quarters`, `rectangle`, `inside` | [`Trim`], [`trim`], [`quarters`], [`rectangle`], private `inside` |
//! | `atlas_domains` | [`atlas_domains`] |
//! | `restricted` | `NurbsSurface::restrict` |
//! | `singular_corner` | [`singular_corner`] |
//! | `Source::{new, domain, point, frame, nearest, guides, measure}`, private `stations` | [`Source`] |
//! | `check_guide_sizes`, `append_guides` | [`check_guide_sizes`], [`append_guides`] |
//! | ops `Source::fit`, `FitError` | [`Source::fit`], [`FitError`] |

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Surface;

use crate::error::{FormsError, Result, invalid};

const OP: &str = "fill::rechart::chart";
/// The most controls of a chart (the pin's `MAX_POINTS`).
const MAX_POINTS: usize = 1 << 20;
/// The most knots of a chart axis (the pin's `MAX_KNOTS`).
const MAX_KNOTS: usize = 1 << 14;
/// The highest degree of a chart axis (the pin's 16).
const MAX_DEGREE: usize = 16;
/// The most controls of a source the evaluator takes (the pin's `eval::MAX_EVAL_POINTS`).
const MAX_EVAL_POINTS: usize = 1 << 18;
/// The most knots of a source axis the evaluator takes (the pin's `eval::MAX_EVAL_KNOTS`).
const MAX_EVAL_KNOTS: usize = 1 << 12;
/// Even cells per axis of the distance check (the pin's `CHECK_CELLS`).
const CHECK_CELLS: usize = 24;
/// The most stations per axis of the distance check (the pin's `MAX_CHECK_STATIONS`).
const MAX_CHECK_STATIONS: usize = 129;
/// The most points of a trim wire (the pin's `MAX_TRIM_POINTS`).
const MAX_TRIM_POINTS: usize = 1 << 20;
/// The most atlas cells (the pin's 256).
const MAX_ATLAS_CELLS: usize = 256;
/// The most points of a trim wire a guided fit takes (the pin's `3..=16`).
const MAX_FIT_WIRE: usize = 16;
/// The most fitted patches a measure takes, and the most guides (the pin's 64).
const MAX_FITTED: usize = 64;
/// Guide rounds of a fit (ops' 3).
const FIT_ROUNDS: usize = 3;
/// The parameter-roundoff rim band of trim inclusion, relative (the pin's `1e-10`).
const RIM_BAND: f64 = 1e-10;
/// How near a rectangle's area a trim's may be, relative (the pin's `1e-12`).
const RECTANGLE_AREA: f64 = 1e-12;
/// Guides nearer than this times the tolerance are the same guide (the pin's `1e-4`).
const GUIDE_SEPARATION: f64 = 1e-4;
/// A corner is singular below the sine of this angle in degrees (the pin's `0.5`).
const SINGULAR_DEGREES: f64 = 0.5;

fn too_large() -> FormsError {
    FormsError::TooLarge { op: OP }
}

/// The pin's bounds of a chart: degrees `1..=16`, at most [`MAX_KNOTS`] knots an axis and
/// [`MAX_POINTS`] controls. Gives the control counts.
fn check(surface: &NurbsSurface<3>) -> Result<[usize; 2]> {
    let mut count = [0; 2];
    for (out, axis) in count.iter_mut().zip([ParamAxis::U, ParamAxis::V]) {
        let kv = surface.knot_vector(axis);
        if !(1..=MAX_DEGREE).contains(&kv.degree()) {
            return Err(invalid(OP, "chart degree outside 1..=16"));
        }
        if kv.knots().len() > MAX_KNOTS {
            return Err(too_large());
        }
        *out = kv.point_count();
    }
    if count[0]
        .checked_mul(count[1])
        .is_none_or(|n| n > MAX_POINTS)
    {
        return Err(too_large());
    }
    Ok(count)
}

/// A surface's knot domain, `[[u0, u1], [v0, v1]]`.
fn domain_of(surface: &NurbsSurface<3>) -> [[f64; 2]; 2] {
    [ParamAxis::U, ParamAxis::V].map(|axis| {
        let d = surface.knot_vector(axis).domain();
        [d.min(), d.max()]
    })
}

/// `uv` clamped to `domain`, with the side each axis reads: the span ending at the domain's
/// end there, the span starting at it elsewhere.
fn clamped(domain: [[f64; 2]; 2], uv: [f64; 2]) -> ([f64; 2], [Approach; 2]) {
    let mut sides = [Approach::Above; 2];
    let mut at = uv;
    for ((t, side), [lo, hi]) in at.iter_mut().zip(&mut sides).zip(domain) {
        *t = t.max(lo).min(hi);
        if *t >= hi {
            *side = Approach::Below;
        }
    }
    (at, sides)
}

/// The surface's point at `uv`, clamped into its domain (so a parameter an ulp past an end
/// reads the end); `None` where it is not finite or the chart is outside the pin's bounds.
#[must_use]
pub fn point(surface: &NurbsSurface<3>, uv: [f64; 2]) -> Option<Point3> {
    check(surface).ok()?;
    if !uv.iter().all(|t| t.is_finite()) {
        return None;
    }
    let (at, sides) = clamped(domain_of(surface), uv);
    let p = surface.point(at, sides).ok()?;
    let p = Point3::from_array(p);
    p.is_finite().then_some(p)
}

/// A trim's parameter box and whether it is that box.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Trim {
    /// The trim's parameter box, `[[u0, u1], [v0, v1]]`.
    pub domain: [[f64; 2]; 2],
    /// Every side is axis-aligned and the trim's area is the box's.
    pub rectangular: bool,
}

/// The closed polygon's edges, each point to the next and the last to the first.
fn edges(wire: &[[f64; 2]]) -> impl Iterator<Item = (&[f64; 2], &[f64; 2])> {
    wire.iter()
        .zip(wire.iter().cycle().skip(1))
        .take(wire.len())
}

/// Qualifies a bounded finite trim wire (3 to `2^20` points), its order unchanged.
///
/// # Errors
///
/// [`FormsError::Invalid`] for a wire out of that range, a coordinate not finite, an area or
/// box that is not finite and positive.
pub fn trim(wire: &[[f64; 2]]) -> Result<Trim> {
    if !(3..=MAX_TRIM_POINTS).contains(&wire.len()) || wire.iter().flatten().any(|x| !x.is_finite())
    {
        return Err(invalid(OP, "trim wire"));
    }
    let domain = [0, 1].map(|d| {
        let values = || wire.iter().filter_map(|p| p.get(d)).copied();
        [
            values().fold(f64::INFINITY, f64::min),
            values().fold(f64::NEG_INFINITY, f64::max),
        ]
    });
    let area = edges(wire)
        .map(|(a, b)| a[0] * b[1] - a[1] * b[0])
        .sum::<f64>()
        .abs()
        * 0.5;
    let [[u0, u1], [v0, v1]] = domain;
    let rectangle = (u1 - u0) * (v1 - v0);
    if !area.is_finite() || !rectangle.is_finite() || rectangle <= 0.0 {
        return Err(invalid(OP, "trim area"));
    }
    let orthogonal = edges(wire).all(|(a, b)| a[0] == b[0] || a[1] == b[1]);
    Ok(Trim {
        domain,
        rectangular: orthogonal && (area - rectangle).abs() <= rectangle.abs() * RECTANGLE_AREA,
    })
}

/// The four dyadic quarters of `domain`, u half outer, v half inner.
///
/// # Errors
///
/// [`FormsError::Invalid`] for a domain not finite and increasing, or a half that rounds
/// empty.
pub fn quarters(domain: [[f64; 2]; 2]) -> Result<[[[f64; 2]; 2]; 4]> {
    if domain
        .iter()
        .any(|[a, b]| !a.is_finite() || !b.is_finite() || a >= b)
    {
        return Err(invalid(OP, "quarter domain"));
    }
    let [u, v] = domain.map(|[a, b]| [[a, a + (b - a) * 0.5], [a + (b - a) * 0.5, b]]);
    if [u, v]
        .iter()
        .flatten()
        .any(|[a, b]| !a.is_finite() || !b.is_finite() || a >= b)
    {
        return Err(invalid(OP, "quarter rounds empty"));
    }
    let [u0, u1] = u;
    let [v0, v1] = v;
    Ok([[u0, v0], [u0, v1], [u1, v0], [u1, v1]])
}

/// The corners of a parameter box in order around it.
#[must_use]
pub const fn rectangle(domain: [[f64; 2]; 2]) -> [[f64; 2]; 4] {
    let [[a, b], [c, d]] = domain;
    [[a, c], [b, c], [b, d], [a, d]]
}

/// Whether `p` is inside the trim or on its rim within the parameter-roundoff band.
fn inside(wire: &[[f64; 2]], p: [f64; 2]) -> bool {
    if wire.len() > MAX_TRIM_POINTS || !p.into_iter().all(f64::is_finite) {
        return false;
    }
    let mut result = false;
    for (a, b) in edges(wire) {
        let delta = [b[0] - a[0], b[1] - a[1]];
        let cross = delta[0] * (p[1] - a[1]) - delta[1] * (p[0] - a[0]);
        let scale = 1.0 + a[0].abs() + a[1].abs() + b[0].abs() + b[1].abs();
        let band = RIM_BAND * scale;
        if cross.abs() <= band
            && p.into_iter()
                .zip(a)
                .zip(b)
                .all(|((p, a), b)| p >= a.min(*b) - band && p <= a.max(*b) + band)
        {
            return true;
        }
        if (a[1] > p[1]) != (b[1] > p[1]) && p[0] < a[0] + delta[0] * (p[1] - a[1]) / delta[1] {
            result = !result;
        }
    }
    result
}

/// The distinct knot cells of `knots` (u, v) inside `domain`, u outer: at most 256.
///
/// # Errors
///
/// [`FormsError::Invalid`] for knots not finite and non-decreasing or a domain not finite and
/// increasing; [`FormsError::TooLarge`] past `2^14` knots or 256 cells.
pub fn atlas_domains(knots: [&[f64]; 2], domain: [[f64; 2]; 2]) -> Result<Vec<[[f64; 2]; 2]>> {
    if knots.iter().any(|k| k.len() > MAX_KNOTS) {
        return Err(too_large());
    }
    if knots.iter().any(|k| {
        k.iter().any(|x| !x.is_finite()) || k.windows(2).any(|w| matches!(w, [a, b] if a > b))
    }) || domain
        .iter()
        .any(|[a, b]| !a.is_finite() || !b.is_finite() || a >= b)
    {
        return Err(invalid(OP, "atlas knots or domain"));
    }
    let [u, v] = [(knots[0], domain[0]), (knots[1], domain[1])].map(|(knots, [lo, hi])| {
        let mut axis = core::iter::once(lo)
            .chain(knots.iter().copied().filter(|k| *k > lo && *k < hi))
            .chain(core::iter::once(hi))
            .collect::<Vec<_>>();
        axis.dedup();
        axis
    });
    if u.len()
        .saturating_sub(1)
        .saturating_mul(v.len().saturating_sub(1))
        > MAX_ATLAS_CELLS
    {
        return Err(too_large());
    }
    let mut output = Vec::new();
    for u in u.windows(2) {
        for v in v.windows(2) {
            if let (&[a, b], &[c, d]) = (u, v) {
                output.push([[a, b], [c, d]]);
            }
        }
    }
    Ok(output)
}

/// The first of the four domain corners (`00, 10, 11, 01`) where the inward unit partials are
/// within half a degree of parallel; `None` where none is. This flags a corner, it does not
/// certify the others regular.
///
/// # Errors
///
/// [`FormsError::Invalid`] or [`FormsError::TooLarge`] for a chart outside the pin's bounds.
pub fn singular_corner(surface: &NurbsSurface<3>) -> Result<Option<usize>> {
    check(surface)?;
    let [[u0, u1], [v0, v1]] = domain_of(surface);
    let limit = scx_num::fmath::sin(SINGULAR_DEGREES.to_radians());
    Ok([
        [u0, v0, 1.0, 1.0],
        [u1, v0, -1.0, 1.0],
        [u1, v1, -1.0, -1.0],
        [u0, v1, 1.0, -1.0],
    ]
    .into_iter()
    .enumerate()
    .find_map(|(corner, [u, v, su, sv])| {
        let (du, dv) = partials(surface, [u, v])?;
        let (a, b) = (
            du.normalized()?.as_vec() * su,
            dv.normalized()?.as_vec() * sv,
        );
        (a.cross(b).length() < limit).then_some(corner)
    }))
}

/// The first partials at `uv` (clamped to the domain, read as [`point`] reads it).
fn partials(surface: &NurbsSurface<3>, uv: [f64; 2]) -> Option<(Vec3, Vec3)> {
    let (at, sides) = clamped(domain_of(surface), uv);
    let jet = surface.jet::<1>(at, sides).ok()?;
    let du = Vec3::from_array(jet.get(1, 0)?);
    let dv = Vec3::from_array(jet.get(0, 1)?);
    (du.is_finite() && dv.is_finite()).then_some((du, dv))
}

/// Why a guided fit of a source chart ([`Source::fit`]) gave no candidate.
#[derive(Debug)]
pub enum FitError<E> {
    /// The tolerance is not in `(0, 1]` or the trim not 3 to 16 points.
    Invalid,
    /// Preparing the source or measuring a candidate failed.
    Forms(FormsError),
    /// The caller's candidate builder failed.
    Build(E),
    /// The worst sampled distance after every guide round, above the tolerance.
    Distance(f64),
}

/// A guided fit's accepted candidate ([`Source::fit`]).
#[derive(Debug, Clone)]
pub struct Fitted<T> {
    /// The builder's candidate.
    pub candidate: T,
    /// Its sampled two-way distance from the source, within the tolerance.
    pub distance: f64,
    /// [`Basis::Sampled`] with [`Owed::GuidedFit`]: the distance is read at stations.
    pub basis: Basis,
}

/// A source chart kept for exact evaluation and nearest points.
#[derive(Clone, Debug)]
pub struct Source {
    nurbs: Arc<NurbsSurface<3>>,
    surface: Surface,
    domain: [[f64; 2]; 2],
}

impl Source {
    /// The chart of `surface`.
    ///
    /// # Errors
    ///
    /// [`FormsError::Invalid`] for a degree outside `1..=16`; [`FormsError::TooLarge`] past
    /// the evaluator's `2^18` controls or `2^12` knots an axis.
    pub fn new(surface: NurbsSurface<3>) -> Result<Self> {
        let [nu, nv] = check(&surface)?;
        if nu * nv > MAX_EVAL_POINTS
            || [ParamAxis::U, ParamAxis::V]
                .into_iter()
                .any(|axis| surface.knots(axis).len() > MAX_EVAL_KNOTS)
        {
            return Err(too_large());
        }
        let domain = domain_of(&surface);
        let nurbs = Arc::new(surface);
        Ok(Self {
            surface: Surface::Nurbs(Arc::clone(&nurbs)),
            nurbs,
            domain,
        })
    }

    /// The knot domain, `[[u0, u1], [v0, v1]]`.
    #[must_use]
    pub const fn domain(&self) -> [[f64; 2]; 2] {
        self.domain
    }

    /// The chart's surface.
    #[must_use]
    pub fn surface(&self) -> &NurbsSurface<3> {
        &self.nurbs
    }

    /// The point at `uv` ([`point`]).
    ///
    /// # Errors
    ///
    /// [`FormsError::Invalid`] where it is not finite.
    pub fn point(&self, uv: [f64; 2]) -> Result<Point3> {
        point(&self.nurbs, uv).ok_or_else(|| invalid(OP, "chart point not finite"))
    }

    /// The differential frame at `uv` along `tangent`: the direction leaving the boundary
    /// (`normal x tangent`) and the unit normal. `None` outside the domain or where a partial
    /// has no direction.
    #[must_use]
    pub fn frame(&self, uv: [f64; 2], tangent: Vec3) -> Option<[Vec3; 2]> {
        if !tangent.is_finite()
            || uv
                .into_iter()
                .zip(self.domain)
                .any(|(t, [a, b])| !t.is_finite() || t < a || t > b)
        {
            return None;
        }
        let (du, dv) = partials(&self.nurbs, uv)?;
        let normal = du
            .normalized()?
            .as_vec()
            .cross(dv.normalized()?.as_vec())
            .normalized()?
            .as_vec();
        let leave = normal.cross(tangent);
        leave.is_finite().then_some([leave, normal])
    }

    /// The nearest point of the chart to `p` over its whole domain, and its parameters.
    ///
    /// # Errors
    ///
    /// [`FormsError::Exhausted`] when `budget` runs out; [`FormsError::Search`] where the
    /// search fails.
    pub fn nearest(&self, p: Point3, budget: &mut Budget) -> Result<([f64; 2], Point3)> {
        let foot = self
            .surface
            .invert(p, None, None, budget, &Stop::new())?
            .into_foot();
        let Point2 { x, y } = foot.at;
        Ok(([x, y], foot.point))
    }

    /// The stations of the distance check in `domain`: each end, the middles of
    /// [`CHECK_CELLS`] even cells and every knot span's middle inside, sorted and distinct.
    fn stations(&self, domain: [[f64; 2]; 2]) -> Result<[Vec<f64>; 2]> {
        let mut result: [Vec<f64>; 2] = domain.map(|[a, b]| {
            core::iter::once(a)
                .chain(
                    (0..CHECK_CELLS).map(|i| a + (b - a) * (i as f64 + 0.5) / CHECK_CELLS as f64),
                )
                .chain(core::iter::once(b))
                .collect()
        });
        for ((axis, knots), [lo, hi]) in result
            .iter_mut()
            .zip([ParamAxis::U, ParamAxis::V].map(|a| self.nurbs.knots(a)))
            .zip(domain)
        {
            for span in knots.windows(2) {
                if let &[a, b] = span {
                    let middle = a + (b - a) * 0.5;
                    if b > a && middle > lo && middle < hi {
                        axis.push(middle);
                    }
                }
            }
            axis.sort_by(f64::total_cmp);
            axis.dedup();
            if axis.len() > MAX_CHECK_STATIONS {
                return Err(too_large());
            }
        }
        Ok(result)
    }

    /// The chart's points at the 7 x 7 interior grid of `domain` that lie in the trim `wire`
    /// (3 to 16 points), u outer.
    ///
    /// # Errors
    ///
    /// [`FormsError::Invalid`] for a wire out of range ([`trim`]) or a point not finite.
    pub fn guides(&self, wire: &[[f64; 2]], domain: [[f64; 2]; 2]) -> Result<Vec<Point3>> {
        if !(3..=MAX_FIT_WIRE).contains(&wire.len()) {
            return Err(invalid(OP, "guide trim size"));
        }
        trim(wire)?;
        let [[u0, u1], [v0, v1]] = domain;
        let mut guides = Vec::new();
        for i in 1..8 {
            for j in 1..8 {
                let uv = [
                    u0 + (u1 - u0) * f64::from(i) / 8.0,
                    v0 + (v1 - v0) * f64::from(j) / 8.0,
                ];
                if inside(wire, uv) {
                    guides.push(self.point(uv)?);
                }
            }
        }
        Ok(guides)
    }

    /// The sampled two-way distance between this chart's trim `wire` over `domain` and the
    /// fitted charts (1 to 64), and every station's distance with its target on this chart,
    /// worst first. From this chart, each station inside the trim to the nearest fitted
    /// chart; from each fitted chart, each of its stations to this chart, whose foot must be
    /// inside the trim. Sampled: it does not bound the distance between the stations.
    ///
    /// # Errors
    ///
    /// [`FormsError::Invalid`] for a wire or fitted count out of range, a distance not finite,
    /// a fitted station whose foot is outside the trim; the nearest-point search's errors
    /// ([`Source::nearest`]).
    pub fn measure<'a>(
        &self,
        wire: &[[f64; 2]],
        domain: [[f64; 2]; 2],
        fitted: impl ExactSizeIterator<Item = &'a Self> + Clone,
        budget: &mut Budget,
    ) -> Result<(f64, Vec<(f64, Point3)>)> {
        if !(3..=MAX_FIT_WIRE).contains(&wire.len()) || !(1..=MAX_FITTED).contains(&fitted.len()) {
            return Err(invalid(OP, "measure trim or fitted count"));
        }
        trim(wire)?;
        let mut misses = Vec::new();
        let mut worst = 0.0_f64;
        let mut remember = |distance: f64, target| -> Result<()> {
            if !distance.is_finite() {
                return Err(invalid(OP, "measured distance not finite"));
            }
            worst = worst.max(distance);
            misses.push((distance, target));
            Ok(())
        };
        let [us, vs] = self.stations(domain)?;
        for &u in &us {
            for &v in &vs {
                if inside(wire, [u, v]) {
                    let point = self.point([u, v])?;
                    let mut distance = f64::INFINITY;
                    for patch in fitted.clone() {
                        let (_, q) = patch.nearest(point, budget)?;
                        distance = distance.min(point.distance(q));
                    }
                    remember(distance, point)?;
                }
            }
        }
        for patch in fitted {
            let [us, vs] = patch.stations(patch.domain())?;
            for &u in &us {
                for &v in &vs {
                    let point = patch.point([u, v])?;
                    let (uv, target) = self.nearest(point, budget)?;
                    if !inside(wire, uv) {
                        return Err(invalid(OP, "fitted station projects outside the trim"));
                    }
                    remember(point.distance(target), target)?;
                }
            }
        }
        misses.sort_by(|a, b| b.0.total_cmp(&a.0));
        Ok((worst, misses))
    }

    /// Fits the trim `wire` (3 to 16 points) to its exact boundary within `tolerance` (in
    /// `(0, 1]`): `build` makes a candidate and its charts from guide points, starting from
    /// [`Source::guides`]; each round [`Source::measure`]s the candidate and adds its worst
    /// misses as guides ([`append_guides`], at most `guide_limit`), for three rounds or until
    /// no guide is added. The candidate and its distance once within the tolerance, Sampled
    /// ([`Owed::GuidedFit`]): the distance is the pin's, read at stations.
    ///
    /// # Errors
    ///
    /// [`FitError::Invalid`] for a tolerance or wire out of range; [`FitError::Forms`] where
    /// the trim, the guides or a measure fails; [`FitError::Build`] with the builder's error;
    /// [`FitError::Distance`] with the last worst distance when no round comes within the
    /// tolerance.
    pub fn fit<T, E>(
        &self,
        wire: &[[f64; 2]],
        tolerance: f64,
        guide_limit: usize,
        budget: &mut Budget,
        mut build: impl FnMut(&[Point3]) -> core::result::Result<(T, Vec<Self>), E>,
    ) -> core::result::Result<Fitted<T>, FitError<E>> {
        if !tolerance.is_finite()
            || tolerance <= 0.0
            || tolerance > 1.0
            || !(3..=MAX_FIT_WIRE).contains(&wire.len())
        {
            return Err(FitError::Invalid);
        }
        let domain = trim(wire).map_err(FitError::Forms)?.domain;
        let mut guides = self.guides(wire, domain).map_err(FitError::Forms)?;
        let mut worst = f64::INFINITY;
        for _ in 0..FIT_ROUNDS {
            let (candidate, fitted) = build(&guides).map_err(FitError::Build)?;
            let (distance, misses) = self
                .measure(wire, domain, fitted.iter(), budget)
                .map_err(FitError::Forms)?;
            if distance <= tolerance {
                return Ok(Fitted {
                    candidate,
                    distance,
                    basis: Basis::Sampled {
                        owed: Owed::GuidedFit,
                    },
                });
            }
            worst = distance;
            let next =
                append_guides(&guides, &misses, tolerance, guide_limit).map_err(FitError::Forms)?;
            if next.len() == guides.len() {
                break;
            }
            guides = next;
        }
        Err(FitError::Distance(worst))
    }
}

/// Checks guide buffer sizes before a caller copies them: a limit of at most 64, guides
/// within it, and no more misses than a measure can return.
///
/// # Errors
///
/// [`FormsError::TooLarge`] past any of these.
pub const fn check_guide_sizes(guides: usize, misses: usize, limit: usize) -> Result<()> {
    if limit > MAX_FITTED
        || guides > limit
        || misses > (MAX_FITTED + 1) * MAX_CHECK_STATIONS * MAX_CHECK_STATIONS
    {
        return Err(FormsError::TooLarge { op: OP });
    }
    Ok(())
}

/// `guides` with the targets of `misses` added worst first, each farther than
/// `tolerance * 1e-4` from every guide, until there are `limit`.
///
/// # Errors
///
/// [`check_guide_sizes`]' errors; [`FormsError::Invalid`] for a tolerance not finite and
/// positive, a point or gap not finite.
pub fn append_guides(
    guides: &[Point3],
    misses: &[(f64, Point3)],
    tolerance: f64,
    limit: usize,
) -> Result<Vec<Point3>> {
    check_guide_sizes(guides.len(), misses.len(), limit)?;
    if !tolerance.is_finite()
        || tolerance <= 0.0
        || guides.iter().any(|point| !point.is_finite())
        || misses
            .iter()
            .any(|(gap, point)| !gap.is_finite() || !point.is_finite())
    {
        return Err(invalid(OP, "guide targets"));
    }
    let mut output = guides.to_vec();
    for &(_, point) in misses {
        if output.len() >= limit {
            break;
        }
        if output
            .iter()
            .all(|p| p.distance(point) > tolerance * GUIDE_SEPARATION)
        {
            output.push(point);
        }
    }
    Ok(output)
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::extent2d::Extent2d;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

    fn kv(degree: usize, knots: &[f64]) -> KnotVector {
        KnotVector::new(degree, knots.to_vec()).unwrap()
    }

    fn polynomial(
        ku: KnotVector,
        kv: KnotVector,
        nu: usize,
        nv: usize,
        p: Vec<[f64; 3]>,
    ) -> NurbsSurface<3> {
        NurbsSurface::new(ku, kv, Net::new(nu, nv, p).unwrap(), None).unwrap()
    }

    /// The pin's quarter cylinder on `[2, 6] x [-1, 3]`: a rational quadratic arc in u (net
    /// order: u index outer), a line in z along v.
    fn atlas_quarter_cylinder() -> NurbsSurface<3> {
        let w = core::f64::consts::FRAC_1_SQRT_2;
        let arc = [[1., 0., 1.], [w, w, w], [0., 1., 1.]];
        let mut weighted = Vec::new();
        let mut weights = Vec::new();
        for [x, y, wt] in arc {
            for z in [0., 2.] {
                weighted.push([x, y, z * wt]);
                weights.push(wt);
            }
        }
        NurbsSurface::from_homogeneous(
            kv(2, &[2., 2., 2., 6., 6., 6.]),
            kv(1, &[-1., -1., 3., 3.]),
            Net::new(3, 2, weighted).unwrap(),
            Net::new(3, 2, weights).unwrap(),
        )
        .unwrap()
    }

    #[test]
    fn restricted_rechart_retains_rational_positions_derivatives_and_original_parameters() {
        let original = atlas_quarter_cylinder();
        let before = original.clone();
        let crop = original
            .restrict(&Extent2d::from_bounds(3., 0., 5., 2.).unwrap())
            .unwrap();
        assert_eq!(crop.knots(ParamAxis::U).first(), Some(&3.));
        assert_eq!(crop.knots(ParamAxis::U).last(), Some(&5.));
        assert_eq!(crop.knots(ParamAxis::V).first(), Some(&0.));
        assert_eq!(crop.knots(ParamAxis::V).last(), Some(&2.));
        for u in [3., 3.5, 4., 4.5, 5.] {
            for v in [0., 0.5, 1., 1.5, 2.] {
                let p = point(&crop, [u, v]).unwrap();
                let t = (u - 2.) / 4.;
                let w = core::f64::consts::FRAC_1_SQRT_2;
                let den = (1. - t) * (1. - t) + 2. * w * t * (1. - t) + t * t;
                let expected = Point3::new(
                    ((1. - t) * (1. - t) + 2. * w * t * (1. - t)) / den,
                    (2. * w * t * (1. - t) + t * t) / den,
                    (v + 1.) * 0.5,
                );
                assert!(p.distance(expected) < 1e-12);
                let (du, dv) = partials(&crop, [u, v]).unwrap();
                let (a, b) = partials(&original, [u, v]).unwrap();
                assert!((du - a).length() < 1e-12 && (dv - b).length() < 1e-12);
            }
        }
        assert_eq!(original, before);
        assert!(
            original
                .restrict(&Extent2d::from_bounds(1., 0., 5., 2.).unwrap())
                .is_err()
        );
        assert!(Extent2d::from_bounds(3., f64::NAN, 5., 2.).is_none());
    }

    #[test]
    fn rechart_trim_and_atlas_preserve_concavity_cell_order_and_caps() {
        let l = [[0., 0.], [2., 0.], [2., 1.], [1., 1.], [1., 2.], [0., 2.]];
        assert!(!trim(&l).unwrap().rectangular);
        assert!(trim(&rectangle([[2., 6.], [-1., 3.]])).unwrap().rectangular);
        assert_eq!(
            quarters([[2., 6.], [-1., 3.]]).unwrap(),
            [
                [[2., 4.], [-1., 1.]],
                [[2., 4.], [1., 3.]],
                [[4., 6.], [-1., 1.]],
                [[4., 6.], [1., 3.]]
            ]
        );
        let cells = atlas_domains(
            [&[0., 0., 0.5, 1., 1.], &[0., 0., 0.25, 0.75, 1., 1.]],
            [[0., 1.], [0., 1.]],
        )
        .unwrap();
        assert_eq!(cells.len(), 6);
        assert_eq!(cells[0], [[0., 0.5], [0., 0.25]]);
        assert_eq!(cells[5], [[0.5, 1.], [0.75, 1.]]);
        let many = (0..=17).map(|i| f64::from(i) / 17.).collect::<Vec<_>>();
        assert!(atlas_domains([&many, &many], [[0., 1.], [0., 1.]]).is_err());
        assert!(trim(&[[0., 0.], [1., 0.], [f64::INFINITY, 1.]]).is_err());
    }

    #[test]
    fn rechart_samples_measure_exact_planar_gap_and_keep_frames_and_guide_order() {
        let plane = |z| {
            polynomial(
                kv(1, &[0., 0., 1., 1.]),
                kv(1, &[0., 0., 1., 1.]),
                2,
                2,
                vec![[0., 0., z], [0., 1., z], [1., 0., z], [1., 1., z]],
            )
        };
        assert_eq!(singular_corner(&plane(2.)).unwrap(), None);
        let source = Source::new(plane(2.)).unwrap();
        let fitted = Source::new(plane(2.001)).unwrap();
        let wire = rectangle(source.domain());
        let mut budget = Budget::new(u64::MAX);
        let (gap, misses) = source
            .measure(
                &wire,
                source.domain(),
                core::iter::once(&fitted),
                &mut budget,
            )
            .unwrap();
        assert!((gap - 0.001).abs() < 1e-12);
        assert!(misses.windows(2).all(|p| p[0].0 >= p[1].0));
        let [leave, normal] = source.frame([0.25, 0.75], Vec3::X).unwrap();
        assert!((leave - Vec3::Y).length() < 1e-12 && (normal - Vec3::Z).length() < 1e-12);
        let guides = source.guides(&wire, source.domain()).unwrap();
        assert_eq!(guides.len(), 49);
        let first = guides[0];
        let target = Point3::new(0.123, 0.321, 2.);
        let guides = append_guides(
            &guides,
            &[(1., first), (0.5, target), (0.4, target)],
            0.05,
            64,
        )
        .unwrap();
        assert_eq!(guides.len(), 50);
        assert_eq!(guides.last(), Some(&target));
        assert!(append_guides(&guides, &[], 0.05, usize::MAX).is_err());
    }

    #[test]
    fn rechart_point_keeps_tiny_domains_and_rounded_singular_corner_identity() {
        let width = 1e-15;
        let square = polynomial(
            kv(1, &[0., 0., width, width]),
            kv(1, &[0., 0., 1., 1.]),
            2,
            2,
            vec![[0., 0., 0.], [0., 1., 0.], [1., 0., 0.], [1., 1., 0.]],
        );
        let p = point(&square, [width / 4., 0.1]).unwrap();
        assert!(p.distance(Point3::new(0.25, 0.1, 0.)) < 1e-14);
        assert_eq!(
            point(
                &square,
                [
                    f64::from_bits(width.to_bits() + 1),
                    f64::from_bits(1.0f64.to_bits() + 1)
                ]
            )
            .unwrap(),
            Point3::new(1., 1., 0.)
        );
        // The pin's controls v outer: (i, j) is [u + v, u v + (j == 2), u v] at u = i,
        // v = j / 2.
        let controls = (0..2)
            .flat_map(|i| {
                (0..3).map(move |j| {
                    let (u, v) = (f64::from(i), f64::from(j) / 2.);
                    [u + v, u * v + if j == 2 { 1. } else { 0. }, u * v]
                })
            })
            .collect();
        let rounded = polynomial(
            kv(1, &[0., 0., 1., 1.]),
            kv(2, &[0., 0., 0., 1., 1., 1.]),
            2,
            3,
            controls,
        );
        assert_eq!(singular_corner(&rounded).unwrap(), Some(0));
    }

    #[test]
    fn rechart_nearest_finds_the_exact_curved_witness() {
        // The pin asserted its foot equal to the plan projector's; here the projector is the
        // certified `Surface::invert`, held to the exact witness.
        let source = Source::new(atlas_quarter_cylinder()).unwrap();
        let w = core::f64::consts::FRAC_1_SQRT_2;
        let query = Point3::new(1.02 * w, 1.02 * w, 1.0);
        let mut budget = Budget::new(u64::MAX);
        let (at, point) = source.nearest(query, &mut budget).unwrap();
        assert!((at[0] - 4.0).abs() < 1e-10 && (at[1] - 1.0).abs() < 1e-10);
        assert!(point.distance(Point3::new(w, w, 1.0)) < 1e-10);
        assert!((point.distance(query) - 0.02).abs() < 1e-10);
        assert!(
            source
                .frame([2.0 - f64::EPSILON * 2., 1.0], Vec3::X)
                .is_none()
        );
    }
}
