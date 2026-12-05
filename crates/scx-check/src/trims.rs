// Written for solidcorex. Apache-2.0.
//! The shape of each NURBS UV trim on its face (row `R10K1`): tests 11 and 13 of the pin's
//! curve check (`SmBSplineCurve::AssertValid`, which the pin's body check runs on every edge
//! use's UV trim with its face's surface, `nurbs::b_spline_curve::p3`). [`run`] runs them
//! under [`Scope::Full`](crate::Scope::Full) on each use whose pcurve is a NURBS curve:
//!
//! - test 11: the trim's speed in `(u, v)` against `tol = (|box| / |domain|) / 10^4`, its
//!   control box's diagonal over its parameter length (the pin's `bounded_scale`), away
//!   from the domain's ends;
//! - test 13: the radius of curvature of the trim mapped by the Cholesky factor of the
//!   surface's first fundamental form at the trim's middle (or at the centre of the
//!   surface's domain where the middle is a singular point; the fork's WR-560
//!   `sm_TrimMetric`), against the mapped box's tolerance; on the trim itself against
//!   `tol` where the surface has no metric at either point.
//!
//! A reading below its tolerance is passed over only where [`certify_image`] proves the
//! trim's image on the surface clears it over the whole trim: its speed against the mapped
//! box's tolerance (the pin's #23062), its radius over the trim less its zero-speed end
//! stretches (the pin's WR-560 bound), and [`certify_stretch`] each stretch to half the
//! growth line it stands for. A trim the bound does not clear is a [`Finding::TrimShape`].
//!
//! **Zero-speed ends.** At an end whose two control points coincide and whose second
//! derivative does not vanish, the radius vanishes as `|t - t_end|`; within the stretch
//! where that growth puts it below the tolerance (the fork's WR-668
//! `sm_ZeroSpeedRadiusStretch`, on the mapped trim moved to the end) a reading is that
//! growth and is passed over.
//!
//! **Basis.** Each finding is [`Basis::Sampled`], owed [`Owed::TrimShape`]: the pin finds the
//! minima of the speed and the radius by its global search; here they are read at
//! [`SAMPLES`] points inside each span and at each knot from both sides, and the edge
//! condition of a stretch (the faces' normals parallel at the vertex, [`tangent_end`]) is
//! read at that one point. The bounds themselves are certified.
//!
//! A stretch counts only at an end that is a vertex of the trim's edge at which the edge's
//! faces are tangent ([`tangent_end`], the rest of the fork's `sm_IsZeroSpeedTangentEnd`):
//! elsewhere coincident end control points are a kink, and the reading stands.
//!
//! The work charged is one unit per reading; the bound runs only on a trim with a reading
//! below its tolerance, at most once per test.

use scx_brep::{Brep, Use, UseGeom};
use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::consts::PARALLEL_ANGLE_RAD;
use scx_num::domain::Clamp;
use scx_num::extent1d::Extent1d;
use scx_num::fmath::hypot;
use scx_num::math::EFF_ZERO;
use scx_num::vector2d::Point2;
use scx_nurbs::{Approach, NurbsCurve};
use scx_surface::{ImageBound, Surface, certify_image, certify_stretch};

use crate::error::CheckError;
use crate::findings::{Finding, TrimFault};

/// The readings inside each span of a trim, besides its knots.
pub(crate) const SAMPLES: usize = 8;

/// The Cholesky factor `[a, b, c]` of a first fundamental form: `(u, v) -> (a u + b v, c v)`.
type Metric = [f64; 3];

/// The pin's `bounded_scale` tolerance of a curve whose box has diagonal `size` over a
/// parameter length `len`: a ten-thousandth of its average speed.
fn scale_tol(size: f64, len: f64) -> f64 {
    (size / len) / 10_000.0
}

/// The diagonal of the box round `pts`; `None` for no points or a non-finite one.
fn box_diagonal(pts: impl Iterator<Item = [f64; 2]>) -> Option<f64> {
    let mut lo = [f64::INFINITY; 2];
    let mut hi = [f64::NEG_INFINITY; 2];
    for [x, y] in pts {
        lo = [lo[0].min(x), lo[1].min(y)];
        hi = [hi[0].max(x), hi[1].max(y)];
    }
    let d = hypot(hi[0] - lo[0], hi[1] - lo[1]);
    d.is_finite().then_some(d)
}

fn map(l: Metric, [x, y]: [f64; 2]) -> [f64; 2] {
    [l[0] * x + l[1] * y, l[2] * y]
}

/// The surface's first fundamental form `[E, F, G]` at `uv`, taken from below in both
/// directions (as the pin), when it is positive definite.
fn form_at(surface: &Surface, uv: Point2) -> Option<[f64; 3]> {
    let jet = surface.jet::<1>(uv, [Approach::Below; 2]);
    let (du, dv) = (jet.get(1, 0)?, jet.get(0, 1)?);
    let efg = [du.dot(du), du.dot(dv), dv.dot(dv)];
    (efg[0] > 0.0 && efg[0] * efg[2] - efg[1] * efg[1] > 0.0).then_some(efg)
}

/// The trim metric (the fork's `sm_TrimMetric`): the Cholesky factor of the surface's first
/// fundamental form at the trim's middle, else at the centre of the surface's domain.
fn metric(trim: &NurbsCurve<2>, surface: &Surface, mid: f64) -> Option<Metric> {
    let at_mid = trim
        .point(mid, Approach::Above)
        .ok()
        .and_then(|[u, v]| form_at(surface, Point2::new(u, v)));
    let efg = at_mid.or_else(|| {
        let d = surface.domain();
        let centre = Point2::new(
            d.u.working(Clamp::Sample).mid(),
            d.v.working(Clamp::Sample).mid(),
        );
        form_at(surface, centre)
    })?;
    let a = efg[0].sqrt();
    Some([
        a,
        efg[1] / a,
        (efg[0] * efg[2] - efg[1] * efg[1]).sqrt() / a,
    ])
}

/// The parameters read on `trim`: each knot from both sides and [`SAMPLES`] points inside
/// each span between.
fn readings(trim: &NurbsCurve<2>) -> Vec<(f64, Approach)> {
    let knots: Vec<f64> = trim.knot_vector().breakpoints().map(|(k, _)| k).collect();
    let mut out = Vec::with_capacity(knots.len() * (SAMPLES + 2));
    for (&a, &b) in knots.iter().zip(knots.iter().skip(1)) {
        out.push((a, Approach::Above));
        out.extend((0..SAMPLES).map(|j| {
            let f = (j as f64 + 0.5) / SAMPLES as f64;
            (a + f * (b - a), Approach::Above)
        }));
        out.push((b, Approach::Below));
    }
    out
}

/// The radius of curvature of a plane curve with derivatives `d1`, `d2`; infinite where it
/// does not turn.
fn radius_of(d1: [f64; 2], d2: [f64; 2]) -> f64 {
    let cross = (d1[0] * d2[1] - d1[1] * d2[0]).abs();
    let speed = hypot(d1[0], d1[1]);
    if cross > 0.0 {
        speed * speed * speed / cross
    } else {
        f64::INFINITY
    }
}

/// `trim` with its control points mapped by `l` (identity for `None`) and moved so that its
/// end `end` (0: the start, 1: the end) is at the origin.
fn moved(trim: &NurbsCurve<2>, l: Option<Metric>, end: usize) -> Option<NurbsCurve<2>> {
    let pts = trim.points();
    let at = |p: [f64; 2]| l.map_or(p, |l| map(l, p));
    let o = at(*if end == 0 { pts.first() } else { pts.last() }?);
    let points = pts
        .iter()
        .map(|&p| {
            let [x, y] = at(p);
            [x - o[0], y - o[1]]
        })
        .collect();
    let weights = trim.weights().map(<[f64]>::to_vec);
    NurbsCurve::new(trim.knot_vector().clone(), points, weights).ok()
}

/// The zero-speed stretch at end `end` (0: the start, 1: the end) of `trim` (the fork's
/// `sm_ZeroSpeedRadiusStretch`, WR-668, read on the trim mapped by `l` and moved to the end):
/// where its two end control points coincide and its second derivative does not vanish,
/// `radius_tol |C'' x C'''| / (2 |C''|^3)`, the length over which the radius, growing as
/// `2 |C''|^3 / |C'' x C'''| |t - t_end|`, stays below `radius_tol`. `0` for no stretch,
/// and where the radius at the stretch's far end is off `radius_tol` by more than half it.
fn stretch(trim: &NurbsCurve<2>, l: Option<Metric>, end: usize, radius_tol: f64) -> f64 {
    let pts = trim.points();
    let pair = if end == 0 {
        pts.first().zip(pts.get(1))
    } else {
        pts.last()
            .zip(pts.len().checked_sub(2).and_then(|i| pts.get(i)))
    };
    let Some((&p_end, &p_next)) = pair else {
        return 0.0;
    };
    let scaled_zero = EFF_ZERO * (1.0 + p_end[0].abs().max(p_end[1].abs()));
    if hypot(p_end[0] - p_next[0], p_end[1] - p_next[1]) > scaled_zero {
        return 0.0;
    }
    let dom = trim.domain();
    let (param, side) = if end == 0 {
        (dom.min(), Approach::Above)
    } else {
        (dom.max(), Approach::Below)
    };
    if !trim
        .derivs::<3>(param, side)
        .is_ok_and(|[_, _, d2]| hypot(d2[0], d2[1]) > scaled_zero)
    {
        return 0.0;
    }
    let Some(local) = moved(trim, l, end) else {
        return 0.0;
    };
    let Ok([_, _, d2, d3]) = local.derivs::<4>(param, side) else {
        return 0.0;
    };
    let cross = (d2[0] * d3[1] - d2[1] * d3[0]).abs();
    let d2_len = hypot(d2[0], d2[1]);
    if cross <= EFF_ZERO * d2_len * d2_len {
        return 0.0;
    }
    let s = radius_tol * cross / (2.0 * d2_len * d2_len * d2_len);
    if s.partial_cmp(&(dom.max() - dom.min())) != Some(core::cmp::Ordering::Less) {
        return 0.0;
    }
    let far = if end == 0 { param + s } else { param - s };
    let Ok([_, a1, a2]) = local.derivs::<3>(far, Approach::Above) else {
        return 0.0;
    };
    let r = radius_of(a1, a2);
    if !r.is_finite() || (r - radius_tol).abs() > 0.5 * radius_tol {
        return 0.0;
    }
    s
}

/// The least reading of `found` (parameter, value), if any.
fn least(found: impl Iterator<Item = (f64, f64)>) -> Option<(f64, f64)> {
    found.fold(None, |best: Option<(f64, f64)>, (t, v)| match best {
        Some((_, b)) if b <= v => best,
        _ => Some((t, v)),
    })
}

/// A failed test: which, the parameter of the worst reading, its value and the tolerance.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Fault {
    kind: TrimFault,
    at: f64,
    value: f64,
    tol: f64,
}

/// Whether end `end` (0: the start, 1: the end) of the NURBS trim `trim` of the use `u`
/// (over the edge's `interval`) is a zero-speed tangent end as far as its edge goes (the
/// edge half of the fork's `sm_IsZeroSpeedTangentEnd`, WR-668; the curve half is
/// [`stretch`]): the trim's end is the edge's end, and the faces of the edge's uses are
/// tangent there ([`faces_tangent`]).
fn tangent_end(u: Use<'_>, trim: &NurbsCurve<2>, interval: Extent1d, end: usize) -> bool {
    let dom = trim.domain();
    let near = EFF_ZERO * (1.0 + (dom.max() - dom.min()));
    let (param, edge_end) = if end == 0 {
        (dom.min(), interval.min())
    } else {
        (dom.max(), interval.max())
    };
    (edge_end - param).abs() <= near && faces_tangent(u, edge_end)
}

/// Whether the faces of the uses of `u`'s edge are tangent at the edge's parameter `t`
/// (the face loop of the fork's `sm_IsZeroSpeedTangentEnd`): each face's normal at its
/// use's pcurve point there (taken from below, as the pin) parallel to the first one's
/// within [`PARALLEL_ANGLE_RAD`] (the pin's `SM_CONTINUITY_ANGLE`), and at least two such
/// faces. A use with no pcurve is passed over; a normal that cannot be read is `false`.
fn faces_tangent(u: Use<'_>, t: f64) -> bool {
    let mut first = None;
    let mut faces = 0usize;
    for other in u.edge().uses() {
        let UseGeom::Pcurve { curve, interval } = other.geom() else {
            continue;
        };
        let p = curve.point(t.clamp(interval.min(), interval.max()));
        let Some(n) = other.face().surface().normal(p, [Approach::Below; 2]) else {
            return false;
        };
        match first {
            None => first = Some(n),
            Some(f) if !scx_num::tol::are_parallel(f.into(), n.into(), PARALLEL_ANGLE_RAD) => {
                return false;
            }
            Some(_) => {}
        }
        faces += 1;
    }
    faces >= 2
}

/// Tests 11 and 13 on the UV trim `trim` on `surface`; `tangent(end)` says whether its end
/// `end` may have a zero-speed stretch ([`tangent_end`]), asked only of an end that has one.
fn faults(
    trim: &NurbsCurve<2>,
    surface: &Surface,
    tangent: impl Fn(usize) -> bool,
    budget: &mut Budget,
) -> Result<Vec<Fault>, CheckError> {
    let dom = trim.domain();
    let (lo, hi) = (dom.min(), dom.max());
    let len = hi - lo;
    // An unsized trim (the pin fails test 11) is a degenerate edge's concern.
    let Some(size) = box_diagonal(trim.points().iter().copied()).filter(|&d| d > 0.0) else {
        return Ok(Vec::new());
    };
    if !(len > 0.0 && len.is_finite()) {
        return Ok(Vec::new());
    }
    let tol = scale_tol(size, len);
    let l = metric(trim, surface, 0.5 * (lo + hi));
    // The mapped box's tolerance; `None` for a mapped trim that cannot be sized.
    let mapped_tol = l
        .and_then(|l| box_diagonal(trim.points().iter().map(|&p| map(l, p))))
        .filter(|&d| d > 0.0)
        .map(|d| scale_tol(d, len));
    let radius_tol = if l.is_some() { mapped_tol } else { Some(tol) };
    let ts = readings(trim);
    budget
        .charge(ts.len() as u64)
        .map_err(|e| CheckError::Exhausted { limit: e.limit })?;
    let at_end = EFF_ZERO * (1.0 + len);
    let mut slow = Vec::new();
    let mut sharp = Vec::new();
    for (t, side) in ts {
        let Ok([_, d1, d2]) = trim.derivs::<3>(t, side) else {
            continue;
        };
        let speed = hypot(d1[0], d1[1]);
        if speed < tol && t - lo > at_end && hi - t > at_end {
            slow.push((t, speed));
        }
        if let Some(rt) = radius_tol {
            let r = l.map_or_else(|| radius_of(d1, d2), |l| radius_of(map(l, d1), map(l, d2)));
            if r < rt {
                sharp.push((t, r));
            }
        }
    }
    let mut out = Vec::new();
    let finding = |kind, (at, value), tol| Fault {
        kind,
        at,
        value,
        tol,
    };
    if let Some(worst) = least(slow.into_iter()) {
        let clears = mapped_tol
            .is_some_and(|st| certify_image(trim, surface, lo, hi, ImageBound::Speed(st)).is_ok());
        if !clears {
            out.push(finding(TrimFault::Slow, worst, tol));
        }
    }
    if let Some(rt) = radius_tol.filter(|_| !sharp.is_empty()) {
        let s = [0, 1].map(|end| {
            let s = stretch(trim, l, end, rt);
            if s > 0.0 && tangent(end) { s } else { 0.0 }
        });
        let others = sharp
            .into_iter()
            .filter(|&(t, _)| t - lo > s[0] && hi - t > s[1]);
        if let Some(worst) = least(others) {
            // The stretches: on the surface, at least half the growth line they stand for.
            let clears = l.is_some()
                && certify_image(trim, surface, lo + s[0], hi - s[1], ImageBound::Radius(rt))
                    .is_ok()
                && s.iter().enumerate().all(|(end, &len)| {
                    len <= 0.0 || certify_stretch(trim, surface, end, len, rt).is_ok()
                });
            if !clears {
                out.push(finding(TrimFault::Sharp, worst, rt));
            }
        }
    }
    Ok(out)
}

/// The trim faults of the body's NURBS UV trims, by face and use order.
pub(crate) fn run(
    body: &Brep,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Finding>, CheckError> {
    let mut out = Vec::new();
    for face in body.faces() {
        let surface = face.surface();
        for lp in face.loops() {
            for u in lp.uses() {
                let UseGeom::Pcurve {
                    curve: Curve2::Nurbs(trim),
                    interval,
                } = u.geom()
                else {
                    continue;
                };
                stop.check().map_err(|_| CheckError::Cancelled)?;
                let edge = u.edge().id();
                let tangent = |end| tangent_end(u, trim, *interval, end);
                out.extend(
                    faults(trim, surface, tangent, budget)?
                        .into_iter()
                        .map(|f| Finding::TrimShape {
                            face: face.id(),
                            edge,
                            fault: f.kind,
                            at: f.at,
                            value: f.value,
                            tol: f.tol,
                            basis: Basis::Sampled {
                                owed: Owed::TrimShape,
                            },
                        }),
                );
            }
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests;
