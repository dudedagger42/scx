// Written for solidcorex. Apache-2.0.
//! A curve carried through a volume (the pin's `SmCrvInVolume`, row PT44): the base curve
//! lives in a [`BSplineVolume`]'s parameter space or in space, and its image is the base
//! curve's points taken through the lattice, then a closed-form [`VolumeMap`], then an
//! affine map, each optional. Nothing is refitted: the image is evaluated where asked, and
//! [`CurveInVolume::exact`] names an exact curve where a rule gives one.
//!
//! Derivatives are carried by the chain rule in a ring of truncated Taylor series
//! (`taylor::Series`): the lattice and the maps are written once over any ring, so the
//! image's first three derivatives need no formula of their own (the pin lifts them by
//! hand from the volume's partial derivatives).
//!
//! The image's breaks ([`CurveInVolume::breaks`]) are the base curve's knots and the
//! points where it crosses an interior knot plane of the lattice, each with how smoothly
//! the image runs across it by the knots; [`CurveInVolume::joins`] grades each from the
//! image's derivatives on its two sides, as the pin's `CalculateContinuities` does.

use std::sync::Arc;

use scx_curve::Curve;
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::jet::CurveJet;
use scx_num::math::{Affine, EFF_ZERO};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::closure::{End, JOIN_ANGLE_DEG, Join, join};

use super::taylor::Series;
use super::{BSplineVolume, CurveImage, CurveParam, KnotJoin, VolumeAxis, VolumeError, VolumeMap};
use super::{Bend, to_local};

/// Why a [`CurveInVolume`] is not built or a query on it has no answer.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum InVolumeError {
    /// The span is not finite, has no length, or reaches past the base curve's domain.
    BadSpan,
    /// The parameter is outside the curve's span.
    Outside {
        /// The parameter.
        s: f64,
    },
    /// The lattice's own cause (a point outside its domain, an overflow).
    Volume(VolumeError),
    /// The image is not finite there.
    NotFinite,
    /// Where the base curve crosses the lattice's knot plane `knot` of `axis` is not decided:
    /// a NURBS piece touches it where its roots are not isolated.
    Crossing {
        /// The direction.
        axis: VolumeAxis,
        /// The knot.
        knot: f64,
    },
    /// The curve may meet an unbend's cut, where its image jumps: the breaks are not
    /// decided.
    OnCut,
}

impl std::fmt::Display for InVolumeError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::BadSpan => f.write_str("the curve's span is not finite or not in its domain"),
            Self::Outside { s } => write!(f, "the parameter {s} is outside the curve's span"),
            Self::Volume(e) => write!(f, "the lattice: {e}"),
            Self::NotFinite => f.write_str("the image is not finite"),
            Self::Crossing { axis, knot } => write!(
                f,
                "the curve may cross the lattice's knot {knot} along {axis} where no closed form finds it"
            ),
            Self::OnCut => f.write_str("the curve may meet the unbend's cut"),
        }
    }
}

impl std::error::Error for InVolumeError {}

impl From<VolumeError> for InVolumeError {
    fn from(e: VolumeError) -> Self {
        Self::Volume(e)
    }
}

/// A curve through a volume (see the module docs). Its parameter `s` runs over
/// [`CurveInVolume::over`]; the base curve's parameter is `t = scale s + shift`.
#[derive(Clone, Debug, PartialEq)]
pub struct CurveInVolume {
    curve: Curve,
    over: Extent1d,
    scale: f64,
    shift: f64,
    lattice: Option<Arc<BSplineVolume>>,
    map: Option<VolumeMap>,
    after: Option<Affine>,
}

impl CurveInVolume {
    /// `curve` over `over`, in space, through `map` (`m_bInParamSpace` false).
    ///
    /// # Errors
    ///
    /// [`InVolumeError::BadSpan`] for a span not finite, of no length, or past the curve's
    /// domain.
    pub fn in_space(curve: Curve, over: Extent1d, map: VolumeMap) -> Result<Self, InVolumeError> {
        Self::build(curve, over, None, Some(map))
    }

    /// `curve` over `over` in the parameter space of `lattice`, through it and then through
    /// `then` (`m_bInParamSpace` true: the pin's lattice first, then its compounded maps).
    ///
    /// # Errors
    ///
    /// As [`CurveInVolume::in_space`].
    pub fn in_parameters(
        curve: Curve,
        over: Extent1d,
        lattice: Arc<BSplineVolume>,
        then: Option<VolumeMap>,
    ) -> Result<Self, InVolumeError> {
        Self::build(curve, over, Some(lattice), then)
    }

    fn build(
        curve: Curve,
        over: Extent1d,
        lattice: Option<Arc<BSplineVolume>>,
        map: Option<VolumeMap>,
    ) -> Result<Self, InVolumeError> {
        let (a, b) = (over.min(), over.max());
        let inside = match curve.domain() {
            ParamDomain::Bounded(e) => e.min() <= a && b <= e.max(),
            ParamDomain::AtLeast { from, .. } => from <= a,
            ParamDomain::AtMost { to, .. } => b <= to,
            _ => true,
        };
        if !(a.is_finite() && b.is_finite() && a < b && inside) {
            return Err(InVolumeError::BadSpan);
        }
        Ok(Self {
            curve,
            over,
            scale: 1.0,
            shift: 0.0,
            lattice,
            map,
            after: None,
        })
    }

    /// The span of the parameter (`GetNaturalInterval`; always bounded, `IsBounded`).
    #[must_use]
    pub const fn over(&self) -> Extent1d {
        self.over
    }

    /// The base curve, its parameter `t = scale s + shift`.
    #[must_use]
    pub const fn curve(&self) -> &Curve {
        &self.curve
    }

    /// Whether the base curve lives in a lattice's parameter space (`m_bInParamSpace`).
    #[must_use]
    pub const fn in_parameter_space(&self) -> bool {
        self.lattice.is_some()
    }

    fn base(&self, s: f64) -> Result<f64, InVolumeError> {
        if !self.over.contains_value(s, 0.0) {
            return Err(InVolumeError::Outside { s });
        }
        Ok(self.scale * s + self.shift)
    }

    /// The base curve's span.
    fn base_over(&self) -> Option<Extent1d> {
        let (a, b) = (self.over.min(), self.over.max());
        Extent1d::spanning(self.scale * a + self.shift, self.scale * b + self.shift)
    }

    /// The point at `s` (`EvaluatePoint`).
    ///
    /// # Errors
    ///
    /// [`InVolumeError::Outside`] off the span; the lattice's [`VolumeError`];
    /// [`InVolumeError::NotFinite`] for an image not finite.
    pub fn point(&self, s: f64) -> Result<Point3, InVolumeError> {
        let mut p = self.curve.point(self.base(s)?);
        if let Some(l) = &self.lattice {
            p = l.map([p.x, p.y, p.z])?;
        }
        if let Some(m) = &self.map {
            p = m.map(p);
        }
        if let Some(a) = &self.after {
            p = a.apply(p);
        }
        if p.is_finite() {
            Ok(p)
        } else {
            Err(InVolumeError::NotFinite)
        }
    }

    /// The point and the first three derivatives at `s` (`Evaluate`), from `side` where the
    /// base curve or the lattice is not smooth: the lattice's basis in each direction is
    /// read from the side the base curve moves to (the pin's rule, by the sign of each
    /// component of the tangent).
    ///
    /// # Errors
    ///
    /// As [`CurveInVolume::point`].
    pub fn jet(&self, s: f64, side: Approach) -> Result<CurveJet<3>, InVolumeError> {
        let t = self.base(s)?;
        let k = self.scale;
        let side_t = if k < 0.0 { flip(side) } else { side };
        let j = self.curve.jet::<3>(t, side_t);
        let [d1, d2, d3] = j.d;
        // the base curve's derivatives in `s`: `k^i` times those in `t`
        let comp = |f: fn(Vec3) -> f64, p: f64| {
            Series::of(p, [k * f(d1), k * k * f(d2), k * k * k * f(d3)])
        };
        let mut q = [
            comp(|v| v.x, j.point.x),
            comp(|v| v.y, j.point.y),
            comp(|v| v.z, j.point.z),
        ];
        if let Some(l) = &self.lattice {
            let moving = |v: f64| if v > 0.0 { side } else { flip(side) };
            let sides = [moving(k * d1.x), moving(k * d1.y), moving(k * d1.z)];
            q = l.map_series(q, sides)?;
        }
        if let Some(m) = &self.map {
            let [x, y, z] = q;
            let p = m.map(Point3::new(x, y, z));
            q = [p.x, p.y, p.z];
        }
        if let Some(a) = &self.after {
            let [x, y, z] = q;
            let (ax, ay, az, b) = (a.x_axis(), a.y_axis(), a.z_axis(), a.translation_part());
            let row = |cx: f64, cy: f64, cz: f64, c: f64| {
                x * Series::constant(cx)
                    + y * Series::constant(cy)
                    + z * Series::constant(cz)
                    + Series::constant(c)
            };
            q = [
                row(ax.x, ay.x, az.x, b.x),
                row(ax.y, ay.y, az.y, b.y),
                row(ax.z, ay.z, az.z, b.z),
            ];
        }
        let [x, y, z] = q.map(Series::derivs);
        let all = [x, y, z].iter().flatten().all(|v| v.is_finite());
        if !all {
            return Err(InVolumeError::NotFinite);
        }
        let vec = |i: usize| {
            Vec3::new(
                x.get(i).copied().unwrap_or(0.0),
                y.get(i).copied().unwrap_or(0.0),
                z.get(i).copied().unwrap_or(0.0),
            )
        };
        Ok(CurveJet {
            point: Point3::new(x[0], y[0], z[0]),
            d: [vec(1), vec(2), vec(3)],
        })
    }

    /// The same image over `to` (`EditParameterization`): `over` stretched onto `to`.
    ///
    /// # Errors
    ///
    /// [`InVolumeError::BadSpan`] for a `to` not finite or of no length.
    pub fn reparametrized(&self, to: Extent1d) -> Result<Self, InVolumeError> {
        let (a, b) = (to.min(), to.max());
        if !(a.is_finite() && b.is_finite() && a < b) {
            return Err(InVolumeError::BadSpan);
        }
        // s = over.min + (r - a) ratio, t = scale s + shift
        let ratio = self.over.length() / (b - a);
        let scale = self.scale * ratio;
        let shift = self.scale * (self.over.min() - a * ratio) + self.shift;
        if !(scale.is_finite() && shift.is_finite() && scale != 0.0) {
            return Err(InVolumeError::BadSpan);
        }
        Ok(Self {
            over: to,
            scale,
            shift,
            ..self.clone()
        })
    }

    /// The same image run the other way, `C'(s) = C(-s)` over `[-b, -a]`
    /// (`ReverseParameterization`).
    #[must_use]
    pub fn reversed(&self) -> Self {
        Self {
            over: self.over.negated(),
            scale: -self.scale,
            ..self.clone()
        }
    }

    /// The image over `to`, inside the span (`Trim`).
    ///
    /// # Errors
    ///
    /// [`InVolumeError::BadSpan`] for a `to` of no length or not inside the span.
    pub fn trimmed(&self, to: Extent1d) -> Result<Self, InVolumeError> {
        let inside = self.over.min() <= to.min() && to.max() <= self.over.max();
        if !(inside && to.min() < to.max()) {
            return Err(InVolumeError::BadSpan);
        }
        Ok(Self {
            over: to,
            ..self.clone()
        })
    }

    /// The image under `a` too (`Transform`: the pin compounds the transform onto the
    /// volume).
    #[must_use]
    pub fn transformed(&self, a: &Affine) -> Self {
        Self {
            after: Some(self.after.map_or(*a, |b| *a * b)),
            ..self.clone()
        }
    }

    /// The image as an exact curve where every step has a rule for one
    /// (`MakeExactBSplineIfPossible`), `None` where one has not: the lattice never has
    /// (the pin's `SmBSplineVolume` gives none), a map by
    /// [`VolumeMap::exact_image_curve`], an affine map by [`Curve::transformed`]. The
    /// image's parameter is given against `s`.
    ///
    /// # Errors
    ///
    /// The map's [`CurveNot`](super::CurveNot) refusals as [`InVolumeError::OnCut`] or
    /// [`InVolumeError::BadSpan`]; [`InVolumeError::NotFinite`] where the affine image
    /// overflows.
    pub fn exact(&self) -> Result<Option<CurveImage>, InVolumeError> {
        if self.lattice.is_some() {
            return Ok(None);
        }
        let base_over = self.base_over().ok_or(InVolumeError::BadSpan)?;
        let own = CurveParam::Affine {
            scale: self.scale,
            shift: self.shift,
        };
        let (mut curve, mut over, mut param) = (self.curve.clone(), base_over, CurveParam::Same);
        if let Some(m) = &self.map {
            match m.exact_image_curve(&curve, over) {
                Ok(Some(CurveImage::Exact {
                    curve: c,
                    over: o,
                    param: p,
                })) => (curve, over, param) = (c, o, p),
                Err(super::CurveNot::OnCut) => return Err(InVolumeError::OnCut),
                Ok(_) | Err(_) => return Ok(None),
            }
        }
        if let Some(a) = &self.after {
            let (c, shift) = curve.transformed(a).map_err(|_| InVolumeError::NotFinite)?;
            let step = CurveParam::Affine {
                scale: 1.0 / shift.stretch(),
                shift: shift.by() / shift.stretch(),
            };
            over = shift.extent(over).ok_or(InVolumeError::NotFinite)?;
            curve = c;
            param = param.then(step);
        }
        let param = own.then(param);
        Ok(Some(CurveImage::Exact {
            curve,
            over,
            param: if param
                == (CurveParam::Affine {
                    scale: 1.0,
                    shift: 0.0,
                }) {
                CurveParam::Same
            } else {
                param
            },
        }))
    }

    /// Where the image may not be smooth, in order with how it joins there (`GetKnots`
    /// with `CalculateContinuities`): both ends of the span ([`KnotJoin::Broken`]); each
    /// interior knot of the base curve, `C^(p - m)` for its degree `p` and multiplicity `m`
    /// (the pin's multiplicities "as if a cubic", which cap it at `C^2`); and each point
    /// where the base curve crosses an interior knot plane of the lattice, with the
    /// lattice's own join there (capped at `C^2` the same way). A closed-form map adds none.
    ///
    /// The crossings are found in closed form for a line and a conic and by Bernstein roots
    /// on the Bézier pieces of a NURBS curve (`crossings`). Breaks within the pin's UVW
    /// tolerance, `EFF_ZERO (1 + max(lattice size, span))`, are one break, joined as the
    /// rougher; one within it of an end is that end. A stretch lying in a knot plane breaks
    /// where it leaves it (the ends of a Bézier piece in it).
    ///
    /// # Errors
    ///
    /// [`InVolumeError::Crossing`] where a NURBS piece touches a knot plane at roots not
    /// isolated; [`InVolumeError::OnCut`] where the curve's
    /// enclosure meets an unbend's cut; [`InVolumeError::BadSpan`] for a span that
    /// overflows.
    pub fn breaks(&self) -> Result<Vec<(f64, KnotJoin)>, InVolumeError> {
        let base = self.base_over().ok_or(InVolumeError::BadSpan)?;
        let (ta, tb) = (base.min(), base.max());
        let cap = |j: KnotJoin| match j {
            KnotJoin::C(k) => KnotJoin::C(k.min(2)),
            KnotJoin::Broken => KnotJoin::Broken,
        };
        // the pin's UVW tolerance, `EFF_ZERO (1 + max(volume size, curve size))`, the curve's
        // size its span here (a line's natural interval is unbounded)
        let size = self.lattice.as_ref().map_or(0.0, |l| {
            l.domain().iter().fold(0.0_f64, |m, &(a, b)| m.max(b - a))
        });
        let tol = EFF_ZERO * (1.0 + size.max(tb - ta));
        let mut found: Vec<(f64, KnotJoin)> = Vec::new();
        if let Curve::Nurbs(n) = &self.curve {
            let p = n.degree();
            for (t, m) in n.knot_vector().breakpoints() {
                if ta < t && t < tb {
                    let join = p.checked_sub(m).map_or(KnotJoin::Broken, KnotJoin::C);
                    found.push((t, cap(join)));
                }
            }
        }
        let hull = self.curve.enclose_over(ta, tb);
        if let Some(l) = &self.lattice {
            let range = [hull.x, hull.y, hull.z];
            for (axis, r) in VolumeAxis::ALL.into_iter().zip(range) {
                let joins = l.joins(axis);
                let inner = joins.len().saturating_sub(2);
                for &(knot, join) in joins.iter().skip(1).take(inner) {
                    if !(r.lo <= knot && knot <= r.hi) {
                        continue;
                    }
                    let at = crossings::crossings(&self.curve, axis, knot, (ta, tb), tol)
                        .map_err(|_| InVolumeError::Crossing { axis, knot })?;
                    found.extend(at.into_iter().map(|t| (t, cap(join))));
                }
            }
        }
        if let Some(m) = &self.map {
            let start = match &self.lattice {
                Some(l) => l.bound(l.domain()),
                None => Extent3d::from_bounds(
                    hull.x.lo, hull.y.lo, hull.z.lo, hull.x.hi, hull.y.hi, hull.z.hi,
                ),
            };
            let start = start.ok_or(InVolumeError::NotFinite)?;
            if meets_cut(m, start)?.is_some() {
                return Err(InVolumeError::OnCut);
            }
        }
        // a crossing within the tolerance of a knot of the curve, of another crossing or of
        // an end is that break, joined as the rougher (the pin keeps the knot; a break at an
        // end is the end's)
        found.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut inner: Vec<(f64, KnotJoin)> = Vec::with_capacity(found.len());
        for (t, j) in found {
            if t - ta <= tol || tb - t <= tol {
                continue;
            }
            match inner.last_mut() {
                Some(last) if t - last.0 <= tol => last.1 = last.1.min(j),
                _ => inner.push((t, j)),
            }
        }
        let to_s = |t: f64| (t - self.shift) / self.scale;
        let mut out: Vec<(f64, KnotJoin)> = Vec::with_capacity(inner.len() + 2);
        out.push((self.over.min(), KnotJoin::Broken));
        let mut mid: Vec<(f64, KnotJoin)> = inner.into_iter().map(|(t, j)| (to_s(t), j)).collect();
        mid.sort_by(|a, b| a.0.total_cmp(&b.0));
        out.extend(mid);
        out.push((self.over.max(), KnotJoin::Broken));
        Ok(out)
    }
}

impl CurveInVolume {
    /// How the image joins at each of its [`breaks`](Self::breaks), graded geometrically
    /// and parametrically from the image's own one-sided derivatives (the pin's
    /// `CalculateContinuities`, its `evaluate_continuity` at each interior break with the
    /// angle tolerance [`JOIN_ANGLE_DEG`]): [`join`] of the jets from below and from above.
    /// The ends are `None` (the pin's discontinuous ends), and so is a break whose two sides
    /// are apart. A break the knots call `C1` may join more smoothly here (a lattice knot the
    /// map is smooth across), and one they call smooth may join less (a base curve whose
    /// derivative vanishes there).
    ///
    /// # Errors
    ///
    /// As [`CurveInVolume::breaks`] and [`CurveInVolume::jet`].
    pub fn joins(&self) -> Result<Vec<(f64, Option<Join>)>, InVolumeError> {
        let breaks = self.breaks()?;
        let last = breaks.len().saturating_sub(1);
        let end = |j: CurveJet<3>| End {
            point: j.point - Point3::ORIGIN,
            d1: j.d[0],
            d2: j.d[1],
        };
        let mut out = Vec::with_capacity(breaks.len());
        for (i, &(t, _)) in breaks.iter().enumerate() {
            let graded = if i == 0 || i == last {
                None
            } else {
                let below = end(self.jet(t, Approach::Below)?);
                let above = end(self.jet(t, Approach::Above)?);
                join(&below, &above, JOIN_ANGLE_DEG)
            };
            out.push((t, graded));
        }
        Ok(out)
    }
}

const fn flip(side: Approach) -> Approach {
    match side {
        Approach::Above => Approach::Below,
        Approach::Below => Approach::Above,
    }
}

/// Whether the box `b` meets the cut of an unbend in `map` (after the maps before it):
/// `Some(())` where it may, walking the chain by [`VolumeMap::bound`].
fn meets_cut(map: &VolumeMap, b: Extent3d) -> Result<Option<()>, InVolumeError> {
    match map {
        VolumeMap::Unbend(u) => Ok(cut_in(u, b).then_some(())),
        VolumeMap::Bend(_) | VolumeMap::Twist(_) => Ok(None),
        VolumeMap::Chain(maps) => {
            let mut at = b;
            for m in maps.iter() {
                if meets_cut(m, at)?.is_some() {
                    return Ok(Some(()));
                }
                at = m.bound(&at).ok_or(InVolumeError::NotFinite)?;
            }
            Ok(None)
        }
    }
}

/// Whether the box may meet the unbend's cut, the half-plane `y = 0`, `x <= 0` of its
/// frame (axis included): every corner taken to the frame, the hull tested.
fn cut_in(u: &Bend, b: Extent3d) -> bool {
    let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
    for i in 0..8 {
        let pick = |bit: usize, a: f64, c: f64| if i & bit == 0 { a } else { c };
        let p = Point3::new(
            pick(1, b.x_min(), b.x_max()),
            pick(2, b.y_min(), b.y_max()),
            pick(4, b.z_min(), b.z_max()),
        );
        let [x, y, _] = to_local(&u.frame, p);
        for (k, v) in [x, y].into_iter().enumerate() {
            if let (Some(l), Some(h)) = (lo.get_mut(k), hi.get_mut(k)) {
                *l = l.min(v);
                *h = h.max(v);
            }
        }
    }
    let [x_lo, y_lo] = lo;
    let [_, y_hi] = hi;
    x_lo <= 0.0 && y_lo <= 0.0 && 0.0 <= y_hi
}

mod crossings;

#[cfg(test)]
mod tests;
