// Written for solidcorex. Apache-2.0.
//! Where a side of one NURBS patch lies along the other patch, or meets it at points (row
//! PF693): the pin's boundary-curve step, `find_boundary_start_points_under` with
//! `add_boundary_curve` and `compute_curve_type`.
//!
//! The pin's order is kept: the first surface's sides, then the second's, each at min u,
//! min v, max u and max v; a stretch whose middle lies on one already found is not taken
//! again, so a side two patches share is one [`Stretch`], which names both sides.
//!
//! # What makes a stretch
//!
//! [`intersect_curve_ranged`] gives the ranges of a side that lie on the other patch, from a
//! proof or from stations along the side: the answer built on them is sampled either way. One is a
//! [`Stretch`] when all of these hold:
//!
//! - it is longer than 1/100 of the side ([`is_long`]); a shorter one is a point, at the end
//!   nearer the other patch unless the start is on that patch's own side;
//! - the distances from the other patch at its two ends are within a factor of 100 of each
//!   other, each read as at least `EFF_ZERO` ([`is_even`]): a side that leaves the patch at a
//!   slant is no stretch;
//! - its middle is on no stretch found before;
//! - it has a pcurve on each patch whose image is within the tolerance of it, at every
//!   parameter. That distance is computed ([`pcurve_edge_gap`]), never assumed.
//!
//! An end that is no corner of its side is where the side crosses the other patch's side
//! ([`Curve::meetings`]), not where it has gone past that by the tolerance.
//!
//! Its [`Kind`] is read at its middle, or at the first of the pin's other fractions where both
//! surfaces have normals and curvatures.
//!
//! The tolerance is the pair's coincidence (the resolution's zone, or an operand's recorded
//! accuracy where that is wider): a side within it of the other patch is on it. The pin's
//! is its trace's approximation tolerance, which is wider, so a side the pin takes may have
//! no stretch here.

use std::sync::Arc;

use scx_curve::{Curve, Curve2, CurveError, Line2, Meeting};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::math::{EFF_ZERO, EFF_ZERO_SQRT};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{Collapse, NurbsSurface, ParamAxis};
use scx_surface::{
    Aim, Contact, CurveSurfaceHit, GapError, PcurveAim, PcurveFit, PcurveFitError, Short, Surface,
    SurfaceError, fit_pcurve, intersect_curve_ranged, pcurve_edge_gap, point_curve_gap,
};

use super::loops::Side;
use super::net::up;
use crate::error::SsiError;

/// The sides in the pin's order.
const SIDES: [Side; 4] = [Side::ULow, Side::VLow, Side::UHigh, Side::VHigh];

/// Where along a stretch its kind is read, in order, until both surfaces answer (the pin's
/// `CURVE_TYPE_FRACTIONS`).
const KIND_AT: [f64; 15] = [
    0.5, 0.25, 0.75, 0.375, 0.625, 0.125, 0.875, 0.4375, 0.5625, 0.3125, 0.6875, 0.1875, 0.8125,
    0.0625, 0.9375,
];

/// The pin's limit on normals, curvatures and principal directions that agree.
const SAME: f64 = 1e-4;

/// The most times a short range's point is moved nearer the other patch.
const REFINE: usize = 16;

/// How the two surfaces stand to each other along a stretch.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Kind {
    /// The normals differ.
    Crossing,
    /// The normals are parallel and the curvatures differ.
    Tangent,
    /// The normals are parallel and the curvatures agree: the surfaces may run on together
    /// beside the stretch.
    Coincident,
}

/// An end of a [`Stretch`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct StretchEnd {
    /// The point, on the stretch's curve.
    pub(super) point: Point3,
    /// Its parameters on the two surfaces, in the caller's order: the pcurves' ends.
    pub(super) uv: [Point2; 2],
    /// Whether the side itself ends here. Otherwise the side goes on and leaves the other
    /// patch.
    pub(super) corner: bool,
}

/// A range of one patch's side that lies along the other patch.
#[derive(Clone, Debug)]
pub(super) struct Stretch {
    /// Which surface's side it is (0 or 1), and which side.
    pub(super) on: (usize, Side),
    /// The range of the side's running parameter, which is the parameter of `curve` and of
    /// both `pcurves`.
    pub(super) over: Extent1d,
    /// The other surface's side it also runs along whole, if any, with that side's range.
    #[cfg_attr(not(test), expect(dead_code, reason = "read by the tests"))]
    pub(super) twin: Option<(Side, Extent1d)>,
    /// The side's curve over the range.
    pub(super) curve: Curve,
    /// The pcurves, in the caller's order of the surfaces.
    pub(super) pcurves: [Curve2; 2],
    /// The largest distance, at one parameter, between `curve` and each pcurve's image on its
    /// surface: computed, an upper bound.
    pub(super) reach: [Length; 2],
    /// The start and the end, by the parameter.
    pub(super) ends: [StretchEnd; 2],
    /// How the surfaces stand to each other along it.
    pub(super) kind: Kind,
}

/// A point where a patch's side meets the other patch, on no [`Stretch`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct RimPoint {
    /// Which surface's side it is (0 or 1), and which side.
    pub(super) on: (usize, Side),
    /// The side's running parameter.
    pub(super) t: f64,
    /// The point, on the side.
    pub(super) point: Point3,
    /// Its parameters on the two surfaces, in the caller's order.
    pub(super) uv: [Point2; 2],
    /// The distance from `point` to the other surface.
    pub(super) gap: Length,
    /// Whether the side crosses the other patch or touches it.
    pub(super) contact: Contact,
    /// Whether the point is on a side of the other patch too.
    pub(super) on_both: bool,
}

/// What the sides of two patches have in common with the patches ([`rims`]).
#[derive(Clone, Debug, Default)]
pub(super) struct Rims {
    /// The stretches, in the order found (module docs).
    pub(super) stretches: Vec<Stretch>,
    /// The points on no stretch, in the order found.
    pub(super) points: Vec<RimPoint>,
    /// The sides something could not be decided on. What was found on them is kept, and more
    /// may be there.
    pub(super) undecided: Vec<(usize, Side)>,
}

/// The sides of `s[0]` over `e[0]` and of `s[1]` over `e[1]`, each against the other patch
/// (module docs). `None` unless both surfaces are NURBS.
///
/// # Errors
///
/// [`SsiError::Budget`] when `budget` runs out, [`SsiError::Stopped`] when `stop` is set.
pub(super) fn rims(
    s: [&Surface; 2],
    e: [&Extent2d; 2],
    res: Resolution,
    tol: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Rims>, SsiError> {
    let [Surface::Nurbs(a), Surface::Nurbs(b)] = s else {
        return Ok(None);
    };
    // The pcurves are held to the approximation tolerance, widened by what the operands'
    // accuracy adds to the coincidence past the resolution.
    let tol = tol.mm().max(res.zone().mm());
    let mut w = Work {
        tol,
        approx: up(res.approx().mm() + (tol - res.zone().mm())),
        res,
        budget,
        stop,
        out: Rims::default(),
        beside: Vec::new(),
    };
    let patches = [
        Patch {
            s: s[0],
            n: a,
            e: *e[0],
        },
        Patch {
            s: s[1],
            n: b,
            e: *e[1],
        },
    ];
    let [pa, pb] = &patches;
    for (k, this, other) in [(0, pa, pb), (1, pb, pa)] {
        for side in SIDES {
            match w.side(k, side, this, other) {
                Ok(true) => {}
                Ok(false) | Err(Cut::Undecided) => w.out.undecided.push((k, side)),
                Err(Cut::End(e)) => return Err(e),
            }
        }
    }
    let Work {
        mut out,
        tol,
        budget,
        stop,
        beside,
        ..
    } = w;
    // A stretch found after a point may run over it.
    let mut kept = Vec::with_capacity(out.points.len());
    for p in out.points {
        match on_stretch(p.point, &out.stretches, tol, budget, stop) {
            Ok(true) => {}
            Ok(false) | Err(Cut::Undecided) => kept.push(p),
            Err(Cut::End(e)) => return Err(e),
        }
    }
    kept.extend(beside);
    out.points = kept;
    Ok(Some(out))
}

/// Why a step gave nothing.
pub(super) enum Cut {
    /// Nothing proved or measured says which.
    Undecided,
    /// The budget or the stop.
    End(SsiError),
}

impl From<SurfaceError> for Cut {
    fn from(e: SurfaceError) -> Self {
        match e {
            SurfaceError::Exhausted(x) => Self::End(x.into()),
            SurfaceError::Stopped => Self::End(SsiError::Stopped),
            _ => Self::Undecided,
        }
    }
}

impl From<CurveError> for Cut {
    fn from(e: CurveError) -> Self {
        match e {
            CurveError::Exhausted(x) => Self::End(x.into()),
            CurveError::Stopped => Self::End(SsiError::Stopped),
            _ => Self::Undecided,
        }
    }
}

impl From<GapError> for Cut {
    fn from(e: GapError) -> Self {
        match e {
            GapError::Undecided {
                why: Short::Exhausted(x),
                ..
            } => Self::End(x.into()),
            GapError::Undecided {
                why: Short::Stopped,
                ..
            } => Self::End(SsiError::Stopped),
            _ => Self::Undecided,
        }
    }
}

/// One of the two patches.
struct Patch<'s> {
    s: &'s Surface,
    n: &'s NurbsSurface<3>,
    e: Extent2d,
}

impl Patch<'_> {
    /// The parameter a side holds, its value there, and the range of the other one.
    const fn held(&self, side: Side) -> (ParamAxis, f64, Extent1d) {
        let e = &self.e;
        match side {
            Side::ULow => (ParamAxis::U, e.x_min(), e.y_interval()),
            Side::UHigh => (ParamAxis::U, e.x_max(), e.y_interval()),
            Side::VLow => (ParamAxis::V, e.y_min(), e.x_interval()),
            Side::VHigh => (ParamAxis::V, e.y_max(), e.x_interval()),
        }
    }

    /// Whether the surface has one point and one normal at `uv`, to `tol`.
    fn is_regular(&self, uv: Point2, tol: f64) -> bool {
        matches!(self.s.collapse(uv, tol), Ok(Collapse::Neither)) && normal(self.s, uv).is_some()
    }
}

/// Whether the side, over a range of it within the tolerance of the other patch, leaves
/// that patch from its nearer end by bending rather than at a slant: its slope off the
/// patch's tangent plane at that end, over the range's length, is at most half the
/// farther end's distance. A side that slants away rises that whole distance at its
/// first slope; one that leaves from a tangency, as a parabola does, rises more than half
/// of it by its curvature. Such a range is a stretch however uneven its ends' distances
/// are: the pin's deviation ratio reads a side at its approximation tolerance, where the
/// range of a tangency is one touch point.
fn leaves_tangent(rim: &Rim, over: Extent1d, feet: [(Point2, f64); 2]) -> bool {
    let [(q0, d0), (q1, d1)] = feet;
    let (t, q) = if d0 <= d1 {
        (over.min(), q0)
    } else {
        (over.max(), q1)
    };
    let (Some(dir), Some(n)) = (
        rim.curve.tangent_dir(t, Approach::Above),
        normal(rim.other.s, q),
    ) else {
        return false;
    };
    let length = (rim.curve.point(over.max()) - rim.curve.point(over.min())).length();
    dir.as_vec().dot(n).abs() * length <= 0.5 * d0.max(d1)
}

/// `uv` with the held parameter `c` and the running one `t`.
const fn on_side(axis: ParamAxis, c: f64, t: f64) -> Point2 {
    match axis {
        ParamAxis::U => Point2::new(c, t),
        ParamAxis::V => Point2::new(t, c),
    }
}

/// `pair` in the caller's order, where its first is of surface `k`.
pub(super) fn ordered<T>(k: usize, pair: [T; 2]) -> [T; 2] {
    let [this, other] = pair;
    if k == 0 { [this, other] } else { [other, this] }
}

/// One call's state.
struct Work<'w> {
    tol: f64,
    /// The bar for a stretch's pcurve on each patch.
    approx: f64,
    res: Resolution,
    budget: &'w mut Budget,
    stop: &'w Stop,
    out: Rims,
    /// The points [`Work::beside`] finds, kept apart from the filter by stretches.
    beside: Vec<RimPoint>,
}

/// One side of a patch, as a curve.
struct Rim<'r> {
    /// Which surface's, and which side.
    on: (usize, Side),
    this: &'r Patch<'r>,
    other: &'r Patch<'r>,
    axis: ParamAxis,
    /// The held parameter's value.
    at: f64,
    /// The running parameter's range.
    ivl: Extent1d,
    curve: Curve,
}

impl Rim<'_> {
    fn this_uv(&self, t: f64) -> Point2 {
        on_side(self.axis, self.at, t)
    }

    /// Whether this is one of the two sides at a parameter's high end.
    const fn is_high(&self) -> bool {
        matches!(self.on.1, Side::UHigh | Side::VHigh)
    }
}

impl Work<'_> {
    /// Every stretch and point of one side, added to the answer; false where one of them
    /// could not be decided.
    fn side(&mut self, k: usize, side: Side, this: &Patch, other: &Patch) -> Result<bool, Cut> {
        let Some(rim) = self.rim(k, side, this, other)? else {
            return Ok(true);
        };
        let ivl = rim.ivl;
        self.search(&rim, ivl, true)
    }

    /// Side `side` of `this` as a curve against `other`; `None` where it is a point or its box
    /// is away from the other patch's.
    fn rim<'r>(
        &self,
        k: usize,
        side: Side,
        this: &'r Patch<'r>,
        other: &'r Patch<'r>,
    ) -> Result<Option<Rim<'r>>, Cut> {
        let (axis, at, ivl) = this.held(side);
        let line = this
            .n
            .iso(axis, at)
            .map_err(|_| Cut::Undecided)?
            .trimmed(ivl)
            .map_err(|_| Cut::Undecided)?;
        let hull = Extent3d::hull(line.points().iter().map(|&[x, y, z]| Point3::new(x, y, z)))
            .ok_or(Cut::Undecided)?;
        if hull.max_dimension() <= EFF_ZERO {
            return Ok(None);
        }
        let there = other.s.box_over(other.e).ok_or(Cut::Undecided)?;
        if hull.are_disjoint(&there, self.tol) {
            return Ok(None);
        }
        Ok(Some(Rim {
            on: (k, side),
            this,
            other,
            axis,
            at,
            ivl,
            curve: Curve::Nurbs(Arc::new(line)),
        }))
    }

    /// Every stretch and point of `rim` over `over`, added to the answer; false where one of
    /// them could not be decided. A range long enough for a stretch is undecided where
    /// `stretches` is false.
    fn search(&mut self, rim: &Rim, over: Extent1d, stretches: bool) -> Result<bool, Cut> {
        let ivl = rim.ivl;
        let other = rim.other;
        let (hits, _) = intersect_curve_ranged(
            &rim.curve,
            &over,
            other.s,
            &other.e,
            Resolution::new(Length::from_mm(self.tol)).unwrap_or(self.res),
            self.budget,
            self.stop,
        )?;
        let mut decided = true;
        for hit in hits {
            let found = match hit {
                CurveSurfaceHit::Point { t, uv, contact, .. } => match contact {
                    Contact::Crossing => Ok((t, uv)),
                    Contact::Tangent => self.settled(rim, t, uv),
                }
                .and_then(|(t, uv)| {
                    let inside = other.e.contains_point(uv, EFF_ZERO);
                    let uv = if inside {
                        uv
                    } else {
                        self.foot(other, rim.curve.point(t))?.0
                    };
                    self.point(rim, t, uv, contact);
                    Ok(())
                }),
                CurveSurfaceHit::Overlap { t } if is_long(&t, &ivl) => {
                    if stretches {
                        self.stretch(rim, t)
                    } else {
                        Err(Cut::Undecided)
                    }
                }
                CurveSurfaceHit::Overlap { t } => self.short(rim, t),
            };
            match found {
                Ok(()) => {}
                Err(Cut::Undecided) => decided = false,
                Err(end) => return Err(end),
            }
        }
        Ok(decided)
    }

    /// The nearest point of the patch to `p`, its distance, and its parameters.
    fn foot(&mut self, on: &Patch, p: Point3) -> Result<(Point2, f64), Cut> {
        let f =
            on.s.invert(p, None, Some(&on.e), self.budget, self.stop)?
                .into_foot();
        if on.e.contains_point(f.at, EFF_ZERO) {
            return Ok((f.at, f.distance));
        }
        // The net's nearest point is past the patch's end: the patch's is on a side. On a part
        // of a closed net that starts at the seam, a point at its corner is also at the net's
        // other end.
        let mut best: Option<(Point2, f64)> = None;
        for side in SIDES {
            let (axis, c, ivl) = on.held(side);
            let line = on.n.iso(axis, c).map_err(|_| Cut::Undecided)?;
            let line = line.trimmed(ivl).map_err(|_| Cut::Undecided)?;
            let f = Curve::Nurbs(Arc::new(line))
                .invert_within(p, Some(&ivl), self.budget, self.stop)?
                .into_foot();
            if best.is_none_or(|(_, d)| f.distance < d) {
                best = Some((on_side(axis, c, ivl.clamp_value(f.at)), f.distance));
            }
        }
        best.ok_or(Cut::Undecided)
    }

    /// Adds the side's point at `t`, met at `uv` of the other patch: not at a pole of either,
    /// and not twice.
    fn point(&mut self, rim: &Rim, t: f64, uv: Point2, contact: Contact) {
        let here = rim.this_uv(t);
        if !rim.this.is_regular(here, self.tol) || !rim.other.is_regular(uv, self.tol) {
            return;
        }
        let point = rim.curve.point(t);
        let p = RimPoint {
            on: rim.on,
            t,
            point,
            uv: ordered(rim.on.0, [here, uv]),
            gap: Length::from_mm((point - rim.other.s.point(uv)).length()),
            contact,
            on_both: rim.other.e.is_point_on_boundary(uv, 100.0 * EFF_ZERO).0,
        };
        let e = ordered(rim.on.0, [rim.this.e, rim.other.e]);
        // Two sides meet at a corner, and a closed patch has one place at two parameters: the
        // same point only where both surfaces' parameters agree.
        let same = |q: &RimPoint| {
            (q.point - point).length() <= self.tol
                && q.uv
                    .iter()
                    .zip(&p.uv)
                    .zip(&e)
                    .all(|((a, b), e)| (*a - *b).length() <= EFF_ZERO_SQRT * e.max_dimension())
        };
        if !self.out.points.iter().any(same) {
            self.out.points.push(p);
        }
    }

    /// A touching point moved to where the side runs along the other patch. The search gives
    /// any point of the range within the tolerance, so one as far off as the tolerance's root
    /// times the radius the two part with, where the side is not yet tangent. Newton on the
    /// side's slope over the other patch, kept as long as it stays within the tolerance.
    fn settled(&mut self, rim: &Rim, t: f64, uv: Point2) -> Result<(f64, Point2), Cut> {
        let (mut t, mut uv) = (t, uv);
        for _ in 0..REFINE {
            let c = rim.curve.jet::<2>(t, Approach::Above);
            let [along, bend] = c.d;
            let sides = [Approach::Above; 2];
            let (Some(n), Some(k)) = (
                normal(rim.other.s, uv),
                rim.other.s.normal_curvature(uv, sides, along),
            ) else {
                break;
            };
            let step = along.dot(n) / (bend.dot(n) - k.along * along.dot(along));
            let next = rim.ivl.clamp_value(t - step);
            if !next.is_finite() || (next - t).abs() <= EFF_ZERO * rim.ivl.length() {
                break;
            }
            let (at, gap) = self.foot(rim.other, rim.curve.point(next))?;
            if gap > self.tol {
                break;
            }
            (t, uv) = (next, at);
        }
        Ok((t, uv))
    }

    /// A range too short for a stretch, as the point of it nearest the other patch: from the
    /// better end (the start where that is on the other patch's side), moved by nearest
    /// points while that brings it nearer.
    fn short(&mut self, rim: &Rim, over: Extent1d) -> Result<(), Cut> {
        let mut t = over.min();
        let (mut uv, mut gap) = self.foot(rim.other, rim.curve.point(t))?;
        let (uv1, gap1) = self.foot(rim.other, rim.curve.point(over.max()))?;
        if gap > gap1 && !rim.other.e.is_point_on_boundary(uv, EFF_ZERO).0 {
            (t, uv, gap) = (over.max(), uv1, gap1);
        }
        let about = over
            .expanded(rim.ivl.length() * EFF_ZERO_SQRT)
            .and_then(|x| x.intersect(rim.ivl))
            .ok_or(Cut::Undecided)?;
        for _ in 0..REFINE {
            let next = rim
                .curve
                .invert_within(rim.other.s.point(uv), Some(&about), self.budget, self.stop)?
                .into_foot()
                .at;
            let (uv1, gap1) = self.foot(rim.other, rim.curve.point(next))?;
            if gap1 >= gap {
                break;
            }
            (t, uv, gap) = (next, uv1, gap1);
        }
        self.point(rim, t, uv, Contact::Tangent);
        Ok(())
    }

    /// The range of the side on the other patch, where `over` runs on past the patch's own
    /// side by as much as the tolerance allows: an end that is no corner, and whose foot is on
    /// a side there, moves to the nearest point the two sides have in common.
    fn clipped(&mut self, rim: &Rim, over: Extent1d) -> Result<Extent1d, Cut> {
        let mut to = [over.min(), over.max()];
        for (t, corner) in to.iter_mut().zip([rim.ivl.min(), rim.ivl.max()]) {
            if *t == corner {
                continue;
            }
            let (uv, _) = self.foot(rim.other, rim.curve.point(*t))?;
            let mut best: Option<f64> = None;
            for side in SIDES {
                let (axis, c, ivl) = rim.other.held(side);
                let held = match axis {
                    ParamAxis::U => uv.x,
                    ParamAxis::V => uv.y,
                };
                if (held - c).abs() > EFF_ZERO_SQRT * rim.other.e.max_dimension() {
                    continue;
                }
                let line = rim.other.n.iso(axis, c).map_err(|_| Cut::Undecided)?;
                let met = rim.curve.meetings(
                    rim.ivl,
                    &Curve::Nurbs(Arc::new(line)),
                    ivl,
                    self.tol,
                    self.budget,
                    self.stop,
                )?;
                // only point meetings move an end: an overlap, proved or owed
                // (`met.owed`, row PF1082), is passed over, so nothing sampled is used
                for m in &met.meets {
                    if let &Meeting::Point { t: [x, _], .. } = m
                        && best.is_none_or(|b| (x - *t).abs() < (b - *t).abs())
                    {
                        best = Some(x);
                    }
                }
            }
            if let Some(x) = best.filter(|x| over.contains_value(*x, 0.0)) {
                *t = x;
            }
        }
        Ok(Extent1d::new(to[0], to[1]).unwrap_or(over))
    }

    /// A long range as a [`Stretch`], where it is one (module docs).
    fn stretch(&mut self, rim: &Rim, over: Extent1d) -> Result<(), Cut> {
        let over = self.clipped(rim, over)?;
        let [p0, p1] = [over.min(), over.max()].map(|t| rim.curve.point(t));
        let mid = rim.curve.point(over.mid());
        let (q0, d0) = self.foot(rim.other, p0)?;
        let (q1, d1) = self.foot(rim.other, p1)?;
        if !is_even(d0, d1) && !leaves_tangent(rim, over, [(q0, d0), (q1, d1)]) {
            return Ok(());
        }
        if on_stretch(mid, &self.out.stretches, self.tol, self.budget, self.stop)? {
            return Ok(());
        }
        let here = along(rim.axis, rim.at).ok_or(Cut::Undecided)?;
        let Some(near) = self.reach(rim.this, &here, rim, over)? else {
            return Ok(());
        };
        let (qm, _) = self.foot(rim.other, mid)?;
        let feet = self.unseam(rim, [p0, mid, p1], [q0, qm, q1]);
        let Some((there, far, twin)) = self.other_pcurve(rim, over, feet)? else {
            return Ok(());
        };
        let pcurves = ordered(rim.on.0, [here, there]);
        let s = ordered(rim.on.0, [rim.this.s, rim.other.s]);
        let end = |t: f64, point: Point3, corner: bool| {
            let [a, b] = &pcurves;
            StretchEnd {
                point,
                uv: [a.point(t), b.point(t)],
                corner,
            }
        };
        let ends = [
            end(over.min(), p0, over.min() <= rim.ivl.min()),
            end(over.max(), p1, over.max() >= rim.ivl.max()),
        ];
        let kind = kind(s, &pcurves, &over);
        let curve = match &rim.curve {
            Curve::Nurbs(c) => Curve::Nurbs(Arc::new(c.trimmed(over).map_err(|_| Cut::Undecided)?)),
            c => c.clone(),
        };
        self.out.stretches.push(Stretch {
            on: rim.on,
            over,
            twin,
            curve,
            pcurves,
            reach: ordered(rim.on.0, [near, far]),
            ends,
            kind,
        });
        // Beside a stretch along which the surfaces coincide is their shared region, which
        // the pin does not search past.
        match twin {
            Some(twin) if kind != Kind::Coincident => self.beside(rim, over, twin),
            _ => Ok(()),
        }
    }

    /// The points where a stretch's side meets the other patch away from the stretch, and its
    /// twin side this patch: where a sheet folds back to the shared side, so that a curve
    /// across the sheet ends on it. The pin's solve of the side finds those apart from the
    /// stretch, as short ranges that become start points; the ranged search here answers the
    /// side as the stretch alone, so each side is searched again against its patch without the
    /// knot span next to the other side. They are kept although they lie on the stretch: their
    /// parameters are on the other sheet.
    fn beside(
        &mut self,
        rim: &Rim,
        over: Extent1d,
        (side, range): (Side, Extent1d),
    ) -> Result<(), Cut> {
        let held = std::mem::take(&mut self.out.points);
        let found = self.sheets(rim, over, side, range);
        let new = std::mem::replace(&mut self.out.points, held);
        self.beside.extend(new);
        found
    }

    /// [`Self::beside`]'s two searches.
    fn sheets(
        &mut self,
        rim: &Rim,
        over: Extent1d,
        side: Side,
        range: Extent1d,
    ) -> Result<(), Cut> {
        let mut decided = true;
        if let Some(e) = past_span(rim.other, side) {
            let other = Patch { e, ..*rim.other };
            if let Some(r) = self.rim(rim.on.0, rim.on.1, rim.this, &other)? {
                decided &= self.search(&r, over, false)?;
            }
        }
        if let Some(e) = past_span(rim.this, rim.on.1) {
            let this = Patch { e, ..*rim.this };
            if let Some(r) = self.rim(1 - rim.on.0, side, rim.other, &this)? {
                decided &= self.search(&r, range, false)?;
            }
        }
        if decided { Ok(()) } else { Err(Cut::Undecided) }
    }

    /// The largest distance between the side and `pc`'s image on the patch over `over`, where
    /// it is within the tolerance.
    fn reach(
        &mut self,
        on: &Patch,
        pc: &Curve2,
        rim: &Rim,
        over: Extent1d,
    ) -> Result<Option<Length>, Cut> {
        let width = 1e-3 * self.tol;
        let mut gap = |aim| {
            match pcurve_edge_gap(on.s, pc, &rim.curve, &over, aim, self.budget, self.stop) {
                Ok(b) => Ok(b),
                // The bracket is the rounding's: its upper end is still a bound.
                Err(GapError::Undecided {
                    reached,
                    why: Short::Precision,
                }) => Ok(reached),
                Err(e) => Err(Cut::from(e)),
            }
        };
        // Whether it is near first: a pcurve far off is not worth a close figure.
        let decided = gap(Aim::Decide {
            allowance: self.tol,
            width,
        })?;
        if decided.exceeds(self.tol) != Some(false) {
            return Ok(None);
        }
        let d = gap(Aim::Width(width))?.upper();
        Ok(is_near(d, self.tol).then(|| Length::from_mm(d)))
    }

    /// The feet of a stretch's start, middle and end on the other patch, read on one side of
    /// its seam. Where the whole stretch is at both ends of a parameter (a closed patch's
    /// seam), the pin takes the low one for a low side and the high one for a high side. Where
    /// only an end is, the one nearer the middle's foot is taken.
    fn unseam(&self, rim: &Rim, p: [Point3; 3], q: [Point2; 3]) -> [Point2; 3] {
        let (s, e) = (rim.other.s, &rim.other.e);
        let mut out = q;
        for axis in [ParamAxis::U, ParamAxis::V] {
            let ivl = match axis {
                ParamAxis::U => e.x_interval(),
                ParamAxis::V => e.y_interval(),
            };
            let split = |q: Point2| match axis {
                ParamAxis::U => (q.x, q.y),
                ParamAxis::V => (q.y, q.x),
            };
            let both = |p: Point3, q: Point2| {
                [ivl.min(), ivl.max()]
                    .into_iter()
                    .all(|c| (s.point(on_side(axis, c, split(q).1)) - p).length() <= self.tol)
            };
            let [p0, pm, p1] = p;
            let [q0, qm, q1] = out;
            let seam = [both(p0, q0), both(pm, qm), both(p1, q1)];
            let to = |q: Point2, high: bool| {
                on_side(axis, if high { ivl.max() } else { ivl.min() }, split(q).1)
            };
            out = if seam == [true; 3] {
                [q0, qm, q1].map(|q| to(q, rim.is_high()))
            } else {
                let high = split(qm).0 > ivl.mid();
                [
                    if seam[0] { to(q0, high) } else { q0 },
                    qm,
                    if seam[2] { to(q1, high) } else { q1 },
                ]
            };
        }
        out
    }

    /// The stretch's pcurve on the other patch and its reach: the line between its ends'
    /// feet (along the patch's own side first, which is then the twin) where that is within
    /// the approximation tolerance, else a fit.
    #[expect(clippy::type_complexity, reason = "one private answer, read at once")]
    fn other_pcurve(
        &mut self,
        rim: &Rim,
        over: Extent1d,
        [q0, qm, q1]: [Point2; 3],
    ) -> Result<Option<(Curve2, Length, Option<(Side, Extent1d)>)>, Cut> {
        for side in SIDES {
            let (axis, c, ivl) = rim.other.held(side);
            let slack = EFF_ZERO_SQRT * rim.other.e.max_dimension();
            let split = |q: Point2| match axis {
                ParamAxis::U => (q.x, q.y),
                ParamAxis::V => (q.y, q.x),
            };
            if [q0, qm, q1].iter().any(|q| (split(*q).0 - c).abs() > slack) {
                continue;
            }
            let [r0, r1] = [q0, q1].map(|q| {
                let r = split(q).1;
                // An end at the side's own end, to rounding.
                let near = ivl.snap_value(r, 1e3 * EFF_ZERO * ivl.max_dimension());
                on_side(axis, c, near)
            });
            if let Some((pc, d)) = self.line(rim, over, r0, r1)? {
                let range = Extent1d::spanning(split(r0).1, split(r1).1);
                return Ok(range.map(|x| (pc, d, Some((side, x)))));
            }
        }
        if let Some((pc, d)) = self.line(rim, over, q0, q1)? {
            return Ok(Some((pc, d, None)));
        }
        let fit = fit_pcurve(
            &rim.curve,
            rim.other.s,
            over,
            PcurveAim::within(self.approx),
            self.res,
            self.budget,
            self.stop,
        );
        let pc = match fit {
            Ok(PcurveFit::Exact(c)) => c,
            Ok(PcurveFit::Fitted(f)) => Curve2::Nurbs(f.pcurve),
            Err(PcurveFitError::Exhausted(x)) => return Err(Cut::End(x.into())),
            Err(PcurveFitError::Stopped) => return Err(Cut::End(SsiError::Stopped)),
            Err(PcurveFitError::OffSurface { .. }) => return Ok(None),
            Err(_) => return Err(Cut::Undecided),
        };
        Ok(self
            .reach(rim.other, &pc, rim, over)?
            .map(|d| (pc, d, None)))
    }

    /// The line from `q0` to `q1` of the other patch over `over`, and its reach, where that is
    /// within the approximation tolerance.
    fn line(
        &mut self,
        rim: &Rim,
        over: Extent1d,
        q0: Point2,
        q1: Point2,
    ) -> Result<Option<(Curve2, Length)>, Cut> {
        let d = (q1 - q0) * (1.0 / over.length());
        let Ok(line) = Line2::new(q0 - d * over.min(), d) else {
            return Ok(None);
        };
        let pc = Curve2::Line(line);
        let d = self.reach(rim.other, &pc, rim, over)?;
        Ok(d.filter(|d| d.mm() <= self.approx).map(|d| (pc, d)))
    }
}

/// `p`'s extent without the knot span next to `side`; `None` where that span is all of it.
fn past_span(p: &Patch, side: Side) -> Option<Extent2d> {
    let (axis, c, _) = p.held(side);
    let ivl = match axis {
        ParamAxis::U => p.e.x_interval(),
        ParamAxis::V => p.e.y_interval(),
    };
    let knots = p.n.knots(axis).iter().copied();
    let rest = if matches!(side, Side::UHigh | Side::VHigh) {
        let k = knots.rev().find(|&k| k < c && k > ivl.min())?;
        Extent1d::new(ivl.min(), k)?
    } else {
        let k = knots.into_iter().find(|&k| k > c && k < ivl.max())?;
        Extent1d::new(k, ivl.max())?
    };
    Some(match axis {
        ParamAxis::U => p.e.with_x_interval(rest),
        ParamAxis::V => p.e.with_y_interval(rest),
    })
}

/// The pcurve of a patch's own side: the held parameter `c`, the other the curve's own.
fn along(axis: ParamAxis, c: f64) -> Option<Curve2> {
    let d = match axis {
        ParamAxis::U => Vec2::new(0.0, 1.0),
        ParamAxis::V => Vec2::new(1.0, 0.0),
    };
    Line2::new(on_side(axis, c, 0.0), d).ok().map(Curve2::Line)
}

/// Whether a range is long enough for a stretch: more than 1/100 of its side.
pub(super) fn is_long(over: &Extent1d, side: &Extent1d) -> bool {
    over.length() > side.length() / 100.0
}

/// Whether the distances at a range's ends are within a factor of 100, each read as at least
/// `EFF_ZERO`.
pub(super) fn is_even(start: f64, end: f64) -> bool {
    let ratio = start.max(EFF_ZERO) / end.max(EFF_ZERO);
    (0.01..=100.0).contains(&ratio)
}

/// Whether a stretch's distance from a surface is within the tolerance.
pub(super) fn is_near(distance: f64, tol: f64) -> bool {
    distance <= tol
}

/// Whether `p` is within `tol` of a stretch. A distance equal to `tol` to its rounding is.
pub(super) fn on_stretch(
    p: Point3,
    found: &[Stretch],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Cut> {
    let aim = Aim::Decide {
        allowance: tol,
        width: 1e-3 * tol,
    };
    for s in found {
        if point_curve_gap(p, &s.curve, &s.over, aim, budget, stop)?.exceeds(tol) != Some(true) {
            return Ok(true);
        }
    }
    Ok(false)
}

pub(super) fn normal(s: &Surface, uv: Point2) -> Option<Vec3> {
    s.normal(uv, [Approach::Above; 2]).map(UnitVec3::as_vec)
}

/// How the surfaces stand to each other along a stretch (the pin's `compute_curve_type`):
/// parallel normals without curvatures anywhere are tangent, no normals crossing.
fn kind(s: [&Surface; 2], pcurves: &[Curve2; 2], over: &Extent1d) -> Kind {
    let ([a, b], [pa, pb]) = (s, pcurves);
    let mut parallel = false;
    for f in KIND_AT {
        let t = over.evaluate(f);
        let (ua, ub) = (pa.point(t), pb.point(t));
        let (Some(na), Some(nb)) = (normal(a, ua), normal(b, ub)) else {
            continue;
        };
        if !are_parallel(na, nb) {
            return Kind::Crossing;
        }
        // One tangent frame for both, and the second's bends about the first's normal.
        let su = a.jet::<1>(ua, [Approach::Above; 2]).get(1, 0);
        let Some(x) = su.and_then(Vec3::normalized) else {
            continue;
        };
        let x = x.as_vec();
        let y = na.cross(x);
        let sign = if na.dot(nb) < 0.0 { -1.0 } else { 1.0 };
        match (bends(a, ua, x, y, 1.0), bends(b, ub, x, y, sign)) {
            (Some(p), Some(q)) if p.agrees(&q) => return Kind::Coincident,
            (Some(_), Some(_)) => return Kind::Tangent,
            _ => parallel = true,
        }
    }
    if parallel {
        Kind::Tangent
    } else {
        Kind::Crossing
    }
}

/// Whether two unit normals are parallel, either way, to the pin's limit.
pub(super) fn are_parallel(a: Vec3, b: Vec3) -> bool {
    a.dot(b).abs() > 1.0 - SAME
}

/// A surface's principal curvatures at a point, the larger first, and the angle of the first
/// one's direction in a tangent frame.
#[derive(Clone, Copy, Debug)]
pub(super) struct Bends {
    pub(super) k: [f64; 2],
    pub(super) angle: f64,
}

/// The principal curvatures of `s` at `uv` in the orthonormal tangent frame `x`, `y`, times
/// `sign`, from its normal curvatures along `x`, `y` and between them.
fn bends(s: &Surface, uv: Point2, x: Vec3, y: Vec3, sign: f64) -> Option<Bends> {
    let along = |d: Vec3| {
        s.normal_curvature(uv, [Approach::Above; 2], d)
            .map(|b| sign * b.along)
            .filter(|k| k.is_finite())
    };
    let (a, d) = (along(x)?, along(y)?);
    let b = along(x + y)? - 0.5 * (a + d);
    let (mean, r) = (0.5 * (a + d), fmath::hypot(0.5 * (a - d), b));
    Some(Bends {
        k: [mean + r, mean - r],
        angle: 0.5 * fmath::atan2(2.0 * b, a - d),
    })
}

impl Bends {
    /// Whether the curvatures agree within the pin's limit, times one more than their size,
    /// and the principal directions line up; at a point that bends the same every way on both
    /// surfaces there are no directions to compare.
    pub(super) fn agrees(&self, o: &Self) -> bool {
        let ([k1, k2], [m1, m2]) = (self.k, o.k);
        let limit = SAME * (1.0 + k1.abs());
        let round = [(k1 - k2).abs() < limit, (m1 - m2).abs() < limit];
        match round {
            [true, true] => (k1 - m1).abs() <= limit,
            [false, false] => {
                fmath::cos(self.angle - o.angle).abs() > 1.0 - SAME
                    && (k1 - m1).abs() <= limit
                    && (k2 - m2).abs() <= SAME * (1.0 + k2.abs())
            }
            _ => false,
        }
    }
}
