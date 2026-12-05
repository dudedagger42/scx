// Written for solidcorex. Apache-2.0.
//! Moving a curve's ends onto targets (row `PT412`), keeping its general shape: a port of the
//! pin's `DeformToEndPointTargets` (`BSplineCurve::deform_to_end_point_targets`,
//! `Line::deform_to_end_point_targets` and the dispatch in `Curve`).
//!
//! The NURBS deformation ([`Curve::deformed_to_ends`] for every kind but a line freed at both
//! ends) is the pin's. The curve's degree is raised to an odd one of at least 3. Each end
//! region (the first and last 15% of the domain) is moved rigidly: translated to the target,
//! and turned about it by the least rotation that takes the curve's end tangent to the one
//! asked. Knots are added near the ends until each region holds two. A displacement curve of
//! the same degree, with the end regions' knots only, carries each region's motion on the
//! control points it moves, and so blends the two motions over the middle; it is refined to
//! the curve's knots and added to its control points (weights kept).
//!
//! | pin | here |
//! |---|---|
//! | `SmInValueType`: `Same`, `Unconstrained`, `Specified` with an optional vector (a missing one `StartTangentNotGiven`, `EndTangentNotGiven`) | [`EndTangent`]: `Keep`, `Free`, `Along(UnitVec3)`; a specified tangent always has one |
//! | `want_new_curve`, an edit in place returning `None`, a new curve where one is needed (`InvalidInput` without `want_new_curve`) | [`Curve::deformed_to_ends`] returns the deformed curve and its extent; nothing is edited |
//! | a line freed at both ends edited to the segment between the targets over `[0, 1]`; one shorter than `SM_EFF_ZERO` the X axis over `[0, 0]` | [`Line::through`] the targets over `[0, 1]`; one of no length [`Degenerate::Direction`](crate::Degenerate::Direction) |
//! | the curve's NURB (a conic's) or an approximation (other kinds) deformed | its [`Curve::nurbs_form`] over the extent asked |
//! | degree elevation, knot insertion and refinement statuses ignored | passed on ([`CurveError::Nurbs`]); a curve whose end knots are not clamped is refused ([`DeformError::Unclamped`]) where the pin took its first and last control points for its ends |
//! | the end tangent `P1 - P0` read from the homogeneous points (`drop_w`) | read from the points themselves, the tangent's true direction on a rational curve too (`bug:deform-rational-end-tangent-weighted`) |
//! | the rotation from the frame of the curve's tangent to the frame of the target, the target frame's second axis negated: a half-turn about the tangent when the two are parallel and alike | the least rotation, none when they are alike (`bug:deform-kept-tangent-turns-end-over`); a half-turn about the pin's axis when they are opposite |
//! | a tangent of no length: an arbitrary frame | [`DeformError::NoTangent`] |
//! | `deform_to_end_point_targets_on_surface`: the curve on a surface kept by deforming its parameter curve | not ported |

use core::fmt;
use std::sync::Arc;

use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::math::EFF_ZERO_SQ;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve, NurbsError};

use crate::blend::End;
use crate::{Curve, CurveError, Line};

/// The share of the domain at each end that moves rigidly (the pin's `break_param_percent`).
const REGION: f64 = 0.15;
/// How near, as a share of `1 +` the domain's length, a knot is to a break or a new knot to
/// count as there (the pin's `near_param_percent`).
const NEAR: f64 = 1.0e-3;
/// The most that nearness may be, as a share of the domain (the pin's `0.35`).
const NEAR_MAX: f64 = 0.35;

/// How a deformation treats a curve's tangent at one end.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum EndTangent {
    /// Keep its direction: the end region is translated only (the pin's `Same`).
    Keep,
    /// Leave it free (the pin's `Unconstrained`): as [`EndTangent::Keep`], except that a line
    /// freed at both ends stays a line.
    Free,
    /// Turn it to this direction (the pin's `Specified`).
    Along(UnitVec3),
}

/// What a deformation asks at one end of a curve: where the end goes (`None`: it stays) and
/// how its tangent is treated.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EndTarget {
    /// The point the end moves to.
    pub point: Option<Point3>,
    /// The tangent there.
    pub tangent: EndTangent,
}

impl EndTarget {
    /// Nothing asked: the end stays and keeps its tangent.
    pub const KEEP: Self = Self {
        point: None,
        tangent: EndTangent::Keep,
    };

    /// Whether this asks for anything: a point, or a tangent direction.
    #[must_use]
    pub const fn asks(&self) -> bool {
        self.point.is_some() || matches!(self.tangent, EndTangent::Along(_))
    }
}

/// A deformed curve ([`Curve::deformed_to_ends`]).
#[derive(Debug, Clone, PartialEq)]
pub struct Deformed {
    /// The curve.
    pub curve: Curve,
    /// Its extent: from the moved start to the moved end.
    pub over: Extent1d,
}

/// Why a curve cannot be deformed to its targets.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum DeformError {
    /// The NURBS form's end knots are not clamped, so its ends are not control points.
    Unclamped,
    /// A tangent direction is asked at an end where the curve's tangent has no length.
    NoTangent {
        /// The end.
        end: End,
    },
    /// A target is not finite.
    NotFinite {
        /// The end.
        end: End,
    },
}

impl DeformError {
    /// The error's kind: [`ErrorKind::Refused`].
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Unclamped => "deform_unclamped",
            Self::NoTangent { .. } => "deform_no_tangent",
            Self::NotFinite { .. } => "deform_not_finite",
        }
    }
}

impl fmt::Display for DeformError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let which = |end: &End| match end {
            End::Start => "start",
            End::End => "end",
        };
        match self {
            Self::Unclamped => f.write_str("the curve's end knots are not clamped"),
            Self::NoTangent { end } => write!(
                f,
                "a tangent is asked at the {} where the curve has none",
                which(end)
            ),
            Self::NotFinite { end } => write!(f, "the target at the {} is not finite", which(end)),
        }
    }
}

impl std::error::Error for DeformError {}

impl From<DeformError> for CurveError {
    fn from(e: DeformError) -> Self {
        Self::Deform(e)
    }
}

impl Curve {
    /// The curve over `over` with its ends moved to the targets and its end tangents as
    /// asked, its general shape kept (the module's construction): the pin's
    /// `Curve::deform_to_end_point_targets`.
    ///
    /// Nothing asked at either end gives the curve as it is. A line freed at both ends
    /// ([`EndTangent::Free`]) gives the line between its new ends over `[0, 1]`. Every other
    /// curve gives its NURBS form over `over` deformed, over the form's domain.
    ///
    /// # Errors
    ///
    /// [`DeformError`] ([`CurveError::Deform`]) for a target not finite, a form not clamped,
    /// or a tangent asked where the curve has none; a line's own causes for ends that
    /// coincide; those of [`Curve::nurbs_form`], and the NURBS causes of degree elevation and
    /// knot insertion.
    pub fn deformed_to_ends(
        &self,
        over: Extent1d,
        start: &EndTarget,
        end: &EndTarget,
    ) -> crate::Result<Deformed> {
        for (t, which) in [(start, End::Start), (end, End::End)] {
            if t.point.is_some_and(|p| !p.is_finite()) {
                return Err(DeformError::NotFinite { end: which }.into());
            }
        }
        if !start.asks() && !end.asks() {
            return Ok(Deformed {
                curve: self.clone(),
                over,
            });
        }
        if let Self::Line(l) = self
            && start.tangent == EndTangent::Free
            && end.tangent == EndTangent::Free
        {
            let a = start.point.unwrap_or_else(|| l.point(over.min()));
            let b = end.point.unwrap_or_else(|| l.point(over.max()));
            return Ok(Deformed {
                curve: Self::Line(Line::through(a, b)?),
                over: Extent1d::new(0.0, 1.0).ok_or(MISSING)?,
            });
        }
        let form = self.nurbs_form(over)?;
        let moved = deform_nurbs(&form.curve, start, end)?;
        let over = moved.domain();
        Ok(Deformed {
            curve: Self::Nurbs(Arc::new(moved)),
            over,
        })
    }
}

/// A rigid motion of one end region: `q -> to + R (q - from)`, `R` the turn about `axis` by
/// `angle` (none: the identity).
struct Motion {
    from: Point3,
    to: Point3,
    turn: Option<(Vec3, f64)>,
}

impl Motion {
    /// The motion taking the end `from` with the tangent `tangent` (pointing into the curve
    /// at the start, out of it at the end: either way the curve's direction) to `target`.
    fn new(from: Point3, tangent: Vec3, target: &EndTarget, end: End) -> Result<Self, DeformError> {
        let to = target.point.unwrap_or(from);
        let EndTangent::Along(goal) = target.tangent else {
            return Ok(Self {
                from,
                to,
                turn: None,
            });
        };
        let c = tangent.normalized().ok_or(DeformError::NoTangent { end })?;
        let axis = c.cross(*goal);
        let turn = if axis.length_squared() > EFF_ZERO_SQ {
            // the pin's `EFF_ZERO_SQ` test of `make_unit_ortho_vectors` for parallel
            Some((axis, scx_num::fmath::atan2(axis.length(), c.dot(*goal))))
        } else if c.dot(*goal) > 0.0 {
            None
        } else {
            // opposite: the half-turn about the third axis of the pin's arbitrary frame
            let [_, _, z] = c
                .make_unit_ortho_vectors(None)
                .map_err(|_| DeformError::NoTangent { end })?;
            Some((*z, core::f64::consts::PI))
        };
        Ok(Self { from, to, turn })
    }

    /// How far the motion moves `q`.
    fn displacement(&self, q: Point3) -> Vec3 {
        let r = q - self.from;
        let r = match self.turn {
            Some((axis, angle)) => r.rotate_vec_about_axis(axis, angle),
            None => r,
        };
        (self.to + r) - q
    }
}

/// An index the built curve's counts rule out: a bug.
const MISSING: CurveError = CurveError::Nurbs(NurbsError::Defect {
    why: "a deformation read an index its counts rule out",
});

/// The knots of `knots` at `range`, or [`MISSING`].
fn knots_at(knots: &[f64], range: core::ops::Range<usize>) -> crate::Result<&[f64]> {
    knots.get(range).ok_or(MISSING)
}

/// The NURBS curve `c` deformed to the targets (the module's construction): the pin's
/// `BSplineCurve::deform_to_end_point_targets`.
fn deform_nurbs(
    c: &NurbsCurve<3>,
    start: &EndTarget,
    end: &EndTarget,
) -> crate::Result<NurbsCurve<3>> {
    if !c.knot_vector().is_clamped() {
        return Err(DeformError::Unclamped.into());
    }
    // an odd degree of at least 3
    let p = c.degree();
    let mut curr = if p < 3 {
        c.elevate(3 - p)?
    } else if p.is_multiple_of(2) {
        c.elevate(1)?
    } else {
        c.clone()
    };
    let p = curr.degree();
    let domain = curr.domain();
    let (lo, hi) = (domain.min(), domain.max());
    let span = hi - lo;
    let break1 = lo + REGION * span;
    let break2 = hi - REGION * span;
    let near = (NEAR * (1.0 + span)).min(span * NEAR_MAX);
    let mut new_knots = [
        lo + REGION / 2.0 * span,
        break1,
        break2,
        hi - REGION / 2.0 * span,
    ];
    let mut snapped = [false; 4];

    // count the interior knots in each region, and snap the new knots to those near them
    let (mut reg1, mut reg2, mut reg3) = (0usize, 0usize, 0usize);
    let len = curr.knots().len();
    for &k in knots_at(curr.knots(), p + 1..len - p - 1)? {
        if k <= break1 + near {
            reg1 += 1;
        } else if k < break2 - near {
            reg2 += 1;
        } else {
            reg3 += 1;
        }
        if let Some((knot, s)) = new_knots
            .iter_mut()
            .zip(snapped.iter_mut())
            .find(|(knot, s)| !**s && (k - **knot).abs() <= near)
        {
            *knot = k;
            *s = true;
        }
    }

    // add knots until each end region holds two
    let mut ii = 0;
    while ii < new_knots.len() {
        let first_half = ii < new_knots.len() / 2;
        let wanted = if first_half { reg1 < 2 } else { reg3 < 2 };
        if snapped.get(ii) == Some(&false) && wanted {
            let knots = curr.knots();
            // with one knot in the region, the new knot farther from it
            if ii == 0 && reg1 == 1 {
                let first = knots_at(knots, p + 1..p + 2)?;
                if let ([k], [a, b, ..]) = (first, new_knots)
                    && (b - k).abs() > (a - k).abs()
                {
                    ii += 1;
                }
            } else if ii == 2 && reg3 == 1 {
                let n = knots.len();
                let last = knots_at(knots, n - p - 2..n - p - 1)?;
                if let ([k], [_, _, a, b]) = (last, new_knots)
                    && (a - k).abs() < (b - k).abs()
                {
                    ii += 1;
                }
            }
            if let Some(&knot) = new_knots.get(ii) {
                curr = curr.insert_knot(knot, 1)?;
                if knot <= break1 + near / 2.0 {
                    reg1 += 1;
                } else {
                    reg3 += 1;
                }
            }
        }
        ii += 1;
    }

    // the displacement curve: the curve's knots less those of the middle region
    let knots = curr.knots();
    let len = knots.len();
    let head = knots_at(knots, 0..reg1 + p + 1)?;
    let middle = knots_at(knots, reg1 + p + 1..reg1 + p + 1 + reg2)?;
    let tail = knots_at(knots, reg1 + p + 1 + reg2..len)?;
    let disp_knots = KnotVector::new(p, head.iter().chain(tail).copied().collect())?;

    let points: Vec<Point3> = curr.points().iter().map(|&q| Point3::from(q)).collect();
    let last = points.len() - 1;
    let (Some(&p0), Some(&p1), Some(&pn1), Some(&pn)) = (
        points.first(),
        points.get(1),
        points.get(last - 1),
        points.last(),
    ) else {
        return Err(MISSING);
    };
    let start_motion = Motion::new(p0, p1 - p0, start, End::Start)?;
    let end_motion = Motion::new(pn, pn - pn1, end, End::End)?;
    let reg1_points = reg1 + p.div_ceil(2);
    let first = points.get(..reg1_points);
    let after = points.get(reg1_points + reg2..);
    let (Some(first), Some(after)) = (first, after) else {
        return Err(MISSING);
    };
    let disp: Vec<[f64; 3]> = first
        .iter()
        .map(|&q| start_motion.displacement(q))
        .chain(after.iter().map(|&q| end_motion.displacement(q)))
        .map(Vec3::to_array)
        .collect();
    let mut disp = NurbsCurve::new(disp_knots, disp, None)?;
    for &k in middle {
        disp = disp.insert_knot(k, 1)?;
    }

    // the curve moved by the displacement, its weights kept
    let moved: Vec<[f64; 3]> = points
        .iter()
        .zip(disp.points())
        .map(|(&q, &d)| (q + Vec3::from(d)).to_array())
        .collect();
    let weights = curr.weights().map(<[f64]>::to_vec);
    Ok(NurbsCurve::new(curr.knot_vector().clone(), moved, weights)?)
}
