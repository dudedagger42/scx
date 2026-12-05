// Written for solidcorex. Apache-2.0.
//! A curve offset sideways in a plane: each point moved `d` along `C'(t) x n`, to the curve's
//! right seen from the normal `n` (research 88, area curve slice 2).
//!
//! Ported from the pin's `CreateSimpleOffset` family (`Line::create_simple_offset`,
//! `Ellipse::create_simple_offset`, `BSplineCurve::create_simple_offset` and
//! `create_simple_offset_with`) and the offset curve kind it approximated
//! (`curve/offset_curve.rs`, `OffsetCurve::evaluate_point`: `C + d (C' x n) / |C' x n|`).
//!
//! - **Line:** exact, the line moved by `d (v x n) / |v x n|`; its parameter unchanged.
//! - **Circle** whose axis is the normal: exact, the circle of radius `r + d` about the same
//!   centre (`r - d` where the axis, taken along the circle's sense, is against the normal),
//!   turned half a turn where that is negative so every parameter keeps its point. A circle
//!   whose axis is off the normal by an angle `phi` is still answered by that circle where
//!   `|d| 2 sin(phi / 2)` (the most the offset direction turns from the radius, since the
//!   tangent is square to the axis) fits within the accuracy asked; otherwise it is fitted.
//! - **Any other curve:** the offset of its exact NURBS form ([`Curve::nurbs_form`]) fitted
//!   as a cubic with FT3's certified fit ([`fit_within`]), its end directions held to the
//!   offset's own, every span proved within the accuracy less the form's rounding. Its
//!   parameter is the form's ([`PlanarOffset::map`]).
//!
//! Against the pin:
//!
//! - The pin approximated with sampled cubic Hermite spans (`ApproximateCurve`'s
//!   `test_span_accuracy`) and returned the sampled gap for the caller to compare; here every
//!   span is certified, and an offset not proved within the accuracy is refused
//!   ([`OffsetError::NotWithin`]).
//! - The pin refused any curve with a tangent break (continuity `C0`, `SM_ANG_TOL_DEG`); here
//!   a break is refused only where the offset itself jumps by more than the accuracy
//!   ([`OffsetError::Kink`]): the jump is the decision, not an angle.
//! - The pin recognised a B-spline arc by sampling it (`IsArc`, 11 points); here an arc is a
//!   [`Circle`] and is offset exactly, and a NURBS curve is always fitted.
//! - A circle whose offset radius is smaller than the accuracy: the pin made a point curve;
//!   scx has no point curve, so the circle of that radius is made, or refused by
//!   [`Circle::new`] at the pin's `EFF_ZERO`.

use core::fmt;
use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::jet::Jet2;
use scx_num::trig::Trig;
use scx_num::units::Length;
use scx_num::vector3d::{UnitVec3, Vec3};
use scx_nurbs::arc_length::point_rounding;
use scx_nurbs::fit::{CurveFn, Ended, FitAim, FitError, fit_within};
use scx_nurbs::{Approach, NurbsCurve};

use crate::nurbs_form::FormMap;
use crate::{Circle, Curve, CurveError, Line};

/// A curve offset in a plane ([`Curve::planar_offset`]).
#[derive(Debug, Clone, PartialEq)]
pub struct PlanarOffset {
    /// The offset curve.
    pub curve: Curve,
    /// Its extent: the one asked where the offset keeps the curve's parameter, the form's
    /// domain where it was fitted.
    pub over: Extent1d,
    /// The map from the curve's parameter to the offset's: the point at `t` moves to the
    /// offset's point at `map.to_form(t)`.
    pub map: FormMap,
    /// A bound, every rounding counted, on the distance from the offset's point at
    /// `map.to_form(t)` to the exact offset of the curve's point at `t`.
    pub bound: f64,
}

/// Why a curve has no offset in a plane.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum OffsetError {
    /// The distance is not finite.
    Distance {
        /// The distance given.
        distance: f64,
    },
    /// The accuracy is not a positive length, or not above the rounding of the curve's form.
    Accuracy {
        /// The accuracy asked.
        within: f64,
        /// The rounding of the form, which the accuracy must exceed.
        rounding: f64,
    },
    /// The tangent is along the normal (or zero) at `at`: no sideways direction.
    Direction {
        /// The curve's parameter.
        at: f64,
    },
    /// The offset jumps by more than the accuracy at the tangent break `at` (the curve's
    /// form's parameter).
    Kink {
        /// The break, on the form's parameter.
        at: f64,
        /// How far the offset's two sides are apart there.
        jump: f64,
    },
    /// The fit failed.
    Fit(FitError),
    /// The fit was not proved within the accuracy.
    NotWithin {
        /// Why the fit's search stopped.
        ended: Ended,
        /// The bound it reached.
        bound: f64,
    },
}

impl OffsetError {
    /// The error's kind: [`ErrorKind::Refused`], or the fit's own.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Fit(e) => e.kind(),
            _ => ErrorKind::Refused,
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Distance { .. } => "offset_distance",
            Self::Accuracy { .. } => "offset_accuracy",
            Self::Direction { .. } => "offset_direction",
            Self::Kink { .. } => "offset_kink",
            Self::Fit(e) => e.name(),
            Self::NotWithin { .. } => "offset_not_within",
        }
    }
}

impl fmt::Display for OffsetError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Distance { distance } => write!(f, "an offset of {distance} is not finite"),
            Self::Accuracy { within, rounding } => write!(
                f,
                "an accuracy of {within} is not a positive length above the form's rounding {rounding}"
            ),
            Self::Direction { at } => {
                write!(
                    f,
                    "the tangent at {at} is along the normal: no offset direction"
                )
            }
            Self::Kink { at, jump } => {
                write!(f, "the offset jumps by {jump} at the tangent break {at}")
            }
            Self::Fit(e) => e.fmt(f),
            Self::NotWithin { ended, bound } => {
                write!(f, "the offset's fit reached {bound}: {ended}")
            }
        }
    }
}

impl std::error::Error for OffsetError {}

/// The offset of a NURBS form, `F + d (F' x n) / |F' x n|`, as the fit's source.
struct Offsetting<'a> {
    form: &'a NurbsCurve<3>,
    normal: [f64; 3],
    distance: f64,
}

impl Offsetting<'_> {
    /// The offset at `t` over any scalar: an enclosure over an interval, a jet over a jet.
    fn at<T: Trig>(&self, t: T) -> [T; 3] {
        let (p, [d]) = self.form.jet_over::<T, 1>(t, Approach::Above);
        let n = self.normal.map(T::lift);
        let b = [
            d[1] * n[2] - d[2] * n[1],
            d[2] * n[0] - d[0] * n[2],
            d[0] * n[1] - d[1] * n[0],
        ];
        let len = (b[0] * b[0] + b[1] * b[1] + b[2] * b[2]).sqrt();
        let k = T::lift(self.distance) / len;
        [p[0] + b[0] * k, p[1] + b[1] * k, p[2] + b[2] * k]
    }

    /// The offset's direction of travel at `t`, from its jet: `None` where it is not finite
    /// or zero.
    fn direction(&self, t: f64) -> Option<[f64; 3]> {
        let jet = self.at(Jet2::variable(Ivl::from(t)));
        let d = jet.map(|c| c.d1.mid());
        let len = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        (len.is_finite() && len > 0.0).then_some(d)
    }

    /// The sideways unit direction at `u` on the side `side`, in `f64`.
    fn sideways(&self, u: f64, side: Approach) -> Option<Vec3> {
        let (_, [d]) = self.form.jet::<1>(u, side).ok()?;
        let b = Vec3::new(d[0], d[1], d[2]).cross(Vec3::new(
            self.normal[0],
            self.normal[1],
            self.normal[2],
        ));
        b.normalized().map(UnitVec3::as_vec)
    }
}

impl CurveFn<3> for Offsetting<'_> {
    fn domain(&self) -> Extent1d {
        self.form.domain()
    }

    fn breaks(&self) -> &[f64] {
        self.form.knots()
    }

    fn eval<T: Trig>(&self, t: T) -> [T; 3] {
        self.at(t)
    }
}

impl Curve {
    /// The curve over `over` offset by `distance` in the plane of `normal`, to its right seen
    /// from the normal (module docs), within `within` of the exact offset at every parameter.
    ///
    /// # Errors
    ///
    /// [`CurveError::Offset`] for a distance not finite, an accuracy not above the form's
    /// rounding, a tangent along the normal, a kink the offset jumps at, the fit's failures
    /// and a fit not proved within the accuracy; [`CurveError::Exhausted`] and
    /// [`CurveError::Stopped`] from the fit's search; those of [`Curve::nurbs_form`] and the
    /// kinds' constructors.
    pub fn planar_offset(
        &self,
        over: Extent1d,
        normal: UnitVec3,
        distance: f64,
        within: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> crate::Result<PlanarOffset> {
        if !distance.is_finite() {
            return Err(OffsetError::Distance { distance }.into());
        }
        if !(within.is_finite() && within > 0.0) {
            return Err(OffsetError::Accuracy {
                within,
                rounding: 0.0,
            }
            .into());
        }
        let n = normal.as_vec();
        let same = |curve: Curve, bound: f64| PlanarOffset {
            curve,
            over,
            map: FormMap::Same,
            bound,
        };
        match self {
            Self::Line(l) => {
                let side = l
                    .direction()
                    .cross(n)
                    .normalized()
                    .ok_or_else(|| OffsetError::Direction { at: over.min() })?
                    .as_vec();
                let moved = side * distance;
                let line = Line::new(l.origin() + moved, l.direction())?;
                let o = l.origin();
                let size = o.x.abs().max(o.y.abs()).max(o.z.abs()) + distance.abs();
                Ok(same(line.into(), gamma(3) * size))
            }
            Self::Circle(c) => {
                if let Some(offset) = circle_offset(c, n, distance, within)? {
                    return Ok(same(offset.0.into(), offset.1));
                }
                self.fitted_offset(over, n, distance, within, budget, stop)
            }
            _ => self.fitted_offset(over, n, distance, within, budget, stop),
        }
    }

    /// The offset of the curve's NURBS form, fitted (module docs).
    fn fitted_offset(
        &self,
        over: Extent1d,
        n: Vec3,
        distance: f64,
        within: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> crate::Result<PlanarOffset> {
        let form = self.nurbs_form(over)?;
        let curve = form.curve.as_ref();
        let size = curve
            .points()
            .iter()
            .flatten()
            .fold(0.0_f64, |m, v| m.max(v.abs()));
        let rounding = point_rounding(curve.degree(), size + distance.abs());
        let aim_within = within - rounding;
        if aim_within.is_nan() || aim_within <= 0.0 {
            return Err(OffsetError::Accuracy { within, rounding }.into());
        }
        let source = Offsetting {
            form: curve,
            normal: [n.x, n.y, n.z],
            distance,
        };
        let domain = curve.domain();
        let p = curve.degree();
        let mut interior: Vec<f64> = curve
            .knots()
            .iter()
            .copied()
            .filter(|&u| domain.min() < u && u < domain.max())
            .collect();
        interior.dedup();
        for u in interior {
            if curve.knot_vector().multiplicity(u) < p {
                continue;
            }
            let (Some(a), Some(b)) = (
                source.sideways(u, Approach::Below),
                source.sideways(u, Approach::Above),
            ) else {
                return Err(OffsetError::Direction {
                    at: form.map.from_form(u),
                }
                .into());
            };
            let jump = (a - b).length() * distance.abs();
            if jump > aim_within {
                return Err(OffsetError::Kink { at: u, jump }.into());
            }
        }
        let held = |t: f64| {
            source.direction(t).ok_or_else(|| OffsetError::Direction {
                at: form.map.from_form(t),
            })
        };
        let aim = FitAim {
            within: aim_within,
            degree: 3,
            start: Some(held(domain.min())?),
            end: Some(held(domain.max())?),
        };
        let fitted = fit_within(&source, &aim, budget, stop).map_err(|e| match e {
            FitError::Exhausted(x) => CurveError::Exhausted(x),
            FitError::Stopped(_) => CurveError::Stopped,
            e => OffsetError::Fit(e).into(),
        })?;
        if fitted.ended != Ended::Within || fitted.bound.is_nan() || fitted.bound > aim_within {
            return Err(OffsetError::NotWithin {
                ended: fitted.ended,
                bound: fitted.bound,
            }
            .into());
        }
        Ok(PlanarOffset {
            curve: Curve::Nurbs(Arc::new(fitted.curve)),
            over: domain,
            map: form.map,
            bound: fitted.bound + rounding,
        })
    }
}

/// The circle `c` offset by `d` sideways of `n`, and its bound, where the circle answers
/// within `within` (module docs); `None` where it must be fitted.
fn circle_offset(c: &Circle, n: Vec3, d: f64, within: f64) -> crate::Result<Option<(Circle, f64)>> {
    let axis = c.frame().z().as_vec() * c.sense().sign();
    let (toward, s) = if axis.dot(n) >= 0.0 {
        (axis, 1.0)
    } else {
        (axis * -1.0, -1.0)
    };
    // `|n - toward|` is the chord `2 sin(phi / 2)` of the angle between them.
    let turn = d.abs() * (n - toward).length();
    let r = c.radius().mm() + s * d;
    let bound = (turn + r.abs() * f64::EPSILON) * (1.0 + gamma(8));
    if bound.is_nan() || bound > within {
        return Ok(None);
    }
    let frame = c.frame();
    let frame = if r < 0.0 {
        Frame::new(
            frame.origin(),
            frame.z().as_vec(),
            frame.x().as_vec() * -1.0,
        )
        .ok_or(CurveError::Degenerate(crate::Degenerate::Plane))?
    } else {
        *frame
    };
    Ok(Some((
        Circle::new(frame, Length::from_mm(r.abs()), c.sense())?,
        bound,
    )))
}
