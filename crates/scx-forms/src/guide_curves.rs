// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-kernel/src/eval/form_guide_curves.rs` (pin
// 08ddd4cd09), which has no upstream.
// Changes: the source is scx's `Curve` (the pin's `geometry::Curve`): a NURBS curve is restricted
// as it is, and every other kind through its exact NURBS form (`Curve::nurbs_form`, the pin's
// `form::curve`), on the form's own interval; that takes in the parabola and the hyperbola,
// which the pin's curve kinds do not have. A polyline (a record kind scx's `Curve` does not
// have) is [`polyline`]. The restriction is `NurbsCurve::trimmed` and `clamped`, then
// `insert_knot` to multiplicity `p` at each interior knot (the pin inserted one knot at a time
// with its own `insert_guide_knot`; A5.1 rounds the same exact values in another order). The
// work counter is a `Budget`, charged the pin's amounts; the pin's string errors are typed.
//! Bounded exact rational restrictions of native Form guide curves.

use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::Point3;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::parameter_line::homogeneous_points;

use crate::curves::charge;
use crate::error::{FormsError, Result, invalid};

/// Largest knot or control array admitted to native guide extraction.
pub const MAX_CONTROLS: usize = 16_384;
/// The largest degree extracted (the pin's `MAX_DEGREE`).
const MAX_DEGREE: usize = 32;
/// The work charged for a conic's exact form (the pin's).
const CONIC_WORK: usize = 128;

const OP: &str = "guide_curves::source_curve";

/// A homogeneous control `[w x, w y, w z, w]`.
pub type Homogeneous = [f64; 4];

/// Extract the exact Bézier pieces of a native curve on its intrinsic interval `range`, as
/// homogeneous Bernstein controls in order.
///
/// # Errors
///
/// [`FormsError::Invalid`] for a form with no bounded exact rational form or a range outside
/// the domain, [`FormsError::TooLarge`] past [`MAX_CONTROLS`], [`FormsError::Exhausted`] when
/// the budget runs out.
pub fn source_curve(
    source: &Curve,
    range: [f64; 2],
    budget: &mut Budget,
) -> Result<Vec<Vec<Homogeneous>>> {
    if let Curve::Nurbs(curve) = source {
        return spline_record(curve, range, budget);
    }
    charge(budget, CONIC_WORK)?;
    let [low, high] = range;
    let over = Extent1d::new(low, high)
        .filter(|_| low < high)
        .ok_or_else(|| invalid(OP, "native Form conic has no bounded exact rational form"))?;
    let form = source
        .nurbs_form(over)
        .map_err(|_| invalid(OP, "native Form conic has no bounded exact rational form"))?;
    // The form's interval is essential: the angle is not the form's parameter on conics.
    let domain = form.curve.domain();
    spline_record(&form.curve, [domain.min(), domain.max()], budget)
}

/// [`source_curve`] for a polyline through `points`, parametrised by its vertex index.
///
/// # Errors
///
/// As [`source_curve`]; [`FormsError::Invalid`] for fewer than two points.
pub fn polyline(
    points: &[Point3],
    range: [f64; 2],
    budget: &mut Budget,
) -> Result<Vec<Vec<Homogeneous>>> {
    if points.len() > MAX_CONTROLS {
        return Err(FormsError::TooLarge { op: OP });
    }
    if points.len() < 2 {
        return Err(invalid(OP, "native Form polyline needs two points"));
    }
    charge(budget, points.len() * 4)?;
    let last = points.len() - 1;
    #[expect(clippy::cast_precision_loss, reason = "at most MAX_CONTROLS vertices")]
    let knots: Vec<f64> = core::iter::once(0.0)
        .chain((0..=last).map(|index| index as f64))
        .chain(core::iter::once(last as f64))
        .collect();
    let knots = KnotVector::new(1, knots)?;
    let curve = NurbsCurve::new(knots, points.iter().map(|p| p.to_array()).collect(), None)?;
    restrict_spline(&curve, range, budget)
}

/// A NURBS source: the pin's borrowed-size check and its work, then the restriction.
fn spline_record(
    curve: &NurbsCurve<3>,
    range: [f64; 2],
    budget: &mut Budget,
) -> Result<Vec<Vec<Homogeneous>>> {
    let count = curve.points().len();
    let knots = curve.knots().len();
    if count > MAX_CONTROLS || knots > MAX_CONTROLS {
        return Err(FormsError::TooLarge { op: OP });
    }
    charge(
        budget,
        count
            .checked_mul(4)
            .and_then(|work| work.checked_add(knots))
            .ok_or(FormsError::TooLarge { op: OP })?,
    )?;
    restrict_spline(curve, range, budget)
}

/// The exact Bézier pieces of `curve` over `[low, high]`: the range made a clamped end at
/// each side, then each interior knot raised to multiplicity `p`.
fn restrict_spline(
    curve: &NurbsCurve<3>,
    range @ [low, high]: [f64; 2],
    budget: &mut Budget,
) -> Result<Vec<Vec<Homogeneous>>> {
    let degree = curve.degree();
    let knots = curve.knots();
    let controls = homogeneous_points(curve);
    if range.iter().any(|value| !value.is_finite())
        || low >= high
        || degree > MAX_DEGREE
        || controls.len() <= degree
        || controls.len() > MAX_CONTROLS
        || controls.iter().any(|point| {
            !point.iter().all(|v| v.is_finite())
                || point.get(3).is_none_or(|w| *w <= f64::MIN_POSITIVE)
        })
        || knots.get(degree).is_none_or(|value| low < *value)
        || knots.get(controls.len()).is_none_or(|value| high > *value)
    {
        return Err(invalid(
            OP,
            "native Form spline restriction leaves its finite positive-weight domain",
        ));
    }
    // The pin's work: one charge per inserted end knot, each on the then-current count.
    let mut count = controls.len();
    for endpoint in range {
        for _ in knots.iter().filter(|value| **value == endpoint).count()..=degree {
            charge(budget, count * (degree + 1))?;
            count += 1;
        }
    }
    let mut piece = curve
        .trimmed(Extent1d::new(low, high).ok_or_else(|| invalid(OP, "empty restriction"))?)?
        .clamped()?;
    let runs: Vec<(f64, usize)> = piece
        .knot_vector()
        .breakpoints()
        .filter(|&(value, _)| low < value && value < high)
        .collect();
    let mut count = piece.points().len();
    for (value, multiplicity) in runs {
        let missing = degree.saturating_sub(multiplicity);
        for _ in 0..missing {
            charge(budget, count * (degree + 1))?;
            count += 1;
            if count > MAX_CONTROLS {
                return Err(FormsError::TooLarge { op: OP });
            }
        }
        piece = piece.insert_knot(value, missing)?;
    }
    Ok(bezier_pieces(&piece, budget)?
        .into_iter()
        .map(|piece| piece.controls)
        .collect())
}

/// A rational Bézier span and its source parameter interval.
#[derive(Clone, Debug, PartialEq)]
pub struct BezierPiece {
    /// Original B-spline parameter span. The controls use a local 0..1 parameter.
    pub parameter: [f64; 2],
    /// Exact world homogeneous controls, in Bernstein order.
    pub controls: Vec<Homogeneous>,
}

/// Read Bernstein controls from a clamped spline split at its interior knots.
/// Each interior multiplicity must be the degree or one higher. The caller
/// shares the work budget between extraction, projection and classification.
///
/// # Errors
///
/// [`FormsError::Invalid`] for a curve not clamped or not split into Bézier spans, a degree
/// past 32 or more than [`MAX_CONTROLS`] controls; [`FormsError::Exhausted`] when the budget
/// runs out.
pub fn bezier_pieces(curve: &NurbsCurve<3>, budget: &mut Budget) -> Result<Vec<BezierPiece>> {
    const OP: &str = "guide_curves::bezier_pieces";
    let degree = curve.degree();
    let knots = curve.knots();
    let controls = homogeneous_points(curve);
    let count = controls.len();
    if degree > MAX_DEGREE || count <= degree || count > MAX_CONTROLS {
        return Err(invalid(OP, "invalid exact Form Bezier source structure"));
    }
    charge(budget, count + knots.len())?;
    if controls.iter().any(|control| {
        control.iter().any(|value| !value.is_finite())
            || control.get(3).is_none_or(|weight| *weight <= 0.0)
    }) {
        return Err(invalid(
            OP,
            "exact Form curve requires finite knots and positive rational weights",
        ));
    }
    let low = *knots
        .get(degree)
        .ok_or_else(|| invalid(OP, "missing exact Form curve start"))?;
    let high = *knots
        .get(count)
        .ok_or_else(|| invalid(OP, "missing exact Form curve end"))?;
    if low >= high
        || knots
            .get(..=degree)
            .is_none_or(|knots| knots.iter().any(|value| *value != low))
        || knots
            .get(count..)
            .is_none_or(|knots| knots.iter().any(|value| *value != high))
    {
        return Err(invalid(
            OP,
            "exact Form Bezier source must have a bounded clamped domain",
        ));
    }
    // Interior multiplicity >= degree is the extraction certificate. Degree+1
    // also permits a discontinuous exact source; its two sides stay separate.
    let interior = knots
        .get(degree + 1..count)
        .ok_or_else(|| invalid(OP, "invalid exact Form curve interior"))?;
    if interior.chunk_by(|a, b| a == b).any(|run| {
        run.len() < degree
            || run.len() > degree + 1
            || run
                .first()
                .is_none_or(|value| *value <= low || *value >= high)
    }) {
        return Err(invalid(
            OP,
            "exact Form curve is not already split into Bezier spans",
        ));
    }
    let mut pieces = Vec::new();
    for (span, interval) in knots
        .windows(2)
        .enumerate()
        .skip(degree)
        .take(count - degree)
    {
        let &[a, b] = interval else {
            return Err(invalid(OP, "invalid exact Form knot span"));
        };
        if a == b {
            continue;
        }
        charge(budget, degree + 1)?;
        let controls = controls
            .get(span - degree..=span)
            .ok_or_else(|| invalid(OP, "missing exact Form Bezier span controls"))?;
        pieces.push(BezierPiece {
            parameter: [a, b],
            controls: controls.to_vec(),
        });
    }
    if pieces.is_empty() {
        return Err(invalid(OP, "exact Form curve has no Bezier spans"));
    }
    Ok(pieces)
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_curve::Circle;
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::Vec3;

    #[test]
    fn restriction_retains_rational_controls_and_original_conic_interval() {
        let source = Curve::Circle(
            Circle::new(
                Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
                Length::from_mm(3.0),
                Sense::Forward,
            )
            .unwrap(),
        );
        let range = [0.2_f64, 1.7_f64];
        let controls = source_curve(&source, range, &mut Budget::new(4096)).unwrap();
        assert_eq!(controls.len(), 2);
        for (control, parameter) in [
            (controls[0][0], range[0]),
            (*controls[1].last().unwrap(), range[1]),
        ] {
            let [x, y, z, w] = control;
            assert!((x / w - 3.0 * fmath::cos(parameter)).abs() < 1e-12);
            assert!((y / w - 3.0 * fmath::sin(parameter)).abs() < 1e-12);
            assert_eq!(z, 0.0);
        }
        assert!(source_curve(&source, range, &mut Budget::new(32)).is_err());
    }
}
