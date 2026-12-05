// Written for solidcorex. Apache-2.0.
//! The exact NURBS form of a curve over an interval, shared by the constructors that build
//! NURBS surfaces from given curves (`ruled`, `coons`, `n_sided`).

use scx_curve::{Curve, CurveError};
use scx_num::extent1d::Extent1d;
use scx_nurbs::{NurbsCurve, NurbsError};

/// Why a curve has no exact NURBS form here.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum FormFault {
    /// The form's knots or points were refused.
    Nurbs(NurbsError),
    /// A parabola or another kind with no exact form here.
    Unsupported,
    /// The interval is not inside a NURBS curve's domain, or is empty or not finite.
    Interval,
}

/// The exact NURBS form of `curve` over `interval`, on the curve's own parameter at the
/// ends ([`Curve::nurbs_over`], the form of [`Curve::nurbs_form`] over `interval`): a line's
/// degree-1 form, a circle's or an ellipse's rational quadratic arcs on the quarter grid of
/// its frame, a hyperbola's one rational quadratic arc, a NURBS curve restricted. A parabola
/// is [`FormFault::Unsupported`] here, as the constructors were built and tested without one.
pub(crate) fn exact_form(curve: &Curve, interval: Extent1d) -> Result<NurbsCurve<3>, FormFault> {
    if matches!(curve, Curve::Parabola(_)) {
        return Err(FormFault::Unsupported);
    }
    curve.nurbs_over(interval).map_err(|e| match e {
        CurveError::Nurbs(e) if !matches!(curve, Curve::Nurbs(_)) => FormFault::Nurbs(e),
        _ => FormFault::Interval,
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use scx_curve::Hyperbola;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::Approach;

    use super::*;

    /// A hyperbola's form over a span cut into arcs lies on the branch: every station of the
    /// form is within rounding of `(x / a)^2 - (y / b)^2 = 1` with `x > 0`, and its ends are
    /// the branch's at the interval's ends.
    #[test]
    fn a_hyperbola_s_form_lies_on_its_branch() {
        let frame = Frame::new(
            Point3::new(1.0, -2.0, 3.0),
            Vec3::new(0.3, 0.4, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let (a, b) = (2.0, 0.5);
        let h = Hyperbola::new(
            frame,
            Length::from_mm(a),
            Length::from_mm(b),
            Sense::Forward,
        )
        .unwrap();
        let curve = Curve::Hyperbola(h);
        for (t0, t1) in [(-0.4, 0.9), (-2.5, 3.0)] {
            let over = Extent1d::new(t0, t1).unwrap();
            let form = exact_form(&curve, over).unwrap();
            let at = |u: f64| {
                let [x, y, z] = form.point(u, Approach::Above).unwrap();
                Point3::new(x, y, z)
            };
            // the form's knots run on the curve's parameter at the ends
            let (k0, k1) = (t0, t1);
            for (k, t) in [(k0, t0), (k1, t1)] {
                let p = at(k);
                assert!(p.distance(curve.point(t)) <= 1e-12, "end {t}");
            }
            for i in 0..=64 {
                let u = k0 + (k1 - k0) * f64::from(i) / 64.0;
                let p = at(u) - frame.origin();
                let (x, y) = (p.dot(frame.x().as_vec()), p.dot(frame.y().as_vec()));
                assert!(
                    p.dot(frame.z().as_vec()).abs() <= 1e-12,
                    "off the plane at {u}"
                );
                let (xa, yb) = (x / a, y / b);
                let g = xa * xa - yb * yb - 1.0;
                assert!(x > 0.0 && g.abs() <= 1e-12, "{g} at {u} over [{t0}, {t1}]");
            }
        }
    }
}
