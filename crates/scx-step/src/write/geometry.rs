// Written for solidcorex. Apache-2.0.
//! The kernel's curves and surfaces as ISO 10303-42 data, ready for `scx_p21::part42::write`.
//! Public: `scx-iges` writes the same data as IGES entities, so both formats share one mapping.
//!
//! A kind's STEP form states the same points at the same parameter, so a curve keeps its
//! parameter and `EDGE_CURVE.same_sense` is always true. A [`Sense::Reversed`] conic or surface
//! is the same set of points with its frame's z turned over (its y term and its height run the
//! other way): the placement is written with that z, and the face says which way its normal
//! points ([`surface_normal_agrees`]).

use scx_curve::Curve;
use scx_num::frame::{Frame, Sense};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_p21::part42::geom::{
    self as g, BSplineCurve, BSplineSurface, CurveForm, KnotSpec, Logical, Placement, SurfaceForm,
    Vector,
};
use scx_surface::Surface;

use super::error::Unwritable;

pub(crate) fn arr(v: Vec3) -> [f64; 3] {
    [v.x, v.y, v.z]
}

pub(crate) fn pt(p: Point3) -> [f64; 3] {
    [p.x, p.y, p.z]
}

/// The frame's origin with its z axis times `sign` and its x axis: STEP's y is then `z x x`.
fn placement(f: &Frame, sign: f64) -> Placement {
    Placement {
        origin: pt(f.origin()),
        axis: Some(arr(*f.z() * sign)),
        ref_direction: Some(arr(*f.x())),
    }
}

/// Distinct knots with their multiplicities, from a full knot vector.
fn distinct(full: &[f64]) -> (Vec<f64>, Vec<usize>) {
    let (mut knots, mut mults) = (Vec::<f64>::new(), Vec::<usize>::new());
    for &k in full {
        match (knots.last(), mults.last_mut()) {
            (Some(&last), Some(m)) if last == k => *m += 1,
            _ => {
                knots.push(k);
                mults.push(1);
            }
        }
    }
    (knots, mults)
}

/// What a clamped knot vector says of its curve: `closed_curve` where it starts at its first
/// control point and ends at its last, whether those meet. Anything else is not known without
/// searching the curve and is written `.U.`.
fn closed_flag(full: &[f64], degree: usize, points: &[[f64; 3]]) -> Logical {
    let clamped =
        |ends: &[f64]| ends.len() > degree && ends.iter().all(|k| Some(k) == ends.first());
    let (Some(first), Some(last)) = (points.first(), points.last()) else {
        return Logical::Unknown;
    };
    let head = full.get(..=degree).unwrap_or_default();
    let tail = full
        .get(full.len().saturating_sub(degree + 1)..)
        .unwrap_or_default();
    if clamped(head) && clamped(tail) {
        let size = points.iter().flatten().fold(1.0_f64, |m, x| m.max(x.abs()));
        let gap = first
            .iter()
            .zip(last)
            .map(|(a, b)| (a - b) * (a - b))
            .sum::<f64>()
            .sqrt();
        if gap <= 1e-12 * size {
            Logical::True
        } else {
            Logical::False
        }
    } else {
        Logical::Unknown
    }
}

/// The STEP curve of an edge's curve, over the same parameter.
pub fn curve(c: &Curve) -> Result<g::Curve, Unwritable> {
    Ok(match c {
        Curve::Line(l) => {
            let d = l.direction();
            let n = d.length();
            g::Curve::Line {
                origin: pt(l.origin()),
                vector: Vector {
                    orientation: arr(d / n),
                    magnitude: n,
                    scale: [1.0; 3],
                },
            }
        }
        Curve::Circle(k) => g::Curve::Circle {
            position: placement(k.frame(), k.sense().sign()),
            radius: k.radius().mm(),
        },
        Curve::Ellipse(k) => {
            let (a, b) = (k.semi_x().mm(), k.semi_y().mm());
            let mut position = placement(k.frame(), k.sense().sign());
            if a >= b {
                g::Curve::Ellipse {
                    position,
                    semi_axis_1: a,
                    semi_axis_2: b,
                }
            } else {
                // `o + a cos t x + b sin t y'` (`y'` the written axis `z' x x`) is
                // `o + b cos s y' + a sin s (-x)` at `s = t - pi/2`: the major axis along `y'`,
                // the same curve in the same direction, so `semi_axis_1 >= semi_axis_2` as readers
                // that take the longer axis first need (the pin turns it the same way).
                let z = *k.frame().z() * k.sense().sign();
                position.ref_direction = Some(arr(z.cross(*k.frame().x())));
                g::Curve::Ellipse {
                    position,
                    semi_axis_1: b,
                    semi_axis_2: a,
                }
            }
        }
        Curve::Parabola(k) => g::Curve::Parabola {
            position: placement(k.frame(), k.sense().sign()),
            focal_dist: k.focal().mm(),
        },
        Curve::Hyperbola(k) => g::Curve::Hyperbola {
            position: placement(k.frame(), k.sense().sign()),
            semi_axis: k.semi_x().mm(),
            semi_imag_axis: k.semi_y().mm(),
        },
        Curve::Nurbs(n) => {
            let full = n.knots();
            let (knots, multiplicities) = distinct(full);
            let points: Vec<[f64; 3]> = n.points().to_vec();
            let closed = closed_flag(full, n.degree(), &points);
            g::Curve::BSpline(Box::new(BSplineCurve {
                degree: n.degree(),
                weights: n.weights().map(<[f64]>::to_vec),
                points,
                knots,
                multiplicities,
                form: CurveForm::Unspecified,
                closed,
                // A straight segment never crosses itself; any other is not known without a search.
                self_intersect: if n.degree() == 1 && n.points().len() == 2 {
                    Logical::False
                } else {
                    Logical::Unknown
                },
                knot_spec: KnotSpec::Unspecified,
            }))
        }
        _ => return Err(Unwritable::Curve),
    })
}

/// The STEP surface of a face's surface, the geometric set of points (the face's `same_sense`
/// carries the normal, [`surface_normal_agrees`]). A cone that narrows along its axis is the
/// cone that widens along the opposite axis, which STEP's positive semi-angle needs.
pub fn surface(s: &Surface) -> Result<g::Surface, Unwritable> {
    Ok(match s {
        Surface::Plane(p) => g::Surface::Plane {
            position: placement(p.frame(), 1.0),
        },
        Surface::Cylinder(c) => g::Surface::Cylinder {
            position: placement(c.frame(), 1.0),
            radius: c.radius().mm(),
        },
        Surface::Sphere(c) => g::Surface::Sphere {
            position: placement(c.frame(), 1.0),
            radius: c.radius().mm(),
        },
        // A horn torus (equal radii) is the degenerate torus's outer part; the plain
        // `TOROIDAL_SURFACE` is a ring torus only, which a reader refuses at `minor >= major`.
        Surface::Torus(c) if c.pole().is_some() => g::Surface::DegenerateTorus {
            position: placement(c.frame(), 1.0),
            major_radius: c.major().mm(),
            minor_radius: c.minor().mm(),
            select_outer: true,
        },
        Surface::Torus(c) => g::Surface::Torus {
            position: placement(c.frame(), 1.0),
            major_radius: c.major().mm(),
            minor_radius: c.minor().mm(),
        },
        Surface::Cone(c) => {
            // The radius at height `h` along the frame's z is `r + k s h`, `s` the sense.
            let slope = c.half_angle() * c.sense().sign();
            g::Surface::Cone {
                position: placement(c.frame(), if slope < 0.0 { -1.0 } else { 1.0 }),
                radius: c.radius().mm(),
                semi_angle: slope.abs(),
            }
        }
        Surface::Nurbs(n) => {
            let net = n.points();
            let (ud, vd) = (n.degree(ParamAxis::U), n.degree(ParamAxis::V));
            let (uk, um) = distinct(n.knots(ParamAxis::U));
            let (vk, vm) = distinct(n.knots(ParamAxis::V));
            g::Surface::BSpline(Box::new(BSplineSurface {
                u_degree: ud,
                v_degree: vd,
                points: net.rows().map(<[_]>::to_vec).collect(),
                weights: n.weights().map(|w| w.rows().map(<[_]>::to_vec).collect()),
                u_knots: uk,
                u_multiplicities: um,
                v_knots: vk,
                v_multiplicities: vm,
                form: SurfaceForm::Unspecified,
                u_closed: Logical::Unknown,
                v_closed: Logical::Unknown,
                self_intersect: Logical::Unknown,
                knot_spec: KnotSpec::Unspecified,
            }))
        }
        _ => return Err(Unwritable::Surface),
    })
}

/// Whether the face's natural normal is the written STEP surface's own normal
/// (`∂S/∂u × ∂S/∂v` of STEP's parameters). A plane and a B-spline surface have the same
/// normal in both; every other kind's STEP normal points away from its axis, which is the
/// natural normal of a [`Sense::Forward`] surface only.
pub fn surface_normal_agrees(s: &Surface) -> bool {
    match s {
        Surface::Cylinder(c) => c.sense() == Sense::Forward,
        Surface::Sphere(c) => c.sense() == Sense::Forward,
        Surface::Torus(c) => c.sense() == Sense::Forward,
        Surface::Cone(c) => c.sense() == Sense::Forward,
        _ => true,
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::float_cmp)]

    use std::sync::Arc;

    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_p21::exchange::Header;
    use scx_p21::part42::read::Reader;
    use scx_p21::units::Units;
    use scx_p21::{Exchange, Writer, part42::write as p42};

    use super::*;

    const MM: Units = Units { len: 1.0, ang: 1.0 };

    fn through(write: impl FnOnce(&mut Writer) -> u64) -> (Exchange, u64) {
        let mut w = Writer::new();
        let id = write(&mut w);
        (Exchange::new(Header::default(), w.finish(None)), id)
    }

    /// A rational NURBS curve is written as the file's B-spline and read back with its
    /// degree, points, weights and knots bit for bit.
    #[test]
    fn a_nurbs_curve_is_written_as_the_b_spline_it_is() {
        let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0]).unwrap();
        let pts = vec![
            [0.0, 0.0, 0.0],
            [1.0, 2.0, 0.0],
            [2.0, 2.0, 1.0],
            [3.0, 0.0, 1.0],
        ];
        let weights = vec![1.0, 2.0, 1.0, 3.0];
        let c = NurbsCurve::new(kv, pts.clone(), Some(weights.clone())).unwrap();
        let written = curve(&Curve::Nurbs(Arc::new(c))).unwrap();
        let (ex, id) = through(|w| p42::curve(w, &written).unwrap());
        let read = Reader::new(&ex, MM).curve(id).unwrap();
        let g::Curve::BSpline(b) = &*read else {
            panic!("{read:?}")
        };
        assert_eq!(b.degree, 2);
        assert_eq!(b.points, pts);
        assert_eq!(b.weights.as_deref(), Some(&weights[..]));
        assert_eq!(b.knots, vec![0.0, 1.0, 2.0]);
        assert_eq!(b.multiplicities, vec![3, 1, 3]);
        // Clamped, starting and ending at different points: not closed.
        assert_eq!(b.closed, Logical::False);
    }

    /// An ellipse whose semi-axis along the frame's y is the longer is written with the longer
    /// first (the major axis as the reference direction), on the same curve in the same
    /// direction: written parameter `s` is the curve's `t = s + pi / 2`.
    #[test]
    fn a_tall_ellipse_is_written_major_axis_first_on_the_same_curve() {
        use scx_curve::Ellipse;
        use scx_num::fmath;
        use scx_num::frame::Sense;
        use scx_num::units::Length;

        for sense in [Sense::Forward, Sense::Reversed] {
            let frame = Frame::new(
                Point3::new(1.0, 2.0, 3.0),
                Vec3::new(0.0, 1.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap();
            let e = Ellipse::new(frame, Length::from_mm(1.0), Length::from_mm(3.0), sense).unwrap();
            let g::Curve::Ellipse {
                position,
                semi_axis_1,
                semi_axis_2,
            } = curve(&Curve::Ellipse(e)).unwrap()
            else {
                panic!("not an ellipse")
            };
            assert_eq!((semi_axis_1, semi_axis_2), (3.0, 1.0));
            let (o, z, x) = (
                position.origin,
                position.axis.unwrap(),
                position.ref_direction.unwrap(),
            );
            let y = [
                z[1] * x[2] - z[2] * x[1],
                z[2] * x[0] - z[0] * x[2],
                z[0] * x[1] - z[1] * x[0],
            ];
            for s in [0.0, 0.7, 2.0, 4.1] {
                let (c, sn) = (fmath::cos(s), fmath::sin(s));
                let written: Vec<f64> = (0..3)
                    .map(|i| o[i] + semi_axis_1 * c * x[i] + semi_axis_2 * sn * y[i])
                    .collect();
                let q = Curve::Ellipse(e).point(s + core::f64::consts::FRAC_PI_2);
                let own = [q.x, q.y, q.z];
                for i in 0..3 {
                    assert!(
                        (written[i] - own[i]).abs() < 1e-12,
                        "{sense:?} {s}: {written:?} {own:?}"
                    );
                }
            }
        }
    }

    /// A NURBS surface likewise, its net in rows along u.
    #[test]
    fn a_nurbs_surface_is_written_as_the_b_spline_it_is() {
        let ku = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap();
        let pts: Vec<[f64; 3]> = (0..6)
            .map(|k| [f64::from(k / 3), f64::from(k % 3), f64::from(k)])
            .collect();
        let n = NurbsSurface::new(ku, kv, Net::new(2, 3, pts.clone()).unwrap(), None).unwrap();
        let written = surface(&Surface::Nurbs(Arc::new(n))).unwrap();
        let (ex, id) = through(|w| p42::surface(w, &written).unwrap());
        let read = Reader::new(&ex, MM).surface(id).unwrap();
        let g::Surface::BSpline(b) = &*read else {
            panic!("{read:?}")
        };
        assert_eq!((b.u_degree, b.v_degree), (1, 1));
        assert_eq!(b.points.len(), 2);
        assert_eq!(b.points[1][2], pts[5]);
        assert_eq!(b.v_knots, vec![0.0, 1.0, 2.0]);
        assert_eq!(b.v_multiplicities, vec![2, 1, 2]);
    }
}
