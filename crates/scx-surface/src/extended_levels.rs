// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-kernel/src/geom/extended_levels.rs` (pin
// 08ddd4cd09, #22794), which has no upstream. Changes: the surface is a
// [`datum::Analytic`](crate::datum::Analytic) and the plane a `Frame` (whose normal is its
// `z`, so axes that span no plane cannot reach here and the pin's `None` is gone); the pin's
// `Carried::TorusAbout` is the torus of [`extended_levels`], whose meetings are the real roots
// of its quartic by `scx_algo::polynomial::solve_quartic` (the pin bisected between the
// derivative's roots: its `real_roots`, `evaluate`); the pin's `Carried::Torus` (the span of
// the bounding sphere) is [`torus_span`].
//! Where the lines along a plane's normal meet a surface carried on without end (a plane, or a
//! cylinder, cone, sphere or torus along its own surface): how far an extrusion over a
//! profile's points must run to reach the To face it ends on, even where that surface lies
//! farther along than the face's own body does.

use scx_algo::polynomial::solve_quartic;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};

use crate::datum::Analytic;

/// The size, against rounding, below which the leading coefficient of a line's quadratic
/// (a product of unit directions, a pure number) is taken as zero and the quadratic as a line
/// (the pin's `16 f64::EPSILON`).
const LINEAR_LEAD: f64 = 16.0 * f64::EPSILON;

/// The roots `t` of `a t^2 + 2 b t + c`, pushed on `out`. `a` is a product of unit directions,
/// so it is a pure number and is judged against rounding alone; `b` and `c` carry lengths and
/// are never compared with it. A vanishing `a` leaves a line.
fn roots(a: f64, b: f64, c: f64, out: &mut Vec<f64>) {
    if a.abs() <= LINEAR_LEAD {
        if b != 0.0 {
            out.push(-c / (2.0 * b));
        }
        return;
    }
    let disc = b * b - a * c;
    if disc >= 0.0 {
        // The root of larger size first, the other from the product `c / a` of the two, so
        // neither is lost to cancellation.
        let q = -(b + b.signum() * disc.sqrt());
        if q == 0.0 {
            out.push(0.0);
        } else {
            out.extend([q / a, c / q]);
        }
    }
}

/// The levels along the unit `n` where the line from `w` (relative to the torus's centre)
/// meets the torus about the unit `axis` with the radii `major` and `minor`: the real roots of
/// `(|P|^2 + R^2 - r^2)^2 = 4 R^2 (|P|^2 - (P . axis)^2)` for `P = w + t n`.
fn torus_roots(w: Vec3, n: Vec3, axis: Vec3, major: f64, minor: f64, out: &mut Vec<f64>) {
    let (s, p, m) = (w.dot(n), w.dot(axis), n.dot(axis));
    let a0 = w.dot(w) + major * major - minor * minor;
    let r4 = 4.0 * major * major;
    let c = [
        a0 * a0 - r4 * (w.dot(w) - p * p),
        4.0 * s * a0 - 2.0 * r4 * (s - p * m),
        4.0 * s * s + 2.0 * a0 - r4 * (1.0 - m * m),
        4.0 * s,
        1.0,
    ];
    // the leading coefficient is 1: the quartic never falls back to the cubic
    out.extend_from_slice(solve_quartic(&c, 0.0).as_slice());
}

/// The levels `t` along the normal of `plane` where the line through each of `points` (in that
/// plane) along the normal meets `surface` carried on without end: where an extrusion over
/// those points must run to reach it. A plane the lines run along gives none; a torus gives
/// where each line truly meets it (up to four). Levels that are not finite are dropped.
#[must_use]
pub fn extended_levels(surface: &Analytic, plane: &Frame, points: &[Point3]) -> Vec<f64> {
    let n = *plane.z();
    let mut out = Vec::new();
    match *surface {
        Analytic::Plane { point, normal } => {
            let normal = *normal;
            let across = n.dot(normal);
            if across != 0.0 {
                for q in points {
                    out.push((point - *q).dot(normal) / across);
                }
            }
        }
        Analytic::Cylinder {
            origin,
            axis,
            radius,
        } => {
            let axis = *axis;
            let u = n - axis * n.dot(axis);
            for q in points {
                let w = *q - origin;
                let v = w - axis * w.dot(axis);
                roots(u.dot(u), u.dot(v), v.dot(v) - radius * radius, &mut out);
            }
        }
        Analytic::Cone {
            apex,
            axis,
            half_angle,
        } => {
            let axis = *axis;
            let c2 = fmath::powi(fmath::cos(half_angle), 2);
            for q in points {
                let w = *q - apex;
                roots(
                    fmath::powi(n.dot(axis), 2) - c2,
                    w.dot(axis) * n.dot(axis) - c2 * w.dot(n),
                    fmath::powi(w.dot(axis), 2) - c2 * w.dot(w),
                    &mut out,
                );
            }
        }
        Analytic::Sphere { centre, radius } => {
            for q in points {
                let w = *q - centre;
                roots(1.0, w.dot(n), w.dot(w) - radius * radius, &mut out);
            }
        }
        Analytic::Torus {
            centre,
            axis,
            major,
            minor,
        } => {
            for q in points {
                torus_roots(*q - centre, n, *axis, major, minor, &mut out);
            }
        }
    }
    out.retain(|t| t.is_finite());
    out
}

/// The span of a torus's bounding sphere along the normal of `plane`, from the plane's
/// origin: `h -+ (major + minor)` for the centre's level `h`. It holds every level where a line
/// along the normal meets the torus, without solving for them (the pin's `Carried::Torus`).
#[must_use]
pub fn torus_span(centre: Point3, major: f64, minor: f64, plane: &Frame) -> [f64; 2] {
    let h = (centre - plane.origin()).dot(*plane.z());
    [h - major - minor, h + major + minor]
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::vector3d::UnitVec3;

    fn p(x: f64, y: f64, z: f64) -> Point3 {
        Point3::new(x, y, z)
    }

    fn unit(v: Vec3) -> UnitVec3 {
        v.normalized().expect("a direction")
    }

    /// The plane through the origin with axes `x` and `y`.
    fn plane(x: Vec3, y: Vec3) -> Frame {
        Frame::new(Point3::ORIGIN, x.cross(y), x).expect("a plane")
    }

    fn xy() -> Frame {
        plane(Vec3::X, Vec3::Y)
    }

    /// From the XY plane (normal Z), the line over (3, 0) meets a Z-perpendicular plane at
    /// height 7 at 7, a cylinder along Y of radius 5 at +-4, a sphere of radius 5 at +-4, and
    /// a torus centred 2 up with radii 6 and 1 over the whole span 2 -+ 7.
    #[test]
    fn a_line_up_from_a_point_meets_each_surface_where_its_equation_says() {
        let q = [p(3.0, 0.0, 0.0)];
        let at = |s: Analytic| extended_levels(&s, &xy(), &q);
        let z = unit(Vec3::Z);
        assert_eq!(
            at(Analytic::Plane {
                point: p(0.0, 0.0, 7.0),
                normal: z
            }),
            vec![7.0]
        );
        assert_eq!(
            at(Analytic::Cylinder {
                origin: Point3::ORIGIN,
                axis: unit(Vec3::Y),
                radius: 5.0
            }),
            vec![-4.0, 4.0]
        );
        assert_eq!(
            at(Analytic::Sphere {
                centre: Point3::ORIGIN,
                radius: 5.0
            }),
            vec![-4.0, 4.0]
        );
        assert_eq!(torus_span(p(0.0, 0.0, 2.0), 6.0, 1.0, &xy()), [-5.0, 9.0]);
        // A line far from a sphere centre still gets both of its meetings, and a plane that is
        // nearly but not exactly along the line is still met.
        let mut hit = extended_levels(
            &Analytic::Sphere {
                centre: p(0.0, 0.0, 2_000_000.0),
                radius: 5.0,
            },
            &xy(),
            &q,
        );
        hit.sort_by(f64::total_cmp);
        assert_eq!(hit.len(), 2);
        assert!(
            (hit[0] - 1_999_996.0).abs() < 1e-6 && (hit[1] - 2_000_004.0).abs() < 1e-6,
            "{hit:?}"
        );
        let slant = unit(Vec3::new(1.0, 0.0, 1e-10));
        let met = extended_levels(
            &Analytic::Plane {
                point: p(0.0, 0.0, 1.0),
                normal: slant,
            },
            &xy(),
            &[Point3::ORIGIN],
        );
        assert_eq!(met.len(), 1);
        assert!((met[0] - 1.0).abs() < 1e-6, "{met:?}");
        // A plane the line runs along has no meeting.
        assert!(
            at(Analytic::Plane {
                point: Point3::ORIGIN,
                normal: unit(Vec3::X)
            })
            .is_empty()
        );
    }

    /// A torus about Z with R 20 and r 6, its centre at the origin: the line up from over
    /// (20, 0) meets the tube at 6 and -6; over (20, 7), at radius sqrt(449), the tube's top is
    /// sqrt(36 - (sqrt(449) - 20)^2); over the axis there is no meeting, and a horizontal line
    /// along X at height 3 through the tube's middle at (20, 0) meets it at 20 -+ sqrt(36 - 9)
    /// and -20 -+ sqrt(27) from its start at the origin.
    #[test]
    fn a_line_meets_a_torus_where_the_tube_is() {
        let torus = Analytic::Torus {
            centre: Point3::ORIGIN,
            axis: unit(Vec3::Z),
            major: 20.0,
            minor: 6.0,
        };
        let over = |x: f64, y: f64, z: f64, on: &Frame| {
            let mut v = extended_levels(&torus, on, &[p(x, y, z)]);
            v.sort_by(f64::total_cmp);
            v
        };
        let up = over(20.0, 0.0, 0.0, &xy());
        assert!(
            up.len() == 2 && (up[0] + 6.0).abs() < 1e-9 && (up[1] - 6.0).abs() < 1e-9,
            "{up:?}"
        );
        let radius = 449.0_f64.sqrt();
        let top = (36.0 - (radius - 20.0) * (radius - 20.0)).sqrt();
        let moved = over(20.0, 7.0, 0.0, &xy());
        assert!(
            moved.len() == 2 && (moved[0] + top).abs() < 1e-9 && (moved[1] - top).abs() < 1e-9,
            "{moved:?}"
        );
        assert!(over(0.0, 0.0, 0.0, &xy()).is_empty());
        // Along X (the plane's normal), from (0, 0, 3): the tube spans 20 +- sqrt(27) and
        // -20 +- sqrt(27).
        let yz = plane(Vec3::Y, Vec3::Z);
        let across = over(0.0, 0.0, 3.0, &yz);
        let reach = 27.0_f64.sqrt();
        let want = [-20.0 - reach, -20.0 + reach, 20.0 - reach, 20.0 + reach];
        assert!(
            across.len() == 4 && across.iter().zip(want).all(|(a, b)| (a - b).abs() < 1e-9),
            "{across:?}"
        );
        // Along X at the height of the tube's top, 6: it only touches the tube, at x = -20
        // and 20.
        let touch = over(0.0, 0.0, 6.0, &yz);
        assert!(
            touch.len() == 2 && (touch[0] + 20.0).abs() < 1e-6 && (touch[1] - 20.0).abs() < 1e-6,
            "{touch:?}"
        );
    }
}
