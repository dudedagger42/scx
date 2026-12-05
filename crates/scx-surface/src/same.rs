// Written for solidcorex. Apache-2.0.
//! Whether two surface records stand for one point set: the analytic kinds compared by
//! their defining parameters, whatever frame each is written on.

use scx_num::extent3d::Extent3d;
use scx_num::units::Resolution;
use scx_num::vector3d::{Point3, Vec3};

use crate::Surface;

/// Whether `a` and `b` are the same point set within `res` wherever `over` reaches, read
/// from their parameters:
/// - planes: normals parallel (either way round) and `a`'s origin on `b`'s plane;
/// - cylinders: axes parallel, `a`'s origin on `b`'s axis line, equal radii;
/// - cones: one apex, one opening direction along the axis, equal half-angles;
/// - spheres: one centre, equal radii;
/// - tori: axes parallel, one centre, equal major and minor radii.
///
/// Lengths agree within the zone. Directions and half-angles are compared at the far end of
/// `over` (the extent the caller reads the two over: the faces' boxes): two axes through a
/// common anchor (`a`'s origin, apex or centre) at angle `theta` stand about
/// `theta L` apart at a distance `L` from it, so the bound on the angle is `zone / L` with
/// `L` the farthest of `over` from that anchor. Sense, the frames' x axes and the
/// parameterisation are not compared: a turned or flipped frame on the same kind and sizes is
/// the same surface. Any other pair, a NURBS or procedural record included, is the same only
/// when the records are equal.
#[must_use]
pub fn same_surface(a: &Surface, b: &Surface, over: &Extent3d, res: Resolution) -> bool {
    if a == b {
        return true;
    }
    let tol = res.zone().mm();
    let near = |p: Point3, q: Point3| (q - p).length() <= tol;
    let one = |x: f64, y: f64| (x - y).abs() <= tol;
    // The drift at the far end of `over` of an angle about `anchor` within the zone.
    let turn = |anchor: Point3, sin: f64| sin * over.max_distance_to_point(anchor) <= tol;
    let parallel = |anchor: Point3, u: Vec3, v: Vec3| turn(anchor, u.cross(v).length());
    // `p`'s distance from the line through `o` along the unit `d`.
    let on_line = |o: Point3, d: Vec3, p: Point3| (p - o).cross(d).length() <= tol;
    match (a, b) {
        (Surface::Plane(p), Surface::Plane(q)) => {
            let (f, g) = (p.frame(), q.frame());
            (f.origin() - g.origin()).dot(*g.z()).abs() <= tol
                && parallel(f.origin(), *f.z(), *g.z())
        }
        (Surface::Cylinder(p), Surface::Cylinder(q)) => {
            let (f, g) = (p.frame(), q.frame());
            one(p.radius().mm(), q.radius().mm())
                && on_line(g.origin(), *g.z(), f.origin())
                && parallel(f.origin(), *f.z(), *g.z())
        }
        (Surface::Cone(p), Surface::Cone(q)) => {
            // The nappe opens along the axis the way the radius grows.
            let opens = |c: &crate::Cone| *c.frame().z() * (c.sense().sign() * c.slope().signum());
            let (dp, dq) = (opens(p), opens(q));
            let apex = p.pole().point;
            near(apex, q.pole().point)
                && dp.dot(dq) > 0.0
                && parallel(apex, dp, dq)
                // A half-angle apart by `d` moves the wall by about `d L` at slant `L`.
                && turn(apex, (p.half_angle().abs() - q.half_angle().abs()).abs())
        }
        (Surface::Sphere(p), Surface::Sphere(q)) => {
            one(p.radius().mm(), q.radius().mm()) && near(p.frame().origin(), q.frame().origin())
        }
        (Surface::Torus(p), Surface::Torus(q)) => {
            let (f, g) = (p.frame(), q.frame());
            one(p.major().mm(), q.major().mm())
                && one(p.minor().mm(), q.minor().mm())
                && near(f.origin(), g.origin())
                && parallel(f.origin(), *f.z(), *g.z())
        }
        _ => false,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Cone, Cylinder, Plane, Sphere, Torus};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;

    fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
        Frame::new(
            Point3::new(o[0], o[1], o[2]),
            Vec3::new(z[0], z[1], z[2]),
            Vec3::new(x[0], x[1], x[2]),
        )
        .expect("frame")
    }

    const RES: Resolution = Resolution::DEFAULT;

    /// The cube of side 20 about the origin: what the tests read the surfaces over.
    fn over() -> Extent3d {
        Extent3d::from_corners(
            Point3::new(-10.0, -10.0, -10.0),
            Point3::new(10.0, 10.0, 10.0),
        )
        .expect("box")
    }

    fn same_surface(a: &Surface, b: &Surface, res: Resolution) -> bool {
        super::same_surface(a, b, &over(), res)
    }
    const UP: [f64; 3] = [0.0, 0.0, 1.0];
    const DOWN: [f64; 3] = [0.0, 0.0, -1.0];
    const X: [f64; 3] = [1.0, 0.0, 0.0];
    const Y: [f64; 3] = [0.0, 1.0, 0.0];

    #[test]
    fn a_plane_on_a_flipped_frame_elsewhere_in_it_is_the_same() {
        let a = Surface::Plane(Plane::new(frame([0.0; 3], UP, X)));
        let b = Surface::Plane(Plane::new(frame([3.0, -2.0, 0.0], DOWN, Y)));
        let c = Surface::Plane(Plane::new(frame([0.0, 0.0, 1e-3], UP, X)));
        assert!(same_surface(&a, &b, RES));
        assert!(!same_surface(&a, &c, RES));
        // A tilt of 1e-6 drifts 1e-5 over 10 units: one surface over a small box, not over
        // the test cube, whose far corner is about 17 away.
        let t = Surface::Plane(Plane::new(frame([0.0; 3], [1e-6, 0.0, 1.0], X)));
        assert!(!same_surface(&a, &t, RES));
        let small =
            Extent3d::from_corners(Point3::new(-1.0, -1.0, 0.0), Point3::new(1.0, 1.0, 0.0))
                .expect("box");
        assert!(super::same_surface(&a, &t, &small, RES));
    }

    #[test]
    fn a_cylinder_turned_and_slid_along_its_axis_is_the_same() {
        let r = Length::from_mm(4.0);
        let a =
            Surface::Cylinder(Cylinder::new(frame([0.0; 3], UP, X), r, Sense::Forward).expect("a"));
        let b = Surface::Cylinder(
            Cylinder::new(frame([0.0, 0.0, 7.0], DOWN, Y), r, Sense::Reversed).expect("b"),
        );
        let c = Surface::Cylinder(
            Cylinder::new(
                frame([0.0; 3], UP, X),
                Length::from_mm(4.001),
                Sense::Forward,
            )
            .expect("c"),
        );
        assert!(same_surface(&a, &b, RES));
        assert!(!same_surface(&a, &c, RES));
    }

    #[test]
    fn a_cone_on_a_flipped_frame_with_its_angle_negated_is_the_same() {
        // Radius 2 at the origin opening upward at 30 degrees; the copy is written at
        // height 1 on a downward frame, so its signed angle is negative.
        let ha = core::f64::consts::FRAC_PI_6;
        let a = Surface::Cone(
            Cone::new(
                frame([0.0; 3], UP, X),
                Length::from_mm(2.0),
                ha,
                Sense::Forward,
            )
            .expect("a"),
        );
        let r1 = 2.0 + scx_num::fmath::tan(ha);
        let b = Surface::Cone(
            Cone::new(
                frame([0.0, 0.0, 1.0], DOWN, Y),
                Length::from_mm(r1),
                -ha,
                Sense::Forward,
            )
            .expect("b"),
        );
        // The other nappe of the same double cone is not the same surface.
        let c = Surface::Cone(
            Cone::new(
                frame([0.0; 3], UP, X),
                Length::from_mm(2.0),
                -ha,
                Sense::Forward,
            )
            .expect("c"),
        );
        assert!(same_surface(&a, &b, RES));
        assert!(!same_surface(&a, &c, RES));
    }

    #[test]
    fn spheres_and_tori_on_other_frames_about_one_centre_are_the_same() {
        let s =
            |f| Surface::Sphere(Sphere::new(f, Length::from_mm(5.0), Sense::Forward).expect("s"));
        assert!(same_surface(
            &s(frame([1.0; 3], UP, X)),
            &s(frame([1.0; 3], X, Y)),
            RES
        ));
        assert!(!same_surface(
            &s(frame([1.0; 3], UP, X)),
            &s(frame([1.0, 1.0, 1.1], UP, X)),
            RES
        ));
        let t = |f| {
            Surface::Torus(
                Torus::new(
                    f,
                    Length::from_mm(5.0),
                    Length::from_mm(1.0),
                    Sense::Forward,
                )
                .expect("t"),
            )
        };
        assert!(same_surface(
            &t(frame([0.0; 3], UP, X)),
            &t(frame([0.0; 3], DOWN, Y)),
            RES
        ));
        assert!(!same_surface(
            &t(frame([0.0; 3], UP, X)),
            &t(frame([0.0; 3], X, Y)),
            RES
        ));
    }
}
