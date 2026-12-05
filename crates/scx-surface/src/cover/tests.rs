// Written for solidcorex. Apache-2.0.
#![allow(clippy::unwrap_used)]

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

use crate::{Cover, Cylinder, Plane, Sphere, Surface};

const TOL: f64 = 1e-3;

fn frame(origin: Point3, x: Vec3) -> Frame {
    Frame::new(origin, Vec3::new(0.2, 0.3, 1.0), x).unwrap()
}

fn cylinder(f: Frame, r: f64, sense: Sense) -> Surface {
    Surface::Cylinder(Cylinder::new(f, Length::from_mm(r), sense).unwrap())
}

fn covers(a: &Surface, b: &Surface, region: &Extent2d) -> Cover {
    a.covers(b, region, TOL, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
}

fn region(u0: f64, v0: f64, u1: f64, v1: f64) -> Extent2d {
    Extent2d::from_bounds(u0, v0, u1, v1).unwrap()
}

/// The same cylinder in another frame: the origin moved along the axis and the x axis
/// turned about it. Every point of one lies on the other (distance 0 to rounding).
#[test]
fn a_cylinder_in_another_frame_covers_it() {
    let z = Vec3::new(0.2, 0.3, 1.0);
    let along = z * (7.0 / z.length());
    let a = cylinder(
        frame(Point3::new(3.0, -1.0, 2.0), Vec3::new(1.0, 0.2, 0.1)),
        5.0,
        Sense::Forward,
    );
    let b = cylinder(
        frame(
            Point3::new(3.0, -1.0, 2.0) + along,
            Vec3::new(-0.3, 1.0, 0.0),
        ),
        5.0,
        Sense::Forward,
    );
    let Cover::Within { max, basis, .. } = covers(&a, &b, &region(0.1, -2.0, 0.4, 3.0)) else {
        panic!("not covered");
    };
    assert!(max <= 1e-9, "{max}");
    assert_eq!(
        basis,
        Basis::Sampled {
            owed: Owed::SurfaceCover
        }
    );
}

/// Coaxial cylinders of radii 5 and 5 + d: every point of one lies exactly d from the
/// other, so the cover holds for d under the tolerance and fails, at distance d, over it.
#[test]
fn coaxial_cylinders_cover_by_the_radius_gap() {
    let f = frame(Point3::new(3.0, -1.0, 2.0), Vec3::new(1.0, 0.2, 0.1));
    let a = cylinder(f, 5.0, Sense::Forward);
    let r = region(0.0, 0.0, 0.25, 4.0);
    let Cover::Within { max, .. } = covers(&a, &cylinder(f, 5.0 + 0.5 * TOL, Sense::Forward), &r)
    else {
        panic!("not covered");
    };
    assert!((max - 0.5 * TOL).abs() <= 1e-9, "{max}");
    let Cover::Apart { distance, .. } =
        covers(&a, &cylinder(f, 5.0 + 2.0 * TOL, Sense::Forward), &r)
    else {
        panic!("covered");
    };
    assert!((distance - 2.0 * TOL).abs() <= 1e-9, "{distance}");
}

/// The same cylinder with its sense reversed: on it, but its normal points inward.
#[test]
fn a_reversed_cylinder_is_opposite() {
    let f = frame(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
    let a = cylinder(f, 2.0, Sense::Forward);
    let b = cylinder(f, 2.0, Sense::Reversed);
    assert_eq!(covers(&a, &b, &region(0.0, 0.0, 0.5, 1.0)), Cover::Opposite);
}

/// A plane tilted by an angle `t` about a line through the region's middle: its corner at
/// distance `h` from that line lies `h sin(t)` from the first plane.
#[test]
fn a_tilted_plane_is_apart_at_its_corner() {
    let a = Surface::Plane(Plane::new(
        Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
    ));
    let t: f64 = 0.01;
    let b = Surface::Plane(Plane::new(
        Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(-scx_num::fmath::sin(t), 0.0, scx_num::fmath::cos(t)),
            Vec3::new(scx_num::fmath::cos(t), 0.0, scx_num::fmath::sin(t)),
        )
        .unwrap(),
    ));
    // The middle is on the line; the corner (-1, -1) is the first point dropped after it.
    let Cover::Apart { distance, .. } = covers(&a, &b, &region(-1.0, -1.0, 1.0, 1.0)) else {
        panic!("covered");
    };
    assert!(
        (distance - scx_num::fmath::sin(t)).abs() <= 1e-12,
        "{distance}"
    );
    // Within a strip narrow enough that h sin(t) stays under the tolerance.
    let h = 0.5 * TOL / scx_num::fmath::sin(t);
    assert!(matches!(
        covers(&a, &b, &region(-h, -1.0, h, 1.0)),
        Cover::Within { .. }
    ));
}

/// A sphere's NURBS form covers the sphere: its points lie on the sphere to the
/// conversion's rounding, which is far under the tolerance.
#[test]
fn a_sphere_covers_its_nurbs_form() {
    let f = frame(Point3::new(3.0, -1.0, 2.0), Vec3::new(1.0, 0.2, 0.1));
    let s = Surface::Sphere(Sphere::new(f, Length::from_mm(4.0), Sense::Forward).unwrap());
    let n = Surface::Nurbs(Arc::new(s.to_nurbs(&region(0.0, 0.0, 1.0, 1.0)).unwrap()));
    let Cover::Within { max, .. } = covers(&s, &n, &region(0.1, 0.2, 0.6, 0.8)) else {
        panic!("not covered");
    };
    assert!(max <= 1e-9, "{max}");
    // and the other way, the sphere's region onto its NURBS form
    assert!(matches!(
        covers(&n, &s, &region(0.1, 0.2, 0.6, 0.8)),
        Cover::Within { .. }
    ));
}

/// The pin's sweep turns (#23441, `sweeps_in_closed_form`, `sweep_turn_window`,
/// `cover_step_inversion_in`): the other half of a cone split along a generator, at angles
/// -pi to 0 below the surface's own seam, and a torus's quarter across its seam, are covered
/// by the same surface. The pin grows its search to every turn holding the surface's angles;
/// here a drop is onto the whole surface, every turn, so they cover as any region does.
#[test]
fn a_region_across_or_below_the_seam_of_a_sweep_is_covered() {
    use crate::{Cone, Torus};
    use core::f64::consts::{FRAC_PI_2, PI};
    let f = frame(Point3::new(3.0, -1.0, 2.0), Vec3::new(1.0, 0.2, 0.1));
    let cone = Surface::Cone(Cone::new(f, Length::from_mm(4.0), 0.3, Sense::Forward).unwrap());
    for r in [region(-PI, -1.0, 0.0, 2.0), region(-0.5, 0.0, 0.5, 1.0)] {
        let Cover::Within { max, .. } = covers(&cone, &cone, &r) else {
            panic!("{r:?} not covered");
        };
        assert!(max <= 1e-9, "{max}");
    }
    let torus = Surface::Torus(
        Torus::new(
            f,
            Length::from_mm(6.0),
            Length::from_mm(2.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let Cover::Within { max, .. } = covers(&torus, &torus, &region(-FRAC_PI_2, -0.4, 0.3, 0.4))
    else {
        panic!("not covered");
    };
    assert!(max <= 1e-9, "{max}");
}
