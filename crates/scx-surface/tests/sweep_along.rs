// Written for solidcorex. Apache-2.0.
//! `sweep_along::runs_along` (the pin's kernel `eval::sweep_along` tests): a sweep runs along a
//! plane holding its direction and a cylinder about it, and the angle tolerance decides a
//! nearly held direction.

#![allow(clippy::unwrap_used)]

use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_surface::sweep_along::{ANGLE_TOLERANCE, runs_along};
use scx_surface::{Cylinder, Plane, Sphere, Surface};

fn frame(z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(1.0, 2.0, 3.0),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn plane(normal: [f64; 3]) -> Surface {
    let hint = if normal[0] == 0.0 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 1.0, 0.0]
    };
    Surface::Plane(Plane::new(frame(normal, hint)))
}

fn dir(d: [f64; 3]) -> UnitVec3 {
    Vec3::new(d[0], d[1], d[2]).normalized().unwrap()
}

/// A plane holding the direction and a cylinder about it are run along; a plane square to it,
/// a slanted plane and a cylinder across it are not; a sphere never is.
#[test]
fn a_sweep_runs_along_planes_holding_it_and_cylinders_about_it() {
    let z = dir([0.0, 0.0, 2.5]);
    assert!(runs_along(&plane([0.0, -1.0, 0.0]), z));
    assert!(!runs_along(&plane([0.0, 0.0, 1.0]), z));
    assert!(!runs_along(&plane([-1.0, 0.0, 1.0]), z));
    let r = Length::from_mm(2.0);
    let about = |axis: [f64; 3], x: [f64; 3]| {
        Surface::Cylinder(Cylinder::new(frame(axis, x), r, Sense::Forward).unwrap())
    };
    assert!(runs_along(&about([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]), z));
    assert!(runs_along(&about([0.0, 0.0, -1.0], [1.0, 0.0, 0.0]), z));
    assert!(!runs_along(&about([0.0, -1.0, 0.0], [1.0, 0.0, 0.0]), z));
    let ball = Sphere::new(frame([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]), r, Sense::Forward).unwrap();
    assert!(!runs_along(&Surface::Sphere(ball), z));
}

/// The tolerance is on the angle: a plane tilted by a tenth of it from the direction is run
/// along, one tilted by ten times it is not.
#[test]
fn the_angle_tolerance_decides_a_nearly_held_direction() {
    let wall = plane([0.0, -1.0, 0.0]);
    assert!(runs_along(&wall, dir([0.0, 0.1 * ANGLE_TOLERANCE, 1.0])));
    assert!(!runs_along(&wall, dir([0.0, 10.0 * ANGLE_TOLERANCE, 1.0])));
}
