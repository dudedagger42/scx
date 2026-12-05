// Written for solidcorex. Apache-2.0.
//! Tests of the analytic surface datums, ported from the pin's
//! `geom/datum/surface/tests.rs`. Each closed form is worked out by hand.

use super::*;
use crate::{Cone, Cylinder, Plane, Sphere, Torus};
use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, FRAC_PI_4};
use scx_num::tol::MODEL_SIZE_ESTIMATE;
use scx_num::{Length, Resolution};

const POINT_EPS: f64 = 1e-12;
const UNIT_EPS: f64 = 1e-15;

fn tol() -> Tolerances {
    Tolerances::of_model(Resolution::DEFAULT, Length::from_mm(MODEL_SIZE_ESTIMATE))
}

fn v(a: [f64; 3]) -> Vec3 {
    Vec3::new(a[0], a[1], a[2])
}

fn p(a: [f64; 3]) -> Point3 {
    Point3::new(a[0], a[1], a[2])
}

fn frame(origin: [f64; 3]) -> Frame {
    Frame::new(p(origin), Vec3::Z, Vec3::X).expect("a frame")
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn unit_z() -> UnitVec3 {
    Frame::WORLD.z()
}

fn assert_point(got: Point3, want: [f64; 3]) {
    let off = (got - p(want)).length();
    assert!(off <= POINT_EPS, "{got:?} is not {want:?} (off by {off})");
}

fn assert_unit(got: Vec3, want: [f64; 3]) {
    for (g, w) in got.to_array().into_iter().zip(want) {
        assert!((g - w).abs() <= UNIT_EPS, "{got:?} is not {want:?}");
    }
}

fn refused<T>(r: Result<T>) -> Option<DatumError> {
    r.err()
}

fn cylinder_at(origin: [f64; 3], radius: f64) -> Analytic {
    let c = Cylinder::new(frame(origin), mm(radius), Sense::Forward).expect("a cylinder");
    analytic_of(&Surface::Cylinder(c)).expect("analytic")
}

#[test]
fn a_cylinder_reads_its_axis() {
    let a = cylinder_at([60.0, 0.0, 0.0], 5.0);
    let line = axis_of(&a).expect("an axis");
    assert_point(line.origin, [60.0, 0.0, 0.0]);
    assert_unit(*line.direction, [0.0, 0.0, 1.0]);
    assert_eq!(refused(centre_of(&a)), Some(DatumError::NoCentre));
}

/// A reversed kind's axis runs against its frame's z (not in the pin's tests: the pin's
/// records have no sense).
#[test]
fn a_reversed_cylinder_reads_its_axis_reversed() {
    let c = Cylinder::new(frame([0.0; 3]), mm(5.0), Sense::Reversed).expect("a cylinder");
    let a = analytic_of(&Surface::Cylinder(c)).expect("analytic");
    assert_unit(*axis_of(&a).expect("an axis").direction, [0.0, 0.0, -1.0]);
}

#[test]
fn a_flat_face_has_no_axis() {
    let a = analytic_of(&Surface::Plane(Plane::new(frame([0.0; 3])))).expect("analytic");
    assert_eq!(refused(axis_of(&a)), Some(DatumError::NoAxis));
    assert_eq!(refused(centre_of(&a)), Some(DatumError::NoCentre));
}

#[test]
fn a_torus_reads_its_axis_and_centre() {
    let t =
        Torus::new(frame([0.0, 60.0, 0.0]), mm(10.0), mm(2.0), Sense::Forward).expect("a torus");
    let a = analytic_of(&Surface::Torus(t)).expect("analytic");
    let line = axis_of(&a).expect("an axis");
    assert_point(line.origin, [0.0, 60.0, 0.0]);
    assert_unit(*line.direction, [0.0, 0.0, 1.0]);
    assert_point(centre_of(&a).expect("a centre"), [0.0, 60.0, 0.0]);
}

#[test]
fn a_cone_reads_its_apex() {
    let c = Cone::new(frame([0.0; 3]), mm(2.0), FRAC_PI_4, Sense::Forward).expect("a cone");
    let Analytic::Cone {
        apex,
        axis,
        half_angle,
    } = analytic_of(&Surface::Cone(c)).expect("analytic")
    else {
        panic!("a cone reads as a cone");
    };
    assert_point(apex, [0.0, 0.0, -2.0]);
    assert_unit(*axis, [0.0, 0.0, 1.0]);
    assert!((half_angle - FRAC_PI_4).abs() <= POINT_EPS);

    let flipped = Cone::new(frame([0.0; 3]), mm(2.0), -FRAC_PI_4, Sense::Forward).expect("a cone");
    let Analytic::Cone { apex, axis, .. } = analytic_of(&Surface::Cone(flipped)).expect("cone")
    else {
        panic!("a cone reads as a cone");
    };
    assert_point(apex, [0.0, 0.0, 2.0]);
    assert_unit(*axis, [0.0, 0.0, -1.0]);
}

#[test]
fn the_normal_line_of_a_cylinder_through_an_outside_point() {
    let a = cylinder_at([60.0, 0.0, 0.0], 5.0);
    let (foot, n) = foot_and_normal(&a, p([66.0, 8.0, 5.0]), &tol()).expect("a foot");
    assert_point(foot, [63.0, 4.0, 5.0]);
    assert_unit(*n, [0.6, 0.8, 0.0]);
    // The normal line through the foot holds the axis point at the same height.
    assert_point(foot - *n * 5.0, [60.0, 0.0, 5.0]);
}

#[test]
fn a_point_on_the_cylinder_axis_refuses() {
    let a = cylinder_at([60.0, 0.0, 0.0], 5.0);
    assert_eq!(
        refused(foot_and_normal(&a, p([60.0, 0.0, 5.0]), &tol())),
        Some(DatumError::PointOnAxis)
    );
}

#[test]
fn the_tangent_plane_to_a_sphere() {
    let s = Sphere::new(frame([0.0, 0.0, 60.0]), mm(5.0), Sense::Forward).expect("a sphere");
    let a = analytic_of(&Surface::Sphere(s)).expect("analytic");
    let (foot, n) = foot_and_normal(&a, p([0.0, 3.0, 64.0]), &tol()).expect("a foot");
    assert_point(foot, [0.0, 3.0, 64.0]);
    assert_unit(*n, [0.0, 0.6, 0.8]);
    assert_eq!(
        refused(foot_and_normal(&a, p([0.0, 0.0, 60.0]), &tol())),
        Some(DatumError::PointOnAxis)
    );
}

/// A plane's foot is the point dropped along its normal (not in the pin's tests).
#[test]
fn a_plane_foot() {
    let a = analytic_of(&Surface::Plane(Plane::new(frame([0.0, 0.0, 2.0])))).expect("plane");
    let (foot, n) = foot_and_normal(&a, p([3.0, 4.0, 7.0]), &tol()).expect("a foot");
    assert_point(foot, [3.0, 4.0, 2.0]);
    assert_unit(*n, [0.0, 0.0, 1.0]);
    assert_point(
        facing_point(&a, p([1.0, 1.0, 1.0]), Vec3::X, 0.3, &tol()).expect("at"),
        [1.0, 1.0, 1.0],
    );
}

fn cone_at_origin() -> Analytic {
    Analytic::Cone {
        apex: p([0.0; 3]),
        axis: unit_z(),
        half_angle: FRAC_PI_4,
    }
}

#[test]
fn a_cone_foot() {
    let a = cone_at_origin();
    let (foot, n) = foot_and_normal(&a, p([2.0, 0.0, 2.0]), &tol()).expect("a foot");
    assert_point(foot, [2.0, 0.0, 2.0]);
    assert_unit(*n, [FRAC_1_SQRT_2, 0.0, -FRAC_1_SQRT_2]);
    assert_eq!(
        refused(foot_and_normal(&a, p([0.0, 0.0, -3.0]), &tol())),
        Some(DatumError::PointOnAxis)
    );
}

fn torus_at_origin() -> Analytic {
    Analytic::Torus {
        centre: p([0.0; 3]),
        axis: unit_z(),
        major: 10.0,
        minor: 2.0,
    }
}

#[test]
fn a_torus_foot() {
    let a = torus_at_origin();
    let (foot, n) = foot_and_normal(&a, p([15.0, 0.0, 0.0]), &tol()).expect("a foot");
    assert_point(foot, [12.0, 0.0, 0.0]);
    assert_unit(*n, [1.0, 0.0, 0.0]);
    assert_eq!(
        refused(foot_and_normal(&a, p([10.0, 0.0, 0.0]), &tol())),
        Some(DatumError::PointOnAxis)
    );
    // on the axis itself the ring is not singled out either
    assert_eq!(
        refused(foot_and_normal(&a, p([0.0, 0.0, 4.0]), &tol())),
        Some(DatumError::PointOnAxis)
    );
}

#[test]
fn facing_on_a_cylinder() {
    let a = cylinder_at([0.0; 3], 5.0);
    let at = p([5.0, 0.0, 3.0]);
    let p0 = facing_point(&a, at, v([0.0, 1.0, 0.0]), 0.0, &tol()).expect("facing");
    assert_point(p0, [0.0, 5.0, 3.0]);
    let p90 = facing_point(&a, at, v([0.0, 1.0, 0.0]), FRAC_PI_2, &tol()).expect("facing");
    assert_point(p90, [5.0, 0.0, 3.0]);
    assert_eq!(
        refused(facing_point(&a, at, v([0.0, 0.0, 1.0]), 0.0, &tol())),
        Some(DatumError::ReferenceAlongAxis)
    );
    assert_eq!(
        refused(facing_point(&a, at, v([0.0, 1.0, 0.0]), f64::NAN, &tol())),
        Some(DatumError::NotFinite)
    );
}

#[test]
fn facing_on_a_sphere() {
    let a = Analytic::Sphere {
        centre: p([0.0; 3]),
        radius: 5.0,
    };
    let at = p([0.0, 0.0, 1.0]);
    let q = facing_point(&a, at, v([0.0, 0.0, 2.0]), 0.0, &tol()).expect("facing");
    assert_point(q, [0.0, 0.0, 5.0]);
    // a reference pointing away from `at` is turned to its side
    let back = facing_point(&a, at, v([0.0, 0.0, -2.0]), 0.0, &tol()).expect("facing");
    assert_point(back, [0.0, 0.0, 5.0]);
    assert_eq!(
        refused(facing_point(&a, at, v([0.0, 0.0, 2.0]), 0.1, &tol())),
        Some(DatumError::NoAxis)
    );
}

#[test]
fn facing_on_a_cone_is_at_the_radius_of_its_height() {
    // Apex at the origin, axis z, half-angle 45 degrees: the radius at height 10 is 10.
    let a = cone_at_origin();
    let at = p([5.0, 0.0, 10.0]);
    let q = facing_point(&a, at, v([1.0, 0.0, 0.0]), 0.0, &tol()).expect("facing");
    assert_point(q, [10.0, 0.0, 10.0]);
    // Behind the apex there is no surface at that height.
    let behind = p([5.0, 0.0, -10.0]);
    assert_eq!(
        refused(facing_point(&a, behind, v([1.0, 0.0, 0.0]), 0.0, &tol())),
        Some(DatumError::BehindApex)
    );
}

#[test]
fn facing_on_a_torus_is_on_its_outer_equator_on_the_side_of_at() {
    let a = torus_at_origin();
    let towards = v([1.0, 0.0, 0.0]);
    let east = facing_point(&a, p([5.0, 1.0, 3.0]), towards, 0.0, &tol()).expect("east");
    assert_point(east, [12.0, 0.0, 0.0]);
    let west = facing_point(&a, p([-5.0, 1.0, 3.0]), towards, 0.0, &tol()).expect("west");
    assert_point(west, [-12.0, 0.0, 0.0]);
}

#[test]
fn a_cone_point_off_the_axis_behind_the_apex_has_no_foot() {
    assert_eq!(
        refused(foot_and_normal(
            &cone_at_origin(),
            p([2.0, 0.0, -5.0]),
            &tol()
        )),
        Some(DatumError::BehindApex)
    );
}
