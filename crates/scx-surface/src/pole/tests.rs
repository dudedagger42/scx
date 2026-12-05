// Written for solidcorex. Apache-2.0.
#![allow(clippy::unwrap_used)]

use std::sync::Arc;

use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{Collapse, CollapseCause, NurbsSurfaceError};

use crate::{Cone, Cylinder, Plane, Sphere, Surface, Torus};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn frame() -> Frame {
    Frame::new(
        Point3::new(3.0, -1.0, 2.0),
        Vec3::new(0.2, 0.3, 1.0),
        Vec3::new(1.0, 0.2, 0.1),
    )
    .unwrap()
}

fn at(s: &Surface, u: f64, v: f64, reach: f64) -> Collapse {
    s.collapse(Point2::new(u, v), reach).unwrap()
}

/// A sphere of radius 1 in the pin's uv: its poles are `v = 0` and `v = 1` exactly.
#[test]
fn a_sphere_collapses_at_its_poles_and_within_reach_of_them() {
    let s = Surface::Sphere(Sphere::new(frame(), mm(1.0), Sense::Forward).unwrap());
    assert_eq!(at(&s, 0.3, 0.0, 0.0), Collapse::U);
    assert_eq!(at(&s, 0.7, 1.0, 0.0), Collapse::U);
    assert_eq!(at(&s, 0.3, 0.5, 0.0), Collapse::Neither);
    // the circle at v = 0.01: u runs four quarter arcs over [0, 1], so u and u + 0.5 are
    // antipodal on it and their distance is its diameter
    let d = s
        .point(Point2::new(0.3, 0.01))
        .distance(s.point(Point2::new(0.8, 0.01)));
    assert_eq!(at(&s, 0.3, 0.01, d * 1.01), Collapse::U);
    assert_eq!(at(&s, 0.3, 0.01, d * 0.99), Collapse::Neither);
    // a whole meridian (diameter 2) within reach
    assert_eq!(at(&s, 0.3, 0.5, 2.5), Collapse::Both);
}

#[test]
fn a_cone_collapses_at_its_apex_only() {
    let c = Cone::new(frame(), mm(2.0), 0.4, Sense::Forward).unwrap();
    let apex_v = -2.0 / fmath::tan(0.4);
    let s = Surface::Cone(c);
    assert_eq!(at(&s, 0.25, apex_v, 0.0), Collapse::U);
    assert_eq!(at(&s, 0.25, 0.0, 0.0), Collapse::Neither);
    // radius 2 at v = 0: diameter 4
    assert_eq!(at(&s, 0.25, 0.0, 4.1), Collapse::U);
}

#[test]
fn a_horn_torus_collapses_on_its_inner_equator_and_a_ring_torus_never() {
    let horn = Surface::Torus(Torus::horn(frame(), mm(2.0), Sense::Forward).unwrap());
    assert_eq!(at(&horn, 0.1, 0.5, 0.0), Collapse::U);
    assert_eq!(at(&horn, 0.1, 0.0, 0.0), Collapse::Neither);
    let ring = Surface::Torus(Torus::new(frame(), mm(5.0), mm(1.5), Sense::Forward).unwrap());
    assert_eq!(at(&ring, 0.1, 0.5, 0.0), Collapse::Neither);
    // the tube's circle, diameter 3
    assert_eq!(at(&ring, 0.1, 0.5, 3.1), Collapse::V);
}

#[test]
fn a_plane_and_a_cylinder_never_collapse() {
    let p = Surface::Plane(Plane::new(frame()));
    assert_eq!(at(&p, 0.0, 0.0, 1e6), Collapse::Neither);
    let c = Surface::Cylinder(Cylinder::new(frame(), mm(1.0), Sense::Forward).unwrap());
    assert_eq!(at(&c, 0.0, 3.0, 1.9), Collapse::Neither);
    assert_eq!(at(&c, 0.0, 3.0, 2.1), Collapse::U);
}

/// The sphere's NURBS image collapses where the sphere does, decided on its net.
#[test]
fn a_nurbs_sphere_collapses_at_its_poles() {
    let sphere = Surface::Sphere(Sphere::new(frame(), mm(1.0), Sense::Forward).unwrap());
    let n = sphere
        .to_nurbs(&Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap())
        .unwrap();
    let s = Surface::Nurbs(Arc::new(n));
    assert_eq!(at(&s, 0.3, 0.0, 0.0), Collapse::U);
    assert_eq!(at(&s, 0.3, 1.0, 0.0), Collapse::U);
    assert_eq!(at(&s, 0.3, 0.5, 0.0), Collapse::Neither);
}

/// The pin's `pole_within` on a spline: a point a little past the knot range (a pcurve's
/// end fitted past the patch) is asked at the range with the reach less the certified shift,
/// so the pole is found from just past it; a point past it by more than the reach allows is
/// refused by name, never answered.
#[test]
fn a_nurbs_sphere_is_asked_a_little_past_its_range() {
    let sphere = Surface::Sphere(Sphere::new(frame(), mm(1.0), Sense::Forward).unwrap());
    let n = sphere
        .to_nurbs(&Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap())
        .unwrap();
    let s = Surface::Nurbs(Arc::new(n));
    assert_eq!(at(&s, 0.3, 1.0 + 1e-7, 1e-3), Collapse::U);
    assert_eq!(at(&s, 0.3, -1e-7, 1e-3), Collapse::U);
    let e = s.collapse(Point2::new(0.3, 1.1), 1e-3).unwrap_err();
    let off = matches!(
        e,
        crate::SurfaceError::Nurbs(NurbsSurfaceError::Collapse(CollapseCause::OffRange { .. }))
    );
    assert!(off, "{e:?}");
}

#[test]
fn a_bad_reach_or_parameter_is_refused_by_name() {
    let p = Surface::Plane(Plane::new(frame()));
    let e = p.collapse(Point2::new(0.0, 0.0), -1.0).unwrap_err();
    assert_eq!(e.name(), "pole_test_refused");
    let e = p.collapse(Point2::new(f64::NAN, 0.0), 0.0).unwrap_err();
    assert_eq!(e.name(), "pole_test_refused");
}
