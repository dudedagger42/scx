// Written for solidcorex. Apache-2.0.
//! [`turns_about`], [`spread_about_axis`] and [`points_round_axis`] (PF53, #23832) against
//! closed forms. Ported from the pin's `solidcore-ops/tests/turns_about.rs` (each kind's frame
//! z; a line moved or tilted off it; a sphere's z only; a plane none) and
//! `solidcore/tests/axial_common_axis.rs:233` to `:299` (points on circles about an axis, the
//! gap, the lean, the probe points). The pin's "an axis of no length" cases are gone: the axis
//! is a unit vector.

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::indexing_slicing,
    clippy::disallowed_methods
)]

use std::f64::consts::{FRAC_PI_2, TAU};

use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_surface::{
    Cone, Cylinder, Plane, Sphere, Surface, Torus, points_round_axis, spread_about_axis,
    turns_about,
};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn v(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

fn unit(x: f64, y: f64, z: f64) -> UnitVec3 {
    v(x, y, z).normalized().unwrap()
}

/// The frame at `o` with z `z` and x `x`.
fn frame(o: Point3, z: Vec3, x: Vec3) -> Frame {
    Frame::new(o, z, x).unwrap()
}

fn about(s: &Surface, o: Point3, z: UnitVec3, reach: f64) -> bool {
    turns_about(s, o, z, mm(1e-6), mm(reach))
}

#[test]
fn a_cylinder_turns_about_its_frame_z_wherever_the_line_starts_and_whichever_way_it_points() {
    let f = frame(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
    let s: Surface = Cylinder::new(f, mm(3.0), Sense::Forward).unwrap().into();
    assert!(about(&s, p(0.0, 0.0, 0.0), unit(0.0, 0.0, 1.0), 50.0));
    assert!(about(&s, p(0.0, 0.0, -7.0), unit(0.0, 0.0, -1.0), 50.0));
}

#[test]
fn a_surface_does_not_turn_about_a_line_moved_or_tilted_off_its_axis() {
    let f = frame(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
    let s: Surface = Cone::new(f, mm(2.0), 0.3, Sense::Forward).unwrap().into();
    assert!(!about(&s, p(10.0, 0.0, 0.0), unit(0.0, 0.0, 1.0), 50.0));
    assert!(!about(&s, p(0.0, 0.0, 0.0), unit(0.0, 1.0, 1.0), 50.0));
    // A hair off within the tolerance over the reach still turns about it.
    assert!(about(&s, p(5e-7, 0.0, 0.0), unit(0.0, 0.0, 1.0), 50.0));
}

/// A sphere answers for the axis its seam turns about, its frame's z, not every line through
/// its centre: the frame's z here is the world x.
#[test]
fn a_sphere_turns_only_about_its_frame_z_not_about_every_line_through_its_centre() {
    let f = frame(p(1.0, 2.0, 3.0), v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0));
    let s: Surface = Sphere::new(f, mm(12.5), Sense::Forward).unwrap().into();
    assert!(about(&s, p(5.0, 2.0, 3.0), unit(1.0, 0.0, 0.0), 25.0));
    assert!(!about(&s, p(1.0, 2.0, 3.0), unit(0.0, 0.0, 1.0), 25.0));
}

#[test]
fn a_plane_turns_about_nothing_and_a_torus_about_its_axis() {
    let f = frame(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
    let plane = Surface::Plane(Plane::new(f));
    assert!(!about(&plane, p(0.0, 0.0, 0.0), unit(0.0, 0.0, 1.0), 50.0));
    let torus: Surface = Torus::new(f, mm(5.0), mm(1.0), Sense::Forward)
        .unwrap()
        .into();
    assert!(about(&torus, p(0.0, 0.0, 4.0), unit(0.0, 0.0, 1.0), 50.0));
    assert!(!about(&torus, p(0.0, 0.1, 4.0), unit(0.0, 0.0, 1.0), 50.0));
}

/// `n` points `r` from the axis x = 1, y = 2 at height `z`, evenly round it; with `half`, over
/// half a turn only (the last at the half).
fn circle(n: usize, r: f64, z: f64, half: bool) -> Vec<Point3> {
    let span = if half { TAU / 2.0 } else { TAU };
    let steps = if half { n - 1 } else { n };
    (0..n)
        .map(|i| {
            let a = span * i as f64 / steps as f64;
            p(1.0 + r * a.cos(), 2.0 + r * a.sin(), z)
        })
        .collect()
}

#[test]
fn points_about_an_axis_spread_in_closed_form() {
    let (o, z) = (p(1.0, 2.0, 0.0), unit(0.0, 0.0, 1.0));
    let full = spread_about_axis(o, z, &circle(12, 3.0, 5.0, false), &[]).unwrap();
    assert!((full.near - 3.0).abs() < 1e-12 && (full.far - 3.0).abs() < 1e-12);
    assert!(
        (full.gap - TAU / 12.0).abs() < 1e-12 && full.lean == 0.0,
        "{full:?}"
    );
    let half = spread_about_axis(o, z, &circle(7, 4.0, -1.0, true), &[]).unwrap();
    assert!((half.gap - TAU / 2.0).abs() < 1e-12 && (half.far - 4.0).abs() < 1e-12);
    // A point on the axis counts toward the distances only.
    let mut on = circle(12, 3.0, 0.0, false);
    on.push(p(1.0, 2.0, 7.0));
    let with = spread_about_axis(o, z, &on, &[]).unwrap();
    assert!(
        with.near == 0.0 && (with.far - 3.0).abs() < 1e-12,
        "{with:?}"
    );
    assert!((with.gap - TAU / 12.0).abs() < 1e-12, "{with:?}");
    let s = spread_about_axis(o, z, &[p(4.0, 2.0, 0.0)], &[v(0.0, 0.0, -5.0)]).unwrap();
    assert!(s.gap == TAU && (s.lean - 1.0).abs() < 1e-12, "{s:?}");
    let square = spread_about_axis(o, z, &[p(4.0, 2.0, 0.0)], &[v(1.0, 1.0, 0.0)]).unwrap();
    assert!(square.lean.abs() < 1e-12, "{square:?}");
    let sixty = spread_about_axis(o, z, &[p(4.0, 2.0, 0.0)], &[v(3f64.sqrt(), 0.0, 1.0)]).unwrap();
    assert!((sixty.lean - 0.5).abs() < 1e-12, "{sixty:?}");
}

#[test]
fn points_or_numbers_not_finite_have_no_spread() {
    let (o, z) = (p(0.0, 0.0, 0.0), unit(0.0, 0.0, 1.0));
    let one = [p(1.0, 0.0, 0.0)];
    assert!(spread_about_axis(o, z, &[], &[]).is_none());
    assert!(spread_about_axis(p(f64::NAN, 0.0, 0.0), z, &one, &[]).is_none());
    assert!(spread_about_axis(o, z, &[p(f64::NAN, 0.0, 0.0)], &[]).is_none());
    assert!(spread_about_axis(o, z, &one, &[v(f64::INFINITY, 0.0, 0.0)]).is_none());
    assert!(points_round_axis(o, z, f64::NAN, 2.0, 4).is_none());
    assert!(points_round_axis(o, z, 1.0, f64::INFINITY, 4).is_none());
}

/// Probe points lie at the radius from the axis, at the level along it, a quarter turn apart.
#[test]
fn points_round_an_axis_lie_at_its_radius_and_level() {
    let (o, z) = (p(1.0, 2.0, 3.0), unit(0.0, 0.0, 1.0));
    let pts = points_round_axis(o, z, 2.5, 6.0, 4).unwrap();
    assert_eq!(pts.len(), 4);
    for q in &pts {
        assert!((q.z - 5.5).abs() < 1e-12, "{q:?}");
        assert!(((q.x - 1.0).hypot(q.y - 2.0) - 6.0).abs() < 1e-12, "{q:?}");
    }
    let s = spread_about_axis(o, z, &pts, &[]).unwrap();
    assert!((s.gap - FRAC_PI_2).abs() < 1e-12, "{s:?}");
    assert!(points_round_axis(o, z, 0.0, 1.0, 0).unwrap().is_empty());
}
