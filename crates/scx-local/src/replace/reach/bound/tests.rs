// Written for solidcorex. Apache-2.0.
//! The certified move bounds against their closed forms.

use super::*;
use scx_curve::{Circle, Line};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_surface::{Cone, Cylinder, Plane, Sphere};

const TOL: f64 = 1e-6;

fn frame(origin: Point3, z: Vec3) -> Frame {
    Frame::new(origin, z, Vec3::new(1.0, 0.0, 0.0)).unwrap()
}

const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

fn class(s: &Surface) -> Class {
    Class::of(s).unwrap()
}

fn cylinder(r: f64) -> Class {
    class(&Surface::Cylinder(
        Cylinder::new(frame(Point3::ORIGIN, Z), Length::from_mm(r), Sense::Forward).unwrap(),
    ))
}

fn circle(r: f64) -> Curve {
    Curve::Circle(
        Circle::new(frame(Point3::ORIGIN, Z), Length::from_mm(r), Sense::Forward).unwrap(),
    )
}

/// Within the tolerance above the closed form, never below it.
fn near(found: Option<f64>, want: f64) {
    let found = found.unwrap();
    assert!(want <= found && found <= want + TOL, "{found} for {want}");
}

#[test]
fn a_plane_raised_over_a_line_is_as_far_as_it_rose() {
    let raised = class(&Surface::Plane(Plane::new(frame(
        Point3::new(0.0, 0.0, 2.0),
        Z,
    ))));
    let line = Curve::Line(Line::new(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0)).unwrap());
    near(edge_maximum(&raised, &line, 0.0, 10.0, TOL), 2.0);
}

#[test]
fn a_tilted_plane_is_farthest_at_the_lines_far_end() {
    // z = x / 10 + 1: one along the line at x = 0, two at x = 10, measured square to it
    let n = Vec3::new(-0.1, 0.0, 1.0);
    let tilted = class(&Surface::Plane(Plane::new(frame(
        Point3::new(0.0, 0.0, 1.0),
        n,
    ))));
    let line = Curve::Line(Line::new(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0)).unwrap());
    let want = 2.0 / n.length();
    near(edge_maximum(&tilted, &line, 0.0, 10.0, TOL), want);
}

/// The pin's `a_round_moved_out_is_reached_on_its_cylinder`, at the bound: a circle of
/// radius 3 beside the coaxial cylinder of radius 5 it moved to.
#[test]
fn a_round_moved_out_is_as_far_as_its_radius_grew() {
    near(
        edge_maximum(&cylinder(5.0), &circle(3.0), 0.0, 6.0, TOL),
        2.0,
    );
    // and on the circle's NURBS form, cut at its knots
    let form = circle(3.0)
        .nurbs_form(Extent1d::new(0.0, 6.0).unwrap())
        .unwrap();
    let nurbs = Curve::Nurbs(form.curve.clone());
    let d = form.curve.domain();
    near(
        edge_maximum(&cylinder(5.0), &nurbs, d.min(), d.max(), TOL),
        2.0,
    );
}

#[test]
fn a_sphere_is_farthest_from_a_lines_far_end() {
    let ball = class(&Surface::Sphere(
        Sphere::new(
            frame(Point3::new(5.0, 0.0, 10.0), Z),
            Length::from_mm(1.0),
            Sense::Forward,
        )
        .unwrap(),
    ));
    let line = Curve::Line(Line::new(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0)).unwrap());
    near(
        edge_maximum(&ball, &line, 0.0, 10.0, TOL),
        125.0_f64.sqrt() - 1.0,
    );
}

#[test]
fn a_cones_distance_at_a_point_is_along_its_meridian() {
    // radius 1 at the origin, half angle 45 degrees: at z = 1 the radius is 2
    let cone = class(&Surface::Cone(
        Cone::new(
            frame(Point3::ORIGIN, Z),
            Length::from_mm(1.0),
            core::f64::consts::FRAC_PI_4,
            Sense::Forward,
        )
        .unwrap(),
    ));
    let d = point_distance(Vec3::new(4.0, 0.0, 1.0), &cone).unwrap();
    let want = 2.0 / 2.0_f64.sqrt();
    assert!(want <= d && d <= want + 1e-12, "{d}");
    let raised = class(&Surface::Plane(Plane::new(frame(
        Point3::new(0.0, 0.0, 2.0),
        Z,
    ))));
    let d = point_distance(Vec3::new(3.0, 4.0, 0.5), &raised).unwrap();
    assert!((1.5..=1.5 + 1e-12).contains(&d), "{d}");
}

#[test]
fn a_line_is_one_piece() {
    let line = Curve::Line(Line::new(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0)).unwrap());
    assert!(matches!(spans(&line, 0.0, 1.0).as_slice(), [(0.0, 1.0, 0)]));
}

/// A fillet corpus edge: a slanted straight edge on the plane it stays on is bounded at the
/// rounding, not by halving.
#[test]
fn a_slanted_edge_on_its_plane_moves_nothing() {
    let on = class(&Surface::Plane(Plane::new(frame(
        Point3::new(75.0, 27.75, 20.0),
        Vec3::new(-2.0, 0.0, 1.0),
    ))));
    let line =
        Curve::Line(Line::new(Point3::new(70.0, 40.0, 10.0), Vec3::new(10.0, 10.0, 20.0)).unwrap());
    let found = edge_maximum(&on, &line, 0.0, 1.0, 2e-5).unwrap();
    assert!(found < 1e-12, "{found}");
}

/// The bottom arc of the pin's quarter cylinder (radius 2 about z, from `(2, 0)` to
/// `(0, 2)`, at height 0) as a curve on `[0, pi/2]`, and the net.
fn bottom_arc() -> (Curve, Surface) {
    (
        Curve::Circle(
            Circle::new(
                frame(Point3::ORIGIN, Z),
                Length::from_mm(2.0),
                Sense::Forward,
            )
            .unwrap(),
        ),
        net::tests::quarter_cylinder(2.0),
    )
}

/// The pin's `a_net_is_bounded_along_its_rulings_below_a_tilted_plane`: in each normal
/// section of the bottom arc the tilted plane `z = -0.2 - 0.05 x` meets the net on the
/// ruling below the edge point (continued past its side `v = 0`), `0.2 + 0.05 x` below it:
/// the edge's bound is the largest, 0.3 at `x = 2`.
#[test]
fn a_net_is_bounded_along_its_rulings_below_a_tilted_plane() {
    let (arc, s) = bottom_arc();
    let n = net::Net::of(&s).unwrap();
    let normal = Vec3::new(0.05, 0.0, 1.0);
    let tilted = class(&Surface::Plane(Plane::new(frame(
        Point3::new(0.0, 0.0, -0.2),
        normal,
    ))));
    let mut guess = net::Guess::from([0.0, 0.0]);
    let half = core::f64::consts::FRAC_PI_2;
    near(
        edge_reach(&tilted, &n, &arc, 0.0, half, TOL, &mut guess),
        0.3,
    );
}

/// A sphere of radius 2.5 about `(0, 0, 1)` meets the cylinder of radius 2 at heights
/// `1 -+ 1.5`: 0.5 below the bottom arc in every normal section.
#[test]
fn a_sphere_meets_the_net_as_far_below_the_arc_everywhere() {
    let (arc, s) = bottom_arc();
    let n = net::Net::of(&s).unwrap();
    let sphere = class(&Surface::Sphere(
        Sphere::new(
            frame(Point3::new(0.0, 0.0, 1.0), Z),
            Length::from_mm(2.5),
            Sense::Forward,
        )
        .unwrap(),
    ));
    let mut guess = net::Guess::from([0.0, 0.0]);
    let half = core::f64::consts::FRAC_PI_2;
    near(
        edge_reach(&sphere, &n, &arc, 0.0, half, TOL, &mut guess),
        0.5,
    );
}
