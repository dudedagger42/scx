// Written for solidcorex. Apache-2.0.
//! A ball bored along `x` through its centre: every vertex of the result lies on a seam, the
//! ball's or the bore's, wherever the bore's frame starts its circles. A whole circle of the
//! intersection is cut only where it crosses a face's boundary, so its own start is no
//! vertex. At the pin a whole circle was an edge from its start round to it, and the pin
//! turns a cone's or cylinder's circle on a closed sphere to start on the sphere's seam
//! (`Sphere::seam_start_axes`, part of tangency-labs/solidcore#3305), so that no extra vertex
//! lands on the ball's rim. Here nothing needs turning.

#![allow(missing_docs, clippy::unwrap_used)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Brep;
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{cylinder, sphere};

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx).unwrap().body
}

/// The ball of radius 5 about the origin, seam on the half plane `y = 0, x >= 0`, and the
/// bore of radius 2 along `x` whose frame's `x` is `x` (its seam the line `2 x` off the
/// axis). The circles at `x = +-sqrt(21)` cross the bore's seam once each, and the one at
/// `+sqrt(21)` crosses the ball's seam twice: the union, the common part and the difference
/// have vertices there and at the ball's poles and the bore's ends only.
#[test]
fn a_ball_bored_across_its_seam_has_vertices_on_the_seams_only() {
    let doc = Document::default();
    let ball = sphere(
        &Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
        Length::from_mm(5.0),
        &doc,
    )
    .unwrap()
    .body;
    for x in [Vec3::Y, Vec3::Z, Vec3::new(0.0, 0.6, 0.8)] {
        let bore = cylinder(
            &Frame::new(Point3::new(-10.0, 0.0, 0.0), Vec3::X, x).unwrap(),
            Length::from_mm(2.0),
            Length::from_mm(20.0),
            &doc,
        )
        .unwrap()
        .body;
        for op in [BooleanOp::Union, BooleanOp::Intersect, BooleanOp::Subtract] {
            let got = run(&ball, &bore, op);
            for v in got.vertices() {
                let q = v.point();
                let on_ball_seam = q.y.abs() < 1e-9 && q.x > -1e-9;
                let off_axis = Vec3::new(0.0, q.y, q.z);
                let on_bore_seam = (off_axis - x * 2.0).length() < 1e-9;
                assert!(on_ball_seam || on_bore_seam, "{op:?} frame x {x:?}: {q:?}");
            }
        }
    }
}
