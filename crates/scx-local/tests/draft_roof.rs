// Written for solidcorex. Apache-2.0.
//! `draft_faces` on a right prism whose drafted sides meet over the floor and consume the top
//! (research 74 CO30): the hip roof, two pyramids, an L whose arms close and a T whose bar and
//! stem close, each held to its closed-form volume, to its area (the floor plus the floor
//! over the sine of the draft, since every roof face has the same slope), to the check and to
//! a second run's bytes; a prism whose top survives is still the replacement's frustum, and
//! one whose ridges reach the top stays refused.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::common;

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use common::{class, doc, mm, plain, total_area, with_cx};
use scx_brep::op::Done;
use scx_brep::{Brep, FaceId};
use scx_check::Class;
use scx_local::{Drafted, LocalError, LocalRefusal, ReplaceRefusal, draft_faces};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Plane;

const DEG: f64 = PI / 180.0;

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

fn floor() -> Plane {
    Plane::new(Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap())
}

fn draft(b: &Brep, faces: &[FaceId], angle: f64) -> Result<Done<Drafted>, LocalError> {
    with_cx(|cx| draft_faces(b, faces, &floor(), UnitVec3::Z, angle, cx))
}

/// The prism over `pts` (counter-clockwise), `h` high: its body and its sides.
fn prism(pts: &[[f64; 2]], h: f64) -> (Brep, Vec<FaceId>) {
    let outer: Vec<Segment> = (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(outer, vec![], doc().resolution()).unwrap();
    let m = scx_make::extrude(
        &region,
        &plain(),
        Span::new(mm(0.0), mm(h)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let sides = m.faces.walls[0].clone();
    (m.body, sides)
}

fn floor_area(pts: &[[f64; 2]]) -> f64 {
    (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            a[0] * b[1] - a[1] * b[0]
        })
        .sum::<f64>()
        / 2.0
}

/// Drafts every side of the prism over `pts` by `angle`, and holds the roof to `want`, to its
/// area, to `faces` faces, to the check and to a second run's bytes.
fn roof(pts: &[[f64; 2]], h: f64, angle: f64, want: f64, faces: usize) -> Done<Drafted> {
    let (b, sides) = prism(pts, h);
    let done = draft(&b, &sides, angle).unwrap();
    close(vol(&done.body), want);
    let f = floor_area(pts);
    close(total_area(&done.body), f * (1.0 + 1.0 / fmath::sin(angle)));
    assert_eq!(done.body.faces().len(), faces);
    assert_eq!(class(&done.body), Class::Solid);
    let again = draft(&b, &sides, angle).unwrap();
    assert_eq!(
        scx_record::encode(&done.body).unwrap(),
        scx_record::encode(&again.body).unwrap()
    );
    done
}

const T: [[f64; 2]; 8] = [
    [0.0, 0.0],
    [20.0, 0.0],
    [20.0, 4.0],
    [13.0, 4.0],
    [13.0, 16.0],
    [7.0, 16.0],
    [7.0, 4.0],
    [0.0, 4.0],
];

#[test]
fn a_box_drafted_past_its_top_is_the_hip_roof() {
    // b^2 (3a - b) / (12 tan theta), a = 30, b = 10: the sides keep their ids, the top goes.
    let (a, b, t) = (30.0, 10.0, fmath::tan(30.0 * DEG));
    let pts = [[0.0, 0.0], [a, 0.0], [a, b], [0.0, b]];
    let done = roof(
        &pts,
        10.0,
        30.0 * DEG,
        b * b * (3.0 * a - b) / (12.0 * t),
        5,
    );
    let (_, sides) = prism(&pts, 10.0);
    for s in sides {
        assert!(done.body.face(s).is_some());
    }
    assert_eq!(done.body.vertices().len(), 6);
    assert_eq!(done.body.edges().len(), 9);
}

#[test]
fn a_square_closes_to_a_pyramid() {
    // Apex at 5 / tan 45 = 5: the floor times the height over 3.
    let pts = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];
    let done = roof(&pts, 10.0, 45.0 * DEG, 100.0 * 5.0 / 3.0, 5);
    assert_eq!(done.body.vertices().len(), 5);
}

#[test]
fn an_l_whose_arms_close() {
    // Two hip roofs on the arms, 20 x 5 and 5 x 15 sharing the 5 x 5 corner whose valley
    // runs from the inner corner: 2125 sqrt 3 / 12 at 30 degrees.
    let pts = [
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 5.0],
        [5.0, 5.0],
        [5.0, 15.0],
        [0.0, 15.0],
    ];
    roof(&pts, 8.0, 30.0 * DEG, 2125.0 * 3f64.sqrt() / 12.0, 7);
}

#[test]
fn a_t_whose_bar_and_stem_close() {
    // At 45 degrees the bar's ridges at 2 meet the stem, whose ridge closes at 3: 182.
    roof(&T, 8.0, 45.0 * DEG, 182.0, 9);
}

#[test]
fn a_top_that_survives_is_the_frustum() {
    // 10 degrees: the sides move in 10 tan 10 by the top, which stays (the replacement).
    let (a, b, h) = (30.0, 10.0, 10.0);
    let s = fmath::tan(10.0 * DEG);
    let pts = [[0.0, 0.0], [a, 0.0], [a, b], [0.0, b]];
    let (body, sides) = prism(&pts, h);
    let done = draft(&body, &sides, 10.0 * DEG).unwrap();
    // The integral of (a - 2 s z)(b - 2 s z) over z in [0, h].
    let want = a * b * h - s * (a + b) * h * h + 4.0 * s * s * h * h * h / 3.0;
    close(vol(&done.body), want);
    assert_eq!(done.body.faces().len(), 6);
}

#[test]
fn ridges_that_reach_the_top_stay_refused() {
    // At 20 degrees the bar closes at 2 / tan 20 < 8 but the stem only at 3 / tan 20 > 8:
    // the top splits, which is not the roof's case.
    let (b, sides) = prism(&T, 8.0);
    match draft(&b, &sides, 20.0 * DEG) {
        Err(LocalError::Refused(LocalRefusal::Replace(ReplaceRefusal::GapDoesNotClose {
            ..
        }))) => {}
        other => panic!("not the gap refusal: {:?}", other.map(|d| d.report.work)),
    }
}

#[test]
fn a_regular_hexagon_closes_to_its_apex() {
    // Six faces meet at once at the inradius r: the floor times r / tan 45 over 3.
    let pts: Vec<[f64; 2]> = (0..6)
        .map(|k| {
            let a = f64::from(k) * PI / 3.0;
            [5.0 * fmath::cos(a), 5.0 * fmath::sin(a)]
        })
        .collect();
    let r = 2.5 * 3f64.sqrt();
    let done = roof(&pts, 8.0, 45.0 * DEG, floor_area(&pts) * r / 3.0, 7);
    assert_eq!(done.body.vertices().len(), 7);
}
