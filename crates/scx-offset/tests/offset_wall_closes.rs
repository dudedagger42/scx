// Written for solidcorex. Apache-2.0.
//! A step's wall closed to nothing by a move (the pin's WR-566,
//! `wr_566_local_operation_closes_a_wall.rs`, its `step_gaps` `squeeze_closed_edge`,
//! `closed_faces` and `remove_closed_faces`): a 40 x 30 x 20 block less the part
//! `x > 20, z > 10`, its low top moved up 10 onto the high top's plane, or its high top moved
//! down 10 onto the low top's. The wall between them closes and the two tops are one face:
//! the plain 40 x 30 x 20 box (24000) or the 40 x 30 x 10 box (12000).
//!
//! The pin squeezes the wall's edges along the sides out and deletes the wall. scx decides the
//! landing up front: the body of planes by the winding route ([`scx_offset`]'s planar
//! route), and the same block with a blind hole (not all planes) by the deletion of the
//! landing plane with the wall it closes ([`scx_offset`]'s `passes::landing`, research 88
//! "offset-steps port slice 1 as built").
#![allow(
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::Join;
use scx_surface::Surface;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn at(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn stepped() -> Brep {
    stepped_with(false)
}

/// The stepped block, with a blind hole r 2, 3 deep drilled up from the bottom at (10, 15)
/// when `hole` (12 pi off the volume): not all planes, so the replacement itself builds it.
fn stepped_with(hole: bool) -> Brep {
    let block = scx_make::block(
        &at([0.0; 3]),
        [40.0, 30.0, 20.0].map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let cut = scx_make::block(
        &at([20.0, -1.0, 10.0]),
        [21.0, 32.0, 11.0].map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let mut body = with_cx(|cx| boolean(&block, &cut, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    if hole {
        let drill = scx_make::cylinder(
            &at([10.0, 15.0, -1.0]),
            mm(2.0),
            mm(4.0),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body;
        body = with_cx(|cx| boolean(&body, &drill, BooleanOp::Subtract, cx))
            .unwrap()
            .body;
    }
    body
}

/// The plane face at height `z` facing up.
fn top(b: &Brep, z: f64) -> FaceId {
    let fs: Vec<FaceId> = b
        .faces()
        .filter(|f| match f.surface() {
            Surface::Plane(p) => {
                (p.frame().origin().z - z).abs() < 1e-9 && p.frame().z().as_vec().z.abs() > 0.5
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(fs.len(), 1, "the top at {z}");
    fs[0]
}

fn moved(b: &Brep, f: FaceId, d: f64) -> Result<Brep, String> {
    with_cx(|cx| {
        scx_offset::offset_faces(b, &[(f, mm(d))], Join::Extend, cx)
            .map(|d| d.body)
            .map_err(|e| format!("{e:?}"))
    })
}

fn held(b: &Brep, want: f64, faces: usize, what: &str) {
    let got = vol(b);
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "{what}: volume {got}, want {want}"
    );
    let class = with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid, "{what}");
    assert_eq!(b.faces().count(), faces, "{what}: faces");
}

#[test]
fn wr_566_low_top_up_onto_the_high_top_closes_the_wall() {
    let b = stepped();
    let r = moved(&b, top(&b, 10.0), 10.0);
    held(&r.unwrap(), 24000.0, 6, "low top up 10");
}

#[test]
fn wr_566_high_top_down_onto_the_low_top_closes_the_wall() {
    let b = stepped();
    let r = moved(&b, top(&b, 20.0), -10.0);
    held(&r.unwrap(), 12000.0, 6, "high top down 10");
}

#[test]
fn wr_566_holed_low_top_up_onto_the_high_top_closes_the_wall() {
    let b = stepped_with(true);
    let r = moved(&b, top(&b, 10.0), 10.0);
    held(
        &r.unwrap(),
        24000.0 - 12.0 * core::f64::consts::PI,
        8,
        "holed, low top up 10",
    );
}

#[test]
fn wr_566_holed_high_top_down_onto_the_low_top_closes_the_wall() {
    let b = stepped_with(true);
    let r = moved(&b, top(&b, 20.0), -10.0);
    held(
        &r.unwrap(),
        12000.0 - 12.0 * core::f64::consts::PI,
        8,
        "holed, high top down 10",
    );
}
