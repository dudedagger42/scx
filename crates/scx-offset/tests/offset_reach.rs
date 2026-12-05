// Written for solidcorex. Apache-2.0.
//! The pin's reach scenarios (`offset_executive/reach.rs` tests): a face moved where the
//! extension of its neighbour must reach far, each against its closed form.
//!
//! - S0475: a long plate's top moved beside a small blind hole hundreds from the origin.
//! - S1499 (#21474, #22804): a half torus's flat face moved out or in, and past the tube.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::asin;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, offset_faces};
use scx_surface::Surface;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn up(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().len(), b.edges().len(), b.vertices().count()]
}

/// The plane face at `z`, facing along z.
fn plane_at(b: &Brep, z: f64) -> FaceId {
    let found: Vec<FaceId> = b
        .faces()
        .filter(|f| match f.surface() {
            Surface::Plane(s) => {
                s.frame().z().as_vec().z.abs() > 1.0 - 1e-12
                    && (s.frame().origin().z - z).abs() < 1e-9
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(found.len(), 1, "plane faces at z = {z}");
    found[0]
}

/// S0475: a 1000 x 200 x 1 plate about the origin less a blind hole r 0.2, 0.4 deep, at
/// (`x`, 0), its top moved up 0.4: the plate grows to 1.4 and the hole to 0.8 deep,
/// `1000 * 200 * 1.4 - pi 0.2^2 0.8`, with the faces, edges and vertices it had. The top's
/// rim, a circle 0.2 across hundreds from the origin, is reached by the moved top.
#[test]
fn a_plate_top_moved_beside_a_small_hole_far_from_the_origin_keeps_its_shape() {
    let d = Document::default();
    let plate = scx_make::block(
        &up([-500.0, -100.0, 0.0]),
        [1000.0, 200.0, 1.0].map(mm),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body;
    let mut fails = Vec::new();
    for x in [-200.0, -300.0, -490.0] {
        let hole = scx_make::cylinder(
            &up([x, 0.0, 0.6]),
            mm(0.2),
            mm(1.4),
            &mut PlainCx::new().cx(&d),
        )
        .unwrap()
        .body;
        let b = op(&plate, &hole, BooleanOp::Subtract);
        let top = plane_at(&b, 1.0);
        let want = 1000.0 * 200.0 * 1.4 - PI * 0.04 * 0.8;
        match with_cx(|cx| offset_faces(&b, &[(top, mm(0.4))], Join::Extend, cx)) {
            Err(e) => fails.push(format!("x {x}: {e:?}")),
            Ok(done) => {
                let got = &done.body;
                let (v, c) = (vol(got), class(got));
                if c != Class::Solid || (v - want).abs() > 1e-6 || counts(got) != counts(&b) {
                    fails.push(format!(
                        "x {x}: {c:?} {v} vs {want}, {:?} vs {:?}",
                        counts(got),
                        counts(&b)
                    ));
                }
            }
        }
    }
    assert!(fails.is_empty(), "{fails:#?}");
}

/// S1499 (#21474): a half torus, R 30 and r 8 about z, less everything below z = 0: its flat
/// face and the body.
fn half_torus() -> (Brep, FaceId) {
    let d = Document::default();
    let torus = scx_make::torus(&up([0.0; 3]), mm(30.0), mm(8.0), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body;
    let below = scx_make::block(
        &up([-40.0, -40.0, -9.0]),
        [80.0, 80.0, 9.0].map(mm),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body;
    let b = op(&torus, &below, BooleanOp::Subtract);
    assert_eq!(b.faces().len(), 2);
    let flat = plane_at(&b, 0.0);
    (b, flat)
}

/// #22804: the half torus's flat face moved `d` out (down) or in: the torus goes on past the
/// cut and the moved plane meets it, a 2 face solid of the cut torus's Pappus volume,
/// `pi^2 R r^2 + 2 pi R (d sqrt(r^2 - d^2) + r^2 asin(d / r))`.
#[test]
fn a_half_toruss_flat_face_moves_out_and_in_to_the_cut_volume() {
    let (major, minor) = (30.0_f64, 8.0_f64);
    let (b, flat) = half_torus();
    let mut fails = Vec::new();
    for d in [0.2, 3.2, 7.5, -2.0] {
        let want = PI * PI * major * minor * minor
            + 2.0
                * PI
                * major
                * (d * (minor * minor - d * d).sqrt() + minor * minor * asin(d / minor));
        match with_cx(|cx| offset_faces(&b, &[(flat, mm(d))], Join::Extend, cx)) {
            Err(e) => fails.push(format!("d {d}: {e:?}")),
            Ok(done) => {
                let got = &done.body;
                let (v, c) = (vol(got), class(got));
                if c != Class::Solid || (v - want).abs() > 1e-4 || got.faces().len() != 2 {
                    fails.push(format!(
                        "d {d}: {c:?} {v} vs {want}, {} faces",
                        got.faces().len()
                    ));
                }
            }
        }
    }
    assert!(fails.is_empty(), "{fails:#?}");
}

/// Moved 9 out, past the tube's bottom at z = -8, the flat face meets the torus nowhere:
/// refused, naming the 8 it could move.
#[test]
fn a_half_toruss_flat_face_moved_past_the_tube_names_its_room() {
    let (b, flat) = half_torus();
    let made = with_cx(|cx| offset_faces(&b, &[(flat, mm(9.0))], Join::Extend, cx));
    let Err(OffsetError::PastSide { face, largest, .. }) = made else {
        panic!("{made:?}");
    };
    assert_eq!(face, flat);
    assert!((largest.mm() - 8.0).abs() <= 1e-9, "{}", largest.mm());
}
