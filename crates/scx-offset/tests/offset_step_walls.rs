// Written for solidcorex. Apache-2.0.
//! A step wall across an edge between two faces of one plane, one of them moved along its
//! normal (the pin's WR-530 addendum, `is_step_across_edge` / `create_step_wall`, research 88
//! "offset-gaps port slice 2 as built"): the pin's split blocks, a block whose top is split
//! in two along `x = split`, the piece `x < split` moved by `d`. The step adds or takes off
//! the piece's footprint times `d`. Each block also has a blind hole drilled up from the
//! bottom under the other piece (radius 2, 3 deep, `12 pi` off the volume), so the body is
//! not all planes and the step is built by the replacement itself, not the winding-number
//! route of a body of planes.
#![allow(
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_curve::{Curve, Line};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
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

/// The plane faces at height `z` facing up.
fn tops(b: &Brep, z: f64) -> Vec<FaceId> {
    b.faces()
        .filter(|f| match f.surface() {
            Surface::Plane(p) => {
                (p.frame().origin().z - z).abs() < 1e-9 && p.frame().z().as_vec().z.abs() > 0.5
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect()
}

/// A `dx x dy x dz` block, with the blind hole under `(hx, dy / 2)` when `hole`, and its top
/// split along `x = split` (each long top edge cut there, then an edge across the top).
fn split_block(dx: f64, dy: f64, dz: f64, split: f64, hole: Option<f64>) -> Brep {
    let mut body = scx_make::block(
        &at([0.0; 3]),
        [dx, dy, dz].map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    if let Some(hx) = hole {
        let cut = scx_make::cylinder(
            &at([hx, dy / 2.0, -1.0]),
            mm(2.0),
            mm(4.0),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body;
        body = with_cx(|cx| boolean(&body, &cut, BooleanOp::Subtract, cx))
            .unwrap()
            .body;
    }
    let mut ends = Vec::new();
    for y in [0.0, dy] {
        let e = body
            .edges()
            .find(|e| {
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return false;
                };
                let (a, b) = (curve.point(interval.min()), curve.point(interval.max()));
                [a, b]
                    .iter()
                    .all(|p| (p.z - dz).abs() < 1e-9 && (p.y - y).abs() < 1e-9)
                    && (a.x - b.x).abs() > 1.0
            })
            .unwrap();
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            unreachable!()
        };
        let (a, b) = (curve.point(interval.min()), curve.point(interval.max()));
        let t = interval.min() + (split - a.x) / (b.x - a.x) * (interval.max() - interval.min());
        let id = e.id();
        let cut = with_cx(|cx| scx_local::split_edge(&body, id, t, cx)).unwrap();
        let scx_local::SplitAt::Made { vertex, .. } = cut.at else {
            panic!("no cut")
        };
        body = cut.done.body;
        ends.push(vertex);
    }
    let top = tops(&body, dz)[0];
    let (p, q) = (Point3::new(split, 0.0, dz), Point3::new(split, dy, dz));
    let line = Curve::Line(Line::new(p, q - p).unwrap());
    let made = with_cx(|cx| {
        scx_local::make_edge_in_face(
            &body,
            top,
            [ends[0], ends[1]],
            line,
            Extent1d::new(0.0, 1.0).unwrap(),
            cx,
        )
    })
    .unwrap();
    let body = made.done.body;
    assert_eq!(tops(&body, dz).len(), 2, "the top is split in two");
    body
}

/// The piece of the top at `dz` whose middle lies below `x = split`.
fn low_piece(b: &Brep, dz: f64, split: f64) -> FaceId {
    let pieces: Vec<FaceId> = tops(b, dz)
        .into_iter()
        .filter(|&f| {
            let face = b.face(f).unwrap();
            let xs: Vec<f64> = face.uses().map(|u| u.start().point().x).collect();
            xs.iter().sum::<f64>() / (xs.len() as f64) < split
        })
        .collect();
    assert_eq!(pieces.len(), 1);
    pieces[0]
}

fn moved(b: &Brep, f: FaceId, d: f64) -> Result<Brep, String> {
    with_cx(|cx| {
        scx_offset::offset_faces(b, &[(f, mm(d))], Join::Extend, cx)
            .map(|d| d.body)
            .map_err(|e| format!("{e:?}"))
    })
}

/// The moved block holds `want` as a solid of `faces` faces.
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

/// The fork's shell-12 dump: a 40 x 30 x 10 block, its top split at x = 20, the piece x < 20
/// up 2: 13200 (8 faces), here less the hole (10 faces).
#[test]
fn a_step_up_on_a_split_block_top_is_built() {
    let b = split_block(40.0, 30.0, 10.0, 20.0, None);
    let piece = low_piece(&b, 10.0, 20.0);
    held(&moved(&b, piece, 2.0).unwrap(), 13200.0, 8, "up 2");
    let b = split_block(40.0, 30.0, 10.0, 20.0, Some(30.0));
    let piece = low_piece(&b, 10.0, 20.0);
    held(
        &moved(&b, piece, 2.0).unwrap(),
        13200.0 - 12.0 * PI,
        10,
        "holed, up 2",
    );
}

/// `ops_kernel`'s split block: 60 x 40 x 20, the top split at x = 30, the piece x < 30 up 1
/// (adds 30 x 40 x 1) and down 1 (takes it off), less the hole.
#[test]
fn a_step_up_and_down_on_a_split_block_top_is_built() {
    for (d, want) in [(1.0, 49200.0), (-1.0, 46800.0)] {
        let b = split_block(60.0, 40.0, 20.0, 30.0, Some(45.0));
        let piece = low_piece(&b, 20.0, 30.0);
        held(
            &moved(&b, piece, d).unwrap(),
            want - 12.0 * PI,
            10,
            &format!("holed, by {d}"),
        );
    }
}

/// The pin's split block made as the fork makes it (`split_block` in the pin's WR-530 tests):
/// a `dx x dy x dz` block imprinted with a box over `x > split, z > dz / 2`, so the top is
/// split along `x = split` and the side faces are split by the box's outline too. With the
/// blind hole under `(hx, dy / 2)` when `hole`.
fn imprinted_block(dx: f64, dy: f64, dz: f64, split: f64, hole: Option<f64>) -> Brep {
    let mut body = scx_make::block(
        &at([0.0; 3]),
        [dx, dy, dz].map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    if let Some(hx) = hole {
        let cut = scx_make::cylinder(
            &at([hx, dy / 2.0, -1.0]),
            mm(2.0),
            mm(4.0),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body;
        body = with_cx(|cx| boolean(&body, &cut, BooleanOp::Subtract, cx))
            .unwrap()
            .body;
    }
    let tool = scx_make::block(
        &at([split, -1.0, dz / 2.0]),
        [dx, dy + 2.0, dz].map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let body = with_cx(|cx| scx_boolean::imprint(&body, &tool, scx_boolean::Imprint::Edges, cx))
        .unwrap()
        .body;
    assert_eq!(tops(&body, dz).len(), 2, "the top is split in two");
    body
}

/// The piece of the top at `dz` whose middle lies above `x = split`.
fn high_piece(b: &Brep, dz: f64, split: f64) -> FaceId {
    let pieces: Vec<FaceId> = tops(b, dz)
        .into_iter()
        .filter(|&f| {
            let face = b.face(f).unwrap();
            let xs: Vec<f64> = face.uses().map(|u| u.start().point().x).collect();
            xs.iter().sum::<f64>() / (xs.len() as f64) > split
        })
        .collect();
    assert_eq!(pieces.len(), 1);
    pieces[0]
}

/// The pin's `wr_530_step_on_the_imprinted_piece_is_built`: the imprinted block's piece
/// x > 30 (its side neighbours the pieces the imprint split off the side faces) up 1, adding
/// 30 x 40 x 1. The step's ends lie on the imprint's edges across the side faces, which the
/// pin splits there (`split_edges_at_step_corners`). Plain, and with the hole under the
/// other piece so the replacement builds it; and down 1 (takes 30 x 40 x 1 off), where the
/// imprint's edges end at the moved piece's corners instead.
#[test]
fn a_step_on_the_imprinted_piece_is_built() {
    let holed = 12.0 * PI;
    for (hole, d, want) in [
        (None, 1.0, 49200.0),
        (Some(15.0), 1.0, 49200.0 - holed),
        (None, -1.0, 46800.0),
        (Some(15.0), -1.0, 46800.0 - holed),
    ] {
        let b = imprinted_block(60.0, 40.0, 20.0, 30.0, hole);
        let piece = high_piece(&b, 20.0, 30.0);
        let got = moved(&b, piece, d).unwrap();
        let what = format!("imprinted piece by {d}, hole {hole:?}");
        let v = vol(&got);
        assert!(
            (v - want).abs() <= 1e-9 * want,
            "{what}: volume {v}, want {want}"
        );
        let class = with_cx(|cx| scx_check::check(&got, cx, Scope::Import).unwrap().class);
        assert_eq!(class, Class::Solid, "{what}");
    }
}
