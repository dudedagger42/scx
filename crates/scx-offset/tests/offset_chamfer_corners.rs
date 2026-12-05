// Written for solidcorex. Apache-2.0.
//! Corners of four plane faces in a chamfered box (the pin's WR-657,
//! `wr_657_offset_splits_corner_vertices.rs`, research 88 "offset-gaps port slice 4 as
//! built"): two chamfers meeting at a box's corner leave a vertex of four planes whose offset
//! planes no longer meet in one point, so the offset or a shell open at one of the four
//! faces must split the corner into an edge. A 30 x 20 x 10 box with the top's edges at
//! x = 30 and y = 0 chamfered 2, with the upright edge at x = 30, y = 0 too, and with every
//! edge chamfered. Each body is convex: the pin's closed forms are the volumes of its faces'
//! half-spaces moved by the offset (an open face stays).
#![allow(
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces, shell};
use scx_surface::Surface;
use scx_surface::blend::Section;

/// The pin's relative tolerance of the volumes.
const REL: f64 = 1e-9;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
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

/// The pin's box edges: 0 the top's at x = 30, 9 the top's at y = 0, 8 the upright at
/// x = 30, y = 0; each picked by where both its ends lie.
#[derive(Clone, Copy)]
enum Pick {
    Top30,
    TopY0,
    Upright,
}

impl Pick {
    fn holds(self, p: Point3) -> bool {
        let at = |a: f64, b: f64| (a - b).abs() < 1e-9;
        match self {
            Self::Top30 => at(p.x, 30.0) && at(p.z, 10.0),
            Self::TopY0 => at(p.y, 0.0) && at(p.z, 10.0),
            Self::Upright => at(p.x, 30.0) && at(p.y, 0.0),
        }
    }
}

/// The box with `picks` (every edge: `None`) chamfered 2.
fn chamfered(picks: Option<&[Pick]>) -> Brep {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let b = scx_make::block(
        &frame,
        [30.0, 20.0, 10.0].map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let edges: Vec<EdgeId> = b
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let ends = [curve.point(interval.min()), curve.point(interval.max())];
            picks.is_none_or(|ps| ps.iter().any(|p| ends.iter().all(|&q| p.holds(q))))
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(edges.len(), picks.map_or(12, <[Pick]>::len));
    let asks = [BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(mm(2.0))),
        section: Section::Chord,
    }];
    with_cx(|cx| blend(&b, &asks, cx).unwrap().done.body)
}

/// The plane face of `b` lying in the plane `n . x = h`.
fn in_plane(b: &Brep, n: [f64; 3], h: f64) -> FaceId {
    let n = Vec3::new(n[0], n[1], n[2]);
    let on = |q: Point3| ((q - Point3::new(0.0, 0.0, 0.0)).dot(n) - h).abs() < 1e-6 * n.length();
    let found: Vec<FaceId> = b
        .faces()
        .filter(|f| {
            matches!(f.surface(), Surface::Plane(_)) && f.uses().all(|u| on(u.start().point()))
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(found.len(), 1, "one face in the plane {n:?} . x = {h}");
    found[0]
}

type Open = fn(&Brep) -> FaceId;

fn x30(b: &Brep) -> FaceId {
    in_plane(b, [1.0, 0.0, 0.0], 30.0)
}
fn y0(b: &Brep) -> FaceId {
    in_plane(b, [0.0, -1.0, 0.0], 0.0)
}
fn z10(b: &Brep) -> FaceId {
    in_plane(b, [0.0, 0.0, 1.0], 10.0)
}
/// The chamfer along the top at x = 30: x + z = 38.
fn chamfer_0(b: &Brep) -> FaceId {
    in_plane(b, [1.0, 0.0, 1.0], 38.0)
}
/// The chamfer along the top at y = 0: z - y = 8.
fn chamfer_9(b: &Brep) -> FaceId {
    in_plane(b, [0.0, -1.0, 1.0], 8.0)
}
/// The upright chamfer at x = 30, y = 0: x - y = 28.
fn chamfer_8(b: &Brep) -> FaceId {
    in_plane(b, [1.0, -1.0, 0.0], 28.0)
}

fn held(b: Result<Brep, String>, want: f64, what: &str) {
    let b = b.unwrap_or_else(|e| panic!("{what}: {e}"));
    let got = vol(&b);
    assert!(
        (got - want).abs() <= REL * want,
        "{what}: volume {got}, want {want}"
    );
    let class = with_cx(|cx| scx_check::check(&b, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid, "{what}");
}

fn shelled(b: &Brep, open: Open, d: f64) -> Result<Brep, String> {
    let f = open(b);
    with_cx(|cx| {
        shell(b, &[f], mm(d), Join::Extend, cx)
            .map(|d| d.body)
            .map_err(|e| format!("{e:?}"))
    })
}

fn offset_all(b: &Brep, d: f64) -> Result<Brep, String> {
    let asks: Vec<(FaceId, Length)> = b.faces().map(|f| (f.id(), mm(d))).collect();
    with_cx(|cx| {
        offset_faces(b, &asks, Join::Extend, cx)
            .map(|d| d.body)
            .map_err(|e| format!("{e:?}"))
    })
}

const TWO: &[Pick] = &[Pick::Top30, Pick::TopY0];
const THREE: &[Pick] = &[Pick::Top30, Pick::TopY0, Pick::Upright];

/// The reported case: shelled 1 inward open at the wall at x = 30.
#[test]
fn two_chamfers_shell_inward_open_at_a_wall() {
    let b = chamfered(Some(TWO));
    held(shelled(&b, x30, -1.0), 1806.1797017478002, "two -1 x30");
}

/// The other faces at the corner: the wall at y = 0 each way and the two chamfers outward.
#[test]
fn two_chamfers_shell_at_each_corner_face() {
    let cases: [(Open, f64, f64); 4] = [
        (y0, -1.0, 1745.3218373715308),
        (y0, 1.0, 2053.4784027704327),
        (chamfer_0, 1.0, 2272.843698672228),
        (chamfer_9, 1.0, 2226.2751561773057),
    ];
    for (i, (open, d, want)) in cases.into_iter().enumerate() {
        let b = chamfered(Some(TWO));
        held(shelled(&b, open, d), want, &format!("two {d} case {i}"));
    }
}

/// Outward open at the wall at x = 30 (the pin's loop-gap case: its volume was right).
#[test]
fn two_chamfers_shell_outward_open_at_a_wall() {
    let b = chamfered(Some(TWO));
    held(shelled(&b, x30, 1.0), 2152.6205383941633, "two +1 x30");
}

#[test]
fn three_chamfers_offset_and_shell() {
    for (d, want) in [(1.0, 8240.319371877506), (-1.0, 3980.1213203435586)] {
        let b = chamfered(Some(THREE));
        held(offset_all(&b, d), want, &format!("three offset {d}"));
    }
    let cases: [(Open, f64, f64); 3] = [
        (x30, -1.0, 1807.9006853824353),
        (x30, 1.0, 2156.802272360098),
        (chamfer_8, 1.0, 2306.5861949340533),
    ];
    for (i, (open, d, want)) in cases.into_iter().enumerate() {
        let b = chamfered(Some(THREE));
        held(shelled(&b, open, d), want, &format!("three {d} case {i}"));
    }
}

#[test]
fn a_fully_chamfered_box_offsets_and_shells() {
    for (d, want) in [(1.0, 7669.145453154059), (-1.0, 3832.9705627484773)] {
        let b = chamfered(None);
        held(offset_all(&b, d), want, &format!("all offset {d}"));
    }
    let cases: [(Open, f64, f64); 5] = [
        (x30, 1.0, 1961.2435773258048),
        (x30, -1.0, 1675.5783549120974),
        (z10, -1.0, 1392.1468974070212),
        (chamfer_0, 1.0, 2014.992807766137),
        (chamfer_8, 1.0, 2061.561350261062),
    ];
    for (i, (open, d, want)) in cases.into_iter().enumerate() {
        let b = chamfered(None);
        held(shelled(&b, open, d), want, &format!("all {d} case {i}"));
    }
}

/// `b` with a blind hole of radius 2 drilled 3 up from its bottom at (10, 10), `12 pi`: the
/// body is no longer all planes, so the face-by-face offset builds it, not the route for
/// bodies of planes. Offset by `d`, the hole's radius and top move by `-d` and the bottom by
/// `-d` too (it is a closed face), so the hole takes `pi (2 - d)^2 3` off (its depth from
/// the moved bottom stays 3); a shell open elsewhere takes the hole off the body and the
/// grown hole off its cavity.
fn drilled(b: &Brep) -> Brep {
    let frame = Frame::new(
        Point3::new(10.0, 10.0, -1.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let cut = scx_make::cylinder(
        &frame,
        mm(2.0),
        mm(4.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    with_cx(|cx| boolean(b, &cut, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

#[test]
fn a_drilled_chamfered_box_splits_its_corners_in_the_offset() {
    let hole = |d: f64| PI * (2.0 - d) * (2.0 - d) * 3.0;
    for (d, want) in [(1.0, 8240.319371877506), (-1.0, 3980.1213203435586)] {
        let b = drilled(&chamfered(Some(THREE)));
        held(
            offset_all(&b, d),
            want - hole(d),
            &format!("drilled three offset {d}"),
        );
    }
    let b = drilled(&chamfered(Some(TWO)));
    held(
        shelled(&b, x30, -1.0),
        1806.1797017478002 - hole(0.0) + hole(-1.0),
        "drilled two -1 x30",
    );
}

/// An inset of a chamfer's width open at a chamfer leaves the cavity meeting the open chamfer
/// along a line only, no manifold solid: refused by name (the pin's `NotManifoldSolid`).
#[test]
fn a_fully_chamfered_box_inset_open_at_a_chamfer_is_refused() {
    let b = chamfered(None);
    let got = shelled(&b, chamfer_0, -1.0).expect_err("a refusal, not a body");
    assert!(got.contains("NonManifold"), "{got}");
}
