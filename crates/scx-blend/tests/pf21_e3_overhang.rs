// Written for solidcorex. Apache-2.0.
//! PM1-4-e3 (solidcore #23767, solidcore#3330): one concave edge under an overhanging tapered
//! block rounds like the whole loop. The pin refused it; here it builds, and its volume is
//! the closed form of the round trimmed by the end faces.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::disallowed_methods
)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

const THETA_DEG: f64 = 52.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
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

fn rel(got: f64, want: f64) -> f64 {
    (got - want).abs() / want.abs()
}

/// The edge of `b` through `p`: a sample of its curve within half a step of `p`.
fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let p = Point3::new(p[0], p[1], p[2]);
    let n = 4000;
    b.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let at = |i: u32| {
                    curve.point(interval.min() + interval.length() * f64::from(i) / f64::from(n))
                };
                let step = (1..=n)
                    .map(|i| (at(i) - at(i - 1)).length())
                    .fold(0.0, f64::max);
                (2..n - 1).any(|i| (at(i) - p).length() <= 0.51 * step + 1e-9)
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap_or_else(|| panic!("no edge at {p:?}"))
        .id()
}

/// The box `[-50, 50] x [-25, 25] x [0, 10]` with a block on top: the frustum from its top
/// face's outline up 10 with a 52 degree draft outward, so the block overhangs the box on all
/// four sides (solidcore#3330, PM1-4-e3).
fn box_under_overhang() -> Brep {
    let d = 10.0 * THETA_DEG.to_radians().tan();
    let base = scx_make::block(
        &Frame::new(
            Point3::new(-50.0, -25.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        [100.0, 50.0, 10.0].map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let corners = [
        Point3::new(-50.0, -25.0, 10.0),
        Point3::new(50.0, -25.0, 10.0),
        Point3::new(50.0, 25.0, 10.0),
        Point3::new(-50.0, 25.0, 10.0),
        Point3::new(-50.0 - d, -25.0 - d, 20.0),
        Point3::new(50.0 + d, -25.0 - d, 20.0),
        Point3::new(50.0 + d, 25.0 + d, 20.0),
        Point3::new(-50.0 - d, 25.0 + d, 20.0),
    ];
    let rings: [[usize; 4]; 6] = [
        [0, 3, 2, 1],
        [4, 5, 6, 7],
        [0, 1, 5, 4],
        [1, 2, 6, 5],
        [2, 3, 7, 6],
        [3, 0, 4, 7],
    ];
    let top = scx_make::polyhedron(
        &corners,
        &rings,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    with_cx(|cx| boolean(&base, &top, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The volume of [`box_under_overhang`]: the box and a prismatoid, `h / 6 (A0 + 4 Amid + A1)`.
fn overhang_volume() -> f64 {
    let d = 10.0 * THETA_DEG.to_radians().tan();
    50000.0
        + 10.0 / 6.0 * (5000.0 + 4.0 * (100.0 + d) * (50.0 + d))
        + 10.0 / 6.0 * (100.0 + 2.0 * d) * (50.0 + 2.0 * d)
}

/// The volume of the body after rounding `edges` of these lengths by `r`: the input, and along
/// each edge the section `r² (tan(θ/2) - θ/2)`, the kite between the two faces and the round's
/// axis less the round's sector. The round ends at both ends on the box's end plane, which is
/// square to the edge.
fn want(r: f64, edges: &[f64]) -> f64 {
    let th = THETA_DEG.to_radians();
    let area = r * r * ((th / 2.0).tan() - th / 2.0);
    overhang_volume() + edges.iter().map(|l| l * area).sum::<f64>()
}

fn round(b: &Brep, picks: &[[f64; 3]], r: f64) -> Brep {
    let edges = picks.iter().map(|&p| edge_at(b, p)).collect();
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(b, &[ask], cx)).unwrap().done.body
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.vertices().count(), b.edges().count(), b.faces().count()]
}

#[test]
fn the_overhanging_block_has_its_closed_form_volume() {
    assert!(rel(vol(&box_under_overhang()), overhang_volume()) < 1e-11);
}

/// Each long edge of the loop alone: a concave edge between the box's side and the block's
/// tapered side, ending at four-edge vertices where neither end face holds the other's
/// corner edge. The pin refused it (#3330); here it builds, valid.
///
/// Each end is one plane, the box's end, the squarer to the edge of the two end faces (row
/// PF922). The pin's fix (#23767) also ends each on one plane, but takes the first face in the
/// order round the vertex: the box's end at one end of the edge and the block's tapered end,
/// extended, at the other. Its volume is so less by `tan(θ)` times the section's first moment
/// about the edge's level: 121397.023878 at 2 for a long edge, against 121397.037385 here
/// (`bug:blend-end-on-squarer-wall`). It has 11 faces, 25 edges and 16
/// vertices, and so has scx: each cap on a box's end is part of that end (row PF934).
#[test]
fn one_concave_edge_under_an_overhanging_tapered_block_rounds() {
    let e = [0.0, -25.0, 10.0];
    for r in [2.0, 1.0] {
        let b = round(&box_under_overhang(), &[e], r);
        assert_eq!(class(&b), Class::Solid, "r {r}");
        assert_eq!(counts(&b), [16, 25, 11], "r {r}");
        let (got, w) = (vol(&b), want(r, &[100.0]));
        assert!(rel(got, w) < 1e-10, "r {r}: {got} against {w}");
    }
}

/// Two long edges together, and the short edge alone, as the pin's test takes them.
#[test]
fn the_long_pair_and_the_short_edge_round() {
    let long = [[0.0, -25.0, 10.0], [0.0, 25.0, 10.0]];
    let b = round(&box_under_overhang(), &long, 2.0);
    assert_eq!(class(&b), Class::Solid);
    assert_eq!(counts(&b), [20, 30, 12]);
    assert!(rel(vol(&b), want(2.0, &[100.0, 100.0])) < 1e-10);
    let b = round(&box_under_overhang(), &[[50.0, 0.0, 10.0]], 2.0);
    assert_eq!(class(&b), Class::Solid);
    assert_eq!(counts(&b), [16, 25, 11]);
    assert!(rel(vol(&b), want(2.0, &[50.0])) < 1e-10);
}
