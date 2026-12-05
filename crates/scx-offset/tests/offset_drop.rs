// Written for solidcorex. Apache-2.0.
//! The pin's executive collapsed-face drop (WR-346, WR-464): an inward shell past a round's
//! radius drops the round from the cavity's source. A boss whose rim is rounded by 1, shelled
//! inward by 2: the torus collapses, the cavity is the sharp boss's, and the shell is the
//! rounded body less it, against the closed form (the pin builds the same, 6880.2141).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use std::collections::BTreeSet;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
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
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import))
        .unwrap()
        .class
}

/// A block 40 x 30 x 10 with a boss of radius 5 and height 10 on it, the boss's top rim
/// rounded by 1 (a torus of major radius 4 and tube 1).
fn boss() -> Brep {
    let block = with_cx(|cx| scx_make::block(&at([0.0; 3]), [40.0, 30.0, 10.0].map(mm), cx))
        .unwrap()
        .body;
    let pin = with_cx(|cx| scx_make::cylinder(&at([20.0, 15.0, 10.0]), mm(5.0), mm(10.0), cx))
        .unwrap()
        .body;
    let body = with_cx(|cx| boolean(&block, &pin, BooleanOp::Union, cx))
        .unwrap()
        .body;
    let rim = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()).z - 20.0).abs() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    let ask = BlendAsk {
        edges: rim,
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    };
    let made = with_cx(|cx| blend(&body, &[ask], cx)).unwrap().done.body;
    assert_eq!(
        made.faces()
            .filter(|f| matches!(f.surface(), Surface::Torus(_)))
            .count(),
        1
    );
    made
}

/// The sharp boss's volume less the rim's round: the corner square less its quarter disc,
/// turned about the axis (Pappus), `2 pi (25/6 - pi)`.
fn boss_volume() -> f64 {
    40.0 * 30.0 * 10.0 + PI * 25.0 * 10.0 - 2.0 * PI * (25.0 / 6.0 - PI)
}

fn bottom(b: &Brep) -> FaceId {
    b.faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(p)
                if p.frame().origin().z.abs() < 1e-9)
        })
        .unwrap()
        .id()
}

#[test]
fn a_boss_rim_rounded_tighter_than_the_wall_is_dropped_from_the_cavity() {
    let b = boss();
    assert!((vol(&b) - boss_volume()).abs() <= 1e-8 * boss_volume());
    // Closed, inward by 2: the cavity is the sharp boss's offset, a block 36 x 26 x 6 and a
    // boss of radius 3 and height 10.
    let made = with_cx(|cx| shell(&b, &[], mm(-2.0), Join::Extend, cx)).unwrap();
    let want = boss_volume() - (36.0 * 26.0 * 6.0 + PI * 9.0 * 10.0);
    let got = vol(&made.body);
    assert!((got - want).abs() <= 1e-8 * want, "{got} vs {want}");
    assert!((want - 6880.2141).abs() < 1e-4, "the pin's");
    assert_eq!(class(&made.body), Class::Solid);
    // The round stays on the outside: the shell keeps the body's faces.
    assert!(
        made.body
            .faces()
            .any(|f| matches!(f.surface(), Surface::Torus(_)))
    );
    // Open at the bottom: the cavity runs down through it, 36 x 26 x 8.
    let made = with_cx(|cx| shell(&b, &[bottom(&b)], mm(-2.0), Join::Extend, cx)).unwrap();
    let want = boss_volume() - (36.0 * 26.0 * 8.0 + PI * 9.0 * 10.0);
    let got = vol(&made.body);
    assert!((got - want).abs() <= 1e-8 * want, "{got} vs {want}");
    assert_eq!(class(&made.body), Class::Solid);
}

#[test]
fn a_rim_round_the_wall_does_not_pass_is_kept() {
    // Inward by 0.5 the torus's tube stays 0.5: no drop, the round offset as it is.
    let b = boss();
    let made = with_cx(|cx| shell(&b, &[], mm(-0.5), Join::Extend, cx)).unwrap();
    // The cavity: a block 39 x 29 x 9 and a boss of radius 4.5, its rim the tube of 0.5
    // about the same circle, the corner square less its quarter disc turned about the axis.
    let rim = 2.0 * PI * (0.25 * 4.25 - PI / 16.0 * 4.0 - 1.0 / 24.0);
    let want = boss_volume() - (39.0 * 29.0 * 9.0 + PI * 4.5 * 4.5 * 10.0 - rim);
    let got = vol(&made.body);
    assert!((got - want).abs() <= 1e-8 * want, "{got} vs {want}");
    assert_eq!(class(&made.body), Class::Solid);
}

/// A 30 x 20 x 10 block with every edge rounded by 2: twelve rounds and eight corner balls
/// about the core 26 x 16 x 6.
fn all_round() -> Brep {
    let block = with_cx(|cx| scx_make::block(&at([0.0; 3]), [30.0, 20.0, 10.0].map(mm), cx))
        .unwrap()
        .body;
    let ask = BlendAsk {
        edges: block.edges().map(scx_brep::Edge::id).collect(),
        size: Size::Radius(mm(2.0)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(&block, &[ask], cx)).unwrap().done.body
}

/// The core 26 x 16 x 6 grown by 2 (Steiner).
fn all_round_volume() -> f64 {
    let (a, b, c, r) = (26.0, 16.0, 6.0, 2.0);
    a * b * c
        + 2.0 * r * (a * b + b * c + c * a)
        + PI * r * r * (a + b + c)
        + 4.0 / 3.0 * PI * r * r * r
}

fn planes(b: &Brep) -> BTreeSet<FaceId> {
    b.faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .map(scx_brep::Face::id)
        .collect()
}

#[test]
fn every_round_of_a_block_deleted_gives_the_block_back() {
    // No plane keeps an edge of its own: each takes a new outer loop, its sides the meets of
    // the planes the rounds stood between, its corners their points of three.
    let b = all_round();
    assert!((vol(&b) - all_round_volume()).abs() <= 1e-8 * all_round_volume());
    let keep = planes(&b);
    assert_eq!(keep.len(), 6);
    let rounds: Vec<FaceId> = b
        .faces()
        .map(scx_brep::Face::id)
        .filter(|f| !keep.contains(f))
        .collect();
    assert_eq!(rounds.len(), 20);
    let made = with_cx(|cx| scx_local::delete_faces(&b, &rounds, cx)).unwrap();
    let got = vol(&made.body);
    assert!((got - 6000.0).abs() <= 1e-9 * 6000.0, "{got}");
    assert_eq!(
        [
            made.body.faces().len(),
            made.body.edges().len(),
            made.body.vertices().len()
        ],
        [6, 12, 8]
    );
    assert_eq!(class(&made.body), Class::Solid);
}

#[test]
fn a_block_rounded_all_round_shelled_past_its_rounds_drops_them() {
    // Inward by the radius or more, every round and ball collapses: the cavity is the sharp
    // block's offset, the shell the rounded body less it (the pin builds 3308.696 and
    // 4460.696).
    let b = all_round();
    for (t, inner, pin) in [
        (2.0, 26.0 * 16.0 * 6.0, 3308.696),
        (3.0, 24.0 * 14.0 * 4.0, 4460.696),
    ] {
        let made = with_cx(|cx| shell(&b, &[], mm(-t), Join::Extend, cx))
            .unwrap_or_else(|e| panic!("{t}: {e:?}"));
        let want = all_round_volume() - inner;
        let got = vol(&made.body);
        assert!((got - want).abs() <= 1e-8 * want, "{t}: {got} vs {want}");
        assert!((want - pin).abs() < 1e-3, "the pin's");
        assert_eq!(class(&made.body), Class::Solid);
    }
    // Open at the top, inward by 2: the cavity runs up through the top's flat, 26 x 16 x 8.
    let top = b
        .faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(p)
                if (p.frame().origin().z - 10.0).abs() < 1e-9)
        })
        .unwrap()
        .id();
    let made = with_cx(|cx| shell(&b, &[top], mm(-2.0), Join::Extend, cx)).unwrap();
    let want = all_round_volume() - 26.0 * 16.0 * 8.0;
    let got = vol(&made.body);
    assert!((got - want).abs() <= 1e-8 * want, "{got} vs {want}");
    assert_eq!(class(&made.body), Class::Solid);
}
