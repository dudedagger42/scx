// Written for solidcorex. Apache-2.0.
//! A round ending at a straight seam's end (the pin's `fillet_geom/p5.rs`
//! `calc_edge_on_tangent_seam`, row `PT11h`, built for NURBS seams on the drafted peg).
//!
//! The part: a bar `0 <= x <= 40`, `0 <= y <= 16`, `0 <= z <= 10` with a half-cylinder boss
//! `R = 8` about `(40, 8)`, `x <= 40`, standing on its top to `z = 20`: the undrafted form of
//! the pin's drafted peg (`report-drafted-peg-front-round-r2`). The boss touches the bar's
//! front `y = 0` along the line `x = 40, y = 0`; its seam with the side `x = 40` runs up from
//! `V = (40, 0, 10)`, a line. A round of `d` on the bar's front top edge runs to the boss: its
//! rail on the top `y = d` meets the boss at `x = 40 - sqrt(16 d - d^2)`, so the round never
//! reaches past the seam's end and the seam is not continued (the drafted peg's cone seam is,
//! by `scx_blend::insert::Insert::continued`).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn q(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn extrude(segs: Vec<Segment>, z0: f64, z1: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(z0), mm(z1)), &doc)
        .unwrap()
        .body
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

/// The bar with the half-cylinder boss on its top.
fn bossed_bar() -> Brep {
    let c = [q(0.0, 0.0), q(40.0, 0.0), q(40.0, 16.0), q(0.0, 16.0)];
    let bar = extrude(
        (0..4)
            .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
            .collect(),
        0.0,
        10.0,
    );
    let boss = extrude(
        vec![
            Segment::line(q(40.0, 0.0), q(40.0, 16.0)),
            Segment::arc(q(40.0, 8.0), q(40.0, 16.0), q(40.0, 0.0), Sense::Forward),
        ],
        10.0,
        20.0,
    );
    with_cx(|cx| boolean(&bar, &boss, BooleanOp::Union, cx).unwrap().body)
}

/// The edge whose curve passes nearest `at` at its middle.
fn edge_at(body: &Brep, at: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - at).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {at:?}");
    best.1.unwrap()
}

#[test]
fn a_round_on_the_undrafted_peg_s_front_runs_to_the_boss() {
    let body = bossed_bar();
    let front = edge_at(&body, Point3::new(20.0, 0.0, 10.0));
    let before = vol(&body);
    for d in [1.0_f64, 2.0, 3.0] {
        let ask = BlendAsk {
            edges: vec![front],
            size: Size::Radius(mm(d)),
            section: Section::Circle,
        };
        let got = with_cx(|cx| blend(&body, &[ask], cx))
            .unwrap_or_else(|e| panic!("{d}: {e:?}"))
            .done
            .body;
        let full = with_cx(|cx| scx_check::check(&got, cx, Scope::Full).unwrap());
        assert_eq!(full.class, Class::Solid, "{d}");
        assert!(full.list.is_empty(), "{d}: {:?}", full.list);
        // the round takes less than the full quarter-circle complement along the bar's 40
        // and more than that complement up to where its top rail meets the boss
        let taken = before - vol(&got);
        let cut = d * d * (1.0 - std::f64::consts::FRAC_PI_4);
        let short = 40.0 - (16.0 * d - d * d).sqrt();
        assert!(
            short * cut < taken && taken < 40.0 * cut,
            "{d}: {taken} not in ({}, {})",
            short * cut,
            40.0 * cut
        );
    }
}
