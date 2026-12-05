// Written for solidcorex. Apache-2.0.
//! A round's face meets the faces it rounds tangentially (the pin's `tangent_edge` tests
//! `a_round_meets_its_faces_smoothly` and `a_procedural_round_is_smooth`): a block with one
//! edge rounded by a conic section (a procedural blend face; a circular round of two planes is
//! a cylinder), the round's two rails proved tangent within a micro-radian by
//! `scx_bodyq::tangent_all_along`, which reads the blend face's normal at its pcurves on its
//! placed net, its two ends and the block's other edges square; `scx_bodyq::continuity` proves
//! the rails G1 and refutes G2 there (the conic's ends bend, the planes do not).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_blend::{BlendAsk, Size, blend};
use scx_bodyq::{ContinuityTolerances, Limit, Order, Tangency, continuity, tangent_all_along};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::Surface;
use scx_surface::blend::{Rho, Section};
use scx_testkit::bodies::made;

fn tangency(body: &Brep, e: EdgeId, angle: f64) -> Tangency {
    let mut budget = Budget::new(20_000);
    tangent_all_along(body, e, angle, &mut budget, &Stop::new()).unwrap()
}

/// The edge whose curve passes nearest `q` at its middle.
fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}");
    best.1.unwrap()
}

#[test]
fn a_round_meets_its_faces_smoothly_and_its_ends_square() {
    let doc = Document::default();
    let mm = Length::from_mm;
    let block = made::block(&Frame::WORLD, [mm(10.0), mm(6.0), mm(4.0)], &doc)
        .unwrap()
        .body;
    let edge = edge_at(&block, Point3::new(5.0, 0.0, 4.0));
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Radius(mm(1.0)),
        section: Section::Conic(Rho::new(0.5).unwrap()),
    };
    let got = blend(&block, &[ask], &mut cx).unwrap();
    let body = got.done.body;
    let round = body.face(got.made[0].face()).unwrap();
    assert!(matches!(round.surface(), Surface::Procedural(_)));
    let mut rails = 0;
    for e in body.edges() {
        let on_round = e.fins().any(|f| f.face == round.id());
        let t = tangency(&body, e.id(), 1e-6);
        if on_round && matches!(t, Tangency::Tangent { .. }) {
            let Tangency::Tangent { bound } = t else {
                unreachable!()
            };
            assert!(bound < 1e-6, "{bound}");
            rails += 1;
            continue;
        }
        // every other edge, the round's ends among them, is square
        match tangency(&body, e.id(), FRAC_PI_2 - 1e-9) {
            Tangency::NotTangent { angle, .. } => {
                assert!(angle.lo <= FRAC_PI_2 + 1e-9 && angle.hi >= FRAC_PI_2 - 1e-9);
            }
            other => panic!("{}: {other:?}", e.id()),
        }
        assert!(matches!(
            tangency(&body, e.id(), (FRAC_PI_2 + 1e-9).min(PI - 1e-15)),
            Tangency::Tangent { .. }
        ));
    }
    assert_eq!(rails, 2);
    // a conic's ends bend, the planes do not: G1 along the rails, G2 refuted there
    let tol = ContinuityTolerances {
        gap: mm(1e-6),
        angle: 1e-6,
        curvature: 1e-6,
        curvature_rate: 1e-6,
        curvature_accel: 1e-6,
    };
    let mut g1 = 0;
    for e in body.edges() {
        if !e.fins().any(|f| f.face == round.id()) {
            continue;
        }
        let mut budget = Budget::new(100_000);
        let c = continuity(&body, e.id(), &tol, &mut budget, &Stop::new()).unwrap();
        if c.proved == Some(Order::G1) {
            assert!(
                matches!(
                    c.limit,
                    Some(Limit::Refuted {
                        order: Order::G2,
                        ..
                    })
                ),
                "{c:?}"
            );
            g1 += 1;
        } else {
            assert_eq!(c.proved, Some(Order::G0), "{c:?}");
        }
    }
    assert_eq!(g1, 2);
}
