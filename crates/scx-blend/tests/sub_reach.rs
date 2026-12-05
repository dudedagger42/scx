// Written for solidcorex. Apache-2.0.
//! Row `BL59`: a blend whose remainder face is narrower than the reach (two chamfers meeting
//! just short of their fit, or a chamfer's rail just short of the edge across) drops the
//! sliver to the ridge the two planes beside it make. Closed forms: the body is the true
//! one plus the ridge's prism, of cross-section the triangle on the sliver's width `g`.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::float_cmp,
    missing_docs
)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, InsertError, Size};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn block(size: [f64; 3]) -> Brep {
    made::block(&Frame::WORLD, size.map(mm), &Document::default())
        .unwrap()
        .body
}

fn edge_at(body: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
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

fn chamfer(edges: &[EdgeId], d: f64) -> BlendAsk {
    BlendAsk {
        edges: edges.to_vec(),
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    }
}

fn round(edges: &[EdgeId], r: f64) -> BlendAsk {
    BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
}

fn run(body: &Brep, asks: &[BlendAsk]) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_blend::blend_with(body, asks, &BlendOptions::default(), &mut cx).map(|b| b.done.body)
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

/// Built, a sound solid of `faces` faces and volume `v` (to 1e-9), bit-equal on a repeat.
fn check(body: &Brep, asks: &[BlendAsk], v: f64, faces: usize) -> Brep {
    let b = run(body, asks).unwrap();
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(&b, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(&b, &mut cx, Contacts::Refused).unwrap();
    let got = vol(&b);
    assert!((got - v).abs() <= 1e-9, "volume {got} != {v}");
    assert_eq!(b.faces().len(), faces);
    let again = run(body, asks).unwrap();
    assert_eq!(
        scx_record::encode(&b).unwrap(),
        scx_record::encode(&again).unwrap()
    );
    b
}

fn wall() -> (Brep, [EdgeId; 2]) {
    let b = block([30.0, 2.0, 10.0]);
    let es = [
        edge_at(&b, [15.0, 0.0, 10.0]),
        edge_at(&b, [15.0, 2.0, 10.0]),
    ];
    (b, es)
}

/// Two equal chamfers meeting `2g` short of each other on a 2 mm wall: each top vertex on
/// the ridge, `(x, 1, 10 + g)`, and the volume the true one plus the ridge's prism
/// (`g²` per length), at a sliver well inside the reach and at the reach's half.
#[test]
fn equal_chamfers_short_of_their_fit_meet_at_the_ridge() {
    for g in [1e-6, 1e-5] {
        let (b, es) = wall();
        let d = 1.0 - g;
        let got = check(
            &b,
            &[chamfer(&es, d)],
            600.0 - 30.0 * d * d + 30.0 * g * g,
            7,
        );
        let mut tops: Vec<Point3> = got
            .vertices()
            .map(scx_brep::Vertex::point)
            .filter(|p| p.z > 9.5)
            .collect();
        tops.sort_by(|p, q| p.x.total_cmp(&q.x));
        assert_eq!(tops.len(), 2);
        for (p, x) in tops.iter().zip([0.0, 30.0]) {
            assert!(
                (*p - Point3::new(x, 1.0, 10.0 + g)).length() <= 1e-9,
                "{p:?} at g {g}"
            );
        }
    }
}

/// Unequal chamfers (0.6 and `1.4 - g`) on the wall: the ridge's prism is `g²/4` per length.
#[test]
fn unequal_chamfers_short_of_their_fit_meet_at_the_ridge() {
    let g = 1e-5;
    let (b, es) = wall();
    let (d1, d2) = (0.6, 1.4 - g);
    let asks = [chamfer(&[es[0]], d1), chamfer(&[es[1]], d2)];
    let want = 600.0 - 15.0 * (d1 * d1 + d2 * d2) + 7.5 * g * g;
    check(&b, &asks, want, 7);
}

/// One chamfer whose rail lands `g` short of the edge across (along the top, and down a
/// plate's side): the far edge rises onto the ridge, a prism of `g²/2` per length.
#[test]
fn a_chamfer_short_of_the_edge_across_meets_its_face_at_the_ridge() {
    let g = 1e-5;
    let (b, es) = wall();
    let d = 2.0 - g;
    check(
        &b,
        &[chamfer(&[es[0]], d)],
        600.0 - 15.0 * d * d + 15.0 * g * g,
        6,
    );
    let plate = block([30.0, 10.0, 1.0]);
    let e = edge_at(&plate, [15.0, 0.0, 1.0]);
    let d = 1.0 - g;
    check(
        &plate,
        &[chamfer(&[e], d)],
        300.0 - 15.0 * d * d + 15.0 * g * g,
        6,
    );
}

/// Two rounds `2g` short of each other at the reach: the rounds are tangent to the top, so
/// there is no ridge to drop to. The pin names no fit (their bands do not meet) and builds
/// them; the face between, narrower than the reach, is consumed, the vertices at its ends
/// recording the certified gap to the rails they join.
#[test]
fn rounds_at_the_reach_build_with_the_sliver_consumed() {
    let (b, es) = wall();
    let d = 1.0 - 1e-5;
    let q = 1.0 - core::f64::consts::FRAC_PI_4;
    check(&b, &[round(&es, d)], 600.0 - 60.0 * d * d * q, 7);
}
