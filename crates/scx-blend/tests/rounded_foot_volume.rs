// Written for solidcorex. Apache-2.0.
//! The volume of a box whose rounded vertical edge has its foot rounded on, at 1e-12: the
//! foot's round runs along the corner's cylinder on a blend net that ends where the straight
//! rounds go on, and the inner integrals at that end read the net's last span. The rounding of
//! its short spans' partials is read there too, so the last attempt passes (it stopped on its
//! step control when the end read no span). The pin answers 2059.895801537053 at 1e-9 and
//! at 1e-12.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

/// The pin's volume of the body, at 1e-9 and at 1e-12 alike.
const PIN: f64 = 2059.895801537053;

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

fn round(b: &Brep, edges: Vec<EdgeId>, r: f64) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    blend(b, &[ask], &mut cx).unwrap().done.body
}

/// A 20 x 20 x 6 box, its vertical edge at (20, 20) rounded R8, then the bottom chain along
/// that corner (the two straight edges and the round's foot) rounded R5.9.
fn body() -> Brep {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let size = [20.0, 20.0, 6.0].map(Length::from_mm);
    let b = made::block(&frame, size, &Document::default())
        .unwrap()
        .body;
    let one = round(&b, vec![edge_at(&b, [20.0, 20.0, 3.0])], 8.0);
    let c = 12.0 + 8.0 / 2f64.sqrt();
    let chain = vec![
        edge_at(&one, [20.0, 6.0, 0.0]),
        edge_at(&one, [c, c, 0.0]),
        edge_at(&one, [6.0, 20.0, 0.0]),
    ];
    round(&one, chain, 5.9)
}

#[test]
fn a_rounded_foot_of_a_rounded_corner_has_its_volume_at_1e_12() {
    let b = body();
    for acc in [1e-9, 1e-12] {
        let got = volume(
            &b,
            RelAccuracy::new(acc).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert!(
            (got.value - PIN).abs() <= got.error,
            "{acc}: {got:?} against the pin's {PIN}"
        );
    }
}
