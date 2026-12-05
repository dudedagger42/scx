// Written for solidcorex. Apache-2.0.
//! A corner of one body on a curved NURBS edge of the other, inside the edge (research 88
//! `N1a`): placed through the edge's foot where the edge lies in the plane of a face at the
//! corner, and where none does too (PF694).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry, not code under test.
#![allow(clippy::disallowed_methods)]

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_make::{Span, extrude};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

const fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn prism(outer: Vec<Segment>, frame: &Frame, lo: f64, hi: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(outer, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(lo), Length::from_mm(hi));
    extrude(&region, frame, span, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// A slab over `z` in `[0, 1]` whose far side is a cubic through `(2, 2.75)` at its middle: a
/// `4 x 2` rectangle and the cap between the cubic and its chord, of area 2.1.
fn slab() -> Brep {
    prism(
        vec![
            Segment::line(p(0.0, 0.0), p(4.0, 0.0)),
            Segment::line(p(4.0, 0.0), p(4.0, 2.0)),
            Segment::cubic(p(4.0, 2.0), p(3.0, 3.0), p(1.0, 3.0), p(0.0, 2.0)),
            Segment::line(p(0.0, 2.0), p(0.0, 0.0)),
        ],
        &Frame::WORLD,
        0.0,
        1.0,
    )
}

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Result<Brep, BooleanError> {
    let doc = Document::default();
    let body = boolean(a, b, op, &mut PlainCx::new().cx(&doc))?.body;
    scx_check::contract(&body, &mut PlainCx::new().cx(&doc), Contacts::Radial).unwrap();
    Ok(body)
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        scx_mass::RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// A wedge standing on the slab's top, its corner at the middle of the cubic rim: one solid
/// of the two volumes, in both orders.
#[test]
fn a_corner_on_a_spline_rim_in_its_own_plane_joins() {
    let wedge = prism(
        vec![
            Segment::line(p(2.0, 2.75), p(1.0, 1.0)),
            Segment::line(p(1.0, 1.0), p(3.0, 1.0)),
            Segment::line(p(3.0, 1.0), p(2.0, 2.75)),
        ],
        &Frame::WORLD,
        1.0,
        2.0,
    );
    let slab = slab();
    for (a, b) in [(&slab, &wedge), (&wedge, &slab)] {
        let body = run(a, b, BooleanOp::Union).unwrap();
        assert_eq!(body.regions().count(), 2, "one solid and the outside");
        let v = volume(&body);
        assert!((v - (10.1 + 1.75)).abs() <= 1e-9, "{v}");
    }
}

/// The same corner on a wedge tilted about the rim's tangent: no face at it lies in the
/// rim's plane, and it is placed through the edge's foot all the same, as the pin's
/// `drop_point` places it (PF694). The wedge meets the slab at that corner alone: the union is
/// the two solids joined at a point, of the sum of their volumes, each difference is its first
/// operand, and the two have nothing in common.
#[test]
fn a_corner_on_a_spline_rim_out_of_its_plane_meets_it_there() {
    let tilted = Frame::new(
        Point3::new(2.0, 2.75, 1.0),
        Vec3::new(0.0, 0.6, 0.8),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let wedge = prism(
        vec![
            Segment::line(p(0.0, 0.0), p(-1.0, -1.75)),
            Segment::line(p(-1.0, -1.75), p(1.0, -1.75)),
            Segment::line(p(1.0, -1.75), p(0.0, 0.0)),
        ],
        &tilted,
        0.0,
        1.0,
    );
    let slab = slab();
    for (a, b, va) in [(&slab, &wedge, 10.1), (&wedge, &slab, 1.75)] {
        let union = run(a, b, BooleanOp::Union).unwrap();
        assert_eq!(union.regions().count(), 3, "two solids and the outside");
        let v = volume(&union);
        assert!((v - (10.1 + 1.75)).abs() <= 1e-9, "{v}");
        let v = volume(&run(a, b, BooleanOp::Subtract).unwrap());
        assert!((v - va).abs() <= 1e-9, "{v} want {va}");
        let doc = Document::default();
        let common = boolean(a, b, BooleanOp::Intersect, &mut PlainCx::new().cx(&doc)).unwrap();
        assert!(common.body.faces().next().is_none());
    }
}
