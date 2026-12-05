// Written for solidcorex. Apache-2.0.
//! `split_edge` and `make_edge_in_face` (the pin's `MakeVertexSplitEdge` and
//! `MakeEdgeInFace`), each judged by counts and closed-form areas:
//!
//! - a unit block's edge cut at its middle: one more vertex and edge, both faces' loops one
//!   use longer, the new vertex at the middle, the area 6 and the check passing;
//! - a parameter whose point is within the zone of the start: the start, nothing cut;
//! - the split's refusals;
//! - the 10 by 10 square sheet cut along its diagonal: two faces of area 50;
//! - a square sheet with a 2 by 2 hole, its corner joined to the hole's: one face, slit, the
//!   area 96;
//! - an edge whose curve does not end at its vertices is refused.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::common;

use common::{class, doc, mm, plain, rel, total_area, with_cx};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, EdgeShape, VertexId};
use scx_check::Class;
use scx_curve::{Curve, Line};
use scx_local::{
    EdgeEditRefusal, EdgeInFaceError, LocalError, LocalRefusal, SplitAt, make_edge_in_face,
    split_edge,
};
use scx_make::sheet;
use scx_num::extent1d::Extent1d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

fn block() -> Brep {
    scx_make::block(&plain(), [mm(1.0); 3], &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn square(c: &[[f64; 2]], holes: &[&[[f64; 2]]]) -> Brep {
    let ring = |c: &[[f64; 2]]| -> Vec<Segment> {
        let p = |i: usize| Point2::new(c[i % c.len()][0], c[i % c.len()][1]);
        (0..c.len())
            .map(|i| Segment::line(p(i), p(i + 1)))
            .collect()
    };
    let r = Region::new(
        ring(c),
        holes.iter().map(|h| ring(h)).collect(),
        doc().resolution(),
    )
    .unwrap();
    sheet(&[r], &plain(), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn vertex_at(b: &Brep, p: [f64; 3]) -> VertexId {
    let p = Point3::new(p[0], p[1], p[2]);
    b.vertices()
        .find(|v| v.point().distance(p) < 1e-12)
        .unwrap()
        .id()
}

fn segment(a: [f64; 3], b: [f64; 3]) -> (Curve, Extent1d) {
    let (a, b) = (Point3::new(a[0], a[1], a[2]), Point3::new(b[0], b[1], b[2]));
    let d: Vec3 = b - a;
    // The line's velocity is `b - a`: it runs from `a` to `b` over `[0, 1]`.
    (
        Curve::Line(Line::new(a, d).unwrap()),
        Extent1d::new(0.0, 1.0).unwrap(),
    )
}

#[test]
fn a_block_edge_cut_at_its_middle() {
    let b = block();
    let e = b.edges().next().unwrap();
    let EdgeShape::Curve { curve, interval } = &e.geometry().shape else {
        panic!("no curve")
    };
    let mid = curve.point(interval.mid());
    let split = with_cx(|cx| split_edge(&b, e.id(), interval.mid(), cx)).unwrap();
    let out = &split.done.body;
    let SplitAt::Made { vertex, edge } = split.at else {
        panic!("not cut")
    };
    assert_eq!(out.vertices().count(), 9);
    assert_eq!(out.edges().count(), 13);
    assert!(out.vertex(vertex).unwrap().point().distance(mid) < 1e-12);
    assert!(out.edge(edge).is_some());
    for f in e.fins() {
        assert_eq!(out.face(f.face).unwrap().uses().count(), 5);
    }
    assert!(rel(total_area(out), 6.0) < 1e-12);
    assert_eq!(class(out), Class::Solid);
}

#[test]
fn a_point_at_the_start_is_the_start() {
    let b = block();
    let e = b.edges().next().unwrap();
    let EdgeShape::Curve { interval, .. } = &e.geometry().shape else {
        panic!("no curve")
    };
    let t = interval.min() + 0.1 * b.resolution().zone().mm();
    let split = with_cx(|cx| split_edge(&b, e.id(), t, cx)).unwrap();
    assert_eq!(split.at, SplitAt::End(e.ends()[0]));
    assert_eq!(split.done.body.vertices().count(), 8);
}

#[test]
fn the_split_refuses_what_it_cannot_take() {
    let b = block();
    let e = b.edges().next().unwrap();
    let EdgeShape::Curve { interval, .. } = &e.geometry().shape else {
        panic!("no curve")
    };
    let refused = |t: f64| match with_cx(|cx| split_edge(&b, e.id(), t, cx)) {
        Err(LocalError::Refused(LocalRefusal::EdgeEdit(why))) => why,
        other => panic!("{other:?}"),
    };
    assert_eq!(refused(f64::NAN), EdgeEditRefusal::NotFinite);
    assert_eq!(refused(interval.max() + 1.0), EdgeEditRefusal::NotOnEdge);
}

#[test]
fn a_diagonal_splits_the_square_in_two() {
    let b = square(&[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]], &[]);
    let ends = [
        vertex_at(&b, [0.0, 0.0, 0.0]),
        vertex_at(&b, [10.0, 10.0, 0.0]),
    ];
    let f = b.faces().next().unwrap().id();
    let (c, span) = segment([0.0, 0.0, 0.0], [10.0, 10.0, 0.0]);
    let made = with_cx(|cx| make_edge_in_face(&b, f, ends, c, span, cx)).unwrap();
    assert_eq!(made.faces.len(), 2);
    for &g in &made.faces {
        assert!(rel(common::one_area(&made.done.body, g), 50.0) < 1e-12);
    }
    assert_eq!(made.done.body.edges().count(), 5);
}

#[test]
fn a_bridge_to_a_hole_slits_the_face() {
    let b = square(
        &[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]],
        &[&[[4.0, 4.0], [4.0, 6.0], [6.0, 6.0], [6.0, 4.0]]],
    );
    let ends = [
        vertex_at(&b, [0.0, 0.0, 0.0]),
        vertex_at(&b, [4.0, 4.0, 0.0]),
    ];
    let f = b.faces().next().unwrap().id();
    let (c, span) = segment([0.0, 0.0, 0.0], [4.0, 4.0, 0.0]);
    let made = with_cx(|cx| make_edge_in_face(&b, f, ends, c, span, cx)).unwrap();
    assert_eq!(made.faces.len(), 1);
    assert!(rel(total_area(&made.done.body), 96.0) < 1e-12);
    assert_eq!(made.done.body.edges().count(), 9);
}

#[test]
fn an_edge_not_ending_at_its_vertices_is_refused() {
    let b = square(&[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]], &[]);
    let ends = [
        vertex_at(&b, [0.0, 0.0, 0.0]),
        vertex_at(&b, [10.0, 0.0, 0.0]),
    ];
    let f = b.faces().next().unwrap().id();
    let (c, span) = segment([0.0, 0.0, 0.0], [10.0, 10.0, 0.0]);
    match with_cx(|cx| make_edge_in_face(&b, f, ends, c, span, cx)) {
        Err(EdgeInFaceError::Refused(EdgeEditRefusal::EndsApart)) => {}
        other => panic!("{other:?}"),
    }
}
