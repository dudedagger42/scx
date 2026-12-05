// Written for solidcorex. Apache-2.0.
//! `split_vertex_fans` and `join_vertex_fans` (the pin's `vertex_fans`, its `wr665` fixture
//! of two blocks meeting at one corner) judged by closed forms:
//!
//! - the union of two unit blocks that share a corner holds one vertex in two fans; the
//!   split gives each block its own corner (8 vertices each, 3 edges at each corner), keeps
//!   the volume 2, and the body passes the manifold contract it failed before (the blocks
//!   still meet at the corner, each at its own copy of it);
//! - neither corner splits again, and the join puts the one vertex back;
//! - two blocks laid side by side as one body, each with its own copy of the corner, join
//!   at that corner;
//! - a block's corner is one fan and is left;
//! - the join refuses the same vertex twice, vertices apart, and a vertex not in the body.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::common;

use common::{doc, mm, rel, with_cx};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Contact, VertexId, compound};
use scx_check::Contacts;
use scx_local::{FanRefusal, LocalError, LocalRefusal, join_vertex_fans, split_vertex_fans};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};

fn cube(lo: f64) -> Brep {
    let at = Frame::new(
        Point3::new(lo, lo, lo),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    scx_make::block(&at, [mm(1.0); 3], &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// Two unit blocks meeting at the corner `(1, 1, 1)`, as one body of one vertex there.
fn corner_union() -> Brep {
    with_cx(|cx| boolean(&cube(0.0), &cube(1.0), BooleanOp::Union, cx))
        .unwrap()
        .body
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

fn at_corner(b: &Brep) -> Vec<VertexId> {
    b.vertices()
        .filter(|v| v.point().distance(Point3::new(1.0, 1.0, 1.0)) < 1e-12)
        .map(scx_brep::Vertex::id)
        .collect()
}

fn contract(b: &Brep, contacts: Contacts) -> bool {
    with_cx(|cx| scx_check::contract(b, cx, contacts)).is_ok()
}

#[test]
fn a_corner_two_blocks_share_splits_into_one_for_each() {
    let body = corner_union();
    assert_eq!(body.vertices().count(), 15);
    let [v] = at_corner(&body)[..] else {
        panic!("one vertex at the corner")
    };
    assert!(!contract(&body, Contacts::Manifold));

    let split = with_cx(|cx| split_vertex_fans(&body, v, cx)).unwrap();
    let out = &split.done.body;
    assert_eq!(split.made.len(), 1);
    assert_eq!(out.vertices().count(), 16);
    let corners = at_corner(out);
    assert_eq!(corners.len(), 2);
    for &c in &corners {
        assert_eq!(out.vertex(c).unwrap().edges().count(), 3);
    }
    assert!(rel(vol(out), 2.0) < 1e-12);
    assert!(contract(out, Contacts::Manifold));
    // The blocks still meet there, each at its own copy of the corner.
    let contacts = out.region_contacts();
    assert_eq!(contacts.len(), 1);
    assert_eq!(contacts[0].contact, Contact::Vertex);

    // Each corner is one fan now.
    for &c in &corners {
        let again = with_cx(|cx| split_vertex_fans(out, c, cx)).unwrap();
        assert!(again.made.is_empty());
        assert!(again.done.changes.vertices.created.is_empty());
    }

    // The join gives the one vertex back.
    let joined = with_cx(|cx| join_vertex_fans(out, v, split.made[0], cx)).unwrap();
    assert_eq!(joined.body.vertices().count(), 15);
    assert_eq!(at_corner(&joined.body), vec![v]);
    assert_eq!(joined.body.vertex(v).unwrap().edges().count(), 6);
    assert!(contract(&joined.body, Contacts::Radial));
    assert!(rel(vol(&joined.body), 2.0) < 1e-12);
}

#[test]
fn blocks_side_by_side_join_at_their_copies_of_the_corner() {
    let (body, _) = compound(&[&cube(0.0), &cube(1.0)], &doc()).unwrap();
    let [a, b] = at_corner(&body)[..] else {
        panic!("a corner for each block")
    };
    let joined = with_cx(|cx| join_vertex_fans(&body, a, b, cx)).unwrap();
    assert_eq!(joined.body.vertices().count(), 15);
    assert_eq!(joined.body.vertex(a).unwrap().edges().count(), 6);
    assert!(joined.body.vertex(b).is_none());
    let contacts = joined.body.region_contacts();
    assert_eq!(contacts.len(), 1);
    assert_eq!(contacts[0].contact, Contact::Vertex);
    assert!(contract(&joined.body, Contacts::Radial));
}

#[test]
fn a_block_corner_is_one_fan() {
    let body = cube(0.0);
    for v in body.vertices() {
        let split = with_cx(|cx| split_vertex_fans(&body, v.id(), cx)).unwrap();
        assert!(split.made.is_empty());
        assert_eq!(split.done.body.vertices().count(), 8);
    }
}

#[test]
fn the_join_refuses_what_it_cannot_take() {
    let body = cube(0.0);
    let refused = |r: Result<_, LocalError>| match r {
        Err(LocalError::Refused(LocalRefusal::Fans(why))) => why,
        other => panic!("{other:?}"),
    };
    let vs: Vec<VertexId> = body.vertices().map(scx_brep::Vertex::id).collect();
    assert_eq!(
        refused(with_cx(|cx| join_vertex_fans(&body, vs[0], vs[0], cx))),
        FanRefusal::SameVertex
    );
    assert_eq!(
        refused(with_cx(|cx| join_vertex_fans(&body, vs[0], vs[1], cx))),
        FanRefusal::Apart
    );
    // A vertex another body holds and this one does not.
    let split = with_cx(|cx| split_vertex_fans(&corner_union(), at_corner(&corner_union())[0], cx))
        .unwrap();
    let foreign = split.made[0];
    if body.vertex(foreign).is_none() {
        assert_eq!(
            refused(with_cx(|cx| join_vertex_fans(&body, vs[0], foreign, cx))),
            FanRefusal::NoVertex
        );
        match with_cx(|cx| split_vertex_fans(&body, foreign, cx)) {
            Err(LocalError::Refused(LocalRefusal::Fans(FanRefusal::NoVertex))) => {}
            other => panic!("{other:?}"),
        }
    }
}
