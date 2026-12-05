// Written for solidcorex. Apache-2.0.
//! [`Outcome`] (research 90 N4b) read the same way across families: a maker's [`Made`], a
//! Boolean's [`Done`], a split's [`Sides`], a removal's [`Removal`] and a feature's
//! [`Featured`], each through `&dyn Outcome` and through a generic `impl Outcome`:
//!
//! - `body()` is the result's body, `into_body()` gives up that same body;
//! - a result that holds its changes lends them (no copy);
//! - a made body's changes are every live entity, created with no origin.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::common;

use std::borrow::Cow;

use common::{doc, mm, plain, with_cx};
use scx_boolean::{BooleanOp, Tool, boolean, split};
use scx_brep::op::{Done, Outcome, PlainCx};
use scx_brep::{Brep, Changes, Origin};
use scx_check::{Contacts, Featured, contract};
use scx_local::remove_faces;
use scx_make::{BlockFaces, Made, block};
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};

fn at(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(
        Point3::new(x, y, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn cube() -> Made<BlockFaces> {
    block(&plain(), [mm(10.0); 3], &mut PlainCx::new().cx(&doc())).unwrap()
}

/// What a caller holding any result reads: the counts of the body and of what changed.
fn read(o: &dyn Outcome) -> (usize, usize) {
    (o.body().faces().len(), o.changes().faces.created.len())
}

/// A caller that keeps only the body.
fn keep(o: impl Outcome) -> Brep {
    o.into_body()
}

/// Whether `o` lends `held` rather than a copy.
fn lends(o: &dyn Outcome, held: &Changes) -> bool {
    matches!(o.changes(), Cow::Borrowed(c) if core::ptr::eq(c, held))
}

#[test]
fn a_made_body_is_all_new() {
    let made = cube();
    let changes = made.changes();
    assert!(matches!(changes, Cow::Owned(_)), "nothing held to lend");
    assert_eq!(*changes, Changes::made(&made.body));
    assert_eq!(changes.faces.created.len(), 6);
    assert_eq!(changes.edges.created.len(), 12);
    assert_eq!(changes.vertices.created.len(), 8);
    assert!(
        changes
            .faces
            .created
            .iter()
            .all(|(_, o)| o.as_slice() == [Origin::Free])
    );
    assert!(changes.faces.replaced.is_empty() && changes.faces.split.is_empty());
    assert_eq!(read(&made), (6, 6));
    let faces = made.body.faces().len();
    assert_eq!(keep(made).faces().len(), faces);
}

#[test]
fn every_family_reads_through_one_adapter() {
    let made = cube();
    let base = &made.body;
    let other = block(
        &at(5.0, 5.0, 5.0),
        [mm(10.0); 3],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;

    let union: Done<_> = with_cx(|cx| boolean(base, &other, BooleanOp::Union, cx)).unwrap();
    let plane = Surface::Plane(Plane::new(at(0.0, 0.0, 4.0)));
    let sides = with_cx(|cx| split(base, &Tool::Surface(&plane), cx)).unwrap();
    let removal = with_cx(|cx| remove_faces(base, &[made.faces.top], cx)).unwrap();
    let proved = with_cx(|cx| contract(&union.body, cx, Contacts::Manifold)).unwrap();
    let featured = Featured::new(proved, union.changes.clone(), union.report.clone());

    let all: [&dyn Outcome; 5] = [&made, &union, &sides, &removal, &featured];
    let bodies = [
        &made.body,
        &union.body,
        &sides.done.body,
        &removal.done.body,
        featured.body.body(),
    ];
    for (o, b) in all.iter().zip(bodies) {
        assert!(core::ptr::eq(o.body(), b), "body() is the result's body");
    }
    // The results that hold their changes lend them.
    assert!(lends(&union, &union.changes));
    assert!(lends(&sides, &sides.done.changes));
    assert!(lends(&removal, &removal.done.changes));
    assert!(lends(&featured, &featured.changes));

    let reads = all.map(read);
    assert_eq!(reads[0], (6, 6));
    assert_eq!(reads[1].0, union.body.faces().len());
    assert_eq!(reads[3].0, 5, "the box less its top");
    assert_eq!(
        reads[4], reads[1],
        "the feature reads as the Boolean it proved"
    );
    assert!(
        sides.body().faces().len() > base.faces().len(),
        "the split cuts faces"
    );

    // Given up through a generic caller: the same bodies.
    let faces = [
        removal.done.body.faces().len(),
        featured.body.body().faces().len(),
    ];
    assert_eq!(keep(removal).faces().len(), faces[0]);
    assert_eq!(keep(featured).faces().len(), faces[1]);
    assert_eq!(keep(sides).faces().len(), reads[2].0);
    assert_eq!(keep(union).faces().len(), reads[1].0);
}
