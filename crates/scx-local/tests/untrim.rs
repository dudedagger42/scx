// Written for solidcorex. Apache-2.0.
//! `untrim` (research 78 LO7; the pin's `O/untrim/tests.rs:42-178`) judged against closed
//! forms:
//!
//! - the untrimmed areas are the pin's 400 (a 20 x 20 square), 400 (a block's top, copied
//!   out) and 100 pi (a quarter cylinder r 10, 20 high), and the square less a round hole
//!   `400 - 16 pi` when the hole is kept;
//! - a kept hole keeps its edge ids and its uses (pcurves included); a removed hole's edges
//!   and vertices are gone;
//! - a NURBS face goes back to its natural domain;
//! - the rest of the body is as it was (the faces' records, the changes name the one face);
//! - the input is not touched; bad asks are typed refusals.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::common;

use core::f64::consts::PI;
use scx_brep::op::PlainCx;
use std::sync::Arc;

use common::{class, doc, mm, one_area, plain, rel, total_area, with_cx};
use scx_brep::{Brep, FaceId};
use scx_check::Class;
use scx_local::{Holes, LocalCause, LocalError, LocalRefusal, LoopId, Untrim, untrim};
use scx_make::{Bound, Span, extrude, face, sheet};
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Region, Segment};
use scx_surface::{Cylinder, Plane, Surface};

fn line(a: [f64; 2], b: [f64; 2]) -> Segment {
    Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
}

fn rect(a: [f64; 2], b: [f64; 2]) -> Vec<Segment> {
    let p = [a, [b[0], a[1]], b, [a[0], b[1]]];
    (0..4).map(|i| line(p[i], p[(i + 1) % 4])).collect()
}

fn circle(x: f64, y: f64, r: f64, sense: Sense) -> Segment {
    Segment::circle(Point2::new(x, y), r, sense)
}

fn region(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Region {
    Region::new(outer, holes, doc().resolution()).unwrap()
}

fn plane() -> Surface {
    Surface::Plane(Plane::new(plain()))
}

/// The pin's sheet: 20 x 20 with a round hole r 4.
fn square_with_hole() -> (Brep, FaceId) {
    let r = region(
        rect([0.0, 0.0], [20.0, 20.0]),
        vec![vec![circle(10.0, 10.0, 4.0, Sense::Reversed)]],
    );
    let m = face(&plane(), &Bound::Region(r), &mut PlainCx::new().cx(&doc())).unwrap();
    (m.body, m.faces)
}

/// A disc r 10 with the same hole: its natural box is the 20 x 20 square.
fn disc_with_hole() -> (Brep, FaceId) {
    let r = region(
        vec![circle(10.0, 10.0, 10.0, Sense::Forward)],
        vec![vec![circle(10.0, 10.0, 4.0, Sense::Reversed)]],
    );
    let m = face(&plane(), &Bound::Region(r), &mut PlainCx::new().cx(&doc())).unwrap();
    (m.body, m.faces)
}

fn counts(b: &Brep) -> (usize, usize, usize) {
    (b.faces().len(), b.edges().len(), b.vertices().len())
}

fn run(b: &Brep, f: FaceId, what: Untrim) -> Result<scx_local::Untrimmed, LocalError> {
    with_cx(|cx| untrim(b, f, what, cx))
}

fn hole(i: usize) -> LoopId {
    LoopId::new(i)
}

#[test]
fn a_sheets_holes_go_in_place() {
    let (b, f) = square_with_hole();
    assert_eq!(LoopId::holes_of(&b, f).unwrap(), vec![hole(1)]);
    let r = run(&b, f, Untrim::Holes(Holes::All)).unwrap();
    let sheet = &r.done.body;
    assert_eq!(class(sheet), Class::Sheet);
    assert!(rel(total_area(sheet), 400.0) < 1e-12);
    assert_eq!(
        counts(sheet),
        (1, 4, 4),
        "the hole's edge and vertex are gone"
    );
    assert_eq!(
        (r.removed.clone(), r.kept.clone(), r.copied_out),
        (vec![hole(1)], vec![], false)
    );
    // The outer loop is the same loop: the same edges.
    assert_eq!(
        sheet.face(f).unwrap().record().loops[0],
        b.face(f).unwrap().record().loops[0]
    );
    // The input is as it was.
    assert_eq!(counts(&b), (1, 5, 5));
    assert!(rel(total_area(&b), 400.0 - 16.0 * PI) < 1e-12);
}

#[test]
fn the_outer_boundary_goes_back_and_the_hole_is_kept_or_gone() {
    let (b, f) = disc_with_hole();
    let want_hole = 100.0 * PI - 16.0 * PI;
    assert!(rel(total_area(&b), want_hole) < 1e-12);

    let kept = run(
        &b,
        f,
        Untrim::Outer {
            holes: Holes::Kept(vec![hole(1)]),
        },
    )
    .unwrap();
    let sheet = &kept.done.body;
    assert_eq!(class(sheet), Class::Sheet);
    let want = 400.0 - 16.0 * PI;
    assert!(
        rel(total_area(sheet), want) < 1e-12,
        "{} vs {want}",
        total_area(sheet)
    );
    // 4 iso edges for the box and the hole's one: the hole kept with its edge id and its
    // use, pcurve included.
    assert_eq!(counts(sheet), (1, 5, 5));
    let (was, now) = (
        &b.face(f).unwrap().record().loops,
        &sheet.face(f).unwrap().record().loops,
    );
    assert_eq!(now.len(), 2);
    assert_eq!(now[1], was[1]);
    assert_eq!(kept.kept, vec![hole(1)]);
    // The old outer circle and its vertex are gone: the box's four edges are new.
    let old = was[0].uses[0].edge;
    assert!(sheet.edge(old).is_none());
    assert!(kept.done.changes.edges.removed.contains(&old));
    assert_eq!(kept.done.changes.edges.created.len(), 4);

    let gone = run(&b, f, Untrim::Outer { holes: Holes::All }).unwrap();
    assert!(rel(total_area(&gone.done.body), 400.0) < 1e-12);
    assert_eq!(counts(&gone.done.body), (1, 4, 4));
    assert_eq!(gone.removed, vec![hole(1)]);

    // The holes alone: the disc whole.
    let disc = run(&b, f, Untrim::Holes(Holes::All)).unwrap();
    assert!(rel(total_area(&disc.done.body), 100.0 * PI) < 1e-12);
    assert_eq!(counts(&disc.done.body), (1, 1, 1));
}

#[test]
fn a_solids_face_is_copied_out_as_a_sheet() {
    let r = region(
        rect([0.0, 0.0], [20.0, 20.0]),
        vec![vec![circle(10.0, 10.0, 4.0, Sense::Reversed)]],
    );
    let m = extrude(
        &r,
        &plain(),
        Span::new(mm(0.0), mm(10.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let (b, top) = (m.body, m.faces.end);
    assert_eq!(class(&b), Class::Solid);
    let want_top = 400.0 - 16.0 * PI;
    assert!(rel(one_area(&b, top), want_top) < 1e-12);

    let all = run(&b, top, Untrim::Holes(Holes::All)).unwrap();
    assert!(all.copied_out);
    assert_eq!(class(&all.done.body), Class::Sheet);
    assert!(rel(total_area(&all.done.body), 400.0) < 1e-12);
    assert_eq!(
        counts(&all.done.body),
        (1, 4, 4),
        "only the top's own edges are left"
    );

    let kept = run(
        &b,
        top,
        Untrim::Outer {
            holes: Holes::Kept(vec![hole(1)]),
        },
    )
    .unwrap();
    assert!(rel(total_area(&kept.done.body), want_top) < 1e-12);
    assert_eq!(counts(&kept.done.body), (1, 5, 5));
    let gone = run(&b, top, Untrim::Outer { holes: Holes::All }).unwrap();
    assert!(rel(total_area(&gone.done.body), 400.0) < 1e-12);
    // The solid is as it was.
    assert_eq!(class(&b), Class::Solid);
    assert_eq!(b.faces().len(), 2 + 4 + 1);
}

/// The quarter cylinder r 10, 20 high, with a window: its u runs along the arc.
fn quarter_with_window() -> (Brep, FaceId, f64) {
    let r = 10.0;
    let cyl = Surface::Cylinder(Cylinder::new(plain(), mm(r), Sense::Forward).unwrap());
    let arc = PI / 2.0 * r;
    let (u0, u1) = (arc * 0.3, arc * 0.6);
    let window = rect([u0, 5.0], [u1, 12.0]);
    let outer = rect([0.0, 0.0], [arc, 20.0]);
    let m = face(
        &cyl,
        &Bound::Region(region(outer, vec![window])),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    // The parameter is the pin's rational quarter arcs, proportional to the angle at the
    // quarters only: the window's area is r times its angle times its height, the angle read
    // off the surface's own points.
    let theta = |u: f64| {
        let p = cyl.point(Point2::new(u, 0.0));
        fmath::atan2(p.y, p.x)
    };
    (m.body, m.faces, r * (theta(u1) - theta(u0)) * 7.0)
}

#[test]
fn a_quarter_cylinder_is_whole_again() {
    let (b, f, window) = quarter_with_window();
    let (got, want) = (total_area(&b), 100.0 * PI - window);
    assert!(rel(got, want) < 1e-10, "{got} vs {want}");
    let r = run(&b, f, Untrim::Holes(Holes::All)).unwrap();
    assert_eq!(class(&r.done.body), Class::Sheet);
    assert!(rel(total_area(&r.done.body), 100.0 * PI) < 1e-10);
    assert_eq!(counts(&r.done.body), (1, 4, 4));
}

#[test]
fn an_l_goes_back_to_the_box_of_its_loop() {
    let r = 10.0;
    let cyl = Surface::Cylinder(Cylinder::new(plain(), mm(r), Sense::Forward).unwrap());
    let arc = PI / 2.0 * r;
    let (um, vm) = (arc / 2.0, 10.0);
    let l = vec![
        line([0.0, 0.0], [arc, 0.0]),
        line([arc, 0.0], [arc, vm]),
        line([arc, vm], [um, vm]),
        line([um, vm], [um, 20.0]),
        line([um, 20.0], [0.0, 20.0]),
        line([0.0, 20.0], [0.0, 0.0]),
    ];
    let m = face(
        &cyl,
        &Bound::Region(region(l, vec![])),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert!(rel(total_area(&m.body), 100.0 * PI * 0.75) < 1e-10);
    let r = run(&m.body, m.faces, Untrim::Outer { holes: Holes::All }).unwrap();
    assert!(rel(total_area(&r.done.body), 100.0 * PI) < 1e-10);
    assert_eq!(counts(&r.done.body), (1, 4, 4));
}

/// A flat NURBS patch, 20 x 20, bilinear.
fn flat_patch() -> Surface {
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = Net::new(
        2,
        2,
        vec![
            [0.0, 0.0, 0.0],
            [0.0, 20.0, 0.0],
            [20.0, 0.0, 0.0],
            [20.0, 20.0, 0.0],
        ],
    )
    .unwrap();
    Surface::Nurbs(Arc::new(NurbsSurface::new(k(), k(), net, None).unwrap()))
}

#[test]
fn a_nurbs_face_goes_back_to_its_natural_domain() {
    let s = flat_patch();
    let r = region(
        rect([0.1, 0.1], [0.9, 0.9]),
        vec![rect([0.4, 0.4], [0.6, 0.6])],
    );
    let m = face(&s, &Bound::Region(r), &mut PlainCx::new().cx(&doc())).unwrap();
    let (b, f) = (m.body, m.faces);
    assert!(rel(total_area(&b), 400.0 * (0.64 - 0.04)) < 1e-12);

    let kept = run(
        &b,
        f,
        Untrim::Outer {
            holes: Holes::Kept(vec![hole(1)]),
        },
    )
    .unwrap();
    assert_eq!(class(&kept.done.body), Class::Sheet);
    assert!(rel(total_area(&kept.done.body), 400.0 * 0.96) < 1e-12);
    assert_eq!(counts(&kept.done.body), (1, 8, 8));
    assert_eq!(
        kept.done.body.face(f).unwrap().record().loops[1],
        b.face(f).unwrap().record().loops[1],
        "the hole keeps its edges and pcurves"
    );
    let gone = run(&b, f, Untrim::Outer { holes: Holes::All }).unwrap();
    assert!(rel(total_area(&gone.done.body), 400.0) < 1e-12);
    assert_eq!(counts(&gone.done.body), (1, 4, 4));
}

#[test]
fn the_rest_of_the_body_is_as_it_was() {
    let with_hole = region(
        rect([0.0, 0.0], [20.0, 20.0]),
        vec![vec![circle(10.0, 10.0, 4.0, Sense::Reversed)]],
    );
    let other = region(rect([30.0, 0.0], [40.0, 10.0]), vec![]);
    let m = sheet(
        &[with_hole, other],
        &plain(),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let (b, f, g) = (m.body, m.faces.faces[0], m.faces.faces[1]);
    let r = run(&b, f, Untrim::Holes(Holes::All)).unwrap();
    let after = &r.done.body;
    assert_eq!(after.face(g).unwrap().record(), b.face(g).unwrap().record());
    assert_eq!(r.done.changes.faces.replaced.len(), 1);
    assert_eq!(r.done.changes.faces.replaced[0].0, f);
    assert!(r.done.changes.faces.created.is_empty() && r.done.changes.faces.removed.is_empty());
    assert!(rel(total_area(after), 500.0) < 1e-12);
    assert_eq!(counts(after), (2, 8, 8));
}

#[test]
fn bad_asks_are_refused() {
    let (b, f) = square_with_hole();
    let refused = |what| run(&b, f, what).unwrap_err();
    let hole1 = Holes::Kept(vec![hole(1)]);
    // Nothing to do: the one hole kept, and no outer boundary asked for.
    assert_eq!(
        refused(Untrim::Holes(hole1.clone())),
        LocalError::Refused(LocalRefusal::NothingToUntrim(f))
    );
    // The outer loop, and a loop past the last, are no holes.
    for bad in [0, 2] {
        assert_eq!(
            refused(Untrim::Outer {
                holes: Holes::Kept(vec![hole(bad)])
            }),
            LocalError::Refused(LocalRefusal::NotAHole {
                face: f,
                hole: hole(bad)
            })
        );
    }
    let nine = FaceId::from_raw(9);
    assert_eq!(
        run(&b, nine, Untrim::Holes(Holes::All)).unwrap_err(),
        LocalError::Refused(LocalRefusal::NoFace(nine))
    );
    // A face with no hole has none to take away.
    let m = face(
        &plane(),
        &Bound::Region(region(rect([0.0, 0.0], [1.0, 1.0]), vec![])),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert_eq!(
        run(&m.body, m.faces, Untrim::Holes(Holes::All)).unwrap_err(),
        LocalError::Refused(LocalRefusal::NothingToUntrim(m.faces))
    );
    // Whole, it may still be asked for its outer boundary: the same box.
    let again = run(&m.body, m.faces, Untrim::Outer { holes: Holes::All }).unwrap();
    assert!(rel(total_area(&again.done.body), 1.0) < 1e-12);
}

#[test]
fn a_sheet_face_whose_boundary_is_shared_is_not_torn() {
    let m = scx_make::block(
        &plain(),
        [mm(10.0), mm(10.0), mm(10.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let open = with_cx(|cx| scx_local::remove_faces(&m.body, &[m.faces.top], cx))
        .unwrap()
        .done
        .body;
    let e = run(&open, m.faces.bottom, Untrim::Outer { holes: Holes::All }).unwrap_err();
    assert!(
        matches!(e, LocalError::Unsupported(LocalCause::SharedBoundary { face, .. }) if face == m.faces.bottom),
        "{e:?}"
    );
}
