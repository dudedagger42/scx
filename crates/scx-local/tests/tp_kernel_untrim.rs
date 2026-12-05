// Written for solidcorex. Apache-2.0.
//! The pin's kernel `surface_untrim` cases (TP-kernel-b, 81 §42), judged against closed forms.
//! Faces are made by `scx_make`, cut by `scx_boolean::split_faces` where the pin cut them by
//! a trim, and untrimmed; each area is a closed form (a slanted cut of a cylinder or cone is
//! an integral of the generator's length), never a number read from the pin.
//!
//! - the plate with three holes: all of them away, or one of them, the others kept;
//! - a cylinder face and a cone face, each cut by a slanted plane, restored to their own span.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::common;

use core::f64::consts::{FRAC_PI_2, PI};
use scx_brep::op::PlainCx;

use common::{class, doc, mm, one_area, plain, rel, total_area, with_cx};
use scx_boolean::{Tool, split_faces};
use scx_brep::{Brep, FaceId};
use scx_check::Class;
use scx_local::{Holes, LoopId, Untrim, remove_faces, untrim};
use scx_make::{Bound, Span, extrude, face};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::{Cone, Cylinder, Plane, Surface};

fn circle(x: f64, y: f64, r: f64) -> Vec<Segment> {
    vec![Segment::circle(Point2::new(x, y), r, Sense::Reversed)]
}

/// A 40 x 20 plate, 2 thick, with three holes of radius 2 at x = 10, 20, 30 on y = 10.
fn plate() -> (Brep, FaceId) {
    let corners = [[0.0, 0.0], [40.0, 0.0], [40.0, 20.0], [0.0, 20.0]];
    let outer = (0..4)
        .map(|i| {
            let (a, b) = (corners[i], corners[(i + 1) % 4]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let holes = [10.0, 20.0, 30.0]
        .iter()
        .map(|&x| circle(x, 10.0, 2.0))
        .collect();
    let r = Region::new(outer, holes, doc().resolution()).unwrap();
    let m = extrude(
        &r,
        &plain(),
        Span::new(mm(0.0), mm(2.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    (m.body, m.faces.end)
}

fn holes_left(b: &Brep, f: FaceId) -> usize {
    b.face(f).unwrap().record().loops.len() - 1
}

fn run(b: &Brep, f: FaceId, what: Untrim) -> scx_local::Untrimmed {
    with_cx(|cx| untrim(b, f, what, cx)).unwrap()
}

/// The closed form: the top is 40 x 20 less three discs of radius 2. All the holes away is the
/// whole rectangle; any one away leaves 800 - 2 * 4 pi with two holes in; the plate, a solid,
/// is not touched and the face comes out as a sheet.
#[test]
fn a_plate_top_loses_all_its_holes_or_one_of_three() {
    let (b, top) = plate();
    let ids = LoopId::holes_of(&b, top).unwrap();
    assert_eq!(ids.len(), 3);
    assert!(rel(one_area(&b, top), 800.0 - 12.0 * PI) < 1e-12);

    let all = run(&b, top, Untrim::Holes(Holes::All));
    assert!(all.copied_out);
    assert_eq!(class(&all.done.body), Class::Sheet);
    assert_eq!(all.done.body.faces().len(), 1);
    assert_eq!(holes_left(&all.done.body, top), 0);
    assert!(rel(total_area(&all.done.body), 800.0) < 1e-12);
    assert_eq!(all.removed, ids);

    // Each hole in turn is the one that goes: the other two are the sheet's loops 1 and 2.
    for gone in &ids {
        let keep: Vec<LoopId> = ids.iter().copied().filter(|h| h != gone).collect();
        let one = run(&b, top, Untrim::Holes(Holes::Kept(keep.clone())));
        assert_eq!(one.removed, vec![*gone]);
        assert_eq!(one.kept, keep);
        assert_eq!(holes_left(&one.done.body, top), 2);
        let want = 800.0 - 2.0 * 4.0 * PI;
        assert!(rel(total_area(&one.done.body), want) < 1e-12);
        // The kept holes keep their edges and uses.
        for (now, was) in keep.iter().enumerate() {
            assert_eq!(
                one.done.body.face(top).unwrap().record().loops[now + 1],
                b.face(top).unwrap().record().loops[was.index()]
            );
        }
    }
    // The plate is as it was.
    assert_eq!(class(&b), Class::Solid);
    assert_eq!(holes_left(&b, top), 3);
    assert_eq!(b.faces().len(), 2 + 4 + 3);
}

/// Cuts `body`'s only face by the plane through `at` with normal `n`, drops the piece whose
/// area is not `keep_area`, and returns the sheet with the one piece.
fn keep_piece(body: &Brep, f: FaceId, at: [f64; 3], n: [f64; 3], keep_area: f64) -> (Brep, FaceId) {
    let n = Vec3::new(n[0], n[1], n[2]);
    let frame = Frame::new(
        Point3::new(at[0], at[1], at[2]),
        n,
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let tool = Surface::Plane(Plane::new(frame));
    let done = with_cx(|cx| split_faces(body, &[f], &[Tool::Surface(&tool)], cx)).unwrap();
    let pieces = done.changes.faces.split_of(f).unwrap().pieces.clone();
    assert_eq!(pieces.len(), 2);
    let (mut keep, mut other) = (None, None);
    for p in pieces {
        if rel(one_area(&done.body, p), keep_area) < 1e-6 {
            keep = Some(p);
        } else {
            other = Some(p);
        }
    }
    let (keep, other) = (keep.unwrap(), other.unwrap());
    let sheet = with_cx(|cx| remove_faces(&done.body, &[other], cx)).unwrap();
    (sheet.done.body, keep)
}

/// A half cylinder sheet, radius 10, angles 0 to pi, 20 high, cut by the slanted plane
/// z = 15 - y / 2: the cut runs 15 down to 10 and back, the part below it has area
/// the integral of (15 - 5 sin t) 10 dt = 150 pi - 100. Restored it fills its own span, angles
/// 0 to pi and heights 0 to 15, 150 pi, on the same cylinder.
#[test]
fn a_cylinder_face_cut_aslant_is_restored_to_its_span() {
    let r = 10.0;
    let cyl = Surface::Cylinder(Cylinder::new(plain(), mm(r), Sense::Forward).unwrap());
    let bound = Bound::Box(Extent2d::from_bounds(0.0, 0.0, PI * r, 20.0).unwrap());
    let m = face(&cyl, &bound, &mut PlainCx::new().cx(&doc())).unwrap();
    assert!(rel(total_area(&m.body), 200.0 * PI) < 1e-12);
    let (cut, f) = keep_piece(
        &m.body,
        m.faces,
        [0.0, 0.0, 15.0],
        [0.0, 0.5, 1.0],
        150.0 * PI - 100.0,
    );
    assert!(rel(total_area(&cut), 150.0 * PI - 100.0) < 1e-9);

    let back = run(&cut, f, Untrim::Outer { holes: Holes::All });
    assert_eq!(class(&back.done.body), Class::Sheet);
    assert_eq!(back.done.body.faces().len(), 1);
    assert!(rel(total_area(&back.done.body), 150.0 * PI) < 1e-9);
    assert!(matches!(
        back.done.body.face(f).unwrap().surface(),
        Surface::Cylinder(c) if (c.radius().mm() - r).abs() < 1e-12
    ));
}

/// A quarter of the cone narrowing from radius 5 at z = 0 to 10 at z = -10 (so the radius is
/// 5 - z / 2), cut by the plane z = -8 + y / 2. The cut runs from z = -8 on the quarter's
/// first edge to z = -4.4 on its last (where 5 - z / 2 = 2 (z + 8)), so the part below it spans
/// z -10 to -4.4 over the whole quarter. Restored: a quarter turn times the slant factor
/// sqrt(1 + 1/4) times the integral of the radius over that range.
#[test]
fn a_cone_face_cut_aslant_is_restored_to_its_span() {
    let cone =
        Surface::Cone(Cone::new(plain(), mm(5.0), -fmath::atan(0.5), Sense::Forward).unwrap());
    let bound = Bound::Box(Extent2d::from_bounds(0.0, -10.0, 0.25, 0.0).unwrap());
    let m = face(&cone, &bound, &mut PlainCx::new().cx(&doc())).unwrap();
    let slant = 1.25_f64.sqrt();
    let radii = |lo: f64, hi: f64| 5.0 * (hi - lo) - 0.25 * (hi * hi - lo * lo);
    let whole = FRAC_PI_2 * slant * radii(-10.0, 0.0);
    assert!(
        rel(total_area(&m.body), whole) < 1e-9,
        "{}",
        total_area(&m.body)
    );
    let z_end = -5.5 / 1.25;
    let want = FRAC_PI_2 * slant * radii(-10.0, z_end);
    let frame = Frame::new(
        Point3::new(0.0, 0.0, -8.0),
        Vec3::new(0.0, -0.5, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let tool = Surface::Plane(Plane::new(frame));
    let done = with_cx(|cx| split_faces(&m.body, &[m.faces], &[Tool::Surface(&tool)], cx)).unwrap();
    let pieces = done.changes.faces.split_of(m.faces).unwrap().pieces.clone();
    assert_eq!(pieces.len(), 2);
    let areas: Vec<f64> = pieces.iter().map(|&p| one_area(&done.body, p)).collect();
    assert!((areas[0] + areas[1] - whole).abs() < 1e-9 * whole);
    // The piece that holds the bottom edge is the larger one.
    let (big, small) = if areas[0] > areas[1] { (0, 1) } else { (1, 0) };
    let sheet = with_cx(|cx| remove_faces(&done.body, &[pieces[small]], cx)).unwrap();
    let back = run(
        &sheet.done.body,
        pieces[big],
        Untrim::Outer { holes: Holes::All },
    );
    assert!(
        rel(total_area(&back.done.body), want) < 1e-9,
        "{} vs {want}",
        total_area(&back.done.body)
    );
    assert!(matches!(
        back.done.body.face(pieces[big]).unwrap().surface(),
        Surface::Cone(_)
    ));
}
