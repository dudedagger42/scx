// Written for solidcorex. Apache-2.0.
//! `subdivide_face` (the pin's `SubdivideFaceAtDiscontinuities` and `subdivide_face_at_knots`)
//! judged on degree-1 sheets over the unit square, as the pin's
//! `subdivide_face_v_knots.rs` fixtures are: a degree-1 sheet's knots are at its control
//! points, so the cuts are the grid lines through them (closed form).
//!
//! - one `u` knot and two `v` knots (`x = 0.3`; `y = 0.2, 0.7`): six faces, the vertices on
//!   the grid (the pin's fixed V pass; upstream makes four);
//! - no `u` knot and one `v` knot (`y = 0.3`): two faces (upstream one);
//! - one `u` knot and no `v` knot: two faces;
//! - by joins: a flat sheet's knots join at G1 and are not cut at C0; a sheet bent along
//!   `x = 0.3` is cut there at C0 and not along its flat `v` knot;
//! - given knots: those outside the domain dropped, repeats one cut;
//! - a plane face has no knots and is its one region.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::collections::BTreeSet;

use crate::common;

use common::{doc, mm, plain, rel, total_area, with_cx};
use scx_brep::Brep;
use scx_brep::FaceId;
use scx_brep::op::PlainCx;
use scx_local::{
    KnotLines, SubdivideError, SubdivideRefusal, SubdivideUnsupported, Subdivided, subdivide_face,
};
use scx_make::nurbs_sheet;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::closure::{Join, Order};
use scx_nurbs_surface::{Net, NurbsSurface};

/// A degree-1 sheet on the grid `xs` by `ys`, at height `z(x)`.
fn sheet(xs: &[f64], ys: &[f64], z: impl Fn(f64) -> f64) -> (Brep, FaceId) {
    let knots = |t: &[f64]| {
        let mut k = vec![t[0]];
        k.extend_from_slice(t);
        k.push(t[t.len() - 1]);
        KnotVector::new(1, k).unwrap()
    };
    let mut points = Vec::new();
    for &x in xs {
        for &y in ys {
            points.push([x, y, z(x)]);
        }
    }
    let s = NurbsSurface::new(
        knots(xs),
        knots(ys),
        Net::new(xs.len(), ys.len(), points).unwrap(),
        None,
    )
    .unwrap();
    let made = nurbs_sheet(s, None, &mut PlainCx::new().cx(&doc())).unwrap();
    (made.body, made.faces)
}

fn run(b: &Brep, f: FaceId, lines: &KnotLines<'_>) -> Result<Subdivided, SubdivideError> {
    with_cx(|cx| subdivide_face(b, f, lines, cx))
}

/// The distinct x and y of the vertices, in units of 1e-12.
fn grid(b: &Brep) -> (BTreeSet<i64>, BTreeSet<i64>) {
    let at = |v: f64| (v * 1e12).round() as i64;
    let ps: Vec<_> = b.vertices().map(scx_brep::Vertex::point).collect();
    (
        ps.iter().map(|p| at(p.x)).collect(),
        ps.iter().map(|p| at(p.y)).collect(),
    )
}

fn set(vs: &[f64]) -> BTreeSet<i64> {
    vs.iter().map(|&v| (v * 1e12).round() as i64).collect()
}

const FLAT: fn(f64) -> f64 = |_| 0.0;

#[test]
fn one_u_knot_and_two_v_knots_make_six_faces() {
    let (b, f) = sheet(&[0.0, 0.3, 1.0], &[0.0, 0.2, 0.7, 1.0], FLAT);
    let r = run(&b, f, &KnotLines::Every).unwrap();
    assert_eq!(r.faces.len(), 6);
    assert_eq!(r.done.body.faces().len(), 6);
    assert_eq!(r.cut, [vec![0.3], vec![0.2, 0.7]]);
    assert!(r.basis.is_none());
    assert_eq!(
        grid(&r.done.body),
        (set(&[0.0, 0.3, 1.0]), set(&[0.0, 0.2, 0.7, 1.0]))
    );
    assert!(rel(total_area(&r.done.body), 1.0) < 1e-12);
}

#[test]
fn one_v_knot_alone_makes_two_faces() {
    let (b, f) = sheet(&[0.0, 1.0], &[0.0, 0.3, 1.0], FLAT);
    let r = run(&b, f, &KnotLines::Every).unwrap();
    assert_eq!(r.faces.len(), 2);
    assert_eq!(
        grid(&r.done.body),
        (set(&[0.0, 1.0]), set(&[0.0, 0.3, 1.0]))
    );
}

#[test]
fn one_u_knot_alone_makes_two_faces() {
    let (b, f) = sheet(&[0.0, 0.3, 1.0], &[0.0, 1.0], FLAT);
    let r = run(&b, f, &KnotLines::Every).unwrap();
    assert_eq!(r.faces.len(), 2);
    assert_eq!(
        grid(&r.done.body),
        (set(&[0.0, 0.3, 1.0]), set(&[0.0, 1.0]))
    );
}

const C0: Join = Join {
    geometric: Order::Zero,
    parametric: Order::Zero,
};

#[test]
fn by_joins_a_flat_sheet_is_not_cut_at_c0() {
    let (b, f) = sheet(&[0.0, 0.3, 1.0], &[0.0, 0.2, 1.0], FLAT);
    let r = run(&b, f, &KnotLines::UpTo(C0)).unwrap();
    assert_eq!(r.faces, vec![f]);
    assert_eq!(r.done.body.faces().len(), 1);
    assert!(r.basis.is_some());
}

#[test]
fn by_joins_a_bent_sheet_is_cut_at_its_crease() {
    let (b, f) = sheet(&[0.0, 0.3, 1.0], &[0.0, 0.2, 1.0], |x| {
        if x > 0.5 { 0.4 } else { 0.0 }
    });
    let r = run(&b, f, &KnotLines::UpTo(C0)).unwrap();
    assert_eq!(r.cut, [vec![0.3], vec![]]);
    assert_eq!(r.faces.len(), 2);
    // At the top of the ladder every knot is cut.
    let all = run(&b, f, &KnotLines::UpTo(Join::TOP)).unwrap();
    assert_eq!(all.cut, [vec![0.3], vec![0.2]]);
    assert_eq!(all.faces.len(), 4);
}

#[test]
fn given_knots_inside_the_domain_are_cut_once() {
    let (b, f) = sheet(&[0.0, 1.0], &[0.0, 1.0], FLAT);
    let r = run(
        &b,
        f,
        &KnotLines::At {
            u: &[0.5, -1.0, 0.5, 1.0],
            v: &[0.25],
        },
    )
    .unwrap();
    assert_eq!(r.cut, [vec![0.5], vec![0.25]]);
    assert_eq!(r.faces.len(), 4);
    assert_eq!(
        grid(&r.done.body),
        (set(&[0.0, 0.5, 1.0]), set(&[0.0, 0.25, 1.0]))
    );
}

#[test]
fn a_plane_face_is_its_one_region() {
    let b = scx_make::block(
        &plain(),
        [mm(10.0), mm(10.0), mm(10.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let f = b.faces().next().unwrap().id();
    let r = run(&b, f, &KnotLines::Every).unwrap();
    assert_eq!(r.faces, vec![f]);
    assert!(r.done.changes.faces.created.is_empty());
}

#[test]
fn refusals() {
    let (b, f) = sheet(&[0.0, 1.0], &[0.0, 1.0], FLAT);
    let refused = |r: Result<Subdivided, SubdivideError>| match r {
        Err(SubdivideError::Refused(why)) => why,
        other => panic!("{other:?}"),
    };
    assert_eq!(
        refused(run(
            &b,
            f,
            &KnotLines::At {
                u: &[f64::NAN],
                v: &[]
            }
        )),
        SubdivideRefusal::NotFinite
    );
    // A face of a block that the one-face sheet does not have.
    let block = scx_make::block(&plain(), [mm(1.0); 3], &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let g = block
        .faces()
        .map(scx_brep::Face::id)
        .find(|&g| b.face(g).is_none())
        .unwrap();
    assert_eq!(
        refused(run(&b, g, &KnotLines::Every)),
        SubdivideRefusal::NoFace
    );
}

#[test]
fn given_knots_on_a_cylinder() {
    // The wall's uv is angle and height; its exact NURBS image keeps that uv. A cut at one
    // angle is a line up the wall. A cut at a height is a whole circle across the seam,
    // which is not done yet, and is said so before any imprint.
    let made =
        scx_make::cylinder(&plain(), mm(5.0), mm(10.0), &mut PlainCx::new().cx(&doc())).unwrap();
    let (b, wall) = (made.body, made.faces.wall);
    let r = run(&b, wall, &KnotLines::At { u: &[1.0], v: &[] }).unwrap();
    assert_eq!(r.cut, [vec![1.0], vec![]]);
    assert_eq!(r.faces.len(), 2);
    assert!(rel(total_area(&r.done.body), total_area(&b)) < 1e-9);
    assert!(matches!(
        run(
            &b,
            wall,
            &KnotLines::At {
                u: &[1.0],
                v: &[5.0]
            }
        ),
        Err(SubdivideError::Unsupported(SubdivideUnsupported::ClosedIso))
    ));
}
