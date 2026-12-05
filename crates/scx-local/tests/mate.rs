// Written for solidcorex. Apache-2.0.
//! `mate_sheet_edge` (the pin's `MateLaminaEdgeToSurface`) on the 10 by 10 square sheet in
//! `z = 0`, its edge `x = 10` moved onto a surface; each area in closed form:
//!
//! - the plane `x = 15`: the sheet grows to 15 by 10 (150);
//! - the plane `x = 6`: it is cut back to 6 by 10 (60);
//! - the plane `x + 0.1 y = 12`: a trapezoid, `∫ (12 − 0.1 y) dy` over `[0, 10]` (115);
//! - the cylinder `x² + y² = 144` about `z`: one neighbour grows to `x = 12`, the other is cut
//!   back to `x = √44`, the edge an arc, the area `∫ √(144 − y²) dy` over `[0, 10]`
//!   (`5√44 + 72 asin(5/6)`);
//! - the quarter disc of radius 10, its side `x = 0` onto `x = 5`: the arc cut back, the area
//!   `∫ √(100 − x²) dx` over `[5, 10]`;
//! - the plane `x = 10`: the edge is on it and nothing moves;
//! - refused: an edge of two faces, the sheet's own plane, a parallel plane apart.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::common;

use common::{doc, edge_through, mm, plain, rel, total_area, with_cx};
use scx_brep::Brep;
use scx_brep::op::{Done, PlainCx};
use scx_local::{ExtendRefusal, Extended, LocalError, LocalRefusal, mate_sheet_edge};
use scx_make::sheet;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::{Cylinder, Plane, Surface};

fn square() -> Brep {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let c = [p(0.0, 0.0), p(10.0, 0.0), p(10.0, 10.0), p(0.0, 10.0)];
    let outer = (0..4)
        .map(|i| Segment::line(c[i % 4], c[(i + 1) % 4]))
        .collect();
    let r = Region::new(outer, Vec::new(), doc().resolution()).unwrap();
    sheet(&[r], &plain(), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// The plane through `at` with normal `n`.
fn plane(at: [f64; 3], n: [f64; 3]) -> Surface {
    let n = Vec3::new(n[0], n[1], n[2]);
    let x = if n.z.abs() < 0.9 {
        Vec3::new(0.0, 0.0, 1.0)
    } else {
        Vec3::new(1.0, 0.0, 0.0)
    };
    let x = x - n * (x.dot(n) / n.dot(n));
    Surface::Plane(Plane::new(
        Frame::new(Point3::new(at[0], at[1], at[2]), n, x).unwrap(),
    ))
}

fn mate(b: &Brep, s: &Surface) -> Result<Done<Extended>, LocalError> {
    let e = edge_through(b, [10.0, 5.0, 0.0]);
    with_cx(|cx| mate_sheet_edge(b, e, s, cx))
}

fn area_after(s: &Surface) -> f64 {
    let made = mate(&square(), s).unwrap_or_else(|e| panic!("{e}"));
    total_area(&made.body)
}

#[test]
fn a_plane_beyond_grows_the_sheet() {
    assert!(rel(area_after(&plane([15.0, 0.0, 0.0], [1.0, 0.0, 0.0])), 150.0) < 1e-12);
}

#[test]
fn a_plane_inside_cuts_the_sheet_back() {
    assert!(rel(area_after(&plane([6.0, 0.0, 0.0], [1.0, 0.0, 0.0])), 60.0) < 1e-12);
}

#[test]
fn a_leaning_plane_makes_a_trapezoid() {
    assert!(rel(area_after(&plane([12.0, 0.0, 0.0], [1.0, 0.1, 0.0])), 115.0) < 1e-12);
}

#[test]
fn a_cylinder_grows_one_side_and_cuts_the_other() {
    let cyl = Surface::Cylinder(Cylinder::new(plain(), mm(12.0), Sense::Forward).unwrap());
    let made = mate(&square(), &cyl).unwrap_or_else(|e| panic!("{e}"));
    let exact = 5.0 * 44.0_f64.sqrt() + 72.0 * fmath::asin(5.0 / 6.0);
    assert!(rel(total_area(&made.body), exact) < 1e-9);
    // The mated edge runs on the circle of radius 12: its middle is there.
    let (c, s) = (fmath::cos(0.4), fmath::sin(0.4));
    let e = edge_through(&made.body, [12.0 * c, 12.0 * s, 0.0]);
    let scx_brep::EdgeShape::Curve { curve, interval } =
        &made.body.edge(e).unwrap().geometry().shape
    else {
        panic!("no curve")
    };
    let m = curve.point(interval.mid());
    assert!(((m.x * m.x + m.y * m.y).sqrt() - 12.0).abs() < 1e-12);
    assert!(m.x > 44.0_f64.sqrt() && m.y > 0.0 && m.y < 10.0);
}

#[test]
fn a_quarter_disc_cut_back_trims_its_arc() {
    // The quarter disc of radius 10, its side `x = 0` moved onto `x = 5`: the arc is cut at
    // `(5, √75)`, the area `∫ √(100 − x²) dx` over `[5, 10]` (`50π/3 − 2.5√75`).
    let p = |x: f64, y: f64| Point2::new(x, y);
    let outer = vec![
        Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
        Segment::arc(p(0.0, 0.0), p(10.0, 0.0), p(0.0, 10.0), Sense::Forward),
        Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
    ];
    let r = Region::new(outer, Vec::new(), doc().resolution()).unwrap();
    let b = sheet(&[r], &plain(), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let e = edge_through(&b, [0.0, 5.0, 0.0]);
    let made = with_cx(|cx| mate_sheet_edge(&b, e, &plane([5.0, 0.0, 0.0], [1.0, 0.0, 0.0]), cx))
        .unwrap_or_else(|e| panic!("{e}"));
    let exact = 50.0 * core::f64::consts::PI / 3.0 - 2.5 * 75.0_f64.sqrt();
    assert!(rel(total_area(&made.body), exact) < 1e-12);
}

#[test]
fn an_edge_on_the_surface_stays() {
    let b = square();
    let made = mate(&b, &plane([10.0, 0.0, 0.0], [1.0, 0.0, 0.0])).unwrap();
    assert!(rel(total_area(&made.body), 100.0) < 1e-12);
    let pts = |b: &Brep| -> Vec<Point3> { b.vertices().map(scx_brep::Vertex::point).collect() };
    assert_eq!(pts(&made.body), pts(&b));
}

#[test]
fn refusals() {
    let refused = |r: Result<Done<Extended>, LocalError>| match r {
        Err(LocalError::Refused(LocalRefusal::Extend(why))) => why,
        other => panic!("{other:?}"),
    };
    let b = square();
    let e = edge_through(&b, [10.0, 5.0, 0.0]);
    assert_eq!(
        refused(mate(&b, &plane([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]))),
        ExtendRefusal::OnMating(e)
    );
    assert_eq!(
        refused(mate(&b, &plane([0.0, 0.0, 5.0], [0.0, 0.0, 1.0]))),
        ExtendRefusal::NoSection(e)
    );
    let block = scx_make::block(&plain(), [mm(1.0); 3], &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let edge = block.edges().next().unwrap().id();
    assert_eq!(
        refused(with_cx(|cx| mate_sheet_edge(
            &block,
            edge,
            &plane([5.0, 0.0, 0.0], [1.0, 0.0, 0.0]),
            cx
        ))),
        ExtendRefusal::NotBoundary(edge)
    );
}
