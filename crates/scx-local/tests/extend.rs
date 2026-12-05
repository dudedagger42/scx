// Written for solidcorex. Apache-2.0.
//! `extend_sheet` (research 78 LO8): every truth re-derived in closed form. A plane's edge
//! moved out by `d` adds `L·d` to its area where its neighbours stand square to it; the
//! trapezoid's top meets its leaning sides at `x = 2 + 5/3` and `x = 4.5` (the pin's
//! `trim_extend.rs:847-848`); the other boxes and areas are the elementary geometry each test
//! names.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::expect_used,
    clippy::indexing_slicing
)]

use crate::common;

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use common::{class, doc, edge_through, mm, plain, rel, total_area, with_cx};
use scx_brep::op::Done;
use scx_brep::{Brep, EdgeId, EdgeShape};
use scx_check::Class;
use scx_local::{
    Continuation, ExtendRefusal, ExtendUnsupported, Extended, LocalCause, LocalError, LocalRefusal,
    extend_sheet,
};
use scx_make::{Bound, Span, extrude, face, sheet};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment};
use scx_surface::{Cone, Cylinder, Sphere, Surface, Torus};

fn line(a: [f64; 2], b: [f64; 2]) -> Segment {
    Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
}

fn arc(c: [f64; 2], a: [f64; 2], b: [f64; 2]) -> Segment {
    Segment::arc(
        Point2::new(c[0], c[1]),
        Point2::new(a[0], a[1]),
        Point2::new(b[0], b[1]),
        Sense::Forward,
    )
}

fn polygon(pts: &[[f64; 2]]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| line(pts[i], pts[(i + 1) % pts.len()]))
        .collect()
}

/// The one-face plane sheet of `outer` and `holes` in z = 0.
fn plate(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Brep {
    let r = Region::new(outer, holes, doc().resolution()).unwrap();
    sheet(&[r], &plain(), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn run(
    b: &Brep,
    edges: &[EdgeId],
    d: f64,
    how: Continuation,
) -> Result<Done<Extended>, LocalError> {
    with_cx(|cx| extend_sheet(b, edges, mm(d), how, cx))
}

fn natural(b: &Brep, e: EdgeId, d: f64) -> Brep {
    run(b, &[e], d, Continuation::Natural)
        .unwrap_or_else(|err| panic!("{err}"))
        .body
}

/// The box of the vertices, `[x0, y0, z0, x1, y1, z1]`.
fn vbox(b: &Brep) -> [f64; 6] {
    let mut out = [
        f64::INFINITY,
        f64::INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
    ];
    for v in b.vertices() {
        let p = v.point();
        for (i, c) in [p.x, p.y, p.z].into_iter().enumerate() {
            out[i] = out[i].min(c);
            out[i + 3] = out[i + 3].max(c);
        }
    }
    out
}

fn near_box(got: [f64; 6], want: [f64; 6]) -> bool {
    got.iter().zip(want).all(|(a, b)| (a - b).abs() < 1e-9)
}

fn counts(b: &Brep) -> (usize, usize, usize) {
    (b.faces().count(), b.edges().count(), b.vertices().count())
}

fn refusal(e: LocalError) -> ExtendRefusal {
    match e {
        LocalError::Refused(LocalRefusal::Extend(r)) => r,
        other => panic!("not an extend refusal: {other:?}"),
    }
}

/// Each side of the 9 x 8 rectangle moves 5 out with its neighbours lengthened: the area is
/// `72 + L·5`, the edges and vertices the same four.
#[test]
fn a_rectangle_grows_on_the_side_of_its_edge() {
    let b = plate(
        polygon(&[[0.0, 0.0], [9.0, 0.0], [9.0, 8.0], [0.0, 8.0]]),
        vec![],
    );
    for (p, l, want) in [
        ([4.5, 0.0], 9.0, [0.0, -5.0, 9.0, 8.0]),
        ([9.0, 4.0], 8.0, [0.0, 0.0, 14.0, 8.0]),
        ([4.5, 8.0], 9.0, [0.0, 0.0, 9.0, 13.0]),
        ([0.0, 4.0], 8.0, [-5.0, 0.0, 9.0, 8.0]),
    ] {
        let e = edge_through(&b, [p[0], p[1], 0.0]);
        let out = natural(&b, e, 5.0);
        let want = [want[0], want[1], 0.0, want[2], want[3], 0.0];
        assert!(near_box(vbox(&out), want), "{p:?}: {:?}", vbox(&out));
        assert!(rel(total_area(&out), 72.0 + l * 5.0) < 1e-12, "{p:?}");
        assert_eq!(counts(&out), (1, 4, 4));
        assert_eq!(class(&out), Class::Sheet);
        let f = out.faces().next().unwrap();
        assert!(matches!(f.surface(), Surface::Plane(_)));
    }
    // The input is read only.
    assert!(rel(total_area(&b), 72.0) < 1e-12);
}

/// Two adjacent sides picked together meet at the moved corner: `(9 + 5)(8 + 5)`.
#[test]
fn two_picked_sides_meet_at_their_corner() {
    let b = plate(
        polygon(&[[0.0, 0.0], [9.0, 0.0], [9.0, 8.0], [0.0, 8.0]]),
        vec![],
    );
    let (r, t) = (
        edge_through(&b, [9.0, 4.0, 0.0]),
        edge_through(&b, [4.5, 8.0, 0.0]),
    );
    let out = run(&b, &[r, t], 5.0, Continuation::Natural).unwrap().body;
    assert!(near_box(vbox(&out), [0.0, 0.0, 0.0, 14.0, 13.0, 0.0]));
    assert!(rel(total_area(&out), 14.0 * 13.0) < 1e-12);
}

/// The trapezoid (0, 0)-(10, 0)-(7, 6)-(2, 6). Its sides are `x = y/3` and `x = 10 - y/2`:
/// the top moved to y = 11 meets them at `x = 11/3 = 2 + 5/3` and `x = 4.5` (the pin's
/// `trim_extend.rs:847-848`); the bottom moved to y = -5 at `x = -5/3` and `x = 12.5`. The
/// left side's outward normal is `(-3, 1)/√10`: moved 5 it is `x = y/3 - 5√10/3`; the right
/// side's is `(2, 1)/√5`: `x = 10 - y/2 + 5√5/2`.
#[test]
fn a_trapezoid_s_sides_are_carried_along() {
    let b = plate(
        polygon(&[[0.0, 0.0], [10.0, 0.0], [7.0, 6.0], [2.0, 6.0]]),
        vec![],
    );
    let top = edge_through(&b, [4.5, 6.0, 0.0]);
    let out = natural(&b, top, 5.0);
    let mut xs: Vec<f64> = out
        .vertices()
        .map(scx_brep::Vertex::point)
        .filter(|p| (p.y - 11.0).abs() < 1e-9)
        .map(|p| p.x)
        .collect();
    xs.sort_by(f64::total_cmp);
    assert_eq!(xs.len(), 2, "{xs:?}");
    assert!((xs[0] - (2.0 + 5.0 / 3.0)).abs() < 1e-9, "{xs:?}");
    assert!((xs[1] - 4.5).abs() < 1e-9, "{xs:?}");
    // The new trapezoid: bottom 10, top 4.5 - 11/3, height 11.
    let want = (10.0 + (4.5 - 11.0 / 3.0)) / 2.0 * 11.0;
    assert!(rel(total_area(&out), want) < 1e-12);
    let s10 = 10f64.sqrt();
    let s5 = 5f64.sqrt();
    for (p, want) in [
        ([5.0, 0.0], [-5.0 / 3.0, -5.0, 12.5, 6.0]),
        ([1.0, 3.0], [-5.0 * s10 / 3.0, 0.0, 10.0, 6.0]),
        ([8.5, 3.0], [0.0, 0.0, 10.0 + 5.0 * s5 / 2.0, 6.0]),
    ] {
        let e = edge_through(&b, [p[0], p[1], 0.0]);
        let out = natural(&b, e, 5.0);
        let want = [want[0], want[1], 0.0, want[2], want[3], 0.0];
        assert!(near_box(vbox(&out), want), "{p:?}: {:?}", vbox(&out));
        assert_eq!(counts(&out), (1, 4, 4));
    }
}

/// Moved 7, the trapezoid's top would pass y = 12, where its sides cross: refused.
#[test]
fn sides_that_cross_before_the_distance_are_refused() {
    let b = plate(
        polygon(&[[0.0, 0.0], [10.0, 0.0], [7.0, 6.0], [2.0, 6.0]]),
        vec![],
    );
    let top = edge_through(&b, [4.5, 6.0, 0.0]);
    let e = run(&b, &[top], 7.0, Continuation::Natural).unwrap_err();
    assert!(matches!(refusal(e), ExtendRefusal::Flips(_)));
}

/// The arched sheet: (0, 0)-(10, 0), up x = 10 to (10, 5), the quarter circle about (5, 0) of
/// radius `5√2` over to (0, 5), down x = 0. Its arc moved 5 out is the circle of radius
/// `R = 5√2 + 5`; the sides meet it at `y = √(R² - 25) = √(50 + 50√2)`; the area under it
/// is `5√(R² - 25) + R² asin(5/R)`. Its bottom moved down 5 adds `10·5`.
#[test]
fn an_arc_is_offset_and_its_neighbours_meet_it() {
    let r0 = 5.0 * 2f64.sqrt();
    let b = plate(
        vec![
            line([0.0, 0.0], [10.0, 0.0]),
            line([10.0, 0.0], [10.0, 5.0]),
            arc([5.0, 0.0], [10.0, 5.0], [0.0, 5.0]),
            line([0.0, 5.0], [0.0, 0.0]),
        ],
        vec![],
    );
    let top = edge_through(&b, [5.0, r0, 0.0]);
    let out = natural(&b, top, 5.0);
    let big = r0 + 5.0;
    let h = (50.0 + 50.0 * 2f64.sqrt()).sqrt();
    assert!(
        near_box(vbox(&out), [0.0, 0.0, 0.0, 10.0, h, 0.0]),
        "{:?}",
        vbox(&out)
    );
    edge_through(&out, [5.0, big, 0.0]);
    let want = 5.0 * (big * big - 25.0).sqrt() + big * big * fmath::asin(5.0 / big);
    assert!(
        rel(total_area(&out), want) < 1e-12,
        "{} vs {want}",
        total_area(&out)
    );
    assert_eq!(counts(&out), (1, 4, 4));
    let under = 5.0 * (r0 * r0 - 25.0).sqrt() + r0 * r0 * fmath::asin(5.0 / r0);
    let bottom = edge_through(&b, [5.0, 0.0, 0.0]);
    let out = natural(&b, bottom, 5.0);
    assert!(near_box(vbox(&out), [0.0, -5.0, 0.0, 10.0, 5.0, 0.0]));
    assert!(rel(total_area(&out), under + 50.0) < 1e-12);
}

/// The half circle of radius 5 about (5, 5) on the 10 x 5 box: moved 5 it is the circle of
/// radius 10, met by the sides at `y = 5 + √(100 - 25) = 5 + 5√3`. Its side x = 0 is
/// refused: the arc leaves (0, 5) along x = 0, so its end tangent never meets the moved side.
#[test]
fn a_half_arch_grows_and_its_side_is_refused() {
    let b = plate(
        vec![
            line([0.0, 0.0], [10.0, 0.0]),
            line([10.0, 0.0], [10.0, 5.0]),
            arc([5.0, 5.0], [10.0, 5.0], [0.0, 5.0]),
            line([0.0, 5.0], [0.0, 0.0]),
        ],
        vec![],
    );
    let top = edge_through(&b, [5.0, 10.0, 0.0]);
    let out = natural(&b, top, 5.0);
    let h = 5.0 + 5.0 * 3f64.sqrt();
    assert!(
        near_box(vbox(&out), [0.0, 0.0, 0.0, 10.0, h, 0.0]),
        "{:?}",
        vbox(&out)
    );
    assert_eq!(counts(&out), (1, 4, 4));
    let side = edge_through(&b, [0.0, 2.5, 0.0]);
    let e = run(&b, &[side], 5.0, Continuation::Natural).unwrap_err();
    assert!(matches!(refusal(e), ExtendRefusal::NeverMeets(_)));
}

/// The quarter disc of radius 10: its bottom moved down 5 keeps the arc and adds a straight
/// edge along the arc's tangent at (10, 0) down to (10, -5). The area is `25π + 10·5`.
#[test]
fn a_curved_neighbour_gets_an_edge_along_its_tangent() {
    let b = plate(
        vec![
            line([0.0, 0.0], [10.0, 0.0]),
            arc([0.0, 0.0], [10.0, 0.0], [0.0, 10.0]),
            line([0.0, 10.0], [0.0, 0.0]),
        ],
        vec![],
    );
    let bottom = edge_through(&b, [5.0, 0.0, 0.0]);
    let out = natural(&b, bottom, 5.0);
    assert!(
        near_box(vbox(&out), [0.0, -5.0, 0.0, 10.0, 10.0, 0.0]),
        "{:?}",
        vbox(&out)
    );
    assert_eq!(counts(&out), (1, 4, 4));
    edge_through(&out, [10.0, -2.5, 0.0]);
    assert!(rel(total_area(&out), 25.0 * PI + 50.0) < 1e-12);
    assert_eq!(class(&out), Class::Sheet);
}

/// A disc's circle moved out is the larger disc; a hole's circle moved out of the face
/// shrinks toward its centre, and past it is refused.
#[test]
fn circles_grow_and_holes_shrink() {
    let disc = plate(
        vec![Segment::circle(Point2::new(0.0, 0.0), 5.0, Sense::Forward)],
        vec![],
    );
    let e = edge_through(&disc, [5.0, 0.0, 0.0]);
    let out = natural(&disc, e, 3.0);
    assert!(rel(total_area(&out), 64.0 * PI) < 1e-12);
    let holed = plate(
        polygon(&[[-10.0, -10.0], [10.0, -10.0], [10.0, 10.0], [-10.0, 10.0]]),
        vec![vec![Segment::circle(
            Point2::new(0.0, 0.0),
            2.0,
            Sense::Reversed,
        )]],
    );
    let hole = edge_through(&holed, [2.0, 0.0, 0.0]);
    let out = natural(&holed, hole, 1.0);
    assert!(rel(total_area(&out), 400.0 - PI) < 1e-12);
    let e = run(&holed, &[hole], 3.0, Continuation::Natural).unwrap_err();
    assert!(matches!(refusal(e), ExtendRefusal::PastCentre(_)));
}

/// On a plane every continuation is the plane itself.
#[test]
fn every_continuation_of_a_plane_is_the_same() {
    let b = plate(
        polygon(&[[0.0, 0.0], [10.0, 0.0], [7.0, 6.0], [2.0, 6.0]]),
        vec![],
    );
    let top = edge_through(&b, [4.5, 6.0, 0.0]);
    let base = natural(&b, top, 5.0);
    for how in [Continuation::Tangent, Continuation::Curvature] {
        let out = run(&b, &[top], 5.0, how).unwrap().body;
        assert_eq!(vbox(&out), vbox(&base));
        assert_eq!(total_area(&out), total_area(&base));
    }
}

/// The quarter cylinder of radius 10 and height 20, its top arc moved up 5: height 25, area
/// `(π/2)·10·25 = 125π`.
#[test]
fn a_quarter_cylinder_grows_along_its_axis() {
    let r = 10.0;
    let cyl = Surface::Cylinder(Cylinder::new(plain(), mm(r), Sense::Forward).unwrap());
    let u = PI / 2.0 * r;
    let rect = polygon(&[[0.0, 0.0], [u, 0.0], [u, 20.0], [0.0, 20.0]]);
    let region = Region::new(rect, vec![], doc().resolution()).unwrap();
    let m = face(&cyl, &Bound::Region(region), &mut PlainCx::new().cx(&doc())).unwrap();
    let h = 0.5f64.sqrt() * r;
    let top = edge_through(&m.body, [h, h, 20.0]);
    let out = natural(&m.body, top, 5.0);
    assert!(
        rel(total_area(&out), 125.0 * PI) < 1e-12,
        "{}",
        total_area(&out)
    );
    assert_eq!(counts(&out), (1, 4, 4));
    assert!((vbox(&out)[5] - 25.0).abs() < 1e-9);
}

/// The arch on legs: the profile (5, -5) up to (5, 0), the half circle of radius 5 about the
/// origin to (-5, 0), down to (-5, -5), extruded 10 with the caps and the closing wall taken
/// away. Three faces, 3 + 3 boundary edges along the profile, 2 outer sides, 2 seams.
fn legs_arch() -> Brep {
    let outer = vec![
        line([5.0, -5.0], [5.0, 0.0]),
        arc([0.0, 0.0], [5.0, 0.0], [-5.0, 0.0]),
        line([-5.0, 0.0], [-5.0, -5.0]),
        line([-5.0, -5.0], [5.0, -5.0]),
    ];
    let region = Region::new(outer, vec![], doc().resolution()).unwrap();
    let m = extrude(
        &region,
        &plain(),
        Span::new(mm(0.0), mm(10.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let gone = [m.faces.start, m.faces.end, m.faces.walls[0][3]];
    with_cx(|cx| scx_local::remove_faces(&m.body, &gone, cx))
        .unwrap()
        .done
        .body
}

/// Extended 5 at its top from the arc's edge or a leg's, the whole top rises to z = 15:
/// the area is `1.5 (2·50 + 50π)`, the counts kept. A leg's outer side moved 5 adds `10·5`.
#[test]
fn the_whole_top_of_an_arch_rises_from_any_pick() {
    let b = legs_arch();
    assert_eq!(counts(&b), (3, 10, 8));
    let a0 = 100.0 + 50.0 * PI;
    assert!(rel(total_area(&b), a0) < 1e-12);
    let w = 0.5f64.sqrt() * 5.0;
    for through in [[w, w, 10.0], [5.0, -2.5, 10.0], [-5.0, -2.5, 10.0]] {
        let e = edge_through(&b, through);
        let out = natural(&b, e, 5.0);
        assert_eq!(counts(&out), (3, 10, 8), "{through:?}");
        for v in out.vertices() {
            let z = v.point().z;
            assert!(
                z.abs() < 1e-9 || (z - 15.0).abs() < 1e-9,
                "{through:?}: z {z}"
            );
        }
        assert!(rel(total_area(&out), 1.5 * a0) < 1e-12, "{through:?}");
        assert_eq!(class(&out), Class::Sheet);
    }
    let side = edge_through(&b, [5.0, -5.0, 5.0]);
    let out = natural(&b, side, 5.0);
    assert!(rel(total_area(&out), a0 + 50.0) < 1e-12);
    assert!(
        near_box(vbox(&out), [-5.0, -10.0, 0.0, 5.0, 0.0, 10.0]),
        "{:?}",
        vbox(&out)
    );
}

#[test]
fn bad_distances_and_edges_are_refused() {
    let b = plate(
        polygon(&[[0.0, 0.0], [9.0, 0.0], [9.0, 8.0], [0.0, 8.0]]),
        vec![],
    );
    let e = edge_through(&b, [4.5, 0.0, 0.0]);
    for d in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let err = run(&b, &[e], d, Continuation::Natural).unwrap_err();
        assert_eq!(refusal(err), ExtendRefusal::NotPositive, "{d}");
    }
    let err = run(&b, &[e], 1e-9, Continuation::Natural).unwrap_err();
    assert_eq!(refusal(err), ExtendRefusal::BelowResolution);
    let err = run(&b, &[], 5.0, Continuation::Natural).unwrap_err();
    assert_eq!(refusal(err), ExtendRefusal::NoEdges);
    let err = run(&b, &[e, e], 5.0, Continuation::Natural).unwrap_err();
    assert_eq!(refusal(err), ExtendRefusal::Repeated(e));
    let arch = legs_arch();
    let seam = edge_through(&arch, [5.0, 0.0, 5.0]);
    let err = run(&arch, &[seam], 5.0, Continuation::Natural).unwrap_err();
    assert_eq!(refusal(err), ExtendRefusal::NotBoundary(seam));
    let far = arch.edges().map(scx_brep::Edge::id).max().unwrap();
    let err = run(&b, &[far], 5.0, Continuation::Natural).unwrap_err();
    assert_eq!(refusal(err), ExtendRefusal::NoEdge(far));
}

/// The face of `s` over STEP's angles (or heights) `[u0, u1] x [v0, v1]`.
fn patch(s: &Surface, u: [f64; 2], v: [f64; 2]) -> Brep {
    let step = |a: f64, b: f64| -> Point2 {
        match s {
            Surface::Cone(k) => k.from_step(Point2::new(a, b)),
            Surface::Sphere(k) => k.from_step(Point2::new(a, b)),
            Surface::Torus(k) => k.from_step(Point2::new(a, b)),
            _ => panic!("not a patch kind"),
        }
    };
    let (lo, hi) = (step(u[0], v[0]), step(u[1], v[1]));
    let bx = Extent2d::from_bounds(lo.x, lo.y, hi.x, hi.y).unwrap();
    face(s, &Bound::Box(bx), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn unsupported_curve(err: &LocalError) -> bool {
    matches!(
        err,
        LocalError::Unsupported(LocalCause::Extend(ExtendUnsupported::Curve(_)))
    )
}

/// The quarter cylinder of radius 10 and height 20, its ruling at angle 0 turned out by
/// `5/10` rad: the area `10·(π/2 + 0.5)·20`, the ruling at angle `-0.5`. Turned by 5 rad the
/// arcs would close over themselves: refused.
#[test]
fn a_ruling_turns_round_its_cylinder() {
    let r = 10.0;
    let cyl = Surface::Cylinder(Cylinder::new(plain(), mm(r), Sense::Forward).unwrap());
    let u = PI / 2.0 * r;
    let rect = polygon(&[[0.0, 0.0], [u, 0.0], [u, 20.0], [0.0, 20.0]]);
    let region = Region::new(rect, vec![], doc().resolution()).unwrap();
    let m = face(&cyl, &Bound::Region(region), &mut PlainCx::new().cx(&doc())).unwrap();
    let ruling = edge_through(&m.body, [r, 0.0, 10.0]);
    let out = natural(&m.body, ruling, 5.0);
    let want = r * (PI / 2.0 + 0.5) * 20.0;
    assert!(rel(total_area(&out), want) < 1e-12, "{}", total_area(&out));
    assert_eq!(counts(&out), (1, 4, 4));
    let (c, s) = (fmath::cos(-0.5), fmath::sin(-0.5));
    edge_through(&out, [r * c, r * s, 7.0]);
    assert_eq!(class(&out), Class::Sheet);
    let err = run(&m.body, &[ruling], 50.0, Continuation::Natural).unwrap_err();
    assert!(matches!(refusal(err), ExtendRefusal::Wraps(_)));
}

/// A quarter of the cone of radius 10 at height 0 opening at 30 degrees, heights 0 to 10.
/// The top parallel moved 4 along the generators rises `4·cos 30°`; the area is the quarter
/// frustum's `(π/4)(r0 + r1)·slant`. The bottom one moved 25 passes the apex (20 down the
/// generator): refused. A ruling moves by no closed form: unsupported.
#[test]
fn a_cone_s_parallel_moves_along_its_generators() {
    let a = PI / 6.0;
    let k = fmath::tan(a);
    let cone = Surface::Cone(Cone::new(plain(), mm(10.0), a, Sense::Forward).unwrap());
    let b = patch(&cone, [0.0, PI / 2.0], [0.0, 10.0]);
    let rad = |v: f64| 10.0 + k * v;
    let top = edge_through(&b, [0.0, rad(10.0), 10.0]);
    let out = natural(&b, top, 4.0);
    let v1 = 10.0 + 4.0 * fmath::cos(a);
    let want = PI / 4.0 * (rad(0.0) + rad(v1)) * v1 / fmath::cos(a);
    assert!(
        rel(total_area(&out), want) < 1e-12,
        "{} {want}",
        total_area(&out)
    );
    assert!((vbox(&out)[5] - v1).abs() < 1e-9);
    assert_eq!(counts(&out), (1, 4, 4));
    assert_eq!(class(&out), Class::Sheet);
    let bottom = edge_through(&b, [0.0, 10.0, 0.0]);
    let err = run(&b, &[bottom], 25.0, Continuation::Natural).unwrap_err();
    assert_eq!(refusal(err), ExtendRefusal::PastCentre(bottom));
    let ruling = edge_through(&b, [rad(5.0), 0.0, 5.0]);
    let err = run(&b, &[ruling], 1.0, Continuation::Natural).unwrap_err();
    assert!(unsupported_curve(&err), "{err:?}");
}

/// The cap of the sphere of radius 4 above latitude 30 degrees (a seam, a pole) grown by 0.8
/// down its meridians: latitude `π/6 - 0.2`, area `2πR²(1 - sin lat)`. Grown past the far
/// pole: refused.
#[test]
fn a_sphere_s_cap_grows_down_its_meridians() {
    let r = 4.0;
    let sphere = Surface::Sphere(Sphere::new(plain(), mm(r), Sense::Forward).unwrap());
    let b = patch(&sphere, [0.0, 2.0 * PI], [PI / 6.0, PI / 2.0]);
    let rim = edge_through(&b, [r * fmath::cos(PI / 6.0), 0.0, r * 0.5]);
    let out = natural(&b, rim, 0.8);
    let lat = PI / 6.0 - 0.2;
    let want = 2.0 * PI * r * r * (1.0 - fmath::sin(lat));
    assert!(
        rel(total_area(&out), want) < 1e-12,
        "{} {want}",
        total_area(&out)
    );
    assert!((vbox(&out)[2] - r * fmath::sin(lat)).abs() < 1e-9);
    assert_eq!(counts(&out), counts(&b));
    assert_eq!(class(&out), Class::Sheet);
    let err = run(&b, &[rim], 4.0 * PI, Continuation::Natural).unwrap_err();
    assert_eq!(refusal(err), ExtendRefusal::PastCentre(rim));
}

/// A quarter of the torus of radii 10 and 2, its tube angles 0 to π/4. The parallel at π/4
/// moved 1 round the tube goes to `π/4 + 0.5` (a cylinder for its wall), the one at 0 moved
/// 0.6 to `-0.3` (a plane, which meets the torus twice more): the area is
/// `(π/2)·r·[R w + r sin w]` over the new angles. Moved 12 the meridians would close over
/// themselves: refused. A meridian moves by no closed form: unsupported.
#[test]
fn a_torus_s_parallels_move_round_its_tube() {
    let (big, r) = (10.0, 2.0);
    let torus = Surface::Torus(Torus::new(plain(), mm(big), mm(r), Sense::Forward).unwrap());
    let b = patch(&torus, [0.0, PI / 2.0], [0.0, PI / 4.0]);
    let ring = |w: f64| big + r * fmath::cos(w);
    let area =
        |w0: f64, w1: f64| PI / 2.0 * r * (big * (w1 - w0) + r * (fmath::sin(w1) - fmath::sin(w0)));
    let upper = edge_through(&b, [ring(PI / 4.0), 0.0, r * fmath::sin(PI / 4.0)]);
    let lower = edge_through(&b, [ring(0.0), 0.0, 0.0]);
    let out = natural(&b, upper, 1.0);
    let w1 = PI / 4.0 + 0.5;
    assert!(
        rel(total_area(&out), area(0.0, w1)) < 1e-12,
        "{}",
        total_area(&out)
    );
    assert!((vbox(&out)[5] - r * fmath::sin(w1)).abs() < 1e-9);
    assert_eq!(class(&out), Class::Sheet);
    let out = natural(&b, lower, 0.6);
    assert!(
        rel(total_area(&out), area(-0.3, PI / 4.0)) < 1e-12,
        "{}",
        total_area(&out)
    );
    assert!((vbox(&out)[2] - r * fmath::sin(-0.3)).abs() < 1e-9);
    assert_eq!(counts(&out), (1, 4, 4));
    assert_eq!(class(&out), Class::Sheet);
    let both = run(&b, &[upper, lower], 0.6, Continuation::Natural)
        .unwrap()
        .body;
    assert!(rel(total_area(&both), area(-0.3, PI / 4.0 + 0.3)) < 1e-12);
    let err = run(&b, &[upper], 12.0, Continuation::Natural).unwrap_err();
    assert!(matches!(refusal(err), ExtendRefusal::Wraps(_)));
    let meridian = edge_through(&b, [ring(0.3), 0.0, r * fmath::sin(0.3)]);
    let err = run(&b, &[meridian], 1.0, Continuation::Natural).unwrap_err();
    assert!(unsupported_curve(&err), "{err:?}");
}

/// The J: a square with a cut-out whose lower arm turns up to a tip `(2, 5)-(0, 5)`. The tip
/// moved up 2 adds `2·2` to the area `100 - 42`; moved up 4 its sides run into the upper arm
/// (`y = 8`): the loop crosses itself and is refused.
#[test]
fn a_tip_grown_into_its_own_face_is_refused() {
    let b = plate(
        polygon(&[
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 10.0],
            [0.0, 10.0],
            [0.0, 8.0],
            [8.0, 8.0],
            [8.0, 2.0],
            [2.0, 2.0],
            [2.0, 5.0],
            [0.0, 5.0],
        ]),
        vec![],
    );
    assert!(rel(total_area(&b), 58.0) < 1e-12);
    let tip = edge_through(&b, [1.0, 5.0, 0.0]);
    let out = natural(&b, tip, 2.0);
    assert!(rel(total_area(&out), 62.0) < 1e-12);
    let e = run(&b, &[tip], 4.0, Continuation::Natural).unwrap_err();
    let r = refusal(e.clone());
    assert!(matches!(r, ExtendRefusal::Crosses(_)), "{e:?}");
}

/// The J of the test above in the uv of the cylinder of radius 10: the tip (an arc of angle
/// `θ`) moved up 2 adds `2·10·θ`; moved up 4 it crosses the upper arm, and the face's uv
/// loop is refused as the plane's is.
#[test]
fn a_tip_grown_into_its_own_cylinder_face_is_refused() {
    let r = 10.0;
    let cyl = Surface::Cylinder(Cylinder::new(plain(), mm(r), Sense::Forward).unwrap());
    let j = polygon(&[
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 10.0],
        [0.0, 10.0],
        [0.0, 8.0],
        [8.0, 8.0],
        [8.0, 2.0],
        [2.0, 2.0],
        [2.0, 5.0],
        [0.0, 5.0],
    ]);
    let region = Region::new(j, vec![], doc().resolution()).unwrap();
    let b = face(&cyl, &Bound::Region(region), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let tip = edge_through(&b, [r * fmath::cos(0.1), r * fmath::sin(0.1), 5.0]);
    let out = natural(&b, tip, 2.0);
    let EdgeShape::Curve { interval, .. } = &b.edge(tip).unwrap().geometry().shape else {
        panic!("collapsed tip");
    };
    let grown = total_area(&b) + 2.0 * r * (interval.max() - interval.min());
    assert!(rel(total_area(&out), grown) < 1e-12, "{}", total_area(&out));
    let e = run(&b, &[tip], 4.0, Continuation::Natural).unwrap_err();
    assert_eq!(
        refusal(e),
        ExtendRefusal::Crosses(b.faces().next().unwrap().id())
    );
}

fn cubic(a: [f64; 2], b: [f64; 2], c: [f64; 2], d: [f64; 2]) -> Segment {
    let p = |q: [f64; 2]| Point2::new(q[0], q[1]);
    Segment::cubic(p(a), p(b), p(c), p(d))
}

/// How far `p` lies from edge `e`'s curve of `b`.
fn off(b: &Brep, e: EdgeId, p: Point3) -> f64 {
    let EdgeShape::Curve { curve, .. } = &b.edge(e).unwrap().geometry().shape else {
        panic!("no curve");
    };
    curve
        .invert_within(p, None, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .foot()
        .distance
}

/// Points along each edge of `b` that is none of `old`'s, at its interval's quarters.
fn new_points(b: &Brep, old: &Brep) -> Vec<Point3> {
    let mut out = Vec::new();
    for e in b.edges() {
        let EdgeShape::Curve { curve, interval } = &e.geometry().shape else {
            continue;
        };
        let mid = curve.point(interval.mid());
        if old.edges().any(|o| {
            let EdgeShape::Curve {
                curve: c,
                interval: i,
            } = &o.geometry().shape
            else {
                return false;
            };
            c.invert_within(mid, None, &mut Budget::unlimited(), &Stop::new())
                .is_ok_and(|f| {
                    let f = f.foot();
                    f.distance < 1e-9 && f.at >= i.min() - 1e-9 && f.at <= i.max() + 1e-9
                })
        }) {
            continue;
        }
        for k in 1..4 {
            let t = interval.min() + (interval.max() - interval.min()) * f64::from(k) / 4.0;
            out.push(curve.point(t));
        }
    }
    out
}

/// The 9-wide plate whose bottom is the cubic bowing down to `y = -1.5`, its bottom moved
/// down 2 (the pin's spline route: the edge to its offset in the plane, the vertical sides
/// lengthened to meet it): the new corners and the new bottom lie 2 from the old cubic, and
/// the plate is one face of four edges.
#[test]
fn a_cubic_edge_moves_to_its_offset() {
    let b = plate(
        vec![
            cubic([0.0, 0.0], [3.0, -2.0], [6.0, -2.0], [9.0, 0.0]),
            line([9.0, 0.0], [9.0, 8.0]),
            line([9.0, 8.0], [0.0, 8.0]),
            line([0.0, 8.0], [0.0, 0.0]),
        ],
        vec![],
    );
    let bottom = edge_through(&b, [4.5, -1.5, 0.0]);
    let out = natural(&b, bottom, 2.0);
    assert_eq!(counts(&out), (1, 4, 4));
    assert_eq!(class(&out), Class::Sheet);
    let tol = doc().resolution().xsect().mm();
    let moved = new_points(&out, &b);
    assert!(moved.len() >= 3, "{moved:?}");
    for p in moved {
        let d = off(&b, bottom, p);
        assert!((d - 2.0).abs() <= 0.1 * tol, "{p:?}: {d}");
    }
    for v in out.vertices() {
        let p = v.point();
        if p.y < -1e-9 {
            assert!((off(&b, bottom, p) - 2.0).abs() <= 0.1 * tol, "{p:?}");
            assert!(p.x.abs() < 1e-9 || (p.x - 9.0).abs() < 1e-9, "{p:?}");
        }
    }
    assert!(total_area(&out) > total_area(&b) + 2.0 * 9.0);
}

/// A cubic whose control points lie on its chord is that line: it moves as the line does,
/// and the plate grows by exactly `9·5`.
#[test]
fn a_straight_cubic_moves_as_its_line() {
    let b = plate(
        vec![
            cubic([0.0, 0.0], [3.0, 0.0], [6.0, 0.0], [9.0, 0.0]),
            line([9.0, 0.0], [9.0, 8.0]),
            line([9.0, 8.0], [0.0, 8.0]),
            line([0.0, 8.0], [0.0, 0.0]),
        ],
        vec![],
    );
    let bottom = edge_through(&b, [4.5, 0.0, 0.0]);
    let out = natural(&b, bottom, 5.0);
    assert!(
        near_box(vbox(&out), [0.0, -5.0, 0.0, 9.0, 8.0, 0.0]),
        "{:?}",
        vbox(&out)
    );
    assert!(rel(total_area(&out), 72.0 + 45.0) < 1e-12);
    assert_eq!(counts(&out), (1, 4, 4));
    // A straight cubic side is lengthened as its line too.
    let b2 = plate(
        vec![
            line([0.0, 0.0], [9.0, 0.0]),
            cubic([9.0, 0.0], [9.0, 2.0], [9.0, 6.0], [9.0, 8.0]),
            line([9.0, 8.0], [0.0, 8.0]),
            line([0.0, 8.0], [0.0, 0.0]),
        ],
        vec![],
    );
    let bottom = edge_through(&b2, [4.5, 0.0, 0.0]);
    let out = natural(&b2, bottom, 5.0);
    assert!(rel(total_area(&out), 72.0 + 45.0) < 1e-12);
    assert_eq!(counts(&out), (1, 4, 4));
    edge_through(&out, [9.0, -2.5, 0.0]);
}

/// The cubic quarter round from `(10, 0)` to `(0, 10)`: its bottom moved down 5 keeps the
/// cubic and adds a straight edge along its tangent at `(10, 0)` down to `(10, -5)`, and the
/// face's loops, the cubic among them, are checked: the area grows by `10·5`.
#[test]
fn a_cubic_neighbour_gets_an_edge_along_its_tangent() {
    let b = plate(
        vec![
            line([0.0, 0.0], [10.0, 0.0]),
            cubic([10.0, 0.0], [10.0, 5.0], [5.0, 10.0], [0.0, 10.0]),
            line([0.0, 10.0], [0.0, 0.0]),
        ],
        vec![],
    );
    let bottom = edge_through(&b, [5.0, 0.0, 0.0]);
    let out = natural(&b, bottom, 5.0);
    assert_eq!(counts(&out), (1, 4, 4));
    edge_through(&out, [10.0, -2.5, 0.0]);
    assert!(rel(total_area(&out), total_area(&b) + 50.0) < 1e-12);
    assert_eq!(class(&out), Class::Sheet);
}

/// The upper half of the ellipse of semi-axes 5 and 3 over its diameter: the arc moved out 1
/// meets the diameter, lengthened, at `(±6, 0)` (the arc stands square to it there), and the
/// area grows by Steiner's `L·1 + π/2` (`L` the half perimeter, the arc turning half a turn).
#[test]
fn an_ellipse_arc_moves_to_its_offset() {
    let b = plate(
        vec![
            Segment::ellipse(
                Point2::new(0.0, 0.0),
                scx_num::vector2d::Vec2::new(5.0, 0.0),
                0.6,
                [Point2::new(5.0, 0.0), Point2::new(-5.0, 0.0)],
                Sense::Forward,
            ),
            line([-5.0, 0.0], [5.0, 0.0]),
        ],
        vec![],
    );
    let arc = edge_through(&b, [0.0, 3.0, 0.0]);
    let out = natural(&b, arc, 1.0);
    assert_eq!(counts(&out), (1, 2, 2));
    assert!(
        near_box(vbox(&out), [-6.0, 0.0, 0.0, 6.0, 0.0, 0.0]),
        "{:?}",
        vbox(&out)
    );
    // The half perimeter, by the midpoint rule on `|(−5 sin t, 3 cos t)|` over `[0, π]`.
    let n = 200_000;
    let h = PI / f64::from(n);
    let half: f64 = (0..n)
        .map(|i| {
            let t = (f64::from(i) + 0.5) * h;
            let (s, c) = (fmath::sin(t), fmath::cos(t));
            (25.0 * s * s + 9.0 * c * c).sqrt() * h
        })
        .sum();
    let want = 7.5 * PI + half + PI / 2.0;
    assert!(
        rel(total_area(&out), want) < 1e-7,
        "{} {want}",
        total_area(&out)
    );
    assert_eq!(class(&out), Class::Sheet);
}

/// The sheet of the parabola `y = x^2`, `x` in `[0, 1]` along u, extruded along z over
/// `[0, 1]` in v (the pin's `parabola` surface), as one NURBS face.
fn parabola_sheet() -> Brep {
    parabola_sheet_to(1.0)
}

/// [`parabola_sheet`] trimmed at `u = u1` (its surface still running to `u = 1`).
fn parabola_sheet_to(u1: f64) -> Brep {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let points = [[0.0, 0.0], [0.5, 0.0], [1.0, 1.0]]
        .iter()
        .flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 1.0]])
        .collect();
    let n = NurbsSurface::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(3, 2, points).unwrap(),
        None,
    )
    .unwrap();
    let trim = Bound::Box(Extent2d::from_bounds(0.0, 0.0, u1, 1.0).unwrap());
    let trim = (u1 < 1.0).then_some(&trim);
    with_cx(|cx| scx_make::nurbs_sheet(n, trim, cx))
        .unwrap()
        .body
}

/// The parabola's arc length from `x = 0` to `x`.
fn parabola_arc(x: f64) -> f64 {
    let t = 2.0 * x;
    0.5 * x * (1.0 + t * t).sqrt() + 0.25 * fmath::ln(t + (t * t + 1.0).sqrt())
}

/// After the pin's `extend_sheet` on one B-spline face (`one_face`, Natural): the parabola
/// sheet grown 0.75 past its `x = 1` side stays one face of four edges on the parabola, and its
/// new side lies where the arc from `x = 1` is 0.75 (closed form); past its `z = 1` side, along
/// its straight rulings, it grows by exactly 0.75.
#[test]
fn a_nurbs_sheet_grows_on_its_own_surface_by_the_length_across() {
    let b = parabola_sheet();
    let side = edge_through(&b, [1.0, 1.0, 0.5]);
    let out = natural(&b, side, 0.75);
    assert_eq!(counts(&out), (1, 4, 4));
    assert_eq!(class(&out), Class::Sheet);
    let end = vbox(&out)[3];
    assert!(
        (parabola_arc(end) - parabola_arc(1.0) - 0.75).abs() < 1e-7,
        "{end}"
    );
    for v in out.vertices() {
        let p = v.point();
        assert!((p.y - p.x * p.x).abs() < 1e-12, "{p:?}");
    }
    let top = edge_through(&b, [0.5, 0.25, 1.0]);
    let out = natural(&b, top, 0.75);
    assert_eq!(counts(&out), (1, 4, 4));
    assert_eq!(class(&out), Class::Sheet);
    assert!(
        near_box(vbox(&out), [0.0, 0.0, 0.0, 1.0, 1.0, 1.75]),
        "{:?}",
        vbox(&out)
    );
}

/// A Tangent or Curvature continuation of a B-spline face is the pin's mirror construction:
/// the sheet grows past the side as it does naturally, one face of four edges.
#[test]
fn a_nurbs_sheet_grows_tangent_or_curvature_continuous() {
    let b = parabola_sheet();
    let side = edge_through(&b, [1.0, 1.0, 0.5]);
    for how in [Continuation::Tangent, Continuation::Curvature] {
        let out = run(&b, &[side], 0.75, how)
            .unwrap_or_else(|err| panic!("{how:?}: {err}"))
            .body;
        assert_eq!(counts(&out), (1, 4, 4));
        assert_eq!(class(&out), Class::Sheet);
    }
}

/// The pin takes an edge within ten tolerances of its box side as on it (`grown_side`): an
/// edge about five tolerances inside the parabola sheet's `x = 1` side grows the sheet as the
/// side does, the arc from `x = 1` to the new side 0.75. The band is decided by an enclosed
/// bound on the surface's speed across the strip, not by samples.
#[test]
fn a_nurbs_sheet_edge_near_its_box_side_grows_as_the_side() {
    let tol = doc().resolution().xsect().mm();
    // `|S_u|` is `√5` at `x = 1`: five tolerances in space.
    let u1 = 1.0 - 5.0 * tol / 5f64.sqrt();
    let b = parabola_sheet_to(u1);
    let side = edge_through(&b, [u1, u1 * u1, 0.5]);
    let out = natural(&b, side, 0.75);
    assert_eq!(counts(&out), (1, 4, 4));
    assert_eq!(class(&out), Class::Sheet);
    let end = vbox(&out)[3];
    assert!(
        (parabola_arc(end) - parabola_arc(1.0) - 0.75).abs() < 1e-7,
        "{end}"
    );
    // Twenty tolerances in is past the band: not a side.
    let far = parabola_sheet_to(1.0 - 20.0 * tol / 5f64.sqrt());
    let u = 1.0 - 20.0 * tol / 5f64.sqrt();
    let side = edge_through(&far, [u, u * u, 0.5]);
    let err = run(&far, &[side], 0.75, Continuation::Natural).unwrap_err();
    assert!(
        matches!(
            err,
            LocalError::Unsupported(LocalCause::Extend(ExtendUnsupported::NotSide(_)))
        ),
        "{err:?}"
    );
}

/// The pin's legs arch (`brep_side_extend::legs_arch`), its top a polynomial cubic: at
/// `z = 0` and `z = 10` the leg from (5, -5) up to (5, 0), the cubic over to (-5, 0), the leg
/// down to (-5, -5), lofted: two plane legs and a NURBS top.
fn nurbs_legs_arch() -> Brep {
    use scx_make::PatchSide;
    use scx_nurbs::{KnotVector, NurbsCurve};
    let line = |a: [f64; 3], b: [f64; 3]| {
        let (a, b) = (Point3::new(a[0], a[1], a[2]), Point3::new(b[0], b[1], b[2]));
        let c = scx_curve::Line::new(a, b - a).unwrap();
        PatchSide::new(scx_curve::Curve::Line(c), Extent1d::new(0.0, 1.0).unwrap())
    };
    let section = |z: f64| {
        let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let top = NurbsCurve::new(
            knots,
            vec![
                [5.0, 0.0, z],
                [5.0, 20.0 / 3.0, z],
                [-5.0, 20.0 / 3.0, z],
                [-5.0, 0.0, z],
            ],
            None,
        )
        .unwrap();
        vec![
            line([5.0, -5.0, z], [5.0, 0.0, z]),
            PatchSide::new(
                scx_curve::Curve::Nurbs(top.into()),
                Extent1d::new(0.0, 1.0).unwrap(),
            ),
            line([-5.0, 0.0, z], [-5.0, -5.0, z]),
        ]
    };
    with_cx(|cx| {
        scx_make::loft::loft_sheet(
            &[section(0.0), section(10.0)],
            1,
            [scx_make::loft::Leave::default(); 2],
            cx,
        )
    })
    .unwrap()
    .body
}

fn planes(b: &Brep) -> usize {
    b.faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .count()
}

/// Ported from the pin (`the_whole_top_rises_from_the_arc_or_a_leg`): the arch extended 5 at
/// its top, picked on the curved top's edge or on a leg's, rises whole to `z = 15`; the legs
/// stay planes, each seam one edge, the bottom where it was.
#[test]
fn the_whole_top_of_a_legs_arch_rises_from_the_top_or_a_leg() {
    let b = nurbs_legs_arch();
    assert_eq!(counts(&b), (3, 10, 8));
    assert_eq!(planes(&b), 2);
    for through in [[0.0, 5.0, 10.0], [5.0, -2.5, 10.0]] {
        let e = edge_through(&b, through);
        let out = run(&b, &[e], 5.0, Continuation::Natural)
            .unwrap_or_else(|err| panic!("{through:?}: {err}"))
            .body;
        assert_eq!(counts(&out), (3, 10, 8), "{through:?}");
        assert_eq!(planes(&out), 2, "{through:?}");
        assert_eq!(class(&out), Class::Sheet, "{through:?}");
        for v in out.vertices() {
            let z = v.point().z;
            assert!(
                z.abs() < 1e-9 || (z - 15.0).abs() < 1e-9,
                "{through:?}: z {z}"
            );
        }
        for p in [
            [5.0, 0.0, 12.5],
            [-5.0, 0.0, 12.5],
            [5.0, -2.5, 15.0],
            [0.0, 5.0, 15.0],
            [-5.0, -2.5, 15.0],
            [5.0, -2.5, 0.0],
        ] {
            edge_through(&out, p);
        }
    }
}

/// Ported from the pin (`a_legs_outer_edge_is_refused`): a leg's outer edge does not run on
/// into the curved top.
#[test]
fn a_legs_outer_edge_is_unsupported() {
    let b = nurbs_legs_arch();
    let e = edge_through(&b, [5.0, -5.0, 5.0]);
    let err = run(&b, &[e], 5.0, Continuation::Natural).unwrap_err();
    assert!(
        matches!(err, LocalError::Unsupported(LocalCause::Extend(_))),
        "{err:?}"
    );
}
