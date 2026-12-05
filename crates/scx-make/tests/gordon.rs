// Written for solidcorex. Apache-2.0.
//! Gordon surfaces (research 75 `MK11b`) judged against truth:
//!
//! - a network of lines on a hyperbolic paraboloid is the bilinear patch exactly, a curve
//!   given backwards included;
//! - a network of parabolas on `z = x^2 - y^2`, unevenly spaced, is that surface exactly;
//! - arcs and lines give the exact cylinder, the arcs' weights carried into the lines;
//! - a network whose crossings are not at common parameters is refitted, its curves proved
//!   within the zone and sampled on it;
//! - one curve across two sections builds through all three, exact or refitted, and is
//!   refused across opposite ends or an end and partway;
//! - a family's size, a pair not crossing or crossing twice and crossings out of order are
//!   refused, as are curves running together; a curve past the outer curves is cut at its
//!   outer crossings; the stop and the budget are honoured.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4};
use scx_brep::op::PlainCx;
use std::sync::Arc;

use scx_brep::{Brep, Document, FaceId};
use scx_curve::{Circle, Curve, Line};
use scx_make::{GordonFaces, GordonFit, PatchError, PatchRefusal, PatchSide, gordon};
use scx_num::budget::Stop;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::NurbsSurface;
use scx_surface::Surface;
use scx_surface::certificate::SpanBound;

fn doc() -> Document {
    Document::default()
}

fn zone() -> f64 {
    doc().resolution().zone().mm()
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn line(a: Point3, b: Point3) -> PatchSide {
    PatchSide::new(
        Curve::Line(Line::through(a, b).unwrap()),
        Extent1d::new(0.0, 1.0).unwrap(),
    )
}

/// The quadratic Bezier curve of three points.
fn quadratic(a: Point3, b: Point3, c: Point3) -> PatchSide {
    let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let c = NurbsCurve::new(k, vec![a.to_array(), b.to_array(), c.to_array()], None).unwrap();
    PatchSide::new(Curve::Nurbs(Arc::new(c)), Extent1d::new(0.0, 1.0).unwrap())
}

/// The arc of radius `r` about the z axis at height `z`, from angle `a0` to `a1`.
fn arc(z: f64, r: f64, a0: f64, a1: f64) -> PatchSide {
    let frame = Frame::new(
        p(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    PatchSide::new(
        Curve::Circle(Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap()),
        Extent1d::new(a0, a1).unwrap(),
    )
}

fn nurbs_of(body: &Brep, f: FaceId) -> NurbsSurface<3> {
    match body.face(f).unwrap().surface() {
        Surface::Nurbs(n) => (**n).clone(),
        other => panic!("not a NURBS face: {other:?}"),
    }
}

fn at(s: &NurbsSurface<3>, u: f64, v: f64) -> Point3 {
    Point3::from_array(s.point([u, v], [Approach::Above; 2]).unwrap())
}

fn bounded(b: SpanBound) -> f64 {
    match b {
        SpanBound::Bounded(x) => x.mm(),
        SpanBound::Unbounded => panic!("unbounded"),
    }
}

fn made(us: &[PatchSide], vs: &[PatchSide]) -> (NurbsSurface<3>, GordonFaces) {
    let m = gordon(us, vs, &mut PlainCx::new().cx(&doc())).unwrap();
    let s = nurbs_of(&m.body, m.faces.face);
    (s, m.faces)
}

#[track_caller]
fn all_within(f: &GordonFaces) {
    for &b in f.us.iter().chain(&f.vs) {
        assert!(bounded(b) <= zone(), "{b:?}");
    }
}

fn grid() -> impl Iterator<Item = (f64, f64)> {
    (0..=10).flat_map(|i| (0..=10).map(move |j| (f64::from(i) / 10.0, f64::from(j) / 10.0)))
}

#[test]
fn a_network_of_lines_is_the_bilinear_patch() {
    // z = x y over [0, 2] x [0, 1]; the middle v-curve given backwards.
    let us: Vec<_> = [0.0, 0.5, 1.0]
        .iter()
        .map(|&y| line(p(0.0, y, 0.0), p(2.0, y, 2.0 * y)))
        .collect();
    let vs = vec![
        line(p(0.0, 0.0, 0.0), p(0.0, 1.0, 0.0)),
        line(p(1.0, 1.0, 1.0), p(1.0, 0.0, 0.0)),
        line(p(2.0, 0.0, 0.0), p(2.0, 1.0, 2.0)),
    ];
    let (s, f) = made(&us, &vs);
    assert_eq!(f.fit, GordonFit::Exact);
    all_within(&f);
    for (u, v) in grid() {
        let got = at(&s, u, v);
        let want = p(2.0 * u, v, 2.0 * u * v);
        assert!(got.distance(want) <= 1e-12, "{u} {v}: {got:?}");
    }
}

#[test]
fn a_network_of_parabolas_is_its_quadric() {
    // z = x^2 - y^2 over [-1, 1]^2, the v-curves at x = -1, 0.5, 1.
    let us: Vec<_> = [-1.0, 0.0, 1.0]
        .iter()
        .map(|&y| {
            let yy = y * y;
            quadratic(
                p(-1.0, y, 1.0 - yy),
                p(0.0, y, -1.0 - yy),
                p(1.0, y, 1.0 - yy),
            )
        })
        .collect();
    let vs: Vec<_> = [-1.0, 0.5, 1.0]
        .iter()
        .map(|&x| {
            let xx = x * x;
            quadratic(
                p(x, -1.0, xx - 1.0),
                p(x, 0.0, xx + 1.0),
                p(x, 1.0, xx - 1.0),
            )
        })
        .collect();
    let (s, f) = made(&us, &vs);
    assert_eq!(f.fit, GordonFit::Exact);
    all_within(&f);
    for (u, v) in grid() {
        let q = at(&s, u, v);
        assert!((q.x - (2.0 * u - 1.0)).abs() <= 1e-12);
        assert!((q.y - (2.0 * v - 1.0)).abs() <= 1e-12);
        assert!(
            (q.z - (q.x * q.x - q.y * q.y)).abs() <= 1e-12,
            "{u} {v}: {q:?}"
        );
    }
}

#[test]
fn arcs_and_lines_give_the_exact_cylinder() {
    let r = 2.0;
    let us: Vec<_> = [0.0, 1.0, 3.0]
        .iter()
        .map(|&z| arc(z, r, 0.0, FRAC_PI_2))
        .collect();
    let vs: Vec<_> = [0.0, FRAC_PI_4, FRAC_PI_2]
        .iter()
        .map(|&a| {
            let (x, y) = (r * scx_num::fmath::cos(a), r * scx_num::fmath::sin(a));
            line(p(x, y, 0.0), p(x, y, 3.0))
        })
        .collect();
    let (s, f) = made(&us, &vs);
    assert_eq!(f.fit, GordonFit::Exact);
    all_within(&f);
    for (u, v) in grid() {
        let q = at(&s, u, v);
        let radius = scx_num::fmath::hypot(q.x, q.y);
        assert!((radius - r).abs() <= 1e-12, "{u} {v}: {radius}");
        assert!((-1e-12..=3.0 + 1e-12).contains(&q.z));
    }
}

#[test]
fn crossings_off_common_parameters_are_refitted() {
    // z = x y; the middle v-curve slants, so the u-curves cross it at x = 0.2, 0.5, 0.8.
    let us: Vec<_> = [0.0, 1.0, 2.0]
        .iter()
        .map(|&y| line(p(0.0, y, 0.0), p(1.0, y, y)))
        .collect();
    let slant = |y: f64| p(0.2 + 0.3 * y, y, (0.2 + 0.3 * y) * y);
    // The quadratic through slant(0), slant(1), slant(2) at 0, 1/2, 1 is slant itself.
    let mid = {
        let (a, m, b) = (slant(0.0), slant(1.0), slant(2.0));
        p(
            2.0 * m.x - 0.5 * (a.x + b.x),
            2.0 * m.y - 0.5 * (a.y + b.y),
            2.0 * m.z - 0.5 * (a.z + b.z),
        )
    };
    let vs = vec![
        line(p(0.0, 0.0, 0.0), p(0.0, 2.0, 0.0)),
        quadratic(slant(0.0), mid, slant(2.0)),
        line(p(1.0, 0.0, 0.0), p(1.0, 2.0, 2.0)),
    ];
    let (s, f) = made(&us, &vs);
    let GordonFit::Refitted { points } = f.fit else {
        panic!("not refitted: {:?}", f.fit);
    };
    assert!(points >= 8);
    all_within(&f);
    // Sampled: the middle u-curve's iso-curve is on the line y = 1, z = x, and the middle
    // v-curve's (at the mean crossing, u = 0.5) on the slant.
    let tol = zone() + 1e-12;
    for i in 0..=100 {
        let t = f64::from(i) / 100.0;
        let q = at(&s, t, 0.5);
        assert!(
            (q.y - 1.0).abs() <= tol && (q.z - q.x).abs() <= tol,
            "{q:?}"
        );
        let q = at(&s, 0.5, t);
        let want = slant(q.y);
        assert!(q.distance(want) <= 2.0 * tol, "{q:?} {want:?}");
    }
}

fn square(n: usize) -> (Vec<PatchSide>, Vec<PatchSide>) {
    let at = |i: usize| i as f64 / (n - 1) as f64;
    let us = (0..n)
        .map(|i| line(p(0.0, at(i), 0.0), p(1.0, at(i), 0.0)))
        .collect();
    let vs = (0..n)
        .map(|i| line(p(at(i), 0.0, 0.0), p(at(i), 1.0, 0.0)))
        .collect();
    (us, vs)
}

fn refusal(us: &[PatchSide], vs: &[PatchSide]) -> PatchRefusal {
    match gordon(us, vs, &mut PlainCx::new().cx(&doc())) {
        Err(PatchError::Refused(r)) => r,
        other => panic!("not refused: {:?}", other.map(|m| m.faces)),
    }
}

#[test]
fn a_flat_square_network_is_its_square() {
    let (us, vs) = square(4);
    let (s, f) = made(&us, &vs);
    assert_eq!(f.fit, GordonFit::Exact);
    all_within(&f);
    for (u, v) in grid() {
        assert!(at(&s, u, v).distance(p(u, v, 0.0)) <= 1e-12);
    }
}

/// One curve each way is refused; one curve across two or more builds
/// (`one_curve_across_two_sections_builds_through_all_three`).
#[test]
fn one_curve_each_way_is_refused() {
    let (us, vs) = square(3);
    assert_eq!(
        refusal(&us[..1], &vs[..1]),
        PatchRefusal::Curves { us: 1, vs: 1 }
    );
}

#[test]
fn a_pair_that_does_not_cross_once_is_refused() {
    let (us, mut vs) = square(3);
    vs[1] = line(p(0.5, 0.0, 1.0), p(0.5, 1.0, 1.0));
    assert_eq!(
        refusal(&us, &vs),
        PatchRefusal::Crossings {
            u: 0,
            v: 1,
            count: 0
        }
    );
    // The middle v-curve bends back across the middle u-curve: twice.
    let (us, mut vs) = square(3);
    vs[1] = quadratic(p(0.4, 0.0, 0.0), p(0.5, 2.0, 0.0), p(0.6, 0.0, 0.0));
    assert!(matches!(
        refusal(&us, &vs),
        PatchRefusal::Crossings { count: 2, .. }
    ));
}

#[test]
fn curves_running_together_are_refused() {
    let (us, mut vs) = square(3);
    vs[1] = line(p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0));
    assert_eq!(refusal(&us, &vs), PatchRefusal::Touching { u: 0, v: 1 });
}

#[test]
fn crossings_out_of_order_are_refused() {
    let (us, mut vs) = square(3);
    vs.swap(1, 2);
    assert_eq!(refusal(&us, &vs), PatchRefusal::Order(0));
}

/// Curves that run on past the outer curves of the other family are cut at their outer
/// crossings, as the pin's network runs each curve from its first crossing to its last
/// (#24482): a middle u-curve from x = -0.5, an outer one on to x = 1.5 and an outer v-curve
/// from y = -1 give the unit square, its corners the outer crossings.
#[test]
fn curves_running_past_the_outer_curves_are_cut_at_their_crossings() {
    let (mut us, mut vs) = square(3);
    us[1] = line(p(-0.5, 0.5, 0.0), p(1.0, 0.5, 0.0));
    us[2] = line(p(0.0, 1.0, 0.0), p(1.5, 1.0, 0.0));
    vs[0] = line(p(0.0, -1.0, 0.0), p(0.0, 1.0, 0.0));
    let (s, f) = made(&us, &vs);
    all_within(&f);
    let corners: Vec<Point3> = [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0), (1.0, 1.0)]
        .iter()
        .map(|&(u, v)| at(&s, u, v))
        .collect();
    for c in [
        p(0.0, 0.0, 0.0),
        p(1.0, 0.0, 0.0),
        p(0.0, 1.0, 0.0),
        p(1.0, 1.0, 0.0),
    ] {
        assert!(
            corners.iter().any(|q| q.distance(c) <= zone()),
            "{c:?} not a corner of {corners:?}"
        );
    }
    for (u, v) in grid() {
        let q = at(&s, u, v);
        assert!(q.z.abs() <= zone(), "{q:?}");
        assert!(
            (-zone()..=1.0 + zone()).contains(&q.x) && (-zone()..=1.0 + zone()).contains(&q.y),
            "{q:?}"
        );
    }
}

#[test]
fn the_stop_and_the_budget_are_honoured() {
    let (us, vs) = square(3);
    let stop = Stop::new();
    stop.set();
    let got = gordon(&us, &vs, &mut PlainCx::new().cx_stopping(&doc(), &stop));
    assert!(matches!(got, Err(PatchError::Stopped)));
    let got = gordon(&us, &vs, &mut PlainCx::with_budget(5).cx(&doc()));
    assert!(matches!(got, Err(PatchError::Exhausted(_))));
}

/// A side collapsed to the point `c` (the pin's `PointCurve`).
fn apex(c: Point3) -> PatchSide {
    let k = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let c = NurbsCurve::new(k, vec![c.to_array(), c.to_array()], None).unwrap();
    PatchSide::new(Curve::Nurbs(Arc::new(c)), Extent1d::new(0.0, 1.0).unwrap())
}

/// The area of `s` by the midpoint rule on an `n` by `n` grid, the derivatives by central
/// differences.
fn area(s: &NurbsSurface<3>, n: u32) -> f64 {
    let h = 1.0 / f64::from(n);
    let mut a = 0.0;
    for i in 0..n {
        for j in 0..n {
            let (x, y) = (h * (f64::from(i) + 0.5), h * (f64::from(j) + 0.5));
            let su = (at(s, x + h / 4.0, y) - at(s, x - h / 4.0, y)) * (2.0 / h);
            let sv = (at(s, x, y + h / 4.0) - at(s, x, y - h / 4.0)) * (2.0 / h);
            a += su.cross(sv).length() * h * h;
        }
    }
    a
}

/// The pin's `three_sides_collapse_one_to_a_point`: a triangle of lines and a quarter disc (two
/// radii and the arc, the apex at the centre), one side a point, are filled flat, the whole
/// patch on their plane, the collapsed side at the apex, with the triangle's and the quarter
/// disc's areas; the point given as a v-curve makes the same patch.
#[test]
fn three_sides_collapse_one_to_a_point() {
    let (a, b, c) = (p(0.0, 0.0, 2.0), p(10.0, 0.0, 2.0), p(4.0, 8.0, 2.0));
    let (s, f) = made(&[line(a, b), apex(c)], &[line(a, c), line(c, b)]);
    all_within(&f);
    for (u, v) in grid() {
        let q = at(&s, u, v);
        assert!((q.z - 2.0).abs() < 1e-9, "{q:?} off the plane");
    }
    let corners = [
        at(&s, 0.0, 0.0),
        at(&s, 1.0, 0.0),
        at(&s, 0.0, 1.0),
        at(&s, 1.0, 1.0),
    ];
    assert_eq!(
        corners.iter().filter(|q| q.distance(c) < 1e-12).count(),
        2,
        "two corners at the apex: {corners:?}"
    );
    let tri = area(&s, 200);
    assert!((tri - 40.0).abs() < 1e-3, "triangle area {tri}");
    // The quarter disc of radius 10 about the origin.
    let r = 10.0;
    let o = p(0.0, 0.0, 0.0);
    let (s, f) = made(
        &[arc(0.0, r, 0.0, FRAC_PI_2), apex(o)],
        &[line(o, p(r, 0.0, 0.0)), line(p(0.0, r, 0.0), o)],
    );
    all_within(&f);
    for (u, v) in grid() {
        let q = at(&s, u, v);
        let len = q.to_vec().length();
        assert!(
            q.z.abs() < 1e-9 && len <= r + 1e-4,
            "{q:?} off the quarter disc"
        );
    }
    let quarter = area(&s, 200);
    let want = core::f64::consts::PI * r * r / 4.0;
    assert!(
        (quarter - want).abs() < 2e-3 * want,
        "quarter disc area {quarter} vs {want}"
    );
    let (s2, _) = made(
        &[line(o, p(r, 0.0, 0.0)), line(p(0.0, r, 0.0), o)],
        &[arc(0.0, r, 0.0, FRAC_PI_2), apex(o)],
    );
    assert!((area(&s2, 200) - quarter).abs() < 1e-6);
}

/// The pin's `misplaced_points_are_refused` for a network: two points, a point in each
/// family, and a point between two curves of its family are refused.
#[test]
fn misplaced_points_are_refused() {
    let (a, b, c) = (p(0.0, 0.0, 0.0), p(10.0, 0.0, 0.0), p(4.0, 8.0, 0.0));
    assert_eq!(
        refusal(&[line(a, b), apex(c)], &[apex(a), line(c, b)]),
        PatchRefusal::PointMisplaced
    );
    assert_eq!(
        refusal(&[apex(a), apex(c)], &[line(a, c), line(c, b)]),
        PatchRefusal::PointMisplaced
    );
    let (us, vs) = square(3);
    let mid = [us[0].clone(), apex(p(0.5, 0.5, 0.0)), us[2].clone()];
    assert_eq!(refusal(&mid, &vs), PatchRefusal::PointInside(1));
}

/// The arch in the plane `x` from `(x, 0, 0)` to `(x, 10, 0)`, its top `(x, 5, 3)`.
fn arch(x: f64) -> PatchSide {
    quadratic(p(x, 0.0, 0.0), p(x, 5.0, 6.0), p(x, 10.0, 0.0))
}

/// A family of one curve (the pin's `network_params` with one crossing, #24164): two
/// sections and one arch across them, at the sections' starts or partway along both. The
/// surface runs through both sections and the arch, each proved within the zone, its top on
/// it. Given the other way round (the arch the only u-curve), the same surface swapped.
#[test]
fn one_curve_across_two_sections_builds_through_all_three() {
    let sections = || {
        vec![
            line(p(0.0, 0.0, 0.0), p(10.0, 0.0, 0.0)),
            line(p(0.0, 10.0, 0.0), p(10.0, 10.0, 0.0)),
        ]
    };
    for x in [0.0, 4.0] {
        let (s, f) = made(&sections(), &[arch(x)]);
        all_within(&f);
        assert_eq!((f.us.len(), f.vs.len()), (2, 1));
        assert_eq!(f.fit, GordonFit::Exact);
        assert!(at(&s, x / 10.0, 0.5).distance(p(x, 5.0, 3.0)) <= zone());
        for (u, v) in grid() {
            let q = at(&s, u, v);
            assert!(
                (q.x - 10.0 * u).abs() <= zone(),
                "x = {x}: {q:?} at {u}, {v}"
            );
        }
        let (t, g) = made(&[arch(x)], &sections());
        all_within(&g);
        assert_eq!((g.us.len(), g.vs.len()), (1, 2));
        for (u, v) in grid() {
            assert!(at(&t, v, u).distance(at(&s, u, v)) <= zone());
        }
    }
}

/// Sections crossed at different places are placed through their mean and refitted, each
/// curve proved within the zone: the arch at x = 4 crosses the first section 0.4 along it
/// and the second, from x = 2, 0.2 along.
#[test]
fn one_curve_across_sections_crossed_at_different_places_is_refitted() {
    let sections = [
        line(p(0.0, 0.0, 0.0), p(10.0, 0.0, 0.0)),
        line(p(2.0, 10.0, 0.0), p(12.0, 10.0, 0.0)),
    ];
    let (s, f) = made(&sections, &[arch(4.0)]);
    all_within(&f);
    assert!(matches!(f.fit, GordonFit::Refitted { .. }), "{:?}", f.fit);
    assert!(at(&s, 0.3, 0.5).distance(p(4.0, 5.0, 3.0)) <= zone());
}

/// One curve across the start of one section and the end of the other cannot line them up
/// (#24164): refused, naming the curve. Across the end of one and partway along the other,
/// likewise.
#[test]
fn one_curve_across_opposite_ends_or_an_end_and_partway_is_refused() {
    let opposite = [
        line(p(0.0, 0.0, 0.0), p(10.0, 0.0, 0.0)),
        line(p(-10.0, 10.0, 0.0), p(0.0, 10.0, 0.0)),
    ];
    assert_eq!(
        refusal(&opposite, &[arch(0.0)]),
        PatchRefusal::CrossOppositeEnds { curve: 2 }
    );
    assert_eq!(
        refusal(&[arch(0.0)], &opposite),
        PatchRefusal::CrossOppositeEnds { curve: 0 }
    );
    let mixed = [
        line(p(0.0, 0.0, 0.0), p(10.0, 0.0, 0.0)),
        line(p(-5.0, 10.0, 0.0), p(5.0, 10.0, 0.0)),
    ];
    assert_eq!(
        refusal(&mixed, &[arch(0.0)]),
        PatchRefusal::CrossEndAndPartway
    );
}
