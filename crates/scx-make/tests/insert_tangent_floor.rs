// Written for solidcorex. Apache-2.0.
//! A bin's insert whose spline top meets the pocket's floor tangentially along the far wall,
//! where that line touches a corner round at its end, joins its bin (the pin's #18064 cases,
//! its curve/edge tangency witness). The volume is the closed form the pin's test checks.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]
// The operands' geometry and the closed form, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_make::{Span, extrude};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

const fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// `region`'s profile placed in `frame`, extruded along its z from 0 to `h`.
fn prism(frame: &Frame, outer: Vec<Segment>, h: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(outer, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(h));
    extrude(&region, frame, span, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// `q` in `frame`'s `x, y` coordinates.
fn local(frame: &Frame, q: Point3) -> Point2 {
    let d = q - frame.origin();
    p(d.dot(frame.x().as_vec()), d.dot(frame.y().as_vec()))
}

fn lines(frame: &Frame, q: &[Point3]) -> Vec<Segment> {
    let n = q.len();
    (0..n)
        .map(|i| Segment::line(local(frame, q[i]), local(frame, q[(i + 1) % n])))
        .collect()
}

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    let body = boolean(a, b, op, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    scx_check::contract(&body, &mut PlainCx::new().cx(&doc), Contacts::Radial).unwrap();
    body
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

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

/// The pin's bin: a 168 x 252 x 35 block with a pocket from z = 7 up, its walls x = 2.85 and
/// 165.15, y = 2.85 and 249.15, its corners rounds of radius 1.15 about (4, 4), (4, 248),
/// (164, 4) and (164, 248).
fn pocketed_bin() -> Brep {
    let (x0, x1, y0, y1, r) = (2.85, 165.15, 2.85, 249.15, 1.15);
    let arc = |c: [f64; 2], from: f64| {
        let at = |t: f64| p(c[0] + r * t.cos(), c[1] + r * t.sin());
        Segment::arc(p(c[0], c[1]), at(from), at(from + PI / 2.0), Sense::Forward)
    };
    let outline = vec![
        Segment::line(p(x0 + r, y0), p(x1 - r, y0)),
        arc([x1 - r, y0 + r], -PI / 2.0),
        Segment::line(p(x1, y0 + r), p(x1, y1 - r)),
        arc([x1 - r, y1 - r], 0.0),
        Segment::line(p(x1 - r, y1), p(x0 + r, y1)),
        arc([x0 + r, y1 - r], PI / 2.0),
        Segment::line(p(x0, y1 - r), p(x0, y0 + r)),
        arc([x0 + r, y0 + r], PI),
    ];
    let up = Frame::new(
        Point3::new(0.0, 0.0, 7.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let pocket = prism(&up, outline, 35.0);
    let block = prism(
        &Frame::WORLD,
        vec![
            Segment::line(p(0.0, 0.0), p(168.0, 0.0)),
            Segment::line(p(168.0, 0.0), p(168.0, 252.0)),
            Segment::line(p(168.0, 252.0), p(0.0, 252.0)),
            Segment::line(p(0.0, 252.0), p(0.0, 0.0)),
        ],
        35.0,
    );
    run(&block, &pocket, BooleanOp::Subtract)
}

/// The top of the insert: the quadratic from (y, z) = (2.85, 28) through the control point
/// (`ym`, 7) to (249.15, 7), tangent there to the floor z = 7, as (y, height above the
/// floor, dy/dt) at `t`.
fn insert_top(ym: f64, t: f64) -> [f64; 3] {
    let (y0, y1) = (2.85, 249.15);
    let u = 1.0 - t;
    let y = u * u * y0 + 2.0 * t * u * ym + t * t * y1;
    let dy = 2.0 * (1.0 - t) * (ym - y0) + 2.0 * t * (y1 - ym);
    [y, 21.0 * u * u, dy]
}

/// The parameter of `insert_top` at `y`.
fn insert_top_at(ym: f64, y: f64) -> f64 {
    let (y0, y1) = (2.85_f64, 249.15_f64);
    let (a, b, c) = (y0 - 2.0 * ym + y1, 2.0 * (ym - y0), y0 - y);
    (-b + (b * b - 4.0 * a * c).sqrt()) / (2.0 * a)
}

/// The insert against the pocket's wall x = 2.85: a prism along y from 2.85 to 249.15 whose
/// section is the quadrilateral of the wall from z = 7 to 28, the floor out to x = 26.868841
/// and a side up to x = 9.247749 at z = 28, less the region above `insert_top` (the
/// quadratic raised to the cubic of the same curve). Its top meets the floor tangentially
/// along y = 249.15, which touches the corner round there at its end.
fn insert_flush_with_a_wall(ym: f64) -> Brep {
    let (f, top) = (7.0, 28.0);
    let along_y = Frame::new(
        Point3::new(0.0, 2.85, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let section = [
        Point3::new(2.85, 2.85, f),
        Point3::new(26.868841, 2.85, f),
        Point3::new(9.247749, 2.85, top),
        Point3::new(2.85, 2.85, top),
    ];
    let body = prism(&along_y, lines(&along_y, &section), 246.3);
    let along_x = Frame::new(
        Point3::new(-5.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let at = |y: f64, z: f64| local(&along_x, Point3::new(-5.0, y, z));
    let (a, m, b) = ([2.85, top], [ym, f], [249.15, f]);
    let third = |s: [f64; 2]| {
        [
            s[0] + 2.0 / 3.0 * (m[0] - s[0]),
            s[1] + 2.0 / 3.0 * (m[1] - s[1]),
        ]
    };
    let (c1, c2) = (third(a), third(b));
    let above = vec![
        Segment::cubic(
            at(a[0], a[1]),
            at(c1[0], c1[1]),
            at(c2[0], c2[1]),
            at(b[0], b[1]),
        ),
        Segment::line(at(b[0], b[1]), at(249.15, top)),
        Segment::line(at(249.15, top), at(a[0], a[1])),
    ];
    let cut = prism(&along_x, above, 200.0);
    run(&body, &cut, BooleanOp::Subtract)
}

/// `f` integrated over [a, b] by Simpson's rule on `n` (even) intervals.
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64, n: u32) -> f64 {
    let h = (b - a) / f64::from(n);
    let inner: f64 = (1..n)
        .map(|i| f(a + f64::from(i) * h) * if i % 2 == 1 { 4.0 } else { 2.0 })
        .sum();
    (f(a) + f(b) + inner) * h / 3.0
}

/// The join of `insert_flush_with_a_wall(ym)` into `pocketed_bin`: the bin and the insert less
/// what they share, the insert's corners inside the walls outside the two rounds, its full
/// section there, of height the top's.
fn joins_its_bin(ym: f64) {
    let r = 1.15_f64;
    let width = |dy: f64| 4.0 - (r * r - dy * dy).max(0.0).sqrt() - 2.85;
    let shared_over = |ya: f64, yb: f64, centre: f64| {
        simpson(
            |t| {
                let [y, h, dy] = insert_top(ym, t);
                width(y - centre) * h * dy
            },
            insert_top_at(ym, ya),
            insert_top_at(ym, yb),
            200_000,
        )
    };
    let shared = shared_over(2.85, 4.0, 4.0) + shared_over(248.0, 249.15, 248.0);
    let bin = pocketed_bin();
    let insert = insert_flush_with_a_wall(ym);
    let want = volume(&bin) + volume(&insert) - shared;
    let joined = run(&bin, &insert, BooleanOp::Union);
    let v = volume(&joined);
    // The bin's 15 faces with the insert's top and slanted side. One edge and one vertex
    // more than the pin's [17, 41, 27]: the insert's own subtraction ends the curve where its
    // top meets its slanted side 0.004 short of the floor's corner, within 2e-8 of the floor
    // (that vertex's recorded accuracy), and an edge along the floor runs on to the corner.
    assert_eq!(counts(&joined), [17, 42, 28]);
    assert!(
        (v - want).abs() <= 1e-9 * want,
        "volume {v}, closed form {want}"
    );
}

/// #18064: the insert's top meets the floor tangentially along the far wall y = 249.15, which
/// is tangent to the corner round about (4, 248) at its end (4, 249.15); the curve where the
/// top crosses the round runs within 1e-10 of the round's floor edge for 0.027 before it ends
/// there. The join holds that run as the one contact at the round's end vertex.
#[test]
fn an_insert_whose_top_is_tangent_to_the_floor_at_a_corner_round_joins_its_bin() {
    joins_its_bin(200.0);
}

/// The same insert with its top's control point at y = 100: ten times flatter where it meets
/// the floor, so the crossing curve stays near the round's floor edge for longer.
#[test]
fn an_insert_whose_flatter_top_is_tangent_to_the_floor_at_a_corner_round_joins_its_bin() {
    joins_its_bin(100.0);
}
