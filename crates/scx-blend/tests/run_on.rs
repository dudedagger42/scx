// Written for solidcorex. Apache-2.0.
//! A round that runs on into an earlier round's end arc (row `BL41`) against its closed form.
//!
//! A box 60 × 40 × 20 takes `r = 5` on its top back edge (`y = 40`, `z = 20`), then `r = 3`
//! on a top side edge (`x = 60` or its mirror `x = 0`), which now ends at `y = 35` on the
//! first round's end arc. The edge continuing it there (the arc) turns down into the side
//! face, away from the edge continued and toward the round's side, so the part falls away
//! from the round run on: the rolling ball runs on past the vertex until it leaves the
//! material, and the round ends on the first round's cylinder, not on a cap.
//!
//! The truth: the box less the first round's corner `(1 − π/4) 25 · 60`, less the second's
//! section `(1 − π/4) 9` over `0 ≤ y ≤ 35` and, past `y = 35`, its corner square under the
//! first round's top `z = 15 + √(25 − (y − 35)²)`: at a height `h` above `z = 17` the part
//! of the square outside the ball's circle is
//! `A(h) = 3h − (h/2 √(9 − h²) + 9/2 asin(h/3))`, integrated over `y` up to `35 + √21`,
//! where the top meets `z = 17` (the test's own quadrature, Gauss–Legendre on a change of
//! variable that takes off the square root at the far end).
//!
//! A wall running on into a quarter cylinder (the same run-on, turned to stand on the
//! wall) meets its own run-on's closed form.
//!
//! Both sides build (the `x = 60` side's rails sit on the round's seam, where its closed
//! form reads either turn) and meet the truth.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::FRAC_PI_4;

use scx_blend::{BlendAsk, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::asin;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn block() -> Brep {
    let doc = Document::default();
    let c = [
        Point2::new(0.0, 0.0),
        Point2::new(60.0, 0.0),
        Point2::new(60.0, 40.0),
        Point2::new(0.0, 40.0),
    ];
    let segs = (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(20.0)), &doc)
        .unwrap()
        .body
}

/// The edge whose middle is nearest `at`.
fn edge_at(body: &Brep, at: [f64; 3]) -> EdgeId {
    let at = Point3::new(at[0], at[1], at[2]);
    body.edges()
        .filter_map(|e| {
            if let EdgeShape::Curve { curve, interval } = e.shape() {
                Some(((curve.point(interval.mid()) - at).length(), e.id()))
            } else {
                None
            }
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap()
        .1
}

fn round(body: &Brep, at: [f64; 3], r: f64) -> Brep {
    try_round(body, at, r).unwrap()
}

fn try_round(body: &Brep, at: [f64; 3], r: f64) -> Result<Brep, InsertError> {
    let e = edge_at(body, at);
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: vec![e],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    blend(body, &[ask], &mut cx).map(|b| b.done.body)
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

/// The part of the corner square `3 × h` outside the ball's circle of radius 3.
fn outside(h: f64) -> f64 {
    let h = h.clamp(0.0, 3.0);
    3.0 * h - (0.5 * h * (9.0 - h * h).max(0.0).sqrt() + 4.5 * asin(h / 3.0))
}

/// The run-on's volume past `y = 35`: `∫ A(15 + √(25 − s²) − 17) ds` over `0 ≤ s ≤ √21`,
/// with `s = √21 (1 − w²)` so the integrand is smooth in `w` at the far end.
fn past_the_vertex() -> f64 {
    let end = 21.0_f64.sqrt();
    let f = |w: f64| {
        let s = end * (1.0 - w * w);
        let h = (25.0 - s * s).max(0.0).sqrt() - 2.0;
        outside(h) * end * 2.0 * w
    };
    gauss(f)
}

/// `∫ f` over `0 ≤ u ≤ 1`, composite Gauss–Legendre: 5 points on each of 400 panels.
fn gauss(f: impl Fn(f64) -> f64) -> f64 {
    let (x, wt) = (
        [
            0.0,
            0.538_469_310_105_683_1,
            -0.538_469_310_105_683_1,
            0.906_179_845_938_664,
            -0.906_179_845_938_664,
        ],
        [
            0.568_888_888_888_888_9,
            0.478_628_670_499_366_5,
            0.478_628_670_499_366_5,
            0.236_926_885_056_189_1,
            0.236_926_885_056_189_1,
        ],
    );
    let n = 400;
    let mut sum = 0.0;
    for k in 0..n {
        let (a, b) = (f64::from(k) / f64::from(n), f64::from(k + 1) / f64::from(n));
        let (m, r) = (0.5 * (a + b), 0.5 * (b - a));
        for i in 0..5 {
            sum += wt[i] * f(m + r * x[i]) * r;
        }
    }
    sum
}

fn truth() -> f64 {
    let corner = |r: f64| (1.0 - FRAC_PI_4) * r * r;
    60.0 * 40.0 * 20.0 - corner(5.0) * 60.0 - corner(3.0) * 35.0 - past_the_vertex()
}

fn run_on(x: f64) -> Brep {
    let b = round(&block(), [30.0, 40.0, 20.0], 5.0);
    round(&b, [x, 20.0, 20.0], 3.0)
}

#[test]
fn the_round_runs_on_into_the_earlier_round_on_either_side() {
    let want = truth();
    for x in [60.0, 0.0] {
        let b = run_on(x);
        // the block's six faces, the first round and the second, with no cap
        assert_eq!(b.faces().count(), 8, "x = {x}");
        let got = vol(&b);
        assert!(
            ((got - want) / want).abs() <= 1e-9,
            "x = {x}: volume {got}, want {want}"
        );
    }
}

/// A wall along `y = 0` running on into a quarter cylinder about `(10, 5)` of radius 5,
/// closed by two lines, 4 high: the top edge along the line runs on tangentially into the
/// arc at `(10, 0, 4)`, which turns into the top (the face the two share) toward the round.
fn line_and_arc() -> Brep {
    let doc = Document::default();
    let segs = vec![
        Segment::line(Point2::new(0.0, 0.0), Point2::new(10.0, 0.0)),
        Segment::arc(
            Point2::new(10.0, 5.0),
            Point2::new(10.0, 0.0),
            Point2::new(15.0, 5.0),
            Sense::Forward,
        ),
        Segment::line(Point2::new(15.0, 5.0), Point2::new(0.0, 5.0)),
        Segment::line(Point2::new(0.0, 5.0), Point2::new(0.0, 0.0)),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(4.0)), &doc)
        .unwrap()
        .body
}

/// The run-on's volume past `x = 10` for the round `r` on [`line_and_arc`]: at `s = x − 10`
/// the wall stands at `w = 5 − √(25 − s²)`, and the corner square's part outside the ball's
/// circle beyond it is `∫ (r − √(r² − (r − Y)²)) dY` over `w ≤ Y ≤ r`, `G(r) − G(w)` in closed
/// form, integrated over `0 ≤ s ≤ √(25 − (5 − r)²)` (where the wall leaves the square) by
/// the same quadrature on `s = end (1 − u²)`.
fn line_run_on(r: f64) -> f64 {
    let big_g = |y: f64| {
        let t = r - y;
        r * y + 0.5 * (t * (r * r - t * t).max(0.0).sqrt() + r * r * asin((t / r).clamp(-1.0, 1.0)))
    };
    let end = (25.0 - (5.0 - r) * (5.0 - r)).sqrt();
    gauss(|u: f64| {
        let s = end * (1.0 - u * u);
        let w = 5.0 - (25.0 - s * s).max(0.0).sqrt();
        (big_g(r) - big_g(w.min(r))) * end * 2.0 * u
    })
}

/// Refused before row `PF936`. The wall as its cylinder and as its NURBS image.
#[test]
fn a_wall_round_running_on_into_a_tangent_arc_runs_on() {
    let body = line_and_arc();
    let wall = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    for body in [crate::plan::as_nurbs(&body, wall), body] {
        let before = vol(&body);
        for r in [0.5, 1.0, 2.0] {
            let out = try_round(&body, [5.0, 0.0, 4.0], r).unwrap();
            // no cap: the six faces and the round
            assert_eq!(out.faces().count(), 7, "r = {r}");
            let want = before - (1.0 - FRAC_PI_4) * r * r * 10.0 - line_run_on(r);
            let got = vol(&out);
            assert!(
                ((got - want) / want).abs() <= 1e-9,
                "r = {r}: volume {got}, want {want}"
            );
        }
    }
}
