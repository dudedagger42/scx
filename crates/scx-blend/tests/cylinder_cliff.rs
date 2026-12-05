// Written for solidcorex. Apache-2.0.
//! A round past a cylinder wall it rolls on (row `PT17`, the pin's cliff overflow: a cylinder,
//! cone, sphere or torus continues as itself, `continued_surface`, tangency-labs/smlib@db4a655).
//!
//! The bar is 15 x 2 x 10: its section, square to z, is the box `[0, 15] x [0, 2]` cut on the
//! left by the circle of radius 10 about `(10, 2)`, so its left wall is a cylinder whose axis
//! runs along the top edge at `(0, 2)`. That edge rounded at `r` puts the ball `r` below the
//! top and `10 - r` from the axis: its centre `(10 - sqrt((10 - r)^2 - r^2), 2 - r)`. Past
//! `r = 10/9` its foot on the wall lies below the bottom: the round runs on the wall continued
//! and is cut at its crease with the bottom. The section loses the region between the top,
//! the round, the bottom and the wall, its area by Green's theorem over its lines and arcs;
//! the pin builds the same volumes (to 1e-12).
//!
//! The bored bar is the same box with the circle about `(-10, 2)` taken away: the plane at
//! the edge runs outside the wall's circle, so the ball lies `10 + r` from the axis, its foot
//! below the bottom past `r = 2.5`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Blended, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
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

/// The edge whose curve passes nearest `q` at its middle.
fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}");
    best.1.unwrap()
}

fn run(body: &Brep, e: EdgeId, r: f64) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asks = [BlendAsk {
        edges: vec![e],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    blend(body, &asks, &mut cx)
}

fn vol(b: &Brep) -> f64 {
    let (mut s, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut s,
        &mut budget,
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The body passes the check as a solid, and its contract.
fn sound(b: &Brep) {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

/// The wall's lower corner: where the circle of radius 10 about `(o, 2)` meets `y = 0`.
fn low(o: f64) -> f64 {
    o - o.signum() * 96.0_f64.sqrt()
}

/// The bar, its section mirrored in `x = 7.5` when `mirror` (the wall then the edge's other
/// face), run 10 along z.
fn bar(mirror: bool) -> Brep {
    let doc = Document::default();
    let m = |x: f64, y: f64| Point2::new(if mirror { 15.0 - x } else { x }, y);
    let a = low(10.0);
    let (top, wall) = (
        [m(15.0, 2.0), m(0.0, 2.0)],
        Segment::arc(
            m(10.0, 2.0),
            m(0.0, 2.0),
            m(a, 0.0),
            if mirror {
                Sense::Reversed
            } else {
                Sense::Forward
            },
        ),
    );
    let mut segs = vec![
        Segment::line(m(a, 0.0), m(15.0, 0.0)),
        Segment::line(m(15.0, 0.0), m(15.0, 2.0)),
        Segment::line(top[0], top[1]),
        wall,
    ];
    if mirror {
        segs = segs.iter().rev().map(Segment::reversed).collect();
    }
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(10.0)), &doc)
        .unwrap()
        .body
}

/// The bored bar: the box with the circle about `(-10, 2)` taken away, run 10 along z.
fn bored() -> Brep {
    let doc = Document::default();
    let p = Point2::new;
    let a = low(-10.0);
    let segs = vec![
        Segment::line(p(a, 0.0), p(15.0, 0.0)),
        Segment::line(p(15.0, 0.0), p(15.0, 2.0)),
        Segment::line(p(15.0, 2.0), p(0.0, 2.0)),
        Segment::arc(p(-10.0, 2.0), p(0.0, 2.0), p(a, 0.0), Sense::Reversed),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(10.0)), &doc)
        .unwrap()
        .body
}

/// `∮ x dy` along the arc about `(cx, ·)` of radius `rad` from angle `t0` to `t1`.
fn arc(cx: f64, rad: f64, t0: f64, t1: f64) -> f64 {
    let (s, d) = (fmath::sin, |t: f64| fmath::sin(2.0 * t));
    cx * rad * (s(t1) - s(t0)) + 0.5 * rad * rad * ((t1 - t0) + 0.5 * (d(t1) - d(t0)))
}

/// The volume of the bar whose wall is the circle about `(o, 2)` (`o` 10 or -10) once its
/// top edge at the wall is rounded `r` (module docs), for a round whose foot on the wall
/// lies below the bottom.
fn rounded(o: f64, r: f64) -> f64 {
    // the wall from the edge (angle `t0` about its axis) to the bottom (`tw`)
    let t0 = if o > 0.0 { PI } else { 0.0 };
    let tw = t0 + o.signum() * fmath::asin(0.2);
    // the section: the box less the part left of the wall, `∮ x dy` counter-clockwise
    let whole = 30.0 + arc(o, 10.0, t0, tw);
    // the ball's centre, `10 -+ r` from the axis, and where it crosses the bottom
    let d = 10.0 - o.signum() * r;
    let (cy, cx) = (2.0 - r, o - o.signum() * (d * d - r * r).sqrt());
    let tx = PI - fmath::asin(-cy / r);
    // the part taken: the top, the round to the bottom, the bottom, the wall
    let taken = (arc(cx, r, PI / 2.0, tx) + arc(o, 10.0, tw, t0)).abs();
    10.0 * (whole - taken)
}

/// The round of the edge at `x` along z on `body`, checked against [`rounded`].
fn rounds_on(body: &Brep, x: f64, o: f64, r: f64, what: &str) {
    let e = edge_at(body, Point3::new(x, 2.0, 5.0));
    let got = run(body, e, r).unwrap_or_else(|e| panic!("{what} {r}: {e:?}"));
    let out = &got.done.body;
    sound(out);
    let (v, want) = (vol(out), rounded(o, r));
    assert!((v - want).abs() <= 1e-9 * want, "{what} {r}: {v} != {want}");
    // the wall is used up: the top, the bottom, the right side, the two ends and the round,
    // on its exact cylinder
    assert_eq!(out.faces().len(), 6, "{what} {r}");
    let m = &got.made[0];
    assert!(matches!(
        out.face(m.face()).unwrap().surface(),
        Surface::Cylinder(c) if (c.radius().mm() - r).abs() < 1e-12
    ));
}

#[test]
fn a_round_past_its_cylinder_wall_runs_on_the_wall_continued() {
    for mirror in [false, true] {
        let body = bar(mirror);
        let x = if mirror { 15.0 } else { 0.0 };
        for r in [1.9, 3.0] {
            rounds_on(&body, x, 10.0, r, if mirror { "mirrored" } else { "bar" });
        }
    }
}

#[test]
fn a_round_past_a_bore_s_wall_runs_on_the_bore_continued() {
    let body = bored();
    for r in [3.0, 4.0] {
        rounds_on(&body, 0.0, -10.0, r, "bored");
    }
}
