// Written for solidcorex. Apache-2.0.
//! Pin #24782, row `PF897`: a single open round beside a cylinder whose seam its End
//! reaches, built with the seam turned out of the way first.
//!
//! A 60 x 60 x 10 plate, top `z = 0`, carries a boss of radius 6 on the axis through the
//! origin along `a = (sin 40, 0, cos 40)`, from `p.a = -2` to `p.a = 23`; its bottom cap
//! overhangs the plate on the `-x` side. The boss's root edge is rounded 1.5. The round
//! ends flush with the cap's plane, its wall rail at 128.96 degrees either side of the
//! frame's `x` (`(cos 40, 0, -sin 40)`), past the root's ends at 113.4 degrees. With the
//! wall's seam at 125 degrees (between the two), the seam's vertex splits the cap's rim
//! where the rail ends, and the cut used to refuse (`PastFace`). The pin turns such a seam
//! into the widest gap the round's edge leaves before the round and puts it back after;
//! scx turns it the same way and keeps it turned where the End took a piece of its rim.
//!
//! The volume is the corpus case `cov-junction-boss-tilt-40-root-round`'s closed form
//! (worked out with no kernel output, its method in the case file): 38598.7184688199.
//! The pin builds the case to it, with 10 faces, 21 edges and 14 vertices.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;
use scx_testkit::relations::{self as rel, Outcome};

/// The closed form (module docs).
const WANT: f64 = 38_598.718_468_819_9;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The boss's axis direction.
fn axis() -> Vec3 {
    let (s, c) = fmath::sincosd(40.0);
    Vec3::new(s, 0.0, c)
}

/// The boss's frame `x` at angle 0, and `y`.
fn across() -> (Vec3, Vec3) {
    let (s, c) = fmath::sincosd(40.0);
    (Vec3::new(c, 0.0, -s), Vec3::new(0.0, 1.0, 0.0))
}

/// The plate with the boss, its wall's seam at `seam` degrees about the axis.
fn part(seam: f64) -> Brep {
    let doc = Document::default();
    let corner = Frame::new(Point3::new(-30.0, -30.0, -10.0), Vec3::Z, Vec3::X).unwrap();
    let plate = made::block(&corner, [mm(60.0), mm(60.0), mm(10.0)], &doc)
        .unwrap()
        .body;
    let a = axis();
    let (x0, y0) = across();
    let (s, c) = fmath::sincosd(seam);
    let frame = Frame::new(Point3::ORIGIN + a * -2.0, a, x0 * c + y0 * s).unwrap();
    let boss = made::cylinder(&frame, mm(6.0), mm(25.0), &doc)
        .unwrap()
        .body;
    with_cx(|cx| boolean(&plate, &boss, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The root edge: the one on the boss's wall with every point on the plate's top.
fn root(b: &Brep) -> EdgeId {
    let a = axis();
    let on: Vec<EdgeId> = b
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=8).all(|i| {
                let p = curve.point(interval.min() + interval.length() * f64::from(i) / 8.0);
                let v = p - Point3::ORIGIN;
                let off = v - a * v.dot(a);
                p.z.abs() < 1e-9 && (off.length() - 6.0).abs() < 1e-9
            })
        })
        .map(scx_brep::Edge::id)
        .collect();
    let [edge] = on[..] else {
        panic!("one root edge, not {on:?}")
    };
    edge
}

fn rounded(b: &Brep, edge: EdgeId, r: f64) -> Result<Brep, String> {
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(b, &[ask], cx))
        .map(|d| d.done.body)
        .map_err(|e| format!("{e:?}"))
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The wall's seam's vertex on the cap's plane: its angle about the axis, degrees.
fn seam_foot(b: &Brep) -> f64 {
    let a = axis();
    let (x0, y0) = across();
    let mut feet = Vec::new();
    for e in b.edges() {
        let mut fins = e.fins();
        let (Some(f), Some(g)) = (fins.next(), fins.next()) else {
            continue;
        };
        if f.face != g.face {
            continue;
        }
        for v in e.ends() {
            let p = b.vertex(v).unwrap().point();
            let v = p - Point3::ORIGIN;
            if (v.dot(a) + 2.0).abs() < 1e-9 {
                let off = v - a * v.dot(a);
                feet.push(fmath::atan2(off.dot(y0), off.dot(x0)).to_degrees());
            }
        }
    }
    let [foot] = feet[..] else {
        panic!("one seam foot, not {feet:?}")
    };
    foot
}

#[test]
fn a_root_round_ends_flush_with_a_cap_whose_rim_the_seam_splits() {
    // the seam between the root's end and the rail's end (refused `PastFace` before), on
    // either side, and beside the root's end: turned an eighth of a turn into the gap the
    // root leaves, and kept there, as the End took a piece of its rim; in the gap's middle:
    // not turned. Each with where the seam's foot ends up, degrees.
    for (seam, foot) in [
        (125.0, 170.0),
        (-125.0, -170.0),
        (115.0, 160.0),
        (180.0, 180.0),
    ] {
        let body = part(seam);
        let b = rounded(&body, root(&body), 1.5).unwrap_or_else(|e| panic!("{seam}: {e}"));
        let report = with_cx(|cx| scx_check::check(&b, cx, Scope::Full)).unwrap();
        assert!(report.list.is_empty(), "{seam}: {report:?}");
        let got = vol(&b);
        assert!((got - WANT).abs() <= 1e-9 * WANT, "{seam}: {got} vs {WANT}");
        assert_eq!(
            [b.faces().count(), b.edges().count(), b.vertices().count()],
            [10, 21, 14],
            "{seam}"
        );
        // where the seam's foot ends up: on the rim, where the turn put it
        let at = seam_foot(&b);
        let off = (at - foot).rem_euclid(360.0);
        assert!(
            off.min(360.0 - off) < 1e-9,
            "{seam}: the seam's foot at {at} degrees, not {foot}"
        );
    }
}

#[test]
fn the_round_is_the_same_on_the_part_placed_every_way() {
    let body = part(125.0);
    let edge = root(&body);
    for map in rel::maps() {
        let out = rel::equivariant(&body, &map, |b, m| rounded(b, edge, 1.5 * m.scale));
        assert!(matches!(out, Outcome::Holds), "{}: {out:?}", map.name);
    }
}
