// Written for solidcorex. Apache-2.0.
//! A corner round whose rail ends past the top under a foot round (the pin's #15767,
//! `tangent_rollover.rs`, SolidCraft #15641's test9: Fillet4 alone with Fillet3 present).
//!
//! The arm: the profile `(0,-65) (0,-40) (-72,-40) (-72,-90)`, the arc about `(-54,-90)` of
//! radius 18 through `(-54,-108)` to `(-36,-90)`, then `(-36,-65)`, swept 5 along z. The boss:
//! the cylinder about `(-54,-90)` of radius 18 and height 20, joined on. The boss's foot on
//! the arm's top rounded 5 (Fillet3). Then the arm's inner corner C = `(-36,-65)` rounded
//! `r4`: its rails are the lines along z through `(-36 + r4, -65)` and `(-36, -65 - r4)`, and
//! the round fills the section `r4^2 (1 - pi/4)` over the arm's height 5. Past
//! `r4 = 25 - sqrt 205` the rail on the side x = -36 reaches z = 5 past W, where the top's
//! edge on the side ends under the foot round.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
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

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

/// The edge whose curve passes nearest `p` at its middle.
fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let q = Point3::new(p[0], p[1], p[2]);
    let mut best = (f64::INFINITY, None);
    for e in b.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}: {}", best.0);
    best.1.unwrap()
}

fn try_round(b: &Brep, e: EdgeId, r: f64) -> Result<Brep, scx_blend::InsertError> {
    let ask = BlendAsk {
        edges: vec![e],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(b, &[ask], cx)).map(|d| d.done.body)
}

fn round(case: &str, b: &Brep, e: EdgeId, r: f64) -> Brep {
    try_round(b, e, r).unwrap_or_else(|err| panic!("{case}: {err:?}"))
}

/// Whether a line edge of `b` passes within `within` of `p`.
fn on_line_edge(b: &Brep, p: [f64; 3], within: f64) -> bool {
    let q = Point3::new(p[0], p[1], p[2]);
    b.edges().any(|e| match e.shape() {
        EdgeShape::Curve {
            curve: scx_curve::Curve::Line(l),
            interval,
        } => {
            let (a, c) = (l.point(interval.min()), l.point(interval.max()));
            let d = c - a;
            let t = ((q - a).dot(d) / d.dot(d)).clamp(0.0, 1.0);
            (a + d * t - q).length() < within
        }
        _ => false,
    })
}

/// The box `[at, at + size]`.
fn cube(at: [f64; 3], size: [f64; 3]) -> Brep {
    let frame = Frame::new(
        Point3::new(at[0], at[1], at[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    with_cx(|cx| scx_make::block(&frame, size.map(mm), cx))
        .unwrap()
        .body
}

/// W's y on the side x = -36: where the foot round's contact circle (radius 23 about
/// (-54, -90)) crosses it.
fn top_end_on_side() -> f64 {
    -90.0 + 205.0_f64.sqrt()
}

/// The radius at which the corner round's rail on the side meets z = 5 at W.
const CORNER_ROUND_REACHES_W: f64 = 25.0 - 14.317_821_063_276_353;

/// The arm and the boss standing 20 tall over it, no foot round (the pin's
/// `arm_and_tall_boss`).
fn arm_tall_boss() -> Brep {
    let doc = Document::default();
    let p = |x: f64, y: f64| Point2::new(x, y);
    let segs = vec![
        Segment::line(p(0.0, -65.0), p(0.0, -40.0)),
        Segment::line(p(0.0, -40.0), p(-72.0, -40.0)),
        Segment::line(p(-72.0, -40.0), p(-72.0, -90.0)),
        Segment::arc(
            p(-54.0, -90.0),
            p(-72.0, -90.0),
            p(-36.0, -90.0),
            Sense::Forward,
        ),
        Segment::line(p(-36.0, -90.0), p(-36.0, -65.0)),
        Segment::line(p(-36.0, -65.0), p(0.0, -65.0)),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let arm = made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(5.0)), &doc)
        .unwrap()
        .body;
    let axis = Frame::new(
        Point3::new(-54.0, -90.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let boss = with_cx(|cx| scx_make::cylinder(&axis, mm(18.0), mm(20.0), cx))
        .unwrap()
        .body;
    with_cx(|cx| boolean(&arm, &boss, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The arm and boss, the boss's foot rounded 5 (the pin's `arm_boss_foot_only`).
fn arm_boss_foot() -> Brep {
    let b = arm_tall_boss();
    let foot = edge_at(&b, [-54.0, -72.0, 5.0]);
    round("the foot", &b, foot, 5.0)
}

/// The corner round `r4`: a sound solid, the round's section over the arm's height added.
fn corner_round_builds(r4: f64) {
    let b = arm_boss_foot();
    let before = vol(&b);
    let case = format!("r4 {r4}");
    let got = round(&case, &b, edge_at(&b, [-36.0, -65.0, 2.5]), r4);
    assert_eq!(class(&got), Class::Solid, "{case}");
    // past W by more than the tolerance, the cap edge from the rail's end to W on z = 5
    let w = top_end_on_side();
    if -65.0 - r4 < w - 1e-5 {
        let y = 0.5 * (-65.0 - r4 + w);
        assert!(
            on_line_edge(&got, [-36.0, y, 5.0], 1e-7),
            "{case}: no cap edge through (-36, {y}, 5)"
        );
    }
    let want = before + 5.0 * r4 * r4 * (1.0 - PI / 4.0);
    let after = vol(&got);
    assert!(
        (after - want).abs() < 1e-6,
        "{case}: the volume {after}, not {want}"
    );
}

/// #15767: past `r4 = 25 - sqrt 205` (10.68) the rail on the side ends past the top's edge,
/// inside the side's lobe under the foot round; up to 25, where it reaches the side's
/// tangent edge into the boss. The end is cut by the top's plane to the rail's end R, and a
/// cap edge from R to W on z = 5 bounds the side's lobe (the side's edge on the top goes).
/// Before, the end was read as the rail running onto the foot round: a sound solid whose
/// volume was off by up to 6.1 (r4 24).
#[test]
fn a_corner_round_whose_rail_ends_past_the_top_under_the_foot_round_builds() {
    for r4 in [10.8, 12.0, 15.0, 20.0, 24.0, 24.5, 24.9] {
        corner_round_builds(r4);
    }
}

/// Controls: below 10.68 the rail on the side meets the top on its edge, short of W.
#[test]
fn a_corner_round_whose_rail_ends_on_the_top_s_edge_builds() {
    for r4 in [8.0, 10.0, 10.6, CORNER_ROUND_REACHES_W - 1e-3] {
        corner_round_builds(r4);
    }
}

/// Next to `r4 = 25 - sqrt 205`, where the rail meets z = 5 at W: 5e-6 past it, within the
/// body's tolerance (1e-5), R is not past W and the rail ends on the top's edge as below it;
/// the pin builds it too (its volume 1.4e-5 off the closed form, here within 1e-6).
#[test]
fn a_corner_round_whose_rail_meets_the_top_within_the_tolerance_of_w_builds() {
    corner_round_builds(CORNER_ROUND_REACHES_W + 5e-6);
}

/// 1e-3 past W, where the side's lobe under the foot round is 3.9e-8 thick at R, the pin
/// builds the turned-back end. Here the plan refuses it first, reading the rail's end as
/// running over the foot round's contact circle (an end overflow, `Unrolled` `Concave`).
#[test]
#[ignore = "PF1117: the plan reads a rail 1e-3 past W as an end overflow onto the foot round"]
fn a_corner_round_whose_rail_ends_just_past_w_builds() {
    corner_round_builds(CORNER_ROUND_REACHES_W + 1e-3);
}

/// The input with the box `[at, at + (7, 1, 1)]` cut out of it, through the side.
fn arm_boss_foot_less(at: [f64; 3]) -> Brep {
    let b = arm_boss_foot();
    let cut = cube(at, [7.0, 1.0, 1.0]);
    let h = with_cx(|cx| boolean(&b, &cut, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    assert_eq!(class(&h), Class::Solid);
    h
}

/// The pin's real miss: a hole 1 x 1 through the side round R = (-36, -80, 5), y -80.5 to
/// -79.5, z 4.5 to 5.5. The rail of the round r4 = 15 meets z = 5 past W but off the side
/// (in the hole), so the turned-back end is not taken: refused, as the pin refuses it (its
/// rail leaving its face), not built.
#[test]
fn a_corner_round_whose_rail_ends_past_w_off_the_side_is_refused() {
    let b = arm_boss_foot_less([-37.0, -80.5, 4.5]);
    let e = edge_at(&b, [-36.0, -65.0, 2.5]);
    assert!(try_round(&b, e, 15.0).is_err());
}

/// The pin's certificate miss: a slot 1 x 1 through the side, y -78.5 to -77.5, z 4.5 to 5.5,
/// between W (y -75.68) and R = (-36, -80, 5) of the round r4 = 15. R stays inside the side,
/// but the slot's edges on the side cross the cap edge's place from W to R: not taken, and
/// refused naming the size at which the rail on the side meets the slot's lower edge
/// (y = -77.5 at z 4.5: 12.5, less the fit margin; the pin, without its corpus fixes, names
/// 10.68). Below that the cap edge is clear of the slot, and r4 = 12 builds.
#[test]
fn a_corner_round_whose_cap_edge_would_cross_a_slot_in_the_side_is_refused() {
    let b = arm_boss_foot_less([-37.0, -78.5, 4.5]);
    let e = edge_at(&b, [-36.0, -65.0, 2.5]);
    match try_round(&b, e, 15.0) {
        Err(scx_blend::InsertError::TooLarge { fits, .. }) => {
            assert!(fits < 12.5 && fits > 12.4, "fits {fits}");
        }
        other => panic!("{:?}", other.map(|_| ())),
    }
    let before = vol(&b);
    let got = round("slot r4 12", &b, e, 12.0);
    assert_eq!(class(&got), Class::Solid);
    let want = before + 5.0 * 144.0 * (1.0 - PI / 4.0);
    let after = vol(&got);
    assert!(
        (after - want).abs() < 1e-6,
        "the volume {after}, not {want}"
    );
    assert!(on_line_edge(&got, [-36.0, -76.0, 5.0], 1e-7));
}

/// The area the round of radius `r` at C adds to the arm's section where its ball rolls onto
/// the boss (the pin's `boss_round_area`): the region bounded by C's two sides, the ball's arc
/// from its contact on y = -65 to its contact on the boss, and the boss's circle back to
/// (-36, -90).
fn boss_round_area(r: f64) -> f64 {
    let (bx, by, rb) = (-54.0, -90.0, 18.0);
    let cy = -65.0 - r;
    let cx = bx + ((rb + r) * (rb + r) - (cy - by) * (cy - by)).sqrt();
    let line = |a: (f64, f64), b: (f64, f64)| 0.5 * (a.0 * b.1 - b.0 * a.1);
    let arc = |ox: f64, oy: f64, rad: f64, from: f64, to: f64| {
        0.5 * (rad * rad * (to - from) + ox * rad * (fmath::sin(to) - fmath::sin(from))
            - oy * rad * (fmath::cos(to) - fmath::cos(from)))
    };
    let toward_b = fmath::atan2(by - cy, bx - cx);
    let total = line((-36.0, -65.0), (cx, -65.0))
        + arc(cx, cy, r, PI / 2.0, toward_b)
        + arc(bx, by, rb, toward_b - PI, 0.0)
        + line((-36.0, -90.0), (-36.0, -65.0));
    total.abs()
}

/// #15767 case 1 (the pin's `a_round_rolled_onto_a_taller_boss_ends_inside_the_boss_face`):
/// the round at C, 25.5 to 30, rolls over the side's tangent edge onto the boss and ends
/// where the arm's top plane z = 5 meets the boss, inside the boss's face. The volume is
/// `5 (section + the round's area) + pi 18^2 15` (the boss above the arm). PF1118 (fixed):
/// the boss's whole cylinder was read as folding under the ball. The rail's end on the top's
/// plane, inside the boss face (the pin's `rolled_rail_turns_back`), is not ported: the plan
/// traces the rolled rail up the boss to its top rim and refuses it there.
#[test]
#[ignore = "fillet-corner: the rolled rail's end on the end face inside the face rolled onto (the pin's rolled_rail_turns_back) is not ported"]
fn a_round_rolled_onto_a_taller_boss_ends_inside_the_boss_face() {
    let profile = 72.0 * 25.0 + 36.0 * 25.0 + PI * 18.0 * 18.0 / 2.0;
    for r in [25.5, 26.0, 27.0, 28.0, 30.0] {
        let b = arm_tall_boss();
        let case = format!("r {r}");
        let got = round(&case, &b, edge_at(&b, [-36.0, -65.0, 2.5]), r);
        assert_eq!(class(&got), Class::Solid, "{case}");
        let want = 5.0 * (profile + boss_round_area(r)) + PI * 18.0 * 18.0 * 15.0;
        let after = vol(&got);
        assert!(
            (after - want).abs() < 1e-6,
            "{case}: the volume {after}, not {want}"
        );
    }
}
