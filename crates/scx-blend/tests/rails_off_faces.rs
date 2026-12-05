// Written for solidcorex. Apache-2.0.
//! Rails that run off their faces past the ends of the blended edge, or round the far side of
//! a closed rail: the pin's rail classification and its check of rails leaving their faces
//! (`fillet_solver::p5`, `p5/rails_fit.rs`; area blend-solver), on the pin's own cases. Each
//! built case is judged by its closed form and the full check; a refused one by its name.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_4, PI};

use scx_blend::{
    BlendAsk, Blended, Chamfer, CornerKind, EndKind, InsertError, RollWhy, Size, blend,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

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
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn solid(b: &Brep) -> bool {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class) == Class::Solid
}

/// The edge whose curve passes nearest `q` at its middle, within `within`.
fn edge_near(body: &Brep, q: Point3, within: f64) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < within, "no edge near {q:?}: {}", best.0);
    best.1.unwrap()
}

/// The edge whose ends are `a` and `b` (either way round).
fn edge_between(body: &Brep, a: Point3, b: Point3) -> EdgeId {
    body.edges()
        .find(|e| {
            let (s, t) = (e.start().point(), e.end().point());
            let near = |p: Point3, q: Point3| (p - q).length() < 1e-6;
            (near(s, a) && near(t, b)) || (near(s, b) && near(t, a))
        })
        .map(scx_brep::Edge::id)
        .expect("the edge")
}

fn round(body: &Brep, e: EdgeId, r: f64) -> Result<Blended, InsertError> {
    let ask = BlendAsk {
        edges: vec![e],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(body, &[ask], cx))
}

fn chamfer(body: &Brep, e: EdgeId, d: f64) -> Result<Blended, InsertError> {
    let ask = BlendAsk {
        edges: vec![e],
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    };
    with_cx(|cx| blend(body, &[ask], cx))
}

fn block(origin: Point3, size: [f64; 3]) -> Brep {
    let doc = Document::default();
    let frame = Frame::new(origin, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    scx_make::block(&frame, size.map(mm), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

fn prism(profile: &[Segment], height: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(profile.to_vec(), vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(height)), &doc)
        .unwrap()
        .body
}

fn lines(outline: &[(f64, f64)]) -> Vec<Segment> {
    (0..outline.len())
        .map(|i| {
            let (a, b) = (outline[i], outline[(i + 1) % outline.len()]);
            Segment::line(Point2::new(a.0, a.1), Point2::new(b.0, b.1))
        })
        .collect()
}

/// The pin's #2175 (tangency-labs/solidcraft#17646): a block with an arc side less a ball of
/// radius 5 at (2.5, 22.5, 5) cut from its back face y = 22.5; the ball's rim on the back face
/// touches the bottom face z = 0 at (2.5, 22.5, 0). The rim edge ending there is chamfered 0.5.
/// Both rails are closed circles that run off their faces round the far side, past both ends of
/// the rim edge: neither run is off its face between the ends. The back-face rail crosses the
/// bottom face's edge in span heading out past the bottom end, where that edge is tangent to the
/// rim: the bottom end is an End at a smooth vertex whose rail end is off its face, so the pin
/// refuses the chamfer there (`ROLLS_INTO_SMOOTH_END`), on both of its kernels.
#[test]
fn a_chamfer_whose_closed_rails_run_round_past_both_ends_is_refused_at_its_smooth_end() {
    let c = (24.0625, 11.25);
    let q = |x: f64, y: f64| Point2::new(x, y);
    let mut profile = lines(&[
        (0.0, 0.0),
        (47.5, 0.0),
        (47.5, 22.5),
        (27.5, 22.5),
        (27.5, 12.5),
        (15.0, 12.5),
        (15.0, 22.5),
        (0.0, 22.5),
    ]);
    // the closing line (0, 22.5) to (0, 0) is the arc about c instead, bulging to x = -2.5
    profile.pop();
    profile.push(Segment::arc(
        q(c.0, c.1),
        q(0.0, 22.5),
        q(0.0, 0.0),
        Sense::Forward,
    ));
    let block = prism(&profile, 17.5);
    let doc = Document::default();
    let ball = scx_make::sphere(
        &Frame::new(
            Point3::new(2.5, 22.5, 5.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        mm(5.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let body = with_cx(|cx| boolean(&block, &ball, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    assert_eq!(body.faces().count(), 12);
    let e = edge_near(
        &body,
        Point3::new(3.152_630_987_392_417_4, 22.5, 0.042_775_695_948_521_88),
        5.0,
    );
    let got = chamfer(&body, e, 0.5);
    // the pin's `ROLLS_INTO_SMOOTH_END`: the End at the smooth bottom vertex refuses it
    assert!(
        matches!(
            got,
            Err(InsertError::Corner {
                kind: CornerKind::End(EndKind::AtSmooth { .. }),
                ..
            })
        ),
        "{:?}",
        got.map(|_| ())
    );
}

/// The pin's WR-302 (the fork's d6a6d53): a 40 x 20 x 10 box united with a cylinder of radius
/// 5 and height 20 on (30, 0); the front top edge runs (0, 0, 10) to (25, 0, 10). A chamfer or
/// round of 2 has its top rail at y = 2, crossing the boss's base arc at x = 30 - sqrt 21, just
/// past the edge's end, and coming back onto the top beyond the boss at 30 + sqrt 21. That run
/// leaves and returns past the same end: no rail leaves its face between the ends, and the blend
/// builds, removing at least the straight section times the edge's 25.
#[test]
fn a_rail_back_on_its_face_beyond_the_boss_is_not_refused() {
    let bx = block(Point3::new(0.0, 0.0, 0.0), [40.0, 20.0, 10.0]);
    let doc = Document::default();
    let boss = scx_make::cylinder(
        &Frame::new(
            Point3::new(30.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        mm(5.0),
        mm(20.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let body = with_cx(|cx| boolean(&bx, &boss, BooleanOp::Union, cx))
        .unwrap()
        .body;
    let before = vol(&body);
    let e = edge_between(
        &body,
        Point3::new(0.0, 0.0, 10.0),
        Point3::new(25.0, 0.0, 10.0),
    );
    for (name, got, section) in [
        ("chamfer", chamfer(&body, e, 2.0), 2.0),
        ("round", round(&body, e, 2.0), (1.0 - FRAC_PI_4) * 4.0),
    ] {
        let got = got.unwrap_or_else(|err| panic!("{name}: {err:?}"));
        let b = &got.done.body;
        let removed = before - vol(b);
        assert!(solid(b), "{name}: not a solid");
        eprintln!(
            "wr302 {name}: removed {removed}, section x 25 {}",
            25.0 * section
        );
        assert!(removed > 25.0 * section, "{name}: removed {removed}");
    }
}

/// The pin's #1024: the prism of height 10 over the outline (0,0) (40,0) (40,5) (52,5)
/// (55,`tip`) (58,5) (70,5) (70,20) (0,20). The front top edge (0,0,10)-(40,0,10) rounded 2: the
/// top's rail at y = 2, run on past the edge's end at x = 40, passes through the spur's tip
/// (55, 2, 10) when `tip` is 2 and clear of it at 2.5. The round removes (1 - pi/4) 2^2 40 either
/// way and is not refused.
#[test]
fn a_rail_through_a_boundary_vertex_past_the_edge_end_is_not_refused() {
    let removed = (1.0 - FRAC_PI_4) * 4.0 * 40.0;
    for tip in [2.0, 2.5] {
        let body = prism(
            &lines(&[
                (0.0, 0.0),
                (40.0, 0.0),
                (40.0, 5.0),
                (52.0, 5.0),
                (55.0, tip),
                (58.0, 5.0),
                (70.0, 5.0),
                (70.0, 20.0),
                (0.0, 20.0),
            ]),
            10.0,
        );
        let before = vol(&body);
        let e = edge_between(
            &body,
            Point3::new(0.0, 0.0, 10.0),
            Point3::new(40.0, 0.0, 10.0),
        );
        let got = round(&body, e, 2.0).unwrap_or_else(|err| panic!("tip {tip}: {err:?}"));
        let b = &got.done.body;
        assert!(solid(b), "tip {tip}: not a solid");
        let off = before - vol(b);
        assert!(
            (off - removed).abs() <= 1e-6,
            "tip {tip}: removed {off}, expected {removed}"
        );
    }
}

/// The area of the section a round of radius `r` removes between perpendicular faces `w` and
/// `h` wide, in closed form (the pin's `removed_area`).
fn removed_area(r: f64, w: f64, h: f64) -> f64 {
    let a = w.min(r);
    let f = |s: f64| s / 2.0 * (r * r - s * s).max(0.0).sqrt() + r * r / 2.0 * fmath::asin(s / r);
    let u_h = if h >= r {
        0.0
    } else {
        r - (r * r - (r - h) * (r - h)).sqrt()
    };
    let mut area = if h < r { h * u_h.min(a) } else { 0.0 };
    if a > u_h {
        area += r * (a - u_h) - (f(r - u_h) - f(r - a));
    }
    area
}

/// The pin's #1467 (WR-630): a 40 x 20 x 10 box's top edge along x rounded just over 10, past
/// the 10 high face: each rail on that face lies `r - 10` below its bottom edge, and the cliff
/// overflow builds the round end to end, removing its section times 40.
#[test]
fn a_round_just_past_the_face_keeps_its_rail_ends_on_the_rails() {
    let _ = PI;
    let body = block(Point3::new(0.0, 0.0, 0.0), [40.0, 20.0, 10.0]);
    for y in [0.0, 20.0] {
        let e = edge_between(&body, Point3::new(0.0, y, 10.0), Point3::new(40.0, y, 10.0));
        for r in [10.05, 10.06, 10.07, 12.0] {
            let expected = 8000.0 - 40.0 * removed_area(r, 20.0, 10.0);
            let got = round(&body, e, r).unwrap_or_else(|err| panic!("y {y} r {r}: {err:?}"));
            let b = &got.done.body;
            assert!(solid(b), "y {y} r {r}: not a solid");
            let v = vol(b);
            assert!(
                (v - expected).abs() <= 1e-8 * expected,
                "y {y} r {r}: volume {v} against {expected}"
            );
        }
    }
}

/// The pin's WR-631 stepped bar: the profile (0,0) (10,0) (10,5) (7,5) (7,10) (0,10) swept 20
/// along z. The edge at (10,0) is convex between the bottom and the 5 high side; the edge at
/// (10,5) convex between that side and the 3 wide step; the edge at (7,5) concave, the step's
/// foot.
fn stepped_bar() -> Brep {
    prism(
        &lines(&[
            (0.0, 0.0),
            (10.0, 0.0),
            (10.0, 5.0),
            (7.0, 5.0),
            (7.0, 10.0),
            (0.0, 10.0),
        ]),
        20.0,
    )
}

/// The swept edge of a prism through `(x, y)`.
fn swept(body: &Brep, x: f64, y: f64) -> EdgeId {
    edge_between(body, Point3::new(x, y, 0.0), Point3::new(x, y, 20.0))
}

/// The pin's WR-631 choice: a convex round over a cliff is built (the cliff overflow), a
/// round of 2 fits, and a chamfer whose leg runs past the step's foot under the wall is built
/// taking off its whole `d^2 / 2` (`chamfer_past_wall_foot_trimmed`). Each volume is the pin's
/// closed form (`wr631_cliff_overflow_construction`).
///
/// The round of 4 at (10, 5), whose rail on the 3 wide step runs on into the wall beyond the
/// foot, the pin refuses (`RoundIntoMaterial`); here it is built, trimmed at the wall: the body
/// less the corner region clipped to the step, `{0 <= u <= 3, 0 <= v <= 4}` outside the
/// circle, the pin's own construction rule for a cliff overflow
/// (`bug:cliff-overflow-round-into-wall-refused`).
#[test]
fn the_stepped_bar_overflows_as_the_pin_builds() {
    let body = stepped_bar();
    for (x, y, r, chamfered, expected) in [
        (
            10.0,
            0.0,
            6.0,
            false,
            1700.0 - 20.0 * removed_area(6.0, 10.0, 5.0),
        ),
        (
            10.0,
            0.0,
            2.0,
            false,
            1700.0 - 20.0 * removed_area(2.0, 10.0, 5.0),
        ),
        (
            10.0,
            5.0,
            4.0,
            false,
            1700.0 - 20.0 * removed_area(4.0, 3.0, 5.0),
        ),
        (10.0, 5.0, 4.0, true, 1700.0 - 20.0 * 8.0),
    ] {
        let e = swept(&body, x, y);
        let got = if chamfered {
            chamfer(&body, e, r)
        } else {
            round(&body, e, r)
        };
        let b = got.unwrap_or_else(|err| panic!("({x}, {y}) r {r}: {err:?}"));
        assert!(solid(&b.done.body), "({x}, {y}) r {r}: not a solid");
        let v = vol(&b.done.body);
        assert!(
            (v - expected).abs() <= 1e-8 * expected,
            "({x}, {y}) r {r}: volume {v} against {expected}"
        );
    }
}

/// The pin's WR-631: the concave round of 8 at the step's foot (7, 5) runs past the step's
/// rim and past the wall's top, and the pin refuses it (`ConcaveOverflow`, "adds material").
/// The ball rolled on the step's rim against the wall has its foot on the wall's plane at
/// y = 5 + sqrt 39, above the wall's top (y = 10): off the wall, so no ball of 8 touches the
/// wall and the rim there, and the round is refused by name (`RollWhy::OffFace`, the wall).
/// Built, it was a lip standing above the top face (volume 1813.72).
#[test]
fn a_concave_round_past_both_rims_is_refused() {
    let body = stepped_bar();
    let wall = face_on_plane_x(&body, 7.0);
    let got = round(&body, swept(&body, 7.0, 5.0), 8.0);
    match got {
        Err(InsertError::Unrolled { why, .. }) => {
            assert_eq!(why, RollWhy::OffFace { face: wall });
            assert!(why.refuses());
        }
        other => panic!("{:?}", other.map(|b| vol(&b.done.body))),
    }
}

/// The face of a prism on the plane `x = c`.
fn face_on_plane_x(body: &Brep, c: f64) -> scx_brep::FaceId {
    let on: Vec<scx_brep::FaceId> = body
        .faces()
        .filter(|f| match f.surface() {
            scx_surface::Surface::Plane(p) => {
                let n: Vec3 = p.frame().z().into();
                n.cross(Vec3::new(1.0, 0.0, 0.0)).length() < 1e-12
                    && (p.frame().origin().x - c).abs() < 1e-12
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(on.len(), 1, "faces on x = {c}: {on:?}");
    on[0]
}

/// An L bar ((0,0) (10,0) (10,10) (7,10) (7,5) (0,5) swept 20) plus a wall box over
/// x in [0, 5], y in [4, 10], z in [5, 15] (the pin's `finite_concave_crash_bar`).
fn finite_concave_crash_bar(extra_cliff: bool) -> Brep {
    let mut outline = if extra_cliff {
        vec![(0.0, 0.0), (20.0, 0.0), (20.0, 1.0), (10.0, 1.0)]
    } else {
        vec![(0.0, 0.0), (10.0, 0.0)]
    };
    outline.extend([(10.0, 10.0), (7.0, 10.0), (7.0, 5.0), (0.0, 5.0)]);
    let base = prism(&lines(&outline), 20.0);
    let wall = block(Point3::new(0.0, 4.0, 5.0), [5.0, 6.0, 10.0]);
    with_cx(|cx| boolean(&base, &wall, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The pin's WR-631 concave crash: the floor rail of the round of 3 at the step's foot (7, 5)
/// is x = 4, on the floor for z in [0, 5] and [15, 20] and crossing the finite wall between
/// them. The pin trims the round at its creases: the untrimmed section adds
/// `A = 9 (1 - pi/4)`, the middle one, clipped at x = 5, adds
/// `B = 6 - 9 pi/4 + sqrt 2 + 4.5 asin(1/3)`, so the volume is `1550 + 10 A + 10 B`.
#[test]
fn a_concave_round_crossing_a_finite_wall_is_trimmed_at_its_creases() {
    let body = finite_concave_crash_bar(false);
    let e = swept(&body, 7.0, 5.0);
    let got = round(&body, e, 3.0);
    let full = 9.0 * (1.0 - PI / 4.0);
    let clipped = 6.0 - 9.0 * PI / 4.0 + 2.0_f64.sqrt() + 4.5 * fmath::asin(1.0 / 3.0);
    let expected = 1550.0 + 10.0 * full + 10.0 * clipped;
    let got = got.unwrap_or_else(|err| panic!("{err:?} ({err})"));
    let b = &got.done.body;
    assert!(solid(b));
    // the pin's topology: the round one face cut at the creases on z = 5 and z = 15 (arcs)
    // and x = 5 (a line); the floor in two pieces; 14 faces, 36 edges, 24 vertices
    assert_eq!(b.faces().count(), 14);
    assert_eq!(b.edges().count(), 36);
    assert_eq!(b.vertices().count(), 24);
    // the made face is the exact cylinder of 3 about the line through (4, 8) along z, its
    // eight edges on it
    let [m] = got.made.as_slice() else {
        panic!("made {:?}", got.made.len());
    };
    let f = b.face(m.face()).expect("the made face");
    let scx_surface::Surface::Cylinder(c) = f.surface() else {
        panic!("{:?}", f.surface());
    };
    let axis: Vec3 = c.frame().z().into();
    let o = c.frame().origin();
    assert!(axis.cross(Vec3::new(0.0, 0.0, 1.0)).length() < 1e-12);
    assert!(
        (o.x - 4.0).abs() < 1e-9 && (o.y - 8.0).abs() < 1e-9,
        "{o:?}"
    );
    assert!((c.radius().mm() - 3.0).abs() < 1e-12);
    assert_eq!(f.uses().count(), 8);
    for u in f.uses() {
        if let EdgeShape::Curve { curve, interval } = u.edge().shape() {
            for t in [interval.min(), interval.mid(), interval.max()] {
                let p = curve.point(t);
                let d = Point3::new(p.x - 4.0, p.y - 8.0, 0.0) - Point3::new(0.0, 0.0, 0.0);
                assert!((d.length() - 3.0).abs() < 1e-9, "{p:?}");
            }
        }
    }
    let v = vol(b);
    assert!((v - expected).abs() < 1e-8 * expected, "{v} vs {expected}");
}

/// The pin's WR-631: the same concave round beside an unrelated convex overflow (the edge at
/// (20, 0), round 3 over its 1 high side) is refused in either order
/// (`OverflowWithConcaveBlend`).
#[test]
fn a_concave_crash_does_not_allow_an_unrelated_convex_overflow() {
    let body = finite_concave_crash_bar(true);
    let edges = [swept(&body, 7.0, 5.0), swept(&body, 20.0, 0.0)];
    for reverse in [false, true] {
        let mut edges = edges;
        if reverse {
            edges.reverse();
        }
        let ask = BlendAsk {
            edges: edges.to_vec(),
            size: Size::Radius(mm(3.0)),
            section: Section::Circle,
        };
        let got = with_cx(|cx| blend(&body, &[ask], cx));
        eprintln!(
            "concave crash + cliff, reverse {reverse}: {:?}",
            got.as_ref().map(|_| ())
        );
        assert!(got.is_err(), "reverse {reverse}");
    }
}

/// The pin's WR-631: the step's foot round of 3 where the wall stands over the whole floor
/// beside it (the profile (0,0) (10,0) (10,10) (7,10) (7,5) (5,5) (5,10) (0,10)): its floor rail
/// x = 4 is wholly off the floor, past the slot's far wall x = 5. The pin refuses it
/// (`ConcaveOverflow`: no classified exit and return). Here it is built, and the body is the
/// truth: the body with the round's region added, `B u W`, where `W` is the round's section
/// clipped at x = 5, `6 - 9 pi/4 + sqrt 2 + 4.5 asin(1/3)` (the pin's `B` of the finite wall
/// case), swept 20.
#[test]
fn a_concave_round_wholly_off_its_support_is_built_as_the_body_with_its_region() {
    let body = prism(
        &lines(&[
            (0.0, 0.0),
            (10.0, 0.0),
            (10.0, 10.0),
            (7.0, 10.0),
            (7.0, 5.0),
            (5.0, 5.0),
            (5.0, 10.0),
            (0.0, 10.0),
        ]),
        20.0,
    );
    let got = round(&body, swept(&body, 7.0, 5.0), 3.0);
    let b = got.unwrap_or_else(|err| panic!("{err:?} ({err})"));
    let clipped = 6.0 - 9.0 * PI / 4.0 + 2.0_f64.sqrt() + 4.5 * fmath::asin(1.0 / 3.0);
    let expected = 1800.0 + 20.0 * clipped;
    assert!(solid(&b.done.body));
    let v = vol(&b.done.body);
    assert!((v - expected).abs() <= 1e-8 * expected, "{v} vs {expected}");
}
