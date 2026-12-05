// Written for solidcorex. Apache-2.0.
//! A round ending at a smooth vertex after its rail has rolled over its side face's tangent
//! edge onto the next face (the pin's #2406 tests, `issue_2406_end_rail_rollover.rs`).
//!
//! The part is the pin's #851 plate with its concave R21 corner wall: the plate x 0..41 1/6,
//! y -21..0, z 0..10 and the corner x 41 1/6..62 1/6 less the cylinder r 21 about the axis
//! A = (62 1/6, -21). Its top front edge (y = -21, z = 10) is rounded R2, then the middle
//! edge, between that round and the arc wall, is rounded alone at r. The middle edge ends at
//! two smooth vertices: at the bottom (41 1/6, -21, 8) it runs on into the wall's upright
//! edge, at the top V = (62 1/6 - sqrt(437), -19, 10) into the arc's top edge. Each End cuts
//! the round on the plane through its vertex square to its edge: z = 8 at the bottom, where
//! the rail on the R2 round reaches its seam with the front face just in that plane, and the
//! plane P through V and the wall's axis at the top.
//!
//! The rail on the R2 round reaches the round's tangent edge T with the top face
//! (y = -19, z = 10) before P: a ball touching the round on T has its centre 21 + r from A,
//! at the angle asin(2 / (21 + r)) about A, short of V's asin(2 / 21). Past T the ball rolls
//! on the top face: from there to P the round is the one between the top face and the wall,
//! its rail on the top face the circle of radius 21 + r at z = 10, and the cap's edge on the
//! top face is the top face's line in P from that rail to V.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, InsertError, PlanError, Size, TraceError, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment, Sense};
use scx_surface::blend::Section;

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
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn sound(case: &str, b: &Brep) {
    let class = with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid, "{case}");
}

/// The edge of `b` whose middle is nearest `p`.
fn edge_near(b: &Brep, p: [f64; 3]) -> EdgeId {
    let p = Point3::new(p[0], p[1], p[2]);
    let far = |e: &scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => (0..=64)
            .map(|i| interval.min() + interval.length() * f64::from(i) / 64.0)
            .map(|t| (curve.point(t) - p).length())
            .fold(f64::INFINITY, f64::min),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    b.edges()
        .min_by(|a, b| far(a).total_cmp(&far(b)))
        .unwrap()
        .id()
}

fn round(b: &Brep, edges: &[EdgeId], r: f64) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(b, &[ask], cx).map(|d| d.done.body))
}

fn prism(outer: Vec<Segment>, height: f64) -> Brep {
    with_cx(|cx| {
        let region = Region::new(outer, Vec::new(), cx.doc.resolution()).unwrap();
        extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(height)), cx)
            .unwrap()
            .body
    })
}

/// The plate's width, x of the arc wall's axis less 21.
const W: f64 = 41.0 + 1.0 / 6.0;
/// The arc wall's axis (x, y), vertical, and its radius.
const AXIS: [f64; 2] = [W + 21.0, -21.0];
const WALL: f64 = 21.0;
/// A point of the plate's top front edge, and of the middle edge (the pin's picks).
const FRONT: [f64; 3] = [20.583_333_333_333_332, -21.0, 10.0];
const MIDDLE: [f64; 3] = [
    41.174_866_883_630_82,
    -20.413_218_067_968_561,
    9.415_188_112_149_071,
];
/// The closed forms' tolerance: off them by rounding only (the pin's).
const EXACT_TOL: f64 = 1e-9;

/// The pin's #851 plate with its concave R21 corner wall, its top front edge rounded R2.
fn front_rounded() -> Brep {
    let p = Point2::new;
    let plate = prism(
        vec![
            Segment::line(p(0.0, -21.0), p(W, -21.0)),
            Segment::arc(
                p(AXIS[0], AXIS[1]),
                p(W, -21.0),
                p(AXIS[0], 0.0),
                Sense::Reversed,
            ),
            Segment::line(p(AXIS[0], 0.0), p(0.0, 0.0)),
            Segment::line(p(0.0, 0.0), p(0.0, -21.0)),
        ],
        10.0,
    );
    sound("plate", &plate);
    let b = round(&plate, &[edge_near(&plate, FRONT)], 2.0).unwrap();
    sound("front", &b);
    b
}

/// The middle edge of `b` rounded `r` alone.
fn middle(b: &Brep, r: f64) -> Result<Brep, InsertError> {
    round(b, &[edge_near(b, MIDDLE)], r)
}

/// The distance of `p` from the arc wall's axis.
fn rho(p: Point3) -> f64 {
    let (dx, dy) = (p.x - AXIS[0], p.y - AXIS[1]);
    (dx * dx + dy * dy).sqrt()
}

/// The point at angle `phi` about the arc wall's axis (from -x towards +y), `rho` from it,
/// at height `z`.
fn about_axis(phi: f64, rho: f64, z: f64) -> Point3 {
    Point3::new(
        AXIS[0] - rho * fmath::cos(phi),
        AXIS[1] + rho * fmath::sin(phi),
        z,
    )
}

/// The closed forms of the middle edge rounded `r`, at its top End.
struct TopEnd {
    /// V's angle about the axis, asin(2 / 21): P is the half-plane at this angle.
    phi_v: f64,
    /// Where the rail on the R2 round meets its tangent edge T with the top face.
    q: Point3,
    /// The rolled rail's end on P (on the top face), and the wall rail's end on P.
    rail_end: Point3,
    wall_end: Point3,
    /// The ball centres at Q and on P.
    centre_q: Point3,
    centre_p: Point3,
    /// The vertex V.
    v: Point3,
}

impl TopEnd {
    fn new(r: f64) -> Self {
        let phi_v = fmath::asin(2.0 / WALL);
        let phi_q = fmath::asin(2.0 / (WALL + r));
        Self {
            phi_v,
            q: about_axis(phi_q, WALL + r, 10.0),
            rail_end: about_axis(phi_v, WALL + r, 10.0),
            wall_end: about_axis(phi_v, WALL, 10.0 - r),
            centre_q: about_axis(phi_q, WALL + r, 10.0 - r),
            centre_p: about_axis(phi_v, WALL + r, 10.0 - r),
            v: about_axis(phi_v, WALL, 10.0),
        }
    }

    /// The signed distance of `p` from P (positive past it, away from the bottom).
    fn past_p(&self, p: Point3) -> f64 {
        let n = Vec3::new(fmath::sin(self.phi_v), fmath::cos(self.phi_v), 0.0);
        (p - self.v).dot(n)
    }
}

/// `n + 1` points along edge `e`'s curve.
fn samples(b: &Brep, e: EdgeId, n: u32) -> Vec<Point3> {
    let EdgeShape::Curve { curve, interval } = b.edge(e).unwrap().shape() else {
        return Vec::new();
    };
    (0..=n)
        .map(|i| curve.point(interval.min() + interval.length() * f64::from(i) / f64::from(n)))
        .collect()
}

/// The one edge every sample of which `on` takes within `tol`, and its worst value.
fn the_edge(b: &Brep, what: &str, tol: f64, on: impl Fn(Point3) -> f64) -> (EdgeId, f64) {
    let found: Vec<(EdgeId, f64)> = b
        .edges()
        .filter_map(|g| {
            let pts = samples(b, g.id(), 16);
            let worst = pts.iter().map(|&p| on(p).abs()).fold(0.0, f64::max);
            (!pts.is_empty() && worst <= tol).then_some((g.id(), worst))
        })
        .collect();
    assert_eq!(found.len(), 1, "{what}: {found:?}");
    found.first().copied().unwrap()
}

/// Some end of edge `e` at `want`.
fn assert_ends_at(b: &Brep, e: EdgeId, what: &str, want: Point3, tol: f64) {
    let ends = b
        .edge(e)
        .unwrap()
        .ends()
        .map(|v| b.vertex(v).unwrap().point());
    let d = ends
        .iter()
        .map(|&p| (p - want).length())
        .fold(f64::INFINITY, f64::min);
    assert!(d <= tol, "{what}: ends {ends:?}, want {want:?} ({d:e} off)");
}

/// Checks the middle edge rounded `r` at its top End: the rail rolls over T onto the top
/// face, the round from there to P is the top face's and the wall's, and the cap's edges
/// lie on the faces' sections by P. The rolled rail's edge is the rail's fitted curve: off
/// its circle within `rail_tol`.
fn check_top_end(b: &Brep, r: f64, rail_tol: f64) {
    let t = TopEnd::new(r);

    // the rolled rail: on the top face (z = 10) on the circle of radius 21 + r about the
    // axis, from T (at Q) to P
    let (rail, off) = the_edge(b, "the rolled rail", rail_tol, |p| {
        if t.past_p(p) > EXACT_TOL || (p - t.q).length() > 4.0 * r {
            1.0
        } else {
            (p.z - 10.0).abs().max((rho(p) - (WALL + r)).abs())
        }
    });
    eprintln!("r {r}: the rolled rail off its closed form by {off:e}");
    assert_ends_at(b, rail, "the rolled rail at T", t.q, EXACT_TOL);
    assert_ends_at(b, rail, "the rolled rail on P", t.rail_end, EXACT_TOL);

    // the cap's edge on the top face: the top face's line in P from the rail's end to V
    let seg = t.v - t.rail_end;
    let (cap_top, _) = the_edge(b, "the cap's edge on the top face", EXACT_TOL, |p| {
        let s = ((p - t.rail_end).dot(seg) / seg.dot(seg)).clamp(0.0, 1.0);
        (p - (t.rail_end + seg * s)).length()
    });
    assert_ends_at(
        b,
        cap_top,
        "the top cap edge at the rail",
        t.rail_end,
        EXACT_TOL,
    );
    assert_ends_at(b, cap_top, "the top cap edge at V", t.v, EXACT_TOL);

    // the cap's edge on the wall: the wall's line in P (vertical) from the wall rail to V
    let (cap_wall, _) = the_edge(b, "the cap's edge on the wall", EXACT_TOL, |p| {
        (p - Point3::new(t.v.x, t.v.y, p.z.clamp(10.0 - r, 10.0))).length()
    });
    assert_ends_at(
        b,
        cap_wall,
        "the wall cap edge at its rail",
        t.wall_end,
        EXACT_TOL,
    );

    // the end rib: the ball's circle on P from the wall's rail to the top face's
    let (rib, off) = the_edge(b, "the end rib", EXACT_TOL, |p| {
        ((p - t.centre_p).length() - r).abs().max(t.past_p(p).abs())
    });
    eprintln!("r {r}: the end rib off its circle by {off:e}");
    assert_ends_at(b, rib, "the end rib on the top face", t.rail_end, EXACT_TOL);
    assert_ends_at(b, rib, "the end rib on the wall", t.wall_end, EXACT_TOL);

    // the seam where the rail rolls over: the ball's circle in the section plane at Q (the
    // half-plane through the axis and Q), between the round on the R2 round and the round
    // on the top face
    let nq = {
        let (dx, dy) = (t.centre_q.x - AXIS[0], t.centre_q.y - AXIS[1]);
        Vec3::new(dy, -dx, 0.0) * (1.0 / (dx * dx + dy * dy).sqrt())
    };
    let (seam, off) = the_edge(b, "the rollover seam", EXACT_TOL, |p| {
        ((p - t.centre_q).length() - r)
            .abs()
            .max((p - t.centre_q).dot(nq).abs())
    });
    eprintln!("r {r}: the rollover seam off its circle by {off:e}");
    assert_ends_at(b, seam, "the seam at T", t.q, EXACT_TOL);
}

/// The middle edge rounded 0.25 builds: its rail rolls over T onto the top face before the
/// top End, and the cap's edge on the top face is the top face's line in P. The round takes
/// less than its ball's corner, r^2 (1 - pi/4), along the edge (a quarter of the R2 round's
/// circle and the rolled stretch).
#[test]
fn the_middle_edge_r0_25_rolls_over_onto_the_top_face_before_its_end() {
    let b = front_rounded();
    let a = middle(&b, 0.25).unwrap();
    sound("r 0.25", &a);
    let removed = vol(&b) - vol(&a);
    let corner = 0.0625 * (1.0 - core::f64::consts::FRAC_PI_4);
    assert!(
        removed > 0.0 && removed < corner * (core::f64::consts::PI + 0.1),
        "{removed}"
    );
    check_top_end(&a, 0.25, EXACT_TOL);
}

/// At r 1 the rolled stretch is four times as long: it builds the same way.
#[test]
fn the_middle_edge_r1_rolls_over_onto_the_top_face_before_its_end() {
    let b = front_rounded();
    let a = middle(&b, 1.0).unwrap();
    sound("r 1", &a);
    check_top_end(&a, 1.0, EXACT_TOL);
}

/// Closer to r 2 the ball's foot on the R2 round sits further past T at P: asin(2 r /
/// (21 (2 - r))), 42 degrees at r 1.75. It still builds the same way; its rolled stretch is
/// longer, and the rail's fitted curve lies off its circle (the pin's 1e-8).
#[test]
fn the_middle_edge_r1_75_rolls_over_onto_the_top_face_before_its_end() {
    let b = front_rounded();
    let a = middle(&b, 1.75).unwrap();
    sound("r 1.75", &a);
    check_top_end(&a, 1.75, 1e-8);
}

/// At r 2, the R2 round's own radius, the ball's offset of the R2 round collapses onto its
/// axis: refused as such (`OffsetCollapses`), naming 2 less the fit margin.
#[test]
fn the_middle_edge_at_the_front_round_s_radius_is_refused_as_a_collapsed_offset() {
    let b = front_rounded();
    match middle(&b, 2.0) {
        Err(InsertError::Plan(PlanError::Trace {
            cause: TraceError::OffsetCollapses { fits, .. },
            ..
        })) => assert!(fits < 2.0 && fits > 1.95, "{fits}"),
        got => panic!("{got:?}"),
    }
}

/// Just short of r 42/23 the ball's foot on the R2 round at P would be 90 degrees past T
/// (its centre on the R2 round's offset as far from the wall's axis's plane through T as
/// it goes), past where the R2 round runs on (45 degrees): the rails traced on it end short
/// of P. The ball rolls over T onto the top face long before P, as at r 0.25, and on it
/// reaches P.
#[test]
fn the_middle_edge_just_short_of_r_42_23_rolls_over_onto_the_top_face_before_its_end() {
    let r = 42.0 / 23.0 - 1e-3;
    let b = front_rounded();
    let a = middle(&b, r).unwrap();
    sound("r 42/23", &a);
    check_top_end(&a, r, 1e-8);
}

/// The round's ball touching the R2 round on T lies short of P (at the angle
/// asin(2 / (21 + r)) about the wall's axis, short of the vertex's asin(2 / 21)) for every r:
/// part of the round lies between the edge's ends, so it is not refused as rolling past an
/// end (#14846). At r 1.9 the wall rail's net stops at the bisection floor where the ball's
/// offset in the R2 round is 0.1, its sampled distance far inside the fit tolerance: it is
/// kept sampled (`Owed::NetSpanFloor`), and the round builds to the pin's closed forms.
#[test]
fn the_middle_edge_r1_9_is_not_refused_as_rolling_past_an_end() {
    let r: f64 = 1.9;
    assert!(2.0 / (21.0 + r) < 2.0 / 21.0);
    let b = front_rounded();
    let a = middle(&b, r).unwrap();
    sound("r 1.9", &a);
    check_top_end(&a, r, 1e-8);
}
