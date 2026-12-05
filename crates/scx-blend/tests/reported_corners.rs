// Written for solidcorex. Apache-2.0.
//! Family I, group F1 (plan 3.9): blends that meet at corners and vertices. Each row is a
//! stand-in, the smallest synthetic body that shows the geometry a public issue's text
//! describes.
//!
//! `PART_1` is piece SX-15 (#5061 #12254 #12906 #12925 #13339 #13648 #13706 #15276 #15407):
//! a round along a rim arc that ends at a notch and the notch's top loop, a run that turns
//! from convex to concave at a vertex where another face starts (a single pick the tangent
//! chain carries on), a chamfer where a rib's top meets a ring's wall, a tongue's foot that
//! runs on past the board as a convex edge, a concave arc foot and a convex upright meeting
//! at one vertex, two setback corners on one short edge, a rim chamfered to a point and every
//! edge of a convex polyhedron chamfered, a tangent chain over a corner cylinder split along
//! its axis, and every edge of a holed plate chamfered with a mixed corner beside it.
//!
//! `PART_2` is piece SX-16 (#15641 #16948 #18424 #24318 core#3295 core#3314 core#3374
//! core#3456): a concave round that consumes a short side and rolls onto a boss it runs into
//! tangentially, a convex and a concave edge rounded or chamfered together at one vertex,
//! rim arcs rounded between slots, a round along a chamfer's edge through a shelf's pointed
//! ends, a chain that folds at a step beside a narrow round on a leaning side, a vertex where
//! three convex and three concave edges meet, chamfers at a concave three-edge corner, a round
//! beside an earlier round that uses up its whole wall, and rounds where bores cross.
//! #15641's second item (a profile arc of radius 9 or more running into an earlier rounded
//! edge) has no row: the text does not give that round's size and place, so it needs the
//! reporter's file. (The issue's to-do guesses items 2 and 3 share a cause; its reproduction
//! comment reads item 2 as item 1's.)
//!
//! Recipes: synthetic stand-ins from the public text of the issues each row names (read with
//! `gh issue view`), and for #16948 the probe branch's own synthetic seed (the issue's text
//! gives only its four picked points on a rim of radius 22.5 at height 7.5); no reporter
//! file, name, part or attachment coordinate is in any of them. Truths are closed forms
//! derived here or from `suite::truth`, or closed-form bounds; never a kernel's output.
//!
//! **Bounds, part 1** (plan 3.9, "anything else"): a blend changes the body only within the
//! square prism of its size along each picked edge (a convex edge loses at most `s²` of
//! section per length, a concave one gains at most that), except near a vertex where it ends
//! or meets another blend; there the change is allowed the cube `(2s)³` more. So
//! `lo = V₀ − s² Σ L_convex − n (2s)³` and `hi = V₀ + s² Σ L_concave + n (2s)³`, `n` the
//! vertices where a picked run ends off a square end face or meets another, and the
//! prism along an arc is its square section swept by Pappus (`turn · (R ∓ s/2) · s²`), or
//! taken on its far side (`turn · (R + s) · s²`) where that is simpler.
//!
//! **Bounds, part 2.** Where the corner's shape is a construction choice (scx's or anyone's),
//! a row asks I1 and closed-form bounds, not one volume. Two kinds are used. Near a vertex:
//! every construction differs from the blends made alone (each edge's plain section along its
//! whole length) only inside a box of a few times the size about the vertex, so the volume
//! lies within that box's volume of the sum made alone; each row says which box. Along a
//! convex edge whose section is not a closed form: the round takes no more than the square
//! of the stated reach of the size along the edge, and adds nothing.
//!
//! `KNOWN` measured at scx `59563c0e47a609df98ed7aafd9ad393138411985` (the suite's base on
//! the fork's `blend-suite` branch).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, FRAC_PI_6, PI};
use std::sync::OnceLock;

use scx_blend::BlendOptions;
use scx_boolean::BooleanOp;
use scx_brep::Brep;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{self, Region, Segment, Span};
use scx_testkit::relations::Known;

use crate::suite::alter::Alter;
use crate::suite::bodies::{block_at, combine, cylinder_at, prism_in};
use crate::suite::judge::{CaseN, Expect, Tally, table_n};
use crate::suite::run::{Kind, asks, doc, mm, run, vol, with_cx};
use crate::suite::truth::{
    ball_corner, chamfer_mitre3, convex_volume, integral, ring_chamfer, ring_round, spandrel,
    straight_round,
};

/// One stand-in: the issue it stands in for, its group and what its body shows, and the case.
pub(crate) struct Standin {
    /// `#N` (a SolidCraft issue) or `core#N`.
    pub issue: &'static str,
    /// The issue group of plan 3.9.
    pub group: &'static str,
    /// What the body and the ask show, from the issue's text.
    pub what: &'static str,
    /// The case.
    pub case: CaseN,
}

// ---- plane sections -----------------------------------------------------------------------

/// `½ ∮ (x dy − y dx)` along the segment from `a` to `b`: a line's share of a loop's area by
/// Green's theorem.
fn green_line(a: [f64; 2], b: [f64; 2]) -> f64 {
    0.5 * (a[0] * b[1] - b[0] * a[1])
}

/// The same along the arc about `c` of radius `r` from the angle `t0` to `t1` (either way):
/// with `x = cₓ + r cos t`, `y = c_y + r sin t` the integrand is
/// `r² + cₓ r cos t + c_y r sin t`.
fn green_arc(c: [f64; 2], r: f64, t0: f64, t1: f64) -> f64 {
    0.5 * (r * r * (t1 - t0) + c[0] * r * (fmath::sin(t1) - fmath::sin(t0))
        - c[1] * r * (fmath::cos(t1) - fmath::cos(t0)))
}

fn angle_of(c: [f64; 2], p: [f64; 2]) -> f64 {
    fmath::atan2(p[1] - c[1], p[0] - c[0])
}

fn on_circle(c: [f64; 2], r: f64, t: f64) -> [f64; 2] {
    [c[0] + r * fmath::cos(t), c[1] + r * fmath::sin(t)]
}

/// The polygon's area by the shoelace, its corners counter-clockwise.
fn shoelace(pts: &[[f64; 2]]) -> f64 {
    let n = pts.len();
    (0..n)
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % n]);
            a[0] * b[1] - b[0] * a[1]
        })
        .sum::<f64>()
        / 2.0
}

/// The circular segment between a chord and its arc of `angle` (radians) on radius `r`.
fn segment_area(r: f64, angle: f64) -> f64 {
    r * r * (angle - fmath::sin(angle)) / 2.0
}

/// The section a round `r` leaves in the wedge at `e` of a revolved body's `(ρ, z)` half
/// plane between the faces running from `e` along the unit directions `u1` and `u2`, and its
/// first moment `∫ ρ dA` (so a whole turn removes `2π` times it, by Pappus). With `θ` the
/// interior angle, the tangent points are `t = r cot(θ/2)` along each face and the centre
/// `O` is `r / sin(θ/2)` along the bisector `b`; the section is the kite `e, T₁, O, T₂` (two
/// triangles of area `r t / 2`, each with its centroid at the mean of its corners) less the
/// sector at `O` of angle `φ = π − θ`, whose centroid lies `4 r sin(φ/2) / (3 φ)` from `O`
/// towards `e`.
fn wedge_section(e: [f64; 2], u1: [f64; 2], u2: [f64; 2], r: f64) -> (f64, f64) {
    let theta = fmath::acos(u1[0] * u2[0] + u1[1] * u2[1]);
    let t = r / fmath::tan(theta / 2.0);
    let t1 = [e[0] + t * u1[0], e[1] + t * u1[1]];
    let t2 = [e[0] + t * u2[0], e[1] + t * u2[1]];
    let n = fmath::hypot(u1[0] + u2[0], u1[1] + u2[1]);
    let b = [(u1[0] + u2[0]) / n, (u1[1] + u2[1]) / n];
    let d = r / fmath::sin(theta / 2.0);
    let o = [e[0] + d * b[0], e[1] + d * b[1]];
    let tri = r * t / 2.0;
    let phi = PI - theta;
    let sector = phi * r * r / 2.0;
    let g = o[0] - b[0] * 4.0 * r * fmath::sin(phi / 2.0) / (3.0 * phi);
    let area = 2.0 * tri - sector;
    let moment = tri * (e[0] + t1[0] + o[0]) / 3.0 + tri * (e[0] + o[0] + t2[0]) / 3.0 - sector * g;
    (area, moment)
}

/// The volume a round `r` of the top rim of an upright cylinder of radius `big_r` takes where
/// the body at radius `ρ` spans the angle `span(ρ)` (the rim between end faces that are
/// planes along the axis, each cutting the round off as it cuts the solid): the spandrel's
/// `∫ depth(ρ) ρ span(ρ) dρ`. With `ρ = R − r + r sin t` the depth below the top is
/// `r (1 − cos t)` and `dρ = r cos t dt`, so the integrand is smooth.
fn rim_round(big_r: f64, r: f64, span: impl Fn(f64) -> f64) -> f64 {
    integral(
        |t| {
            let rho = big_r - r + r * fmath::sin(t);
            r * (1.0 - fmath::cos(t)) * rho * span(rho) * r * fmath::cos(t)
        },
        0.0,
        FRAC_PI_2,
    )
}

// ---- building ------------------------------------------------------------------------------

fn e(x: impl core::fmt::Debug) -> String {
    format!("{x:?}")
}

fn pt(p: [f64; 2]) -> Point2 {
    Point2::new(p[0], p[1])
}

fn frame_at(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Result<Frame, String> {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .ok_or_else(|| "frame".into())
}

/// The frame whose `x, y` plane is the world's `y, z` plane at `x = x0`, extruding along `+x`.
fn yz_frame(x0: f64) -> Result<Frame, String> {
    frame_at([x0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0])
}

/// The region bounded by `segs` in `frame`'s `x, y` plane, extruded from `0` to `h`.
fn extruded(frame: &Frame, segs: Vec<Segment>, h: f64) -> Result<Brep, String> {
    let doc = doc();
    let region = Region::new(segs, vec![], doc.resolution()).map_err(e)?;
    made::extrude(
        &region,
        frame,
        Span::new(Length::from_mm(0.0), Length::from_mm(h)),
        &doc,
    )
    .map(|m| m.body)
    .map_err(e)
}

/// The cylinder of radius `r` about `frame`'s z axis from `0` to `h` (its seam on the
/// frame's x axis side).
fn cylinder_in(frame: &Frame, r: f64, h: f64) -> Result<Brep, String> {
    made::cylinder(frame, Length::from_mm(r), Length::from_mm(h), &doc())
        .map(|m| m.body)
        .map_err(e)
}

/// `body` if its volume is `want` to `1e-10` relative (the measure's own accuracy is `1e-12`;
/// leave it room on the curved bodies).
fn checked(body: Brep, want: f64, name: &str) -> Result<Brep, String> {
    let v = vol(&body)?;
    if (v - want).abs() > 1e-10 * want {
        return Err(format!("{name} measures {v}, not {want}"));
    }
    Ok(body)
}

/// `body` with an earlier blend of `kind` at `size` on the picked edges and their smooth runs.
fn blended(
    body: &Brep,
    picks: &[[f64; 3]],
    kind: Kind,
    size: f64,
    name: &str,
) -> Result<Brep, String> {
    let a = asks(body, picks, kind, size)?;
    let out = run(body, &a, &BlendOptions::default());
    out.body()
        .cloned()
        .ok_or_else(|| format!("{name}: the earlier blend does not build: {}", out.line()))
}

/// [`blended`], its volume checked against `want`.
fn earlier(
    body: &Brep,
    picks: &[[f64; 3]],
    kind: Kind,
    size: f64,
    want: f64,
    name: &str,
) -> Result<Brep, String> {
    checked(blended(body, picks, kind, size, name)?, want, name)
}

/// [`blended`], its volume checked to lie in `[lo, hi]` (where the earlier blend's truth is a
/// pair of bounds).
fn earlier_within(
    body: &Brep,
    picks: &[[f64; 3]],
    kind: Kind,
    size: f64,
    (lo, hi): (f64, f64),
    name: &str,
) -> Result<Brep, String> {
    let b = blended(body, picks, kind, size, name)?;
    let v = vol(&b)?;
    if v < lo || v > hi {
        return Err(format!("{name} measures {v}, outside [{lo}, {hi}]"));
    }
    Ok(b)
}

fn opts() -> BlendOptions {
    BlendOptions::default()
}

/// The convex polyhedron with `corners` and the faces `rings` (counter-clockwise seen from
/// outside), by `scx_make::polyhedron`.
fn polyhedron(corners: &[[f64; 3]], rings: &[[usize; 3]]) -> Result<Brep, String> {
    let pts: Vec<Point3> = corners
        .iter()
        .map(|c| Point3::new(c[0], c[1], c[2]))
        .collect();
    with_cx(|cx| scx_make::polyhedron(&pts, rings, cx))
        .map(|m| m.body)
        .map_err(e)
}

/// The planes `n · x <= c` of the box `[lo, hi]`, with the chamfer plane of each of its twelve
/// edges at the equal distance `d`: for the edge between the faces `n₁ · x <= c₁` and
/// `n₂ · x <= c₂` (unit and square to each other), the plane through the two rails `d` into
/// each face is `(n₁ + n₂) · x <= c₁ + c₂ − d`.
fn chamfered_box(lo: [f64; 3], hi: [f64; 3], d: f64) -> Vec<([f64; 3], f64)> {
    let mut faces = Vec::new();
    for axis in 0..3 {
        let mut n = [0.0; 3];
        n[axis] = -1.0;
        faces.push((n, -lo[axis]));
        let mut n = [0.0; 3];
        n[axis] = 1.0;
        faces.push((n, hi[axis]));
    }
    let mut planes = faces.clone();
    for (i, a) in faces.iter().enumerate() {
        for b in &faces[i + 1..] {
            let square = a.0.iter().zip(b.0).map(|(x, y)| x * y).sum::<f64>() == 0.0;
            if square {
                let n = [a.0[0] + b.0[0], a.0[1] + b.0[1], a.0[2] + b.0[2]];
                planes.push((n, a.1 + b.1 - d));
            }
        }
    }
    planes
}

/// The middles of the box `[lo, hi]`'s twelve edges.
const fn box_edges(lo: [f64; 3], hi: [f64; 3]) -> [[f64; 3]; 12] {
    let m = [
        (lo[0] + hi[0]) / 2.0,
        (lo[1] + hi[1]) / 2.0,
        (lo[2] + hi[2]) / 2.0,
    ];
    [
        [m[0], lo[1], lo[2]],
        [m[0], hi[1], lo[2]],
        [m[0], lo[1], hi[2]],
        [m[0], hi[1], hi[2]],
        [lo[0], m[1], lo[2]],
        [hi[0], m[1], lo[2]],
        [lo[0], m[1], hi[2]],
        [hi[0], m[1], hi[2]],
        [lo[0], lo[1], m[2]],
        [hi[0], lo[1], m[2]],
        [lo[0], hi[1], m[2]],
        [hi[0], hi[1], m[2]],
    ]
}

// ---- #5061: a rim arc that ends square at a notch ------------------------------------------

/// The cylinder of radius 20 about z from 0 to 20 with the quadrant `x, y > 0` cut away above
/// `z = 10`: `8000π − 1000π`. Its top rim is an arc of `3π/2` ending on the notch's two
/// walls, the planes `x = 0` and `y = 0` through the axis, so square to the arc.
fn notched5061() -> Result<Brep, String> {
    let b = combine(
        &cylinder_at([0.0; 3], 20.0, 20.0)?,
        &block_at([0.0, 0.0, 10.0], [25.0, 25.0, 15.0])?,
        BooleanOp::Subtract,
    )?;
    checked(b, notched5061_v0(), "#5061's notched cylinder")
}

fn notched5061_v0() -> f64 {
    7000.0 * PI
}

/// The rim arc rounded 2: the ring round over `3π/2` (`truth::ring_round`), its ends square on
/// the notch's walls.
fn rim5061_round() -> f64 {
    notched5061_v0() - ring_round(20.0, 2.0, true, 1.5 * PI)
}

/// The same, chamfered 2 (`truth::ring_chamfer`).
fn rim5061_chamfer() -> f64 {
    notched5061_v0() - ring_chamfer(20.0, 2.0, true, 1.5 * PI)
}

/// The whole top loop rounded 2: the rim arc and the notch's two top edges, each 20 long, all
/// convex. The loop meets itself at three vertices (two where the arc turns into a wall's edge,
/// one at the notch's inside corner). The arc's prism `2 × 2` has its centroid at `R − 1`.
fn loop5061_lo() -> f64 {
    let s = 2.0;
    notched5061_v0() - s * s * (1.5 * PI * (20.0 - s / 2.0) + 40.0) - 3.0 * 8.0 * s * s * s
}

fn loop5061_hi() -> f64 {
    notched5061_v0()
}

// ---- #12254: a run that turns from convex to concave -------------------------------------

/// A ledge `[0, 20] × [0, 5] × [0, 15]` before a lower back `[0, 20] × [5, 10] × [0, 10]`, with
/// a tower `[15, 20] × [5, 10] × [0, 20]` at the back right. The ledge's back top edge
/// (`y = 5`, `z = 15`) is convex for `x < 15` and concave beside the tower: one straight run
/// that turns over at the tower's corner, which the tangent chain carries on.
fn ledge12254() -> Result<Brep, String> {
    let b = combine(
        &block_at([0.0; 3], [20.0, 5.0, 15.0])?,
        &block_at([0.0, 5.0, 0.0], [20.0, 5.0, 10.0])?,
        BooleanOp::Union,
    )?;
    let b = combine(
        &b,
        &block_at([15.0, 5.0, 0.0], [5.0, 5.0, 20.0])?,
        BooleanOp::Union,
    )?;
    checked(b, ledge12254_v0(), "#12254's ledge and tower")
}

/// The control: the ledge and its lower back with no tower, so the back top edge is one
/// convex edge, square at both ends.
fn bare12254() -> Result<Brep, String> {
    let b = combine(
        &block_at([0.0; 3], [20.0, 5.0, 15.0])?,
        &block_at([0.0, 5.0, 0.0], [20.0, 5.0, 10.0])?,
        BooleanOp::Union,
    )?;
    checked(b, 2500.0, "#12254's ledge without its tower")
}

/// The bare ledge's edge rounded 1: the spandrel taken along 20.
fn bare12254_round() -> f64 {
    2500.0 - straight_round(1.0, 20.0)
}

fn ledge12254_v0() -> f64 {
    1500.0 + 1000.0 + 250.0
}

/// The run at size 1: 15 convex, 5 concave; its ends are square on the end faces `x = 0` and
/// `x = 20`, and it turns over at one vertex.
fn ledge12254_lo() -> f64 {
    ledge12254_v0() - 15.0 - 8.0
}

fn ledge12254_hi() -> f64 {
    ledge12254_v0() + 5.0 + 8.0
}

// ---- #12906: a rib's top meets a ring's wall ----------------------------------------------

/// The rib's half angle about its middle, `y`: 15°.
const RIB: f64 = PI / 12.0;

/// The ring `25 <= r <= 30`, 20 high, with a rib on its outside: the sector `30 <= r <= 36`
/// of `30°` about the `y` axis, 10 high, its sides on the radial planes. The rib's top meets
/// the ring's wall in a concave arc of radius 30 at `z = 10`, square to the rib's sides.
fn ring12906() -> Result<Brep, String> {
    let ring = combine(
        &cylinder_at([0.0; 3], 30.0, 20.0)?,
        &cylinder_at([0.0, 0.0, -1.0], 25.0, 22.0)?,
        BooleanOp::Subtract,
    )?;
    let at = |r: f64, a: f64| [r * fmath::cos(a), r * fmath::sin(a)];
    let (a0, a1) = (FRAC_PI_2 - RIB, FRAC_PI_2 + RIB);
    let wedge = prism_in(
        &Frame::WORLD,
        &[at(27.0, a0), at(40.0, a0), at(40.0, a1), at(27.0, a1)],
        10.0,
    )?;
    let rib = combine(
        &cylinder_at([0.0; 3], 36.0, 10.0)?,
        &wedge,
        BooleanOp::Intersect,
    )?;
    let b = combine(&ring, &rib, BooleanOp::Union)?;
    checked(b, ring12906_v0(), "#12906's ribbed ring")
}

/// `π (30² − 25²) 20 + (30°/2)(36² − 30²) 10`.
fn ring12906_v0() -> f64 {
    5500.0 * PI + RIB * (36.0 * 36.0 - 30.0 * 30.0) * 10.0
}

/// The concave arc chamfered 2: the triangle `2²/2` swept `30°` outside the wall,
/// `truth::ring_chamfer(30, 2, concave)`.
fn rib12906_chamfer() -> f64 {
    ring12906_v0() + ring_chamfer(30.0, 2.0, false, 2.0 * RIB)
}

/// The concave arc rounded 2, `truth::ring_round(30, 2, concave)`.
fn rib12906_round() -> f64 {
    ring12906_v0() + ring_round(30.0, 2.0, false, 2.0 * RIB)
}

/// The rib's top is 6 wide: a concave chamfer whose leg on it is wider runs off its far,
/// sharp edge.
fn six() -> f64 {
    6.0
}

fn just_under_six() -> f64 {
    6.0 - 6e-3
}

// ---- #12925: a tongue's foot that runs off the board ----------------------------------------

/// The board `[0, 60] × [0, 40] × [0, 6]` with a tongue `[0, len] × [10, 20] × [6, 16]` on it.
fn board12925(len: f64) -> Result<Brep, String> {
    let b = combine(
        &block_at([0.0; 3], [60.0, 40.0, 6.0])?,
        &block_at([0.0, 10.0, 6.0], [len, 10.0, 10.0])?,
        BooleanOp::Union,
    )?;
    checked(b, 14400.0 + 100.0 * len, "#12925's board and tongue")
}

/// The tongue 70 long, 10 past the board's end: its foot (concave over the board) runs on as
/// the convex edge of its overhang's underside, one straight run.
fn overhang12925() -> Result<Brep, String> {
    board12925(70.0)
}

/// The tongue as long as the board: its foot is one concave edge, square at both ends.
fn flush12925() -> Result<Brep, String> {
    board12925(60.0)
}

/// The run at 2: 60 concave, 10 convex, one vertex where it turns over; both ends square.
fn overhang12925_lo() -> f64 {
    21400.0 - 4.0 * 10.0 - 64.0
}

fn overhang12925_hi() -> f64 {
    21400.0 + 4.0 * 60.0 + 64.0
}

/// The flush tongue's foot rounded 2: the spandrel added along 60.
fn flush12925_round() -> f64 {
    20400.0 + straight_round(2.0, 60.0)
}

// ---- #13339: a concave arc foot and a convex upright at one vertex ------------------------

/// `acos(0.6)`: where the boss's flat `x = 6` meets its circle of radius 10.
fn flat13339() -> f64 {
    fmath::acos(0.6)
}

/// The plate `[−20, 20]² × [0, 5]` with a D boss on it: the cylinder of radius 10, 10 high,
/// cut flat at `x = 6`. The boss's arc foot (concave) and the upright where its flat meets
/// its wall (convex) meet at `(6, 8, 5)`.
fn dboss13339() -> Result<Brep, String> {
    let boss = combine(
        &cylinder_at([0.0, 0.0, 5.0], 10.0, 10.0)?,
        &block_at([-11.0, -11.0, 4.0], [17.0, 22.0, 12.0])?,
        BooleanOp::Intersect,
    )?;
    let b = combine(
        &block_at([-20.0, -20.0, 0.0], [40.0, 40.0, 5.0])?,
        &boss,
        BooleanOp::Union,
    )?;
    checked(b, dboss13339_v0(), "#13339's plate and D boss")
}

/// The plate and the boss: the disc less its segment past `x = 6`,
/// `r² acos(d/r) − d √(r² − d²) = 100 acos 0.6 − 48`.
fn dboss13339_v0() -> f64 {
    8000.0 + 10.0 * (100.0 * PI - (100.0 * flat13339() - 48.0))
}

/// Size 1: the arc foot, concave over `2π − 2 acos 0.6` on the far side `R + 1`, and the
/// upright, convex, 10 long; three vertices (the mixed one and the arc's other end off the
/// square, the upright's top square but counted too).
fn dboss13339_lo() -> f64 {
    dboss13339_v0() - 10.0 - 3.0 * 8.0
}

fn dboss13339_hi() -> f64 {
    dboss13339_v0() + (2.0 * PI - 2.0 * flat13339()) * 11.0 + 3.0 * 8.0
}

// ---- #13648: two setback corners on one short edge ------------------------------------------

/// The block `[0, 12] × [0, 30] × [0, 20]`: its front top edge, 12 long, has a corner at each
/// end.
fn block13648() -> Result<Brep, String> {
    block_at([0.0; 3], [12.0, 30.0, 20.0])
}

/// Five rounds 3 (the front top edge, both top side edges, both front uprights): a ball at
/// each front corner, `truth::ball_corner`.
fn balls13648() -> f64 {
    7200.0
        - straight_round(3.0, (12.0 - 6.0) + 2.0 * (30.0 - 3.0) + 2.0 * (20.0 - 3.0))
        - 2.0 * ball_corner(3.0)
}

/// The front top edge at 4 and the other four at 3: a setback corner at each end of the short
/// edge. Convex rounds only take material, so the body is the upper bound; the lower takes
/// the five prisms (both corners counted within them).
fn setbacks13648_lo() -> f64 {
    7200.0 - 16.0 * 12.0 - 9.0 * (30.0 + 30.0 + 20.0 + 20.0)
}

fn setbacks13648_hi() -> f64 {
    7200.0
}

// ---- #13706: a rim chamfered to a point; every edge of a convex polyhedron ------------------

/// The cylinder of radius 5, 10 high.
fn rod13706() -> Result<Brep, String> {
    cylinder_at([0.0; 3], 5.0, 10.0)
}

/// The top rim chamfered 5, the cap shrunk to the cone's apex: `250π − ring_chamfer(5, 5)`,
/// which is the cylinder below 5 and the cone above, `125π + 125π/3 = 500π/3`.
fn point13706() -> f64 {
    250.0 * PI - ring_chamfer(5.0, 5.0, true, 2.0 * PI)
}

/// The control at 4.5, which leaves a cap of radius 0.5.
fn short13706() -> f64 {
    250.0 * PI - ring_chamfer(5.0, 4.5, true, 2.0 * PI)
}

/// The octahedron `|x| + |y| + |z| <= 10`.
const OCTA: [[f64; 3]; 6] = [
    [10.0, 0.0, 0.0],
    [-10.0, 0.0, 0.0],
    [0.0, 10.0, 0.0],
    [0.0, -10.0, 0.0],
    [0.0, 0.0, 10.0],
    [0.0, 0.0, -10.0],
];

/// Its faces, counter-clockwise from outside: the face of signs `(sx, sy, sz)` runs the corners
/// on those half axes, in axis order where `sx sy sz > 0` and reversed in `y, z` otherwise.
fn octa_rings() -> Vec<[usize; 3]> {
    let mut rings = Vec::new();
    for sx in [0, 1] {
        for sy in [2, 3] {
            for sz in [4, 5] {
                let odd = (sx + sy + sz) % 2 == 1;
                rings.push(if odd { [sx, sz, sy] } else { [sx, sy, sz] });
            }
        }
    }
    rings
}

fn octa13706() -> Result<Brep, String> {
    let b = polyhedron(&OCTA, &octa_rings())?;
    checked(b, 4000.0 / 3.0, "#13706's octahedron")
}

/// The octahedron's face planes `s · x <= 10` and, for each edge between faces `s` and `s'`
/// (they differ in one sign), the chamfer plane `(s + s')/2 · x <= 10 − 2d/√6`: by symmetry it
/// is square to the faces' bisector, and on the face `(1, 1, 1)` the point `d` in from the
/// edge's middle `(5, 5, 0)`, along the face towards its centre, `(5, 5, 0) + d (−1, −1, 2)/√6`,
/// has `x + y = 10 − 2d/√6`.
fn octa_planes(d: f64) -> Vec<([f64; 3], f64)> {
    let mut planes = Vec::new();
    for sx in [-1.0, 1.0] {
        for sy in [-1.0, 1.0] {
            for sz in [-1.0, 1.0] {
                planes.push(([sx, sy, sz], 10.0));
            }
        }
    }
    let c = 10.0 - 2.0 * d / 6f64.sqrt();
    for a in [-1.0, 1.0] {
        for b in [-1.0, 1.0] {
            planes.push(([a, b, 0.0], c));
            planes.push(([0.0, a, b], c));
            planes.push(([a, 0.0, b], c));
        }
    }
    planes
}

/// The issue's chamfer size `√6`, past the `1.2247` the reported fault says fits.
const SQRT6: f64 = 2.449_489_742_783_178;

/// Every edge of the octahedron chamfered `√6`, mitred: `truth::convex_volume` of its planes,
/// the issue's `2944/3`.
fn octa13706_chamfer() -> f64 {
    convex_volume(&octa_planes(SQRT6), [[-11.0; 3], [11.0; 3]])
}

/// The octahedron's twelve edges, by their middles.
const OCTA_EDGES: &[[f64; 3]] = &[
    [5.0, 5.0, 0.0],
    [5.0, -5.0, 0.0],
    [-5.0, 5.0, 0.0],
    [-5.0, -5.0, 0.0],
    [0.0, 5.0, 5.0],
    [0.0, 5.0, -5.0],
    [0.0, -5.0, 5.0],
    [0.0, -5.0, -5.0],
    [5.0, 0.0, 5.0],
    [5.0, 0.0, -5.0],
    [-5.0, 0.0, 5.0],
    [-5.0, 0.0, -5.0],
];

fn cube13706() -> Result<Brep, String> {
    block_at([0.0; 3], [20.0; 3])
}

/// Every edge of the cube 20 chamfered 2, mitred: `truth::convex_volume`.
fn cube13706_chamfer() -> f64 {
    convex_volume(
        &chamfered_box([0.0; 3], [20.0; 3], 2.0),
        [[-1.0; 3], [21.0; 3]],
    )
}

const CUBE_EDGES: &[[f64; 3]] = &box_edges([0.0; 3], [20.0; 3]);

// ---- #15276: a tangent chain over a corner cylinder split along its axis ---------------------

/// The plan 40 × 30 with its corners rounded 5, extruded 10: one closed tangent loop of four
/// lines and four quarter arcs on top.
fn rounded15276() -> Result<Brep, String> {
    let segs = vec![
        Segment::line(pt([5.0, 0.0]), pt([35.0, 0.0])),
        Segment::arc(
            pt([35.0, 5.0]),
            pt([35.0, 0.0]),
            pt([40.0, 5.0]),
            Sense::Forward,
        ),
        Segment::line(pt([40.0, 5.0]), pt([40.0, 25.0])),
        Segment::arc(
            pt([35.0, 25.0]),
            pt([40.0, 25.0]),
            pt([35.0, 30.0]),
            Sense::Forward,
        ),
        Segment::line(pt([35.0, 30.0]), pt([5.0, 30.0])),
        Segment::arc(
            pt([5.0, 25.0]),
            pt([5.0, 30.0]),
            pt([0.0, 25.0]),
            Sense::Forward,
        ),
        Segment::line(pt([0.0, 25.0]), pt([0.0, 5.0])),
        Segment::arc(
            pt([5.0, 5.0]),
            pt([0.0, 5.0]),
            pt([5.0, 0.0]),
            Sense::Forward,
        ),
    ];
    let b = extruded(&Frame::WORLD, segs, 10.0)?;
    checked(b, rounded15276_v0(), "#15276's rounded plate")
}

fn rounded15276_v0() -> f64 {
    10.0 * (1200.0 - 4.0 * spandrel(5.0))
}

/// The top loop rounded `r`: straight rounds along the lines' `2 · 30 + 2 · 20` and a quarter
/// ring round on each corner's rim of radius 5.
fn loop15276(r: f64) -> f64 {
    rounded15276_v0() - straight_round(r, 100.0) - 4.0 * ring_round(5.0, r, true, FRAC_PI_2)
}

fn loop15276_r1() -> f64 {
    loop15276(1.0)
}

fn loop15276_r01() -> f64 {
    loop15276(0.1)
}

/// The back right corner's cylinder split by the plane through its axis at 45°: two faces of
/// one cylinder, the top arc cut in two at a vertex where the split's upright edge arrives.
const SPLIT15276: &[Alter] = &[Alter::Plane {
    face_at: [
        35.0 + 5.0 * core::f64::consts::FRAC_1_SQRT_2,
        25.0 + 5.0 * core::f64::consts::FRAC_1_SQRT_2,
        5.0,
    ],
    origin: [35.0, 25.0, 0.0],
    normal: [-1.0, 1.0, 0.0],
}];

// ---- #15407: every edge of a holed plate; a mixed corner ------------------------------------

/// The plate `[0, 60] × [0, 30] × [0, 5]` with two through holes of radius 3 at `(15, 15)`
/// and `(45, 15)`.
fn holed15407() -> Result<Brep, String> {
    let b = combine(
        &block_at([0.0; 3], [60.0, 30.0, 5.0])?,
        &cylinder_at([15.0, 15.0, -1.0], 3.0, 7.0)?,
        BooleanOp::Subtract,
    )?;
    let b = combine(
        &b,
        &cylinder_at([45.0, 15.0, -1.0], 3.0, 7.0)?,
        BooleanOp::Subtract,
    )?;
    checked(b, 9000.0 - 90.0 * PI, "#15407's holed plate")
}

/// Every edge chamfered 0.5, mitred: the chamfered box by `truth::convex_volume`, less the
/// holes and the four rims' chamfers. A hole's rim chamfer lies outside the hole's cylinder,
/// its centroid at `3 + d/3` from the axis (`truth::ring_chamfer`, concave side's sign).
fn holed15407_chamfer() -> f64 {
    let d = 0.5;
    convex_volume(
        &chamfered_box([0.0; 3], [60.0, 30.0, 5.0], d),
        [[-1.0; 3], [61.0, 31.0, 6.0]],
    ) - 90.0 * PI
        - 4.0 * ring_chamfer(3.0, d, false, 2.0 * PI)
}

const HOLED15407_EDGES: &[[f64; 3]] = &{
    let b = box_edges([0.0; 3], [60.0, 30.0, 5.0]);
    [
        b[0],
        b[1],
        b[2],
        b[3],
        b[4],
        b[5],
        b[6],
        b[7],
        b[8],
        b[9],
        b[10],
        b[11],
        [12.0, 15.0, 5.0],
        [12.0, 15.0, 0.0],
        [42.0, 15.0, 5.0],
        [42.0, 15.0, 0.0],
    ]
};

/// The plate `[0, 40]² × [0, 5]` with the block `[10, 30]² × [5, 15]` on it: at `(10, 10, 5)`
/// the block's convex upright meets its two concave foot edges.
fn boss15407() -> Result<Brep, String> {
    let b = combine(
        &block_at([0.0; 3], [40.0, 40.0, 5.0])?,
        &block_at([10.0, 10.0, 5.0], [20.0, 20.0, 10.0])?,
        BooleanOp::Union,
    )?;
    checked(b, 12000.0, "#15407's plate and block")
}

/// Size 0.5 on the upright (convex, 10) and the two feet (concave, 20 each): four vertices
/// (the mixed corner, the feet's far ends, the upright's top).
fn boss15407_lo() -> f64 {
    12000.0 - 0.25 * 10.0 - 4.0
}

fn boss15407_hi() -> f64 {
    12000.0 + 0.25 * 40.0 + 4.0
}

// ---- #15641: an arm whose short side runs into a boss tangentially --------------------------

/// #15641's boss centre: the arm's lower end is the half disc of radius 18 about it.
const B15641: [f64; 2] = [-54.0, -90.0];

/// #15641's arm, a hypothesis of the geometry the issue's reproduction comment describes for
/// item 1 (a side 25 long running tangentially into a boss of radius 18, rounded at R28,
/// which builds to R25 without the earlier foot round; the ball's centre `−54 + √(46² − 3²)` across). The 5 thickness and
/// the spans of 72, 36 and 25 beyond that side are invented (the probe's seed). The arm, 5
/// thick: the section `x ∈ [−72, 0], y ∈ [−65, −40]`, joined below by
/// `x ∈ [−72, −36]` down to `y = −90` and the lower half of the circle of radius 18 about
/// `(−54, −90)`. The side `x = −36` is 25 long and runs into the half circle tangentially at
/// `(−36, −90)`; the corner `(−36, −65)` between it and the face `y = −65` is concave.
fn arm15641() -> Result<Brep, String> {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let segs = vec![
        Segment::line(p(0.0, -65.0), p(0.0, -40.0)),
        Segment::line(p(0.0, -40.0), p(-72.0, -40.0)),
        Segment::line(p(-72.0, -40.0), p(-72.0, -90.0)),
        Segment::arc(pt(B15641), p(-72.0, -90.0), p(-36.0, -90.0), Sense::Forward),
        Segment::line(p(-36.0, -90.0), p(-36.0, -65.0)),
        Segment::line(p(-36.0, -65.0), p(0.0, -65.0)),
    ];
    checked(
        extruded(&Frame::WORLD, segs, 5.0)?,
        arm15641_v0(),
        "#15641's arm",
    )
}

fn arm15641_v0() -> f64 {
    5.0 * (72.0 * 25.0 + 36.0 * 25.0 + 162.0 * PI)
}

/// The concave corner's round `r` when it is wider than the 25 long side: its circle touches
/// the face `y = −65` at `T₁` and the boss from outside at `T₂`, so its centre `A` is
/// `(−54 + √((18 + r)² − (r − 25)²), −65 − r)`. Gives `A`, `T₁`, `T₂`.
fn fill15641(r: f64) -> ([f64; 2], [f64; 2], [f64; 2]) {
    let dx = ((18.0 + r) * (18.0 + r) - (r - 25.0) * (r - 25.0)).sqrt();
    let a = [B15641[0] + dx, -65.0 - r];
    let t1 = [a[0], -65.0];
    let k = 18.0 / (18.0 + r);
    let t2 = [
        B15641[0] + k * (a[0] - B15641[0]),
        B15641[1] + k * (a[1] - B15641[1]),
    ];
    (a, t1, t2)
}

/// The section the round 28 fills: the loop `T₁`, the corner `(−36, −65)`, the side's foot
/// `D = (−36, −90)`, the boss's arc on to `T₂` (clockwise), and the round's arc back to `T₁`
/// (clockwise), by Green's theorem. The side is wholly inside it: consumed.
fn filled15641(r: f64) -> f64 {
    let (a, t1, t2) = fill15641(r);
    let c = [-36.0, -65.0];
    let d = [-36.0, -90.0];
    green_line(t1, c)
        + green_line(c, d)
        + green_arc(B15641, 18.0, 0.0, angle_of(B15641, t2))
        + green_arc(a, r, angle_of(a, t2), FRAC_PI_2)
}

/// The round 28 rolls past the side onto the boss: the arm plus 5 times the filled section,
/// 8 faces (the side's face is gone, the round's is new).
fn rolled15641() -> f64 {
    arm15641_v0() + 5.0 * filled15641(28.0)
}

/// The round 20 fits on the side: the arm plus the concave spandrel along the 5.
fn fits15641() -> f64 {
    arm15641_v0() + 5.0 * spandrel(20.0)
}

// #15641, item 3: a ledge corner where a convex and a concave edge meet.

/// The ledge: the L section `(y, z)` = (0, 0) (20, 0) (20, 20) (10, 20) (10, 10) (0, 10),
/// 30 long along x. At `(0, 10, 10)` the concave edge along x meets the convex edge up the
/// riser's end; the end face's edge along the tread is left sharp.
fn ledge15641() -> Result<Brep, String> {
    let b = prism_in(
        &yz_frame(0.0)?,
        &[
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0, 20.0],
            [10.0, 20.0],
            [10.0, 10.0],
            [0.0, 10.0],
        ],
        30.0,
    )?;
    checked(b, 9000.0, "#15641's ledge")
}

/// The two rounds made alone: the concave one adds `A(r)` along 30, the convex one takes
/// `A(r)` along 10, each with square ends. Every corner differs from that only inside the box
/// `[0, r] × [10 − r, 10 + r] × [10 − r, 10 + 2r]` (both bands' reach about the vertex), of
/// volume `6r³`.
fn ledge15641_bounds(r: f64) -> (f64, f64) {
    let alone = 9000.0 + 30.0 * spandrel(r) - 10.0 * spandrel(r);
    (alone - 6.0 * r * r * r, alone + 6.0 * r * r * r)
}

fn ledge15641_lo_05() -> f64 {
    ledge15641_bounds(0.5).0
}
fn ledge15641_hi_05() -> f64 {
    ledge15641_bounds(0.5).1
}
fn ledge15641_lo_2() -> f64 {
    ledge15641_bounds(2.0).0
}
fn ledge15641_hi_2() -> f64 {
    ledge15641_bounds(2.0).1
}

// ---- #16948: rim arcs between slots -------------------------------------------------------

/// The disc's radius and height.
const R16948: f64 = 22.5;

/// The slots `(y₀, width)` cut from `x = 12` outwards: across `|y| ≤ 2`, and `7 ≤ |y| ≤ 9`.
const SLOTS16948: [(f64, f64); 3] = [(-2.0, 4.0), (7.0, 2.0), (-9.0, 2.0)];

/// #16948's stand-in (the probe's seed): the disc of radius 22.5, 7.5 high, with three slots
/// cut in from `x = 12`, which break the top rim into two tabs' arcs (`2 ≤ |y| ≤ 7`) and the
/// long arc round the back (`|y| ≥ 9`). The issue's four picks lie on these arcs.
fn disc16948() -> Result<Brep, String> {
    let mut d = cylinder_at([0.0; 3], R16948, 7.5)?;
    for (y0, w) in SLOTS16948 {
        d = combine(
            &d,
            &block_at([12.0, y0, -1.0], [15.0, w, 10.0])?,
            BooleanOp::Subtract,
        )?;
    }
    checked(d, disc16948_v0(), "#16948's disc")
}

/// The disc's area in `x ≥ 12, a ≤ y ≤ b`: `∫ (√(R² − y²) − 12) dy`, with
/// `∫ √(R² − y²) dy = (y √(R² − y²) + R² asin(y/R)) / 2`.
fn slot16948_area(a: f64, b: f64) -> f64 {
    let rr = R16948 * R16948;
    let f = |y: f64| (y * (rr - y * y).sqrt() + rr * fmath::asin(y / R16948)) / 2.0;
    f(b) - f(a) - 12.0 * (b - a)
}

fn disc16948_v0() -> f64 {
    7.5 * (PI * R16948 * R16948
        - SLOTS16948
            .iter()
            .map(|&(y0, w)| slot16948_area(y0, y0 + w))
            .sum::<f64>())
}

/// The angle the disc spans at radius `ρ` near the rim (where every slot reaches past it):
/// a whole turn less `|y| < 9` on the slot side, plus the two tabs `2 < |y| < 7`.
fn span16948(rho: f64) -> f64 {
    2.0 * PI - 2.0 * fmath::asin(9.0 / rho)
        + 2.0 * (fmath::asin(7.0 / rho) - fmath::asin(2.0 / rho))
}

/// The three arcs rounded `r`, each ending on the slots' walls: the disc less
/// [`rim_round`] over the span. 17 faces (14 and the three rounds).
fn rounded16948(r: f64) -> f64 {
    disc16948_v0() - rim_round(R16948, r, span16948)
}

fn rounded16948_r2() -> f64 {
    rounded16948(2.0)
}
fn rounded16948_r1() -> f64 {
    rounded16948(1.0)
}

// ---- #18424: a round along a chamfer's edge through a shelf's pointed ends ----------------

/// The points where the crescent's circle (radius 12 about `(−1, 0)`) crosses a circle of
/// radius `rho` about the origin: `(x + 1)² − x² = 144 − ρ²`, so `x = (143 − ρ²) / 2`.
fn cross18424(rho: f64) -> [f64; 2] {
    let x = (143.0 - rho * rho) / 2.0;
    [x, (rho * rho - x * x).sqrt()]
}

/// #18424's grooved disc before its chamfer: the disc of radius 14, 4 high, with a groove from below
/// (radius 10.5 to 12, 2 deep), widened at `z ∈ [1, 2]` on the left into the crescent inside
/// the circle of radius 12 about `(−1, 0)`, whose floor is a shelf at `z = 1` that narrows to
/// nothing at `(−0.5, ±11.99)`. The crescent's cut is the region inside that circle and
/// outside radius 11.25 about the origin (its part inside radius 12 lies in the groove), so
/// no two cut faces coincide.
fn disc18424() -> Result<Brep, String> {
    let plate = cylinder_at([0.0; 3], 14.0, 4.0)?;
    let groove = combine(
        &cylinder_at([0.0, 0.0, -1.0], 12.0, 3.0)?,
        &cylinder_at([0.0, 0.0, -2.0], 10.5, 5.0)?,
        BooleanOp::Subtract,
    )?;
    let q = cross18424(11.25);
    let c1 = [-1.0, 0.0];
    let segs = vec![
        Segment::arc(pt(c1), pt(q), pt([q[0], -q[1]]), Sense::Forward),
        Segment::arc(
            Point2::new(0.0, 0.0),
            pt([q[0], -q[1]]),
            pt(q),
            Sense::Reversed,
        ),
    ];
    let crescent = extruded(
        &frame_at([0.0, 0.0, 1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])?,
        segs,
        1.0,
    )?;
    let b = combine(&plate, &groove, BooleanOp::Subtract)?;
    let b = combine(&b, &crescent, BooleanOp::Subtract)?;
    checked(b, disc18424_v0(), "#18424's grooved disc")
}

/// The crescent: the disc of radius 12 about `(−1, 0)` less its lens with the disc about the
/// origin, `2r² acos(d/2r) − (d/2) √(4r² − d²)` at `d = 1`.
fn crescent18424() -> f64 {
    144.0 * PI - (288.0 * fmath::acos(1.0 / 24.0) - 0.5 * 575.0_f64.sqrt())
}

fn disc18424_v0() -> f64 {
    784.0 * PI - 2.0 * PI * (144.0 - 110.25) - crescent18424()
}

/// The grooved disc with the groove's outer bottom edge chamfered `up` the wall and `across` the
/// bottom: less the ring of the triangle `(12, 0) (12 + across, 0) (12, up)` (Pappus, its
/// centroid at `ρ = 12 + across/3`). At `up = 1` the chamfer reaches the shelf; 10 faces.
fn chamfered18424_v(up: f64, across: f64) -> f64 {
    disc18424_v0() - 2.0 * PI * (12.0 + across / 3.0) * (up * across / 2.0)
}

fn chamfered18424(up: f64, across: f64) -> Result<Brep, String> {
    earlier(
        &disc18424()?,
        &[[-12.0, 0.0, 0.0]],
        Kind::Chamfer2 {
            second: across / up,
            along: [0.0, 0.0, 1.0],
        },
        up,
        chamfered18424_v(up, across),
        "#18424's chamfered disc",
    )
}

/// The grooved disc with the 1 mm chamfer, cut as the ring between a cone (radius 13 at `z = −1`,
/// shrinking 0.5 per unit of height, so 12.5 at the bottom and 12 at the shelf) and a
/// cylinder of radius 11 inside the groove; above the shelf the cone runs inside the groove,
/// so it cuts nothing else. The row `18424-chamfer-that-ends-exactly-on-a-shelf` asks scx
/// for the same chamfer by `blend`, and it builds right; but on that body a point of the
/// chamfer's edge on the shelf's side picks two edges, so the rows that round the edge start
/// from this cut instead.
fn shelf18424() -> Result<Brep, String> {
    let f = frame_at([0.0, 0.0, -1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])?;
    let cone = with_cx(|cx| scx_make::cone(&f, [mm(13.0), mm(11.55)], mm(2.9), cx))
        .map(|m| m.body)
        .map_err(e)?;
    let ring = combine(
        &cone,
        &cylinder_at([0.0, 0.0, -2.0], 11.0, 5.0)?,
        BooleanOp::Subtract,
    )?;
    checked(
        combine(&disc18424()?, &ring, BooleanOp::Subtract)?,
        chamfered18424_v(1.0, 0.5),
        "#18424's chamfered disc",
    )
}

fn below18424() -> Result<Brep, String> {
    chamfered18424(0.9, 0.5)
}

/// The grooved disc with the 1 mm chamfer ([`chamfered18424_v`]).
fn chamfer18424_v() -> f64 {
    chamfered18424_v(1.0, 0.5)
}

/// The round `r` along the 1 mm chamfer's edge: convex all round, so it adds nothing. Its
/// section lies within `5r` of the edge (the ball's centre is at most `r / sin(θ/2)` from it
/// in the narrowest wedge, `θ` 63.4° between the chamfer and the shelf, plus where it rolls
/// past the narrowing shelf onto the crescent's wall), in a wedge of the body of at most
/// `θ = π − atan(1/2)` (the chamfer and the wall), so it takes at most `2π (12 + 5r)` times
/// `θ (5r)² / 2`. Loose: the shelf's pointed ends have no closed form.
fn shelf18424_bounds(r: f64) -> (f64, f64) {
    let v = chamfered18424_v(1.0, 0.5);
    let theta = PI - fmath::atan(0.5);
    (
        v - 2.0 * PI * (12.0 + 5.0 * r) * theta * 25.0 * r * r / 2.0,
        v,
    )
}

fn shelf18424_lo_03() -> f64 {
    shelf18424_bounds(0.3).0
}
fn shelf18424_hi_03() -> f64 {
    shelf18424_bounds(0.3).1
}
fn shelf18424_lo_005() -> f64 {
    shelf18424_bounds(0.05).0
}
fn shelf18424_hi_005() -> f64 {
    shelf18424_bounds(0.05).1
}

/// The control: the 0.9 chamfer's edge is a whole circle on the wall below the shelf, the
/// chamfer's cone (from `(12, 0.9)` towards `(12.5, 0)`) against the wall (up). The round
/// 0.05 takes `2π` times its section's moment ([`wedge_section`]); 11 faces.
fn below18424_round() -> f64 {
    let n = fmath::hypot(0.5, 0.9);
    let (_, m) = wedge_section([12.0, 0.9], [0.0, 1.0], [0.5 / n, -0.9 / n], 0.05);
    chamfered18424_v(0.9, 0.5) - 2.0 * PI * m
}

// ---- #24318: a chain that folds at a step beside a narrow round on a leaning side ----------

/// The centre height of the side rounds, radius 5: the leaning side's line through
/// `(12.9, 9)` along `(8, 20)` is tangent to the circle about `(15.9, z_c)`, so
/// `20 · 3 − 8 (z_c − 9) = −5 √464`.
fn zc24318() -> f64 {
    9.0 + (60.0 + 5.0 * 464.0_f64.sqrt()) / 8.0
}

/// The angle (about each round's centre) where the leaning side meets it: `−atan(0.4)`.
fn tangent24318() -> f64 {
    -fmath::atan(0.4)
}

/// The angle where the plane `z = 29` cuts each round.
fn at29_24318() -> f64 {
    fmath::asin((29.0 - zc24318()) / 5.0)
}

/// #24318's block: a lower block, x ∈ [−14, 14], whose section leans (a parallelogram from
/// `(±12.9, 9)` along `(8, 20)`), and an upper block, x ∈ [−10, 10], up to `z = 65` with
/// upright sides `y = −4.9` and `20.9`; each side passes from leaning to upright through an
/// arc of radius 5 about `(15.9, z_c)` (convex, right) or `(−9.9, z_c)` (a concave cove,
/// left), split at `z = 29` between the blocks. Then the step: the concave edge where the
/// upper block's end `x = 10` stands on the lower block's top filled at 45° out to the lower
/// block's end, `x + z ≤ 43` (the reports' chamfer 4).
fn step24318() -> Result<Brep, String> {
    let zc = zc24318();
    let (cr, cl) = ([15.9, zc], [-9.9, zc]);
    let (tt, t29) = (tangent24318(), at29_24318());
    let (tr, r29) = (on_circle(cr, 5.0, tt), on_circle(cr, 5.0, t29));
    let (tl, l29) = (on_circle(cl, 5.0, tt), on_circle(cl, 5.0, t29));
    let lower = vec![
        Segment::line(pt([-12.9, 9.0]), pt([12.9, 9.0])),
        Segment::line(pt([12.9, 9.0]), pt(tr)),
        Segment::arc(pt(cr), pt(tr), pt(r29), Sense::Forward),
        Segment::line(pt(r29), pt(l29)),
        Segment::arc(pt(cl), pt(l29), pt(tl), Sense::Reversed),
        Segment::line(pt(tl), pt([-12.9, 9.0])),
    ];
    let upper = vec![
        Segment::line(pt(l29), pt(r29)),
        Segment::arc(pt(cr), pt(r29), pt([20.9, zc]), Sense::Forward),
        Segment::line(pt([20.9, zc]), pt([20.9, 65.0])),
        Segment::line(pt([20.9, 65.0]), pt([-4.9, 65.0])),
        Segment::line(pt([-4.9, 65.0]), pt([-4.9, zc])),
        Segment::arc(pt(cl), pt([-4.9, zc]), pt(l29), Sense::Reversed),
    ];
    // the step is the upper section carried on to x = 14 less the wedge x + z > 43 beyond
    // x = 10: the same solid as the reports' chamfer 4, a band exactly as wide as the top it
    // runs on, built here by a cut
    let wedge = prism_in(
        &frame_at([0.0, -10.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0])?,
        &[
            [33.0, 10.0],
            [70.0, 10.0],
            [70.0, 20.0],
            [27.0, 20.0],
            [27.0, 16.0],
        ],
        40.0,
    )?;
    let upper = combine(
        &extruded(&yz_frame(-10.0)?, upper, 24.0)?,
        &wedge,
        BooleanOp::Subtract,
    )?;
    let b = combine(
        &extruded(&yz_frame(-14.0)?, lower, 28.0)?,
        &upper,
        BooleanOp::Union,
    )?;
    checked(b, step24318_v(), "#24318's stepped block")
}

/// The two sections' areas by Green's theorem, as [`step24318`] draws them.
fn sections24318() -> (f64, f64) {
    let zc = zc24318();
    let (cr, cl) = ([15.9, zc], [-9.9, zc]);
    let (tt, t29) = (tangent24318(), at29_24318());
    let (tr, r29) = (on_circle(cr, 5.0, tt), on_circle(cr, 5.0, t29));
    let (tl, l29) = (on_circle(cl, 5.0, tt), on_circle(cl, 5.0, t29));
    let lower = green_line([-12.9, 9.0], [12.9, 9.0])
        + green_line([12.9, 9.0], tr)
        + green_arc(cr, 5.0, tt, t29)
        + green_line(r29, l29)
        + green_arc(cl, 5.0, t29, tt)
        + green_line(tl, [-12.9, 9.0]);
    let upper = green_line(l29, r29)
        + green_arc(cr, 5.0, t29, 0.0)
        + green_line([20.9, zc], [20.9, 65.0])
        + green_line([20.9, 65.0], [-4.9, 65.0])
        + green_line([-4.9, 65.0], [-4.9, zc])
        + green_arc(cl, 5.0, 0.0, t29);
    (lower, upper)
}

fn block24318_v0() -> f64 {
    let (lower, upper) = sections24318();
    28.0 * lower + 20.0 * upper
}

/// The step adds the wedge `x ≥ 10, z ≥ 29, x + z ≤ 43` between the upper block's two sides
/// carried on over it (the faces its ends meet). The sides are one curve translated by 25.8
/// in y, so the wedge is 25.8 wide at every height: `25.8 · 4²/2`.
fn step24318_v() -> f64 {
    block24318_v0() + 25.8 * 8.0
}

/// The chain the issue rounds, as four smooth runs' lengths: the step against the wall
/// (`(33 − z_c) √2`), the step against the round (the plane `x + z = 43` on the round, from
/// `z = 29` to `z_c`, by quadrature of `√(2 + y′(z)²)`), the end face `x = 14` against the
/// lower round (`5 (θ₂₉ − θ_T)`) and against the leaning side (from `z = 9` to the tangent
/// point, `√1.16` per unit of height).
fn chain24318() -> f64 {
    let zc = zc24318();
    let wall = (33.0 - zc) * 2.0_f64.sqrt();
    let round = integral(
        |z| {
            let s = z - zc;
            let dy = -s / (25.0 - s * s).sqrt();
            (2.0 + dy * dy).sqrt()
        },
        29.0,
        zc,
    );
    let end_round = 5.0 * (at29_24318() - tangent24318());
    let zt = zc + 5.0 * fmath::sin(tangent24318());
    let end_side = (zt - 9.0) * 1.16_f64.sqrt();
    wall + round + end_round + end_side
}

/// Each edge of the chain is convex with an interior angle of at least 82° (the step against
/// the round, 82.2° at `z = 29`; the others 90°), and a round in a wedge of at least
/// about 52° takes less than `r²` per length; the fold where the corner's ball touches the leaning
/// side past the narrow round, and the chain's two other ends, each change it by at most
/// `(2r)³`. Nothing is added.
fn fold24318_bounds(r: f64) -> (f64, f64) {
    let v = step24318_v();
    (v - r * r * chain24318() - 3.0 * 8.0 * r * r * r, v)
}

fn fold24318_lo_2() -> f64 {
    fold24318_bounds(2.0).0
}
fn fold24318_hi_2() -> f64 {
    fold24318_bounds(2.0).1
}
fn fold24318_lo_1() -> f64 {
    fold24318_bounds(1.0).0
}
fn fold24318_hi_1() -> f64 {
    fold24318_bounds(1.0).1
}

// ---- core#3295: three convex and three concave edges at one vertex --------------------------

/// Three 40 mm cubes joined onto the three faces of a fourth at the origin: at `(40, 40, 40)`
/// three convex and three concave edges meet, each 40 long.
fn tripod3295() -> Result<Brep, String> {
    let mut b = block_at([0.0; 3], [40.0; 3])?;
    for at in [[40.0, 0.0, 0.0], [0.0, 40.0, 0.0], [0.0, 0.0, 40.0]] {
        b = combine(&b, &block_at(at, [40.0; 3])?, BooleanOp::Union)?;
    }
    checked(b, 256_000.0, "core#3295's tripod")
}

/// `convex` convex and `concave` concave edges at the vertex rounded `r`, made alone: each
/// takes or adds `A(r)` along its 40, its far end square. Every corner differs from that only
/// inside the cube of side `4r` about the vertex.
fn tripod3295_bounds(convex: f64, concave: f64, r: f64) -> (f64, f64) {
    let alone = 256_000.0 + (concave - convex) * 40.0 * spandrel(r);
    let box_ = 64.0 * r * r * r;
    (alone - box_, alone + box_)
}

fn tripod_lo_1() -> f64 {
    tripod3295_bounds(1.0, 0.0, 2.0).0
}
fn tripod_hi_1() -> f64 {
    tripod3295_bounds(1.0, 0.0, 2.0).1
}
fn tripod_lo_2() -> f64 {
    tripod3295_bounds(2.0, 0.0, 2.0).0
}
fn tripod_hi_2() -> f64 {
    tripod3295_bounds(2.0, 0.0, 2.0).1
}
fn tripod_lo_3() -> f64 {
    tripod3295_bounds(3.0, 0.0, 2.0).0
}
fn tripod_hi_3() -> f64 {
    tripod3295_bounds(3.0, 0.0, 2.0).1
}
fn tripod_lo_3c() -> f64 {
    tripod3295_bounds(0.0, 3.0, 2.0).0
}
fn tripod_hi_3c() -> f64 {
    tripod3295_bounds(0.0, 3.0, 2.0).1
}
fn tripod_lo_6() -> f64 {
    tripod3295_bounds(3.0, 3.0, 2.0).0
}
fn tripod_hi_6() -> f64 {
    tripod3295_bounds(3.0, 3.0, 2.0).1
}

// ---- core#3314: chamfers at a concave three-edge corner; a round beside a used-up wall -----

/// A block 40 × 30 × 20 with the pocket `[10, 30] × [10, 20] × [10, 20]` open at the top: at
/// its floor corner `(10, 10, 10)` three concave edges meet (20, 10 and 10 long).
fn pocket3314() -> Result<Brep, String> {
    let b = combine(
        &block_at([0.0; 3], [40.0, 30.0, 20.0])?,
        &block_at([10.0, 10.0, 10.0], [20.0, 10.0, 15.0])?,
        BooleanOp::Subtract,
    )?;
    checked(b, 22_000.0, "core#3314's pocket")
}

/// Concave chamfers `d` at the corner, mitred: the union of their wedges. In `u, v, w` from
/// the corner the wedges are `v + w ≤ d`, `u + w ≤ d`, `u + v ≤ d`; two of them share
/// `∫₀^d (d − w)² dw = d³/3`, all three `d³/3 − ∫₀^{d/2} (d − 2w)²/2 dw = d³/4`. Three:
/// `d²/2 · 40 − 3 d³/3 + d³/4`; two (the floor's): `d²/2 · 30 − d³/3`. 14 and 13 faces.
fn pocket3314_three() -> f64 {
    22_000.0 + 0.5 * 40.0 - 1.0 + 0.25
}

fn pocket3314_two() -> f64 {
    22_000.0 + 0.5 * 30.0 - 1.0 / 3.0
}

/// The notched box (the issue's smaller repro): 100 × 100 × 50 less the notch
/// `[40, 60] × [−10, 50] × [30, 50]`, and the notch floor's front edge rounded `rr` before.
/// The round ends on the notch's walls and caps where the wall below the notch goes on
/// (square ends); at `rr = 30` it uses up the whole wall under the notch.
fn notch3314(rr: f64) -> Result<Brep, String> {
    let b = combine(
        &block_at([0.0; 3], [100.0, 100.0, 50.0])?,
        &block_at([40.0, -10.0, 30.0], [20.0, 60.0, 20.0])?,
        BooleanOp::Subtract,
    )?;
    let b = checked(b, 480_000.0, "core#3314's notched box")?;
    earlier(
        &b,
        &[[50.0, 0.0, 30.0]],
        Kind::Round,
        rr,
        480_000.0 - 20.0 * spandrel(rr),
        "core#3314's notch round",
    )
}

fn notch3314_30() -> Result<Brep, String> {
    notch3314(30.0)
}

fn notch3314_29() -> Result<Brep, String> {
    notch3314(29.0)
}

/// Under the notch, the bottom front edge's section (y, z) after the notch round `rr`: the
/// bottom `z = 0`, the front `y = 0` up to `z = 30 − rr`, then the round's circle about
/// `c = (rr, 30 − rr)` (the body inside it). The ball `r` touches the bottom and the circle
/// from inside: centre `(y_c, r)` with `|centre − c| = rr − r`. Its section: the loop from
/// the corner along the bottom to the ball's foot, the ball's arc (clockwise) to its contact
/// on the round, the round's arc to the front (anticlockwise) and down the front, by Green.
fn notch3314_section(rr: f64, r: f64) -> f64 {
    let c = [rr, 30.0 - rr];
    let yc = rr - ((rr - r) * (rr - r) - (r - c[1]) * (r - c[1])).sqrt();
    let ball = [yc, r];
    let phi = angle_of(c, ball);
    green_line([0.0, 0.0], [yc, 0.0])
        + green_arc(ball, r, -FRAC_PI_2, phi - 2.0 * PI)
        + green_arc(c, rr, phi, PI)
        + green_line([0.0, c[1]], [0.0, 0.0])
}

/// The bottom front edge rounded 5 after the notch round `rr`: `A(5)` along 80 and the
/// section of [`notch3314_section`] along 20. Where the support changes (x = 40, 60) the ball
/// within `r` of it sees both; there both sections lie in the square `[0, 1.5r]²`, so each
/// change moves the volume by at most `2r (1.5r)²`. Nothing is added.
fn notch3314_bounds(rr: f64) -> (f64, f64) {
    let r = 5.0;
    let before = 480_000.0 - 20.0 * spandrel(rr);
    let plain = before - 80.0 * spandrel(r) - 20.0 * notch3314_section(rr, r);
    let change = 2.0 * 2.0 * r * 2.25 * r * r;
    (plain - change, before.min(plain + change))
}

fn notch3314_lo_30() -> f64 {
    notch3314_bounds(30.0).0
}
fn notch3314_hi_30() -> f64 {
    notch3314_bounds(30.0).1
}
fn notch3314_lo_29() -> f64 {
    notch3314_bounds(29.0).0
}
fn notch3314_hi_29() -> f64 {
    notch3314_bounds(29.0).1
}

// ---- core#3374: rounds where three bores cross ------------------------------------------------

/// The bores' radius.
const R3374: f64 = 25.0;

/// The middles of the cube's twelve edges.
const CUBE3374_EDGES: &[[f64; 3]] = &[
    [0.0, -50.0, -50.0],
    [0.0, -50.0, 50.0],
    [0.0, 50.0, -50.0],
    [0.0, 50.0, 50.0],
    [-50.0, 0.0, -50.0],
    [-50.0, 0.0, 50.0],
    [50.0, 0.0, -50.0],
    [50.0, 0.0, 50.0],
    [-50.0, -50.0, 0.0],
    [-50.0, 50.0, 0.0],
    [50.0, -50.0, 0.0],
    [50.0, 50.0, 0.0],
];

/// The middles of the twelve edges where two bores meet (each from one triple corner,
/// `R/√2` on every axis, to the next).
const BORE3374_EDGES: &[[f64; 3]] = &[
    [25.0, -25.0, 0.0],
    [25.0, 25.0, 0.0],
    [-25.0, -25.0, 0.0],
    [-25.0, 25.0, 0.0],
    [25.0, 0.0, 25.0],
    [25.0, 0.0, -25.0],
    [-25.0, 0.0, 25.0],
    [-25.0, 0.0, -25.0],
    [0.0, 25.0, 25.0],
    [0.0, 25.0, -25.0],
    [0.0, -25.0, 25.0],
    [0.0, -25.0, -25.0],
];

/// The cube 100 with its twelve edges rounded 3: `L³ − A(3)(12 L − 24 r) − 8 r³ (1 − π/6)`
/// (the edge prisms between the corners, and at each corner the cube `r³` less the ball's
/// eighth).
fn cube3374_v() -> f64 {
    let r = 3.0;
    1.0e6 - spandrel(r) * (1200.0 - 24.0 * r) - 8.0 * r * r * r * (1.0 - PI / 6.0)
}

/// The three bores' union inside the cube: `3 π R² L` less each pair's Steinmetz solid
/// `16 R³/3`, plus the three's `8 (2 − √2) R³`.
fn bores3374_v0() -> f64 {
    let r3 = R3374 * R3374 * R3374;
    cube3374_v()
        - (3.0 * PI * R3374 * R3374 * 100.0 - 3.0 * 16.0 * r3 / 3.0
            + 8.0 * (2.0 - 2.0_f64.sqrt()) * r3)
}

fn bores3374_build() -> Result<Brep, String> {
    let b = block_at([-50.0; 3], [100.0; 3])?;
    let mut b = earlier(
        &b,
        CUBE3374_EDGES,
        Kind::Round,
        3.0,
        cube3374_v(),
        "core#3374's rounded cube",
    )?;
    // seams set off the edges the one- and two-edge rows pick and every triple corner
    let (c, s) = (3.0_f64.sqrt() / 2.0, 0.5);
    for (o, z, x) in [
        ([-60.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, c, s]),
        ([0.0, -60.0, 0.0], [0.0, 1.0, 0.0], [s, 0.0, c]),
        ([0.0, 0.0, -60.0], [0.0, 0.0, 1.0], [s, c, 0.0]),
    ] {
        let bore = cylinder_in(&frame_at(o, z, x)?, R3374, 120.0)?;
        b = combine(&b, &bore, BooleanOp::Subtract)?;
    }
    checked(b, bores3374_v0(), "core#3374's bored cube")
}

/// #3374's cube 100, its edges rounded 3, with a bore of radius 25 along each axis (built
/// once).
fn bores3374() -> Result<Brep, String> {
    static BODY: OnceLock<Result<Brep, String>> = OnceLock::new();
    BODY.get_or_init(bores3374_build).clone()
}

/// A bore edge's length: on the plane `y = −x` the curve is `(R cos t, −R cos t, R sin t)`
/// for `|t| ≤ π/4`, so `R ∫ √(1 + sin² t) dt`.
fn bore3374_edge() -> f64 {
    R3374
        * integral(
            |t| (1.0 + fmath::sin(t) * fmath::sin(t)).sqrt(),
            -FRAC_PI_4,
            FRAC_PI_4,
        )
}

/// What rounding `n` bore edges `r` can take: each edge's wedge is convex, 90° at its middle
/// and 120° at the triple corners, and its walls bend away from the body, so the section
/// lies within `2r` of the edge in the body: at most `4r²` per length. Each of the edge's two
/// ends, at a triple corner, adds at most `(2r)³`. Nothing is added.
fn bores3374_take(n: f64, r: f64) -> f64 {
    n * (4.0 * r * r * bore3374_edge() + 2.0 * 8.0 * r * r * r)
}

/// The bored cube with the edge through `(25, −25, 0)` rounded `r` before.
fn second3374(r: f64) -> Result<Brep, String> {
    let v = bores3374_v0();
    earlier_within(
        &bores3374()?,
        &[[25.0, -25.0, 0.0]],
        Kind::Round,
        r,
        (v - bores3374_take(1.0, r), v),
        "core#3374's first bore round",
    )
}

fn second3374_2() -> Result<Brep, String> {
    second3374(2.0)
}

fn second3374_15() -> Result<Brep, String> {
    second3374(1.5)
}

fn bores3374_hi() -> f64 {
    bores3374_v0()
}
fn bores3374_lo_two_2() -> f64 {
    bores3374_v0() - bores3374_take(2.0, 2.0)
}
fn bores3374_lo_two_15() -> f64 {
    bores3374_v0() - bores3374_take(2.0, 1.5)
}
fn bores3374_lo_all_2() -> f64 {
    bores3374_v0() - bores3374_take(12.0, 2.0)
}

// ---- core#3456: a concave and a convex edge at one vertex -----------------------------------

/// The L plate: 50 × 5 × 50 less `[20, 50] × [0, 5] × [20, 50]`. At `(20, 5, 20)` the concave
/// inner edge (along y) meets the convex edge `x = 20` on the front face and the convex edge
/// `z = 20` on it.
fn plate3456() -> Result<Brep, String> {
    let b = combine(
        &block_at([0.0; 3], [50.0, 5.0, 50.0])?,
        &block_at([20.0, -1.0, 20.0], [31.0, 7.0, 31.0])?,
        BooleanOp::Subtract,
    )?;
    checked(b, 8000.0, "core#3456's L plate")
}

/// The concave chamfer 1 (`d²/2` along 5) and the convex one up `x = 20` (`d²/2` along 30)
/// meet at the vertex, and how is a choice. With `u, w` from the inner edge: the convex
/// chamfer's plane `x + y = 24` carried on through the concave wedge `u + w ≤ 1` cuts from
/// it `∫∫ (1 + u) = 2/3`; the concave chamfer ended on that plane keeps `∫∫ (4 − u) = 11/6`
/// of it, the same body's volume; the convex chamfer ended on the concave one's plane
/// `x + z = 41` carried on keeps `∫₀¹ s (2 − s) ds = 2/3` more of the body. All differ from
/// the two made alone, `8000 + 2.5 − 15`, only inside `[19, 21] × [4, 5] × [19, 21]`, `4d³`.
fn plate3456_chamfers_lo() -> f64 {
    8000.0 + 2.5 - 15.0 - 4.0
}
fn plate3456_chamfers_hi() -> f64 {
    8000.0 + 2.5 - 15.0 + 4.0
}

/// Rounds 1 on the same two edges: made alone, `+A` along 5 and `−A` along 30; a corner
/// differs only inside `[19, 21] × [4, 5] × [19, 21]`, `4r³`.
fn plate3456_rounds_bounds() -> (f64, f64) {
    let alone = 8000.0 + 5.0 * spandrel(1.0) - 30.0 * spandrel(1.0);
    (alone - 4.0, alone + 4.0)
}

fn plate3456_rounds_lo() -> f64 {
    plate3456_rounds_bounds().0
}
fn plate3456_rounds_hi() -> f64 {
    plate3456_rounds_bounds().1
}

/// All three edges at the vertex chamfered 1: alone `+2.5 − 15 − 15`; the corner's shape is
/// a choice, inside the box `[19, 21] × [4, 5] × [19, 21]` (`4 d³`).
fn plate3456_three_lo() -> f64 {
    8000.0 + 2.5 - 30.0 - 4.0
}
fn plate3456_three_hi() -> f64 {
    8000.0 + 2.5 - 30.0 + 4.0
}

/// A plate 120 × 80 × 4 with the through slot `[24, 96] × [56, 70]`: the slot's end wall
/// `x = 24` has two concave uprights (4 long) and two convex edges along its top and bottom
/// (14 long). The plate is exactly `2 (s + c)` thick for chamfers 1.
fn slot3456() -> Result<Brep, String> {
    let b = combine(
        &block_at([0.0; 3], [120.0, 80.0, 4.0])?,
        &block_at([24.0, 56.0, -1.0], [72.0, 14.0, 6.0])?,
        BooleanOp::Subtract,
    )?;
    checked(b, 38_400.0 - 72.0 * 14.0 * 4.0, "core#3456's slotted plate")
}

/// The four end wall edges chamfered 1: alone `+2 · 4/2 − 2 · 14/2`. Each of the four
/// corners (an upright's end at the top or the bottom chamfer) is a choice, and the issue's
/// comment sets out three; each differs from the chamfers made alone only inside a box of
/// `2d × 2d × d` about it, `4 d³`, so 16 in all.
fn slot3456_lo() -> f64 {
    34_368.0 + 4.0 - 14.0 - 16.0
}
fn slot3456_hi() -> f64 {
    34_368.0 + 4.0 - 14.0 + 16.0
}

// ---- the table ------------------------------------------------------------------------------

const fn row(
    id: &'static str,
    body: fn() -> Result<Brep, String>,
    asks: &'static [(&'static [[f64; 3]], Kind, f64)],
    expect: Expect,
) -> CaseN {
    CaseN {
        id,
        body,
        alters: &[],
        asks,
        opts,
        expect,
        full: true,
    }
}

/// A row too slow for I6 and I7 in tier 1.
const fn quick(c: CaseN) -> CaseN {
    CaseN { full: false, ..c }
}

const fn volume(mm3: fn() -> f64, faces: usize) -> Expect {
    Expect::Volume { mm3, faces }
}

const fn bounds(lo: fn() -> f64, hi: fn() -> f64) -> Expect {
    Expect::Bounds { lo, hi }
}

const fn split(
    id: &'static str,
    body: fn() -> Result<Brep, String>,
    alters: &'static [Alter],
    asks: &'static [(&'static [[f64; 3]], Kind, f64)],
    expect: Expect,
) -> CaseN {
    CaseN {
        id,
        body,
        alters,
        asks,
        opts,
        expect,
        full: true,
    }
}

const fn refused(at_least: fn() -> f64, at_most: fn() -> f64) -> Expect {
    Expect::Refused { at_least, at_most }
}

const RIM5061: &[[f64; 3]] = &[[-20.0, 0.0, 20.0]];
const LOOP5061: &[[f64; 3]] = &[[-20.0, 0.0, 20.0], [10.0, 0.0, 20.0], [0.0, 10.0, 20.0]];
const LEDGE12254: &[[f64; 3]] = &[[7.5, 5.0, 15.0]];
const RIB12906: &[[f64; 3]] = &[[0.0, 30.0, 10.0]];
const FOOT12925: &[[f64; 3]] = &[[30.0, 10.0, 6.0]];
const DBOSS13339: &[[f64; 3]] = &[[-10.0, 0.0, 5.0], [6.0, 8.0, 10.0]];
const SHORT13648: &[[f64; 3]] = &[[6.0, 0.0, 20.0]];
const OTHERS13648: &[[f64; 3]] = &[
    [0.0, 15.0, 20.0],
    [12.0, 15.0, 20.0],
    [0.0, 0.0, 10.0],
    [12.0, 0.0, 10.0],
];
const ALL13648: &[[f64; 3]] = &[
    [6.0, 0.0, 20.0],
    [0.0, 15.0, 20.0],
    [12.0, 15.0, 20.0],
    [0.0, 0.0, 10.0],
    [12.0, 0.0, 10.0],
];
const RIM13706: &[[f64; 3]] = &[[-5.0, 0.0, 10.0]];
const LOOP15276: &[[f64; 3]] = &[[20.0, 0.0, 10.0]];
const BOSS15407: &[[f64; 3]] = &[[10.0, 10.0, 10.0], [20.0, 10.0, 5.0], [10.0, 20.0, 5.0]];

/// A point of the 1 mm chamfer's edge on the shelf's side, at 135° (the cone's seam ends on
/// the edge at 180°).
const SHELF18424_EDGE: &[[f64; 3]] = &[[-8.485_281_374_238_57, 8.485_281_374_238_57, 1.0]];
const ARM15641_CORNER: &[[f64; 3]] = &[[-36.0, -65.0, 2.5]];
const LEDGE15641_EDGES: &[[f64; 3]] = &[[15.0, 10.0, 10.0], [0.0, 10.0, 15.0]];
const DISC16948_ARCS: &[[f64; 3]] = &[
    [22.024_758_795_501_032, 4.6, 7.5],
    [19.548_667_473_769_15, 11.14, 7.5],
    [22.024_758_795_501_032, -4.6, 7.5],
    [19.548_667_473_769_15, -11.14, 7.5],
];
/// The four picks of #24318's chain: step against wall, step against round, end face
/// against round, end face against the leaning side.
const FOLD24318_CHAIN: &[[f64; 3]] = &[
    [11.5, 20.9, 31.5],
    [13.5, 20.878_525_129_367_407, 29.5],
    [14.0, 20.710_662_203_027_51, 28.6],
    [14.0, 16.9, 19.0],
];
const TRIPOD_CONVEX: [[f64; 3]; 3] = [[60.0, 40.0, 40.0], [40.0, 40.0, 60.0], [40.0, 60.0, 40.0]];
const TRIPOD_CONCAVE: [[f64; 3]; 3] = [[40.0, 40.0, 20.0], [40.0, 20.0, 40.0], [20.0, 40.0, 40.0]];
const TRIPOD_ALL: &[[f64; 3]] = &[
    TRIPOD_CONVEX[0],
    TRIPOD_CONVEX[1],
    TRIPOD_CONVEX[2],
    TRIPOD_CONCAVE[0],
    TRIPOD_CONCAVE[1],
    TRIPOD_CONCAVE[2],
];
const POCKET3314_EDGES: &[[f64; 3]] = &[[20.0, 10.0, 10.0], [10.0, 15.0, 10.0], [10.0, 10.0, 15.0]];
const NOTCH3314_BOTTOM: &[[f64; 3]] = &[[50.0, 0.0, 0.0], [20.0, 0.0, 0.0], [80.0, 0.0, 0.0]];
const PLATE3456_EDGES: &[[f64; 3]] = &[[20.0, 2.5, 20.0], [20.0, 5.0, 35.0]];
const PLATE3456_ALL: &[[f64; 3]] = &[[20.0, 2.5, 20.0], [20.0, 5.0, 35.0], [35.0, 5.0, 20.0]];
const SLOT3456_WALL: &[[f64; 3]] = &[
    [24.0, 56.0, 2.0],
    [24.0, 70.0, 2.0],
    [24.0, 63.0, 0.0],
    [24.0, 63.0, 4.0],
];

/// SX-15: group F1, part 1.
pub(crate) const PART_1: &[Standin] = &[
    Standin {
        issue: "#5061",
        group: "F1",
        what: "a round 2 on a cylinder's top rim arc that ends square on the two walls of a notch cut in its top",
        case: row(
            "5061-round-on-a-rim-arc-that-ends-at-a-notch",
            notched5061,
            &[(RIM5061, Kind::Round, 2.0)],
            volume(rim5061_round, 7),
        ),
    },
    Standin {
        issue: "#5061",
        group: "F1",
        what: "the same arc chamfered 2",
        case: row(
            "5061-chamfer-on-a-rim-arc-that-ends-at-a-notch",
            notched5061,
            &[(RIM5061, Kind::Chamfer, 2.0)],
            volume(rim5061_chamfer, 7),
        ),
    },
    Standin {
        issue: "#5061",
        group: "F1",
        what: "a round 2 on the notched top's whole loop: the curved rim and the notch's two straight edges, meeting at three corners",
        case: row(
            "5061-round-on-a-notched-top-s-whole-loop",
            notched5061,
            &[(LOOP5061, Kind::Round, 2.0)],
            bounds(loop5061_lo, loop5061_hi),
        ),
    },
    Standin {
        issue: "#12254",
        group: "F1",
        what: "one edge picked at a corner: the tangent chain carries it on into the collinear edge beside a tower, where the run turns from convex to concave; round 1",
        case: row(
            "12254-round-on-a-run-that-turns-from-convex-to-concave",
            ledge12254,
            &[(LEDGE12254, Kind::Round, 1.0)],
            bounds(ledge12254_lo, ledge12254_hi),
        ),
    },
    Standin {
        issue: "#12254",
        group: "F1",
        what: "control: the ledge without its tower, the same edge alone rounded 1",
        case: row(
            "12254-control-round-on-a-ledge-edge-alone",
            bare12254,
            &[(LEDGE12254, Kind::Round, 1.0)],
            volume(bare12254_round, 9),
        ),
    },
    Standin {
        issue: "#12254",
        group: "F1",
        what: "the same run chamfered 1",
        case: row(
            "12254-chamfer-on-a-run-that-turns-from-convex-to-concave",
            ledge12254,
            &[(LEDGE12254, Kind::Chamfer, 1.0)],
            bounds(ledge12254_lo, ledge12254_hi),
        ),
    },
    Standin {
        issue: "#12906",
        group: "F1",
        what: "a chamfer 2 on the curved edge where a rib's flat top meets a ring's cylindrical wall",
        case: row(
            "12906-chamfer-where-a-rib-top-meets-a-ring-wall",
            ring12906,
            &[(RIB12906, Kind::Chamfer, 2.0)],
            volume(rib12906_chamfer, 9),
        ),
    },
    Standin {
        issue: "#12906",
        group: "F1",
        what: "the same edge rounded 2",
        case: row(
            "12906-round-where-a-rib-top-meets-a-ring-wall",
            ring12906,
            &[(RIB12906, Kind::Round, 2.0)],
            volume(rib12906_round, 9),
        ),
    },
    Standin {
        issue: "#12906",
        group: "F1",
        what: "the same edge chamfered 8, wider than the rib's 6 mm top: refused, naming 6",
        case: row(
            "12906-chamfer-wider-than-the-rib-top",
            ring12906,
            &[(RIB12906, Kind::Chamfer, 8.0)],
            refused(just_under_six, six),
        ),
    },
    Standin {
        issue: "#12925",
        group: "F1",
        what: "a round 2 on a tongue's foot on a board: the chain runs the whole tongue, past the board's end where the foot turns into the overhang's convex edge",
        case: row(
            "12925-round-along-a-tongue-foot-that-runs-off-the-board",
            overhang12925,
            &[(FOOT12925, Kind::Round, 2.0)],
            bounds(overhang12925_lo, overhang12925_hi),
        ),
    },
    Standin {
        issue: "#12925",
        group: "F1",
        what: "control: the tongue as long as the board, its foot one concave edge, rounded 2",
        case: row(
            "12925-control-round-on-a-flush-tongue-foot",
            flush12925,
            &[(FOOT12925, Kind::Round, 2.0)],
            volume(flush12925_round, 11),
        ),
    },
    Standin {
        issue: "#13339",
        group: "F1",
        what: "a chamfer 1 on two picked edges that meet at a corner on a curved face: a D boss's concave arc foot and the convex upright where its flat meets its wall",
        case: row(
            "13339-chamfer-a-d-boss-s-arc-foot-and-the-upright-it-meets",
            dboss13339,
            &[(DBOSS13339, Kind::Chamfer, 1.0)],
            bounds(dboss13339_lo, dboss13339_hi),
        ),
    },
    Standin {
        issue: "#13339",
        group: "F1",
        what: "the same two edges rounded 1",
        case: row(
            "13339-round-a-d-boss-s-arc-foot-and-the-upright-it-meets",
            dboss13339,
            &[(DBOSS13339, Kind::Round, 1.0)],
            bounds(dboss13339_lo, dboss13339_hi),
        ),
    },
    Standin {
        issue: "#13648",
        group: "F1",
        what: "control: five rounds 3 at both ends of a 12 mm edge, a ball at each corner",
        case: row(
            "13648-control-two-ball-corners-on-one-short-edge",
            block13648,
            &[(ALL13648, Kind::Round, 3.0)],
            volume(balls13648, 13),
        ),
    },
    Standin {
        issue: "#13648",
        group: "F1",
        what: "the short edge at 4 and the rest at 3: a setback corner at each end of one short edge, whose bound must not depend on which corner is made first",
        case: row(
            "13648-two-setback-corners-on-one-short-edge",
            block13648,
            &[
                (SHORT13648, Kind::Round, 4.0),
                (OTHERS13648, Kind::Round, 3.0),
            ],
            bounds(setbacks13648_lo, setbacks13648_hi),
        ),
    },
    Standin {
        issue: "#13706",
        group: "F1",
        what: "a cylinder's top rim chamfered by its radius, the cap shrunk to a cone's apex",
        case: row(
            "13706-chamfer-a-cylinder-rim-to-a-point",
            rod13706,
            &[(RIM13706, Kind::Chamfer, 5.0)],
            volume(point13706, 3),
        ),
    },
    Standin {
        issue: "#13706",
        group: "F1",
        what: "control: the same rim chamfered 4.5, leaving a cap",
        case: row(
            "13706-control-chamfer-a-cylinder-rim-short-of-a-point",
            rod13706,
            &[(RIM13706, Kind::Chamfer, 4.5)],
            volume(short13706, 4),
        ),
    },
    Standin {
        issue: "#13706",
        group: "F1",
        what: "every edge of an octahedron chamfered √6 (the issue's size), four chamfers mitred at each vertex",
        case: row(
            "13706-chamfer-every-edge-of-an-octahedron",
            octa13706,
            &[(OCTA_EDGES, Kind::Chamfer, SQRT6)],
            volume(octa13706_chamfer, 20),
        ),
    },
    Standin {
        issue: "#13706",
        group: "F1",
        what: "every edge of a cube chamfered 2, three chamfers mitred at each corner",
        case: row(
            "13706-chamfer-every-edge-of-a-cube",
            cube13706,
            &[(CUBE_EDGES, Kind::Chamfer, 2.0)],
            volume(cube13706_chamfer, 18),
        ),
    },
    Standin {
        issue: "#15276",
        group: "F1",
        what: "control: a round 1 on the tangent top loop of a plate with rounded corners",
        case: row(
            "15276-control-round-a-rounded-plate-s-top-loop",
            rounded15276,
            &[(LOOP15276, Kind::Round, 1.0)],
            volume(loop15276_r1, 18),
        ),
    },
    Standin {
        issue: "#15276",
        group: "F1",
        what: "the same with one corner's cylinder in two faces split along its axis, the tangent chain passing the vertex where the split's edge meets it",
        case: split(
            "15276-round-a-top-loop-past-a-split-corner-cylinder",
            rounded15276,
            SPLIT15276,
            &[(LOOP15276, Kind::Round, 1.0)],
            volume(loop15276_r1, 18),
        ),
    },
    Standin {
        issue: "#15276",
        group: "F1",
        what: "the same at the small radius 0.1",
        case: split(
            "15276-round-a-top-loop-past-a-split-corner-cylinder-r0.1",
            rounded15276,
            SPLIT15276,
            &[(LOOP15276, Kind::Round, 0.1)],
            volume(loop15276_r01, 18),
        ),
    },
    Standin {
        issue: "#15407",
        group: "F1",
        what: "every edge of a plate with two holes chamfered 0.5: twelve straight edges mitred at eight corners and four hole rims",
        case: row(
            "15407-chamfer-every-edge-of-a-plate-with-two-holes",
            holed15407,
            &[(HOLED15407_EDGES, Kind::Chamfer, 0.5)],
            volume(holed15407_chamfer, 24),
        ),
    },
    Standin {
        issue: "#15407",
        group: "F1",
        what: "a chamfer 0.5 on a block's convex upright and the two concave foot edges it meets on a plate: chamfers of both convexities at one vertex",
        case: row(
            "15407-chamfer-a-mixed-corner-at-a-block-s-foot",
            boss15407,
            &[(BOSS15407, Kind::Chamfer, 0.5)],
            bounds(boss15407_lo, boss15407_hi),
        ),
    },
    Standin {
        issue: "#15407",
        group: "F1",
        what: "the same three edges rounded 0.5",
        case: row(
            "15407-round-a-mixed-corner-at-a-block-s-foot",
            boss15407,
            &[(BOSS15407, Kind::Round, 0.5)],
            bounds(boss15407_lo, boss15407_hi),
        ),
    },
];

/// Part 2 of group F1 (SX-16).
pub(crate) const PART_2: &[Standin] = &[
    Standin {
        issue: "#15641",
        group: "F1",
        what: "a concave corner rounded 28 past its 25 long side, which runs into a boss tangentially: the round consumes the side and touches the boss",
        case: row(
            "15641-concave-round-rolls-past-a-short-side-onto-a-boss",
            arm15641,
            &[(ARM15641_CORNER, Kind::Round, 28.0)],
            volume(rolled15641, 8),
        ),
    },
    Standin {
        issue: "#15641",
        group: "F1",
        what: "control: the same corner rounded 20, which fits on the side",
        case: row(
            "15641-control-concave-round-fits-on-the-side",
            arm15641,
            &[(ARM15641_CORNER, Kind::Round, 20.0)],
            volume(fits15641, 9),
        ),
    },
    Standin {
        issue: "#15641",
        group: "F1",
        what: "a ledge corner: the convex edge up the riser's end and the concave edge along the ledge, rounded 0.5 together; each builds alone",
        case: row(
            "15641-convex-and-concave-edges-at-a-ledge-corner-r0.5",
            ledge15641,
            &[(LEDGE15641_EDGES, Kind::Round, 0.5)],
            bounds(ledge15641_lo_05, ledge15641_hi_05),
        ),
    },
    Standin {
        issue: "#15641",
        group: "F1",
        what: "the same at 2",
        case: row(
            "15641-convex-and-concave-edges-at-a-ledge-corner-r2",
            ledge15641,
            &[(LEDGE15641_EDGES, Kind::Round, 2.0)],
            bounds(ledge15641_lo_2, ledge15641_hi_2),
        ),
    },
    Standin {
        issue: "#16948",
        group: "F1",
        what: "four picked arcs of a disc's top rim between slots, rounded 2: each round ends on the slots' walls",
        case: row(
            "16948-rim-arcs-between-slots-r2",
            disc16948,
            &[(DISC16948_ARCS, Kind::Round, 2.0)],
            volume(rounded16948_r2, 17),
        ),
    },
    Standin {
        issue: "#16948",
        group: "F1",
        what: "the same at 1",
        case: row(
            "16948-rim-arcs-between-slots-r1",
            disc16948,
            &[(DISC16948_ARCS, Kind::Round, 1.0)],
            volume(rounded16948_r1, 17),
        ),
    },
    Standin {
        issue: "#18424",
        group: "F1",
        what: "the first chamfer, 1 up the groove's wall and 0.5 across its bottom: it ends exactly on the shelf",
        case: row(
            "18424-chamfer-that-ends-exactly-on-a-shelf",
            disc18424,
            &[(
                &[[-12.0, 0.0, 0.0]],
                Kind::Chamfer2 {
                    second: 0.5,
                    along: [0.0, 0.0, 1.0],
                },
                1.0,
            )],
            volume(chamfer18424_v, 10),
        ),
    },
    Standin {
        issue: "#18424",
        group: "F1",
        what: "a round 0.3 along the edge a 1 mm chamfer leaves at a groove's narrowing shelf: the edge runs along the shelf on one side and the wall on the other, through the shelf's pointed ends",
        case: row(
            "18424-round-along-a-chamfer-edge-through-a-shelf-s-pointed-ends-r0.3",
            shelf18424,
            &[(SHELF18424_EDGE, Kind::Round, 0.3)],
            bounds(shelf18424_lo_03, shelf18424_hi_03),
        ),
    },
    Standin {
        issue: "#18424",
        group: "F1",
        what: "the same at 0.05",
        case: row(
            "18424-round-along-a-chamfer-edge-through-a-shelf-s-pointed-ends-r0.05",
            shelf18424,
            &[(SHELF18424_EDGE, Kind::Round, 0.05)],
            bounds(shelf18424_lo_005, shelf18424_hi_005),
        ),
    },
    Standin {
        issue: "#18424",
        group: "F1",
        what: "control: a 0.9 chamfer stops below the shelf, its edge a whole circle on the wall, rounded 0.05",
        case: row(
            "18424-control-round-along-a-chamfer-edge-below-the-shelf",
            below18424,
            &[(&[[-12.0, 0.0, 0.9]], Kind::Round, 0.05)],
            volume(below18424_round, 11),
        ),
    },
    Standin {
        issue: "#24318",
        group: "F1",
        what: "a chain round 2 where a 45° step meets a narrow convex round on a leaning side: at the 135° fold the corner's ball touches the leaning face past the round",
        case: row(
            "24318-chain-folds-at-a-step-beside-a-narrow-round-r2",
            step24318,
            &[(FOLD24318_CHAIN, Kind::Round, 2.0)],
            bounds(fold24318_lo_2, fold24318_hi_2),
        ),
    },
    Standin {
        issue: "#24318",
        group: "F1",
        what: "the same at 1, where the ball still touches the round",
        case: row(
            "24318-chain-folds-at-a-step-beside-a-narrow-round-r1",
            step24318,
            &[(FOLD24318_CHAIN, Kind::Round, 1.0)],
            bounds(fold24318_lo_1, fold24318_hi_1),
        ),
    },
    Standin {
        issue: "core#3295",
        group: "F1",
        what: "a tripod vertex (three convex, three concave edges): one convex edge rounded 2",
        case: row(
            "core3295-tripod-one-convex-edge",
            tripod3295,
            &[(&[TRIPOD_CONVEX[0]], Kind::Round, 2.0)],
            bounds(tripod_lo_1, tripod_hi_1),
        ),
    },
    Standin {
        issue: "core#3295",
        group: "F1",
        what: "two convex edges rounded 2",
        case: row(
            "core3295-tripod-two-convex-edges",
            tripod3295,
            &[(&[TRIPOD_CONVEX[0], TRIPOD_CONVEX[1]], Kind::Round, 2.0)],
            bounds(tripod_lo_2, tripod_hi_2),
        ),
    },
    Standin {
        issue: "core#3295",
        group: "F1",
        what: "the three convex edges rounded 2 (the report)",
        case: row(
            "core3295-tripod-three-convex-edges",
            tripod3295,
            &[(&TRIPOD_CONVEX, Kind::Round, 2.0)],
            bounds(tripod_lo_3, tripod_hi_3),
        ),
    },
    Standin {
        issue: "core#3295",
        group: "F1",
        what: "the three concave edges rounded 2",
        case: row(
            "core3295-tripod-three-concave-edges",
            tripod3295,
            &[(&TRIPOD_CONCAVE, Kind::Round, 2.0)],
            bounds(tripod_lo_3c, tripod_hi_3c),
        ),
    },
    Standin {
        issue: "core#3295",
        group: "F1",
        what: "all six edges rounded 2",
        case: row(
            "core3295-tripod-all-six-edges",
            tripod3295,
            &[(TRIPOD_ALL, Kind::Round, 2.0)],
            bounds(tripod_lo_6, tripod_hi_6),
        ),
    },
    Standin {
        issue: "core#3314",
        group: "F1",
        what: "a chamfer 1 on the three concave edges of a pocket's floor corner",
        case: row(
            "core3314-three-chamfers-at-a-concave-corner",
            pocket3314,
            &[(POCKET3314_EDGES, Kind::Chamfer, 1.0)],
            volume(pocket3314_three, 14),
        ),
    },
    Standin {
        issue: "core#3314",
        group: "F1",
        what: "two of them, the floor's: each alone builds, the two together failed",
        case: row(
            "core3314-two-chamfers-at-a-concave-corner",
            pocket3314,
            &[(
                &[[20.0, 10.0, 10.0], [10.0, 15.0, 10.0]],
                Kind::Chamfer,
                1.0,
            )],
            volume(pocket3314_two, 13),
        ),
    },
    Standin {
        issue: "core#3314",
        group: "F1",
        what: "a notch floor's front edge rounded 30, using up the whole wall under the notch, then the bottom front edge rounded 5: the ball rolls onto the earlier round",
        case: row(
            "core3314-bottom-round-under-a-notch-round-that-uses-up-the-wall",
            notch3314_30,
            &[(NOTCH3314_BOTTOM, Kind::Round, 5.0)],
            bounds(notch3314_lo_30, notch3314_hi_30),
        ),
    },
    Standin {
        issue: "core#3314",
        group: "F1",
        what: "the same with the notch round 29, which leaves 1 of the wall: the ball still rolls onto the earlier round",
        case: row(
            "core3314-bottom-round-under-a-notch-round-that-leaves-1",
            notch3314_29,
            &[(NOTCH3314_BOTTOM, Kind::Round, 5.0)],
            bounds(notch3314_lo_29, notch3314_hi_29),
        ),
    },
    Standin {
        issue: "core#3374",
        group: "F1",
        what: "on a cube bored along three axes, a second bore edge rounded 2 after a neighbouring one, the two meeting at a triple corner",
        case: quick(row(
            "core3374-second-bore-edge-after-the-first-r2",
            second3374_2,
            &[(&[[25.0, 0.0, 25.0]], Kind::Round, 2.0)],
            bounds(bores3374_lo_two_2, bores3374_hi),
        )),
    },
    Standin {
        issue: "core#3374",
        group: "F1",
        what: "control: the same two rounds at 1.5",
        case: quick(row(
            "core3374-second-bore-edge-after-the-first-r1.5",
            second3374_15,
            &[(&[[25.0, 0.0, 25.0]], Kind::Round, 1.5)],
            bounds(bores3374_lo_two_15, bores3374_hi),
        )),
    },
    Standin {
        issue: "core#3374",
        group: "F1",
        what: "the two neighbouring bore edges in one round 2",
        case: quick(row(
            "core3374-two-bore-edges-in-one-round",
            bores3374,
            &[(&[[25.0, -25.0, 0.0], [25.0, 0.0, 25.0]], Kind::Round, 2.0)],
            bounds(bores3374_lo_two_2, bores3374_hi),
        )),
    },
    Standin {
        issue: "core#3374",
        group: "F1",
        what: "every bore edge in one round 2, the twelve meeting in threes at the triple corners",
        case: quick(row(
            "core3374-every-bore-edge-in-one-round",
            bores3374,
            &[(BORE3374_EDGES, Kind::Round, 2.0)],
            bounds(bores3374_lo_all_2, bores3374_hi),
        )),
    },
    Standin {
        issue: "core#3456",
        group: "F1",
        what: "a concave and a convex edge meeting at one vertex chamfered 1 together, the third edge left sharp",
        case: row(
            "core3456-concave-and-convex-chamfers-at-one-vertex",
            plate3456,
            &[(PLATE3456_EDGES, Kind::Chamfer, 1.0)],
            bounds(plate3456_chamfers_lo, plate3456_chamfers_hi),
        ),
    },
    Standin {
        issue: "core#3456",
        group: "F1",
        what: "the same two edges rounded 1",
        case: row(
            "core3456-concave-and-convex-rounds-at-one-vertex",
            plate3456,
            &[(PLATE3456_EDGES, Kind::Round, 1.0)],
            bounds(plate3456_rounds_lo, plate3456_rounds_hi),
        ),
    },
    Standin {
        issue: "core#3456",
        group: "F1",
        what: "all three edges at the vertex chamfered 1",
        case: row(
            "core3456-all-three-chamfers-at-the-vertex",
            plate3456,
            &[(PLATE3456_ALL, Kind::Chamfer, 1.0)],
            bounds(plate3456_three_lo, plate3456_three_hi),
        ),
    },
    Standin {
        issue: "core#3456",
        group: "F1",
        what: "the four edges of a through slot's end wall chamfered 1 on a plate exactly 2 (s + c) = 4 thick",
        case: row(
            "core3456-slot-end-wall-four-chamfers-on-a-4-mm-plate",
            slot3456,
            &[(SLOT3456_WALL, Kind::Chamfer, 1.0)],
            bounds(slot3456_lo, slot3456_hi),
        ),
    },
];

/// Every case of the file's tables (SX-05's sweep and SX-27's report read it).
pub(crate) fn cases() -> Vec<CaseN> {
    PART_1.iter().chain(PART_2).map(|s| s.case).collect()
}

/// Cases scx does not meet at the commit in the module doc.
const KNOWN: &[Known] = &[
    Known {
        case: "12254-round-on-a-run-that-turns-from-convex-to-concave",
        cause: "unsupported: blend_rails_cross (research 80, BL35j): the run's convex and concave pieces leave the vertex along one tangent and their rails cross before the corner, which is not built",
        row: "I/12254-round-on-a-run-that-turns-from-convex-to-concave",
    },
    Known {
        case: "12254-chamfer-on-a-run-that-turns-from-convex-to-concave",
        cause: "unsupported: blend_rails_cross (research 80, BL35j): as the round, for the chamfer",
        row: "I/12254-chamfer-on-a-run-that-turns-from-convex-to-concave",
    },
    Known {
        case: "12906-chamfer-wider-than-the-rib-top",
        cause: "unsupported: blend_unrolled (BL16): the overflow is not built: the chain is concave; the truth is a refusal naming the rib top's 6",
        row: "I/12906-chamfer-wider-than-the-rib-top",
    },
    Known {
        case: "12925-round-along-a-tongue-foot-that-runs-off-the-board",
        cause: "unsupported: blend_rails_cross (research 80, BL35j): the foot (concave) and the overhang's edge (convex) leave the vertex along one tangent and their rails cross before the corner, which is not built",
        row: "I/12925-round-along-a-tongue-foot-that-runs-off-the-board",
    },
    Known {
        case: "13339-chamfer-a-d-boss-s-arc-foot-and-the-upright-it-meets",
        cause: "unsupported: blend_unrolled (BL16): the overflow is not built: the face is not a plane",
        row: "I/13339-chamfer-a-d-boss-s-arc-foot-and-the-upright-it-meets",
    },
    Known {
        case: "13339-round-a-d-boss-s-arc-foot-and-the-upright-it-meets",
        cause: "defect: blend_corner_solve: the corner at the vertex does not close: the Mixed corner has no closed-form edges (mixed_3x2_faces: the 3x2 corner's step refuses)",
        row: "I/13339-round-a-d-boss-s-arc-foot-and-the-upright-it-meets",
    },
    Known {
        case: "13648-two-setback-corners-on-one-short-edge",
        cause: "defect: blend_corner_solve: the corner at the vertex does not close: a rail of the edge does not cross the corner (the short edge's two setback corners; with equal rounds the two balls build)",
        row: "I/13648-two-setback-corners-on-one-short-edge",
    },
    Known {
        case: "15276-round-a-top-loop-past-a-split-corner-cylinder*",
        cause: "wrong: volume off by 0 (the truth to 1e-9, and the unsplit round's); 19 faces once healed, not 18, at both r 1 and r 0.1: the round over the split corner cylinder is two torus faces of major radius 5 − r that differ in the last bits (3.9999999999999982 and 4.000000000000002 at r 1; about 4.9 at r 0.1, not measured to the bit), not one surface by ==, so the heal keeps both",
        row: "I/15276-round-a-top-loop-past-a-split-corner-cylinder",
    },
    Known {
        case: "15407-round-a-mixed-corner-at-a-block-s-foot",
        cause: "unsupported: blend_via_setback (BL14g): the vertex has more edges than the closed form takes, a hole the fill does not take yet",
        row: "I/15407-round-a-mixed-corner-at-a-block-s-foot",
    },
    Known {
        case: "18424-round-along-a-chamfer-edge-through-a-shelf-s-pointed-ends-r*",
        cause: "unsupported: blend_corner (BL12): at a shelf's pointed end the corner is a join of two rounds ending on a cliff",
        row: "I/18424-round-along-a-chamfer-edge-through-a-shelf-s-pointed-ends",
    },
    Known {
        case: "24318-chain-folds-at-a-step-beside-a-narrow-round-r2",
        cause: "unsupported: blend_via_setback (BL14g): the corner at the fold is a mitre turn, for the vertex blend: a round is not between two planes along a line, a hole the fill does not take yet",
        row: "I/24318-chain-folds-at-a-step-beside-a-narrow-round-r2",
    },
    Known {
        case: "24318-chain-folds-at-a-step-beside-a-narrow-round-r1",
        cause: "unsupported: blend_corner (BL10): the corner at the fold is a chain whose rail runs out of its reach",
        row: "I/24318-chain-folds-at-a-step-beside-a-narrow-round-r1",
    },
    Known {
        case: "core3295-tripod-three-convex-edges",
        cause: "unsupported: blend_via_setback (BL14g): the ball corner of equal rounds at the tripod vertex has more edges than the closed form takes, a hole the fill does not take yet",
        row: "I/core3295-tripod-three-convex-edges",
    },
    Known {
        case: "core3295-tripod-three-concave-edges",
        cause: "unsupported: blend_via_setback (BL14g): the ball corner of equal rounds at the tripod vertex has more edges than the closed form takes, a hole the fill does not take yet",
        row: "I/core3295-tripod-three-concave-edges",
    },
    Known {
        case: "core3295-tripod-all-six-edges",
        cause: "unsupported: blend_via_setback (BL14g): the ball corner of equal rounds at the tripod vertex has more edges than the closed form takes, a hole the fill does not take yet",
        row: "I/core3295-tripod-all-six-edges",
    },
    Known {
        case: "core3314-bottom-round-under-a-notch-round-that-uses-up-the-wall",
        cause: "unsupported: blend_corner (BL12): the corner where the bottom round passes the notch round's cap is a join of two rounds ending on a cliff",
        row: "I/core3314-bottom-round-under-a-notch-round-that-uses-up-the-wall",
    },
    Known {
        case: "core3314-bottom-round-under-a-notch-round-that-leaves-1",
        cause: "unsupported: blend_unrolled (BL16): the overflow is not built: the face the round is off runs on smoothly across the edge (the 1 mm of wall into the notch round)",
        row: "I/core3314-bottom-round-under-a-notch-round-that-leaves-1",
    },
    Known {
        case: "core3374-second-bore-edge-after-the-first-r*",
        cause: "unsupported: plan_trace: the earlier round's face (or its boundary) is procedural: no enclosure certifies a crossing with it",
        row: "I/core3374-second-bore-edge-after-the-first",
    },
    Known {
        case: "core3374-every-bore-edge-in-one-round",
        cause: "unsupported: blend_via_setback (BL14g): the ball corner of equal rounds at a triple corner: a round is not between two planes along a line, a hole the fill does not take yet",
        row: "I/core3374-every-bore-edge-in-one-round",
    },
];

// ---- the tests ----------------------------------------------------------------------------

/// Every row of the file judged into one tally against its `KNOWN`, as its tests judge them
/// slice by slice: what the suite's report (`suite_report`) reads.
pub(crate) fn tallies() -> Vec<(&'static str, Tally)> {
    let mut tally = Tally::new(KNOWN);
    table_n(&cases(), |_| true, &mut tally);
    vec![("reported: corners and vertices", tally)]
}

/// The rows of `table`, run into one tally, reported.
fn run_part(table: &[&Standin], name: &str) -> Tally {
    let mut tally = Tally::new(KNOWN);
    let rows: Vec<CaseN> = table.iter().map(|s| s.case).collect();
    table_n(&rows, |_| true, &mut tally);
    let report = tally.report(name);
    println!("{report}");
    assert!(tally.clean(), "{report}");
    tally
}

/// Part 1 runs in two tests, split by issue number, so neither runs long (docs/02 §8.2).
const PART_1_SPLIT: u32 = 13339;

fn number(s: &Standin) -> u32 {
    s.issue.trim_start_matches('#').parse().unwrap()
}

#[test]
fn corner_reports_part_1_up_to_12925() {
    let rows: Vec<&Standin> = PART_1.iter().filter(|s| number(s) < PART_1_SPLIT).collect();
    run_part(
        &rows,
        "reported: corners and vertices, part 1, #5061 to #12925",
    );
}

#[test]
fn corner_reports_part_1_from_13339() {
    let rows: Vec<&Standin> = PART_1
        .iter()
        .filter(|s| number(s) >= PART_1_SPLIT)
        .collect();
    run_part(
        &rows,
        "reported: corners and vertices, part 1, #13339 to #15407",
    );
}

fn part_2_of(issues: &[&str]) -> Vec<&'static Standin> {
    PART_2
        .iter()
        .filter(|s| issues.contains(&s.issue))
        .collect()
}

/// Part 2 runs in three tests, split by issue, so none runs long (docs/02 §8.2).
const PART_2_TESTS: [&[&str]; 3] = [
    &["#15641", "#16948", "#18424", "#24318"],
    &["core#3295", "core#3314"],
    &["core#3374", "core#3456"],
];

#[test]
fn corner_reports_part_2_from_15641_to_24318() {
    run_part(
        &part_2_of(PART_2_TESTS[0]),
        "reported: corners and vertices, part 2, #15641 to #24318",
    );
}

#[test]
fn corner_reports_part_2_core_3295_and_3314() {
    run_part(
        &part_2_of(PART_2_TESTS[1]),
        "reported: corners and vertices, part 2, core#3295 and core#3314",
    );
}

#[test]
fn corner_reports_part_2_core_3374_and_3456() {
    run_part(
        &part_2_of(PART_2_TESTS[2]),
        "reported: corners and vertices, part 2, core#3374 and core#3456",
    );
}

#[test]
fn the_part_1_corner_closed_forms_agree_with_a_second_derivation() {
    let close = |a: f64, b: f64, what: &str| {
        assert!(
            (a - b).abs() <= 1e-11 * b.abs().max(1.0),
            "{what}: {a} != {b}"
        );
    };
    // #13706: the rim chamfered to a point is the cylinder below 5 and the cone above
    close(
        point13706(),
        125.0 * PI + 125.0 * PI / 3.0,
        "rim to a point",
    );
    close(point13706(), 500.0 * PI / 3.0, "the issue's 500π/3");
    // the octahedron's planes at the issue's √6 give its mitred 2944/3, and with no chamfer
    // the octahedron itself
    close(
        convex_volume(&octa_planes(6f64.sqrt()), [[-11.0; 3], [11.0; 3]]),
        2944.0 / 3.0,
        "octahedron at √6",
    );
    close(
        convex_volume(&octa_planes(0.0)[..8], [[-11.0; 3], [11.0; 3]]),
        4000.0 / 3.0,
        "octahedron",
    );
    // a box's chamfered edges by prisms: each edge `d²/2` along its length, and each corner's
    // three prisms overlapping in `3d³/4` (`truth::chamfer_mitre3`) added back
    let boxed = |size: [f64; 3], d: f64| {
        size[0] * size[1] * size[2] - 2.0 * d * d * (size[0] + size[1] + size[2])
            + 8.0 * chamfer_mitre3(d)
    };
    close(cube13706_chamfer(), boxed([20.0; 3], 2.0), "cube");
    close(
        holed15407_chamfer(),
        boxed([60.0, 30.0, 5.0], 0.5) - 90.0 * PI - 4.0 * PI * (3.0 + 0.5 / 3.0) * 0.25,
        "holed plate",
    );
    // the rib's sector: the ring's outside from 30 to 36 over 30°
    close(
        ring12906_v0() - 5500.0 * PI,
        (PI / 6.0) / 2.0 * (36.0 * 36.0 - 30.0 * 30.0) * 10.0,
        "rib",
    );
    close(2.0 * RIB, FRAC_PI_6, "rib angle");
    // the rib's top is 6 wide; its arc foot's chamfer at 2 and 8 against it
    assert!(2.0 < six() && 8.0 > six());
    // #13339: the D's flat meets the circle where `cos θ = 0.6`, `sin θ = 0.8`
    close(fmath::cos(flat13339()) * 10.0, 6.0, "flat x");
    close(fmath::sin(flat13339()) * 10.0, 8.0, "flat y");
    // the rounded plate's plan by its pieces: the cross of rectangles and four quarter discs
    close(
        rounded15276_v0() / 10.0,
        30.0 * 30.0 + 2.0 * 5.0 * 20.0 + PI * 25.0,
        "rounded plan",
    );
    // every bounded row's bounds are ordered
    for s in PART_1 {
        if let Expect::Bounds { lo, hi } = s.case.expect {
            assert!(lo() < hi(), "{}: bounds out of order", s.case.id);
        }
    }
}

#[test]
fn the_part_2_corner_closed_forms_agree_with_a_second_derivation() {
    let close = |a: f64, b: f64, what: &str| {
        assert!(
            (a - b).abs() <= 1e-11 * b.abs().max(1.0),
            "{what}: {a} != {b}"
        );
    };
    // #15641: the filled section as the polygon T₁ C D T₂ less the two circular segments
    // whose arcs bulge into it (the boss's between D and T₂, the round's between T₂ and T₁)
    let r = 28.0;
    let (a, t1, t2) = fill15641(r);
    let poly = shoelace(&[t1, [-36.0, -65.0], [-36.0, -90.0], t2]);
    let boss = -angle_of(B15641, t2);
    let round = angle_of(a, t2) - FRAC_PI_2;
    close(
        filled15641(r),
        poly - segment_area(18.0, boss) - segment_area(r, round),
        "#15641 filled",
    );
    // the round touches the boss past the side's foot, and is clear of the face x = 0
    assert!(t2[0] < -36.0 && t2[1] < -90.0 && t1[0] < 0.0);
    // the plain rim: rim_round over a whole turn is Pappus's ring
    close(
        rim_round(R16948, 2.0, |_| 2.0 * PI),
        ring_round(R16948, 2.0, true, 2.0 * PI),
        "rim round",
    );
    // #16948: the slots' areas by the shoelace of fine strips agree with the closed form
    let strips = 20_000;
    let (a0, b0) = (7.0, 9.0);
    let h = (b0 - a0) / f64::from(strips);
    let mid: f64 = (0..strips)
        .map(|i| {
            let y = a0 + (f64::from(i) + 0.5) * h;
            ((R16948 * R16948 - y * y).sqrt() - 12.0) * h
        })
        .sum();
    assert!((mid - slot16948_area(a0, b0)).abs() < 1e-7, "slot area");
    // wedge_section at a right angle is the plain spandrel, and a whole turn of it on a
    // cylinder's top rim is Pappus's ring
    let (area, m) = wedge_section([10.0, 4.0], [-1.0, 0.0], [0.0, -1.0], 1.5);
    close(area, spandrel(1.5), "wedge area");
    close(
        2.0 * PI * m,
        ring_round(10.0, 1.5, true, 2.0 * PI),
        "wedge moment",
    );
    // #18424's control: the section's moment by Green, ∫∫ ρ dA = ∮ ρ²/2 dz, on its loop
    let n = fmath::hypot(0.5, 0.9);
    let (u1, u2) = ([0.0, 1.0], [0.5 / n, -0.9 / n]);
    let (e, rr) = ([12.0, 0.9], 0.05);
    let theta = fmath::acos(u1[0] * u2[0] + u1[1] * u2[1]);
    let t = rr / fmath::tan(theta / 2.0);
    let p1 = [e[0] + t * u1[0], e[1] + t * u1[1]];
    let p2 = [e[0] + t * u2[0], e[1] + t * u2[1]];
    let b = [(u1[0] + u2[0]), (u1[1] + u2[1])];
    let bn = fmath::hypot(b[0], b[1]);
    let dist = rr / fmath::sin(theta / 2.0);
    let o = [e[0] + dist * b[0] / bn, e[1] + dist * b[1] / bn];
    // a line from p to q: ∫ ρ²/2 dz = (q_z − p_z) (p_ρ² + p_ρ q_ρ + q_ρ²) / 6
    let line =
        |p: [f64; 2], q: [f64; 2]| (q[1] - p[1]) * (p[0] * p[0] + p[0] * q[0] + q[0] * q[0]) / 6.0;
    // the loop e → A → the arc about o through the side facing e → B → e, A and B the
    // tangent points (the loop's sense is whichever; the moment is its size)
    let toward_e = angle_of(o, e);
    let phi = PI - theta;
    let (sa, sb) = (toward_e - phi / 2.0, toward_e + phi / 2.0);
    let (pa, pb) = (on_circle(o, rr, sa), on_circle(o, rr, sb));
    for q in [pa, pb] {
        assert!(
            fmath::hypot(q[0] - p1[0], q[1] - p1[1]).min(fmath::hypot(q[0] - p2[0], q[1] - p2[1]))
                < 1e-12,
            "a tangent point"
        );
    }
    let arc = integral(
        |s| {
            let x = o[0] + rr * fmath::cos(s);
            x * x / 2.0 * rr * fmath::cos(s)
        },
        sa,
        sb,
    );
    let green = line(e, pa) + arc + line(pb, e);
    let (_, m) = wedge_section(e, u1, u2, rr);
    close(green.abs(), m, "#18424 moment");
    // #24318: the two sides are one curve 25.8 apart in y, so each section is 25.8 wide at
    // every height (Cavalieri): 25.8 by 20 and 25.8 by 36
    let zc = zc24318();
    let tt = tangent24318();
    let cr = [15.9, zc];
    let tr = on_circle(cr, 5.0, tt);
    let (lower, upper) = sections24318();
    close(lower, 25.8 * (29.0 - 9.0), "#24318 lower");
    close(upper, 25.8 * (65.0 - 29.0), "#24318 upper");
    // the side round meets the leaning side at its tangent point
    let zt = zc + 5.0 * fmath::sin(tt);
    close(tr[0] - 12.9, 0.4 * (zt - 9.0), "#24318 tangent point");
    // the picks on the side round and the leaning side lie on them
    close(
        fmath::hypot(FOLD24318_CHAIN[1][1] - 15.9, FOLD24318_CHAIN[1][2] - zc),
        5.0,
        "step/round pick",
    );
    close(
        fmath::hypot(FOLD24318_CHAIN[2][1] - 15.9, FOLD24318_CHAIN[2][2] - zc),
        5.0,
        "end/round pick",
    );
    // core#3314: the three wedges' common part by quadrature over w of the square
    // u, v ≤ d − w less its corner past u + v = d
    let d = 1.0;
    let common = |w: f64| {
        let s = d - w;
        let over = (2.0 * s - d).max(0.0);
        s * s - over * over / 2.0
    };
    close(
        integral(common, 0.0, d / 2.0) + integral(common, d / 2.0, d),
        d * d * d / 4.0,
        "core#3314 three wedges",
    );
    close(
        integral(|w| (d - w) * (d - w), 0.0, d),
        d * d * d / 3.0,
        "core#3314 two wedges",
    );
    // core#3314's notch sections as the polygon corner, ball's foot, contact, front's top,
    // less the ball's circular segment (its arc bulges into the section) and plus the
    // round's (its arc bulges out of it)
    for rr in [30.0_f64, 29.0] {
        let r = 5.0_f64;
        let c = [rr, 30.0 - rr];
        let yc = rr - ((rr - r) * (rr - r) - (r - c[1]) * (r - c[1])).sqrt();
        let ball = [yc, r];
        let k = rr / (rr - r);
        let p = [c[0] + k * (ball[0] - c[0]), c[1] + k * (ball[1] - c[1])];
        let phi = angle_of(c, ball);
        let poly = shoelace(&[[0.0, 0.0], [yc, 0.0], p, [0.0, c[1]]]);
        close(
            notch3314_section(rr, r),
            poly - segment_area(r, 1.5 * PI - phi) + segment_area(rr, PI - phi),
            "core#3314 notch section",
        );
        // the ball is clear of the front, and touches the round above the front's top
        assert!(yc > r && p[1] > c[1]);
    }
    // core#3374: the bore edge's length as a polyline of 10⁵ chords through its points
    // (R cos t, −R cos t, R sin t)
    let n = 100_000;
    let at = |i: i32| {
        let t = -FRAC_PI_4 + FRAC_PI_2 * f64::from(i) / f64::from(n);
        let (c, s) = (fmath::cos(t), fmath::sin(t));
        [R3374 * c, -R3374 * c, R3374 * s]
    };
    let chords: f64 = (0..n)
        .map(|i| {
            let (p, q) = (at(i), at(i + 1));
            let d = [q[0] - p[0], q[1] - p[1], q[2] - p[2]];
            (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
        })
        .sum();
    assert!(
        (chords - bore3374_edge()).abs() <= 1e-8 * bore3374_edge(),
        "bore edge: {chords} != {}",
        bore3374_edge()
    );
    // every bounded row's bounds are ordered
    for s in PART_2 {
        if let Expect::Bounds { lo, hi } = s.case.expect {
            assert!(lo() < hi(), "{}: bounds out of order", s.case.id);
        }
    }
}

#[test]
fn every_corner_row_names_its_issue_and_every_known_entry_covers_a_case() {
    let mut seen = std::collections::BTreeSet::new();
    assert_eq!(cases().len(), PART_1.len() + PART_2.len());
    for s in PART_1.iter().chain(PART_2) {
        assert!(
            seen.insert(s.case.id),
            "{} is in the tables twice",
            s.case.id
        );
        let n = s.issue.trim_start_matches('#').replace("core#", "core");
        assert!(
            s.case.id.starts_with(&format!("{n}-")),
            "{}: the id does not start with its issue {}",
            s.case.id,
            s.issue
        );
        assert_eq!(s.group, "F1", "{}", s.case.id);
        assert!(!s.what.is_empty(), "{}", s.case.id);
    }
    let tested: usize = PART_2_TESTS.iter().map(|t| part_2_of(t).len()).sum();
    assert_eq!(
        tested,
        PART_2.len(),
        "a part 2 row is in no test, or in two"
    );
    let unused: Vec<&str> = KNOWN
        .iter()
        .filter(|k| !cases().iter().any(|c| k.covers(c.id)))
        .map(|k| k.case)
        .collect();
    assert!(
        unused.is_empty(),
        "known entries that cover no case: {unused:?}"
    );
}
