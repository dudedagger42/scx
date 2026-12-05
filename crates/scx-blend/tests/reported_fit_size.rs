// Written for solidcorex. Apache-2.0.
//! The blend suite's family I, group F3 (plan 3.9): stand-ins for SolidCraft issues where a
//! blend that should fit was refused, or a refusal named no size or the wrong one. Each
//! stand-in is a small synthetic body from primitives that shows the geometry the issue's
//! public text describes; no reporter file was opened, and no coordinate, name or measure
//! comes from one. Every expectation is geometry (a closed form, closed-form bounds, or a
//! sized refusal with a closed-form bound and I4), never what a kernel did.
//!
//! **Part 1** ([`PART_1`], SX-11): #431 #3064 #4429 #7662 #9516 #10805 #10843 #10971 #11429
//! #12030 #12316 #13819.
//!
//! - **#431** a round along a smooth run of lines and an arc on a planar top, the run
//!   ending at sharp corners: a bar with a half-round end of radius 5, its top outline
//!   (the arc and both 40 long sides) rounded 1. Square ends:
//!   `80 A(1) + ring_round(5, 1, convex, π)` removed.
//! - **#3064** a round of 6 at the foot of a 28.1 high block with rounded corners standing
//!   on a plate: the block is 30 × 50 with corners of radius 8, so the closed foot loop is
//!   96 of straight and a whole turn of concave arc: `96 A(6) + ring_round(8, 6, concave,
//!   2π)` added.
//! - **#4429** a chamfer of 1 on the rim of a hexagonal hole through a block face (a nut
//!   trap) and on the face's top edge: the rim's six chamfers meet in mitres, the frustum
//!   between the hexagon and its offset by 1, `∫₀¹ (P t + 6 tan 30° t²) dt = 12 + 2√3/3`
//!   for side 4; the top edge `30 · 1/2`.
//! - **#7662** a chamfer of 0.05 on the rims of strokes cut 1 deep into a plate (engraved
//!   text): a 2 × 0.3 slot, its rim a rectangle with four mitres,
//!   `(L + W) d² + 4 d³/3`, and a round dot of radius 0.5, `ring_chamfer(0.5, 0.05, hole
//!   rim, 2π)`.
//! - **#9516** a round across the full width of a cylinder's top: radius 10 on a cylinder
//!   of radius 10 is the dome, 3 faces, `2000π − ring_round(10, 10, convex, 2π)`. The G2
//!   section has the same feet and lies inside the triangle of the feet and the corner, so
//!   it removes no more than the swept triangle and nothing outside the body: bounds.
//! - **#10805** a round of 0.5 on the outer top rim of a tube (radii 20 and 17) with a slot
//!   6 wide cut across its top: the two outer arcs end on the slot's sides, not square to
//!   them. Bounds: no more than the body within 0.5 of both the top and the outer wall,
//!   no less than the spandrel swept where all of it lies clear of the slot
//!   (`|cos φ| ≥ 3/19.5`).
//! - **#10843** the comment's plate: a 60 × 40 rounded rectangle (corner radius 8) 1.1
//!   thick, its top loop rounded 1.3: refused, the band on the 1.1 high side reaching its
//!   sharp bottom edge, fit at most 1.1. At 1 it builds:
//!   `136 A(1) + ring_round(8, 1, convex, 2π)` removed.
//! - **#10971** the issue's own D block (a cylinder of radius 31.1225 joined to a box
//!   behind it, a 22 high opening cut from the front) with a round cut along x whose circle
//!   stops 0.05 short of the opening's top and bottom; the round cut's half-circle rim on
//!   the flat right side rounded 1. Its ends meet the opening's back wall square, 0.05
//!   from the opening's top, so the round's end section crosses that edge. Bounds: no more
//!   than the half annulus `π (2r + 1)/2` (1 deep), no less than the spandrel over the half
//!   turn, `ring_round(r, 1, hole rim, π)`. The issue's control, the round cut of radius 9
//!   clear of the opening's faces: square ends inside the back wall, that volume exactly,
//!   12 faces and the round.
//! - **#11429** no case: the text does not say enough to build the geometry ("needs the
//!   reporter's file").
//! - **#12030** three overlapping cylinders joined, their top arcs rounded 2. Our stand-in
//!   puts the three (radius 20, 40 high) in a row 30 apart so no point is in all three:
//!   four top arcs meeting at reflex corners. Bounds: removed material lies in the top 2
//!   within 2 of the outline (`2 (U(20) − U(18))`, `U(ρ)` the union of the three discs of
//!   radius `ρ`), and holds the spandrel swept along every arc (the arcs end where
//!   `cos φ = 3/4`, and there the spandrel stands clear of the next disc).
//! - **#12316** a chamfer of 1 on the concave edge under a shelf, space all round: an
//!   inverted L prism, `+ 10 · 1/2`.
//! - **#13819** the bossed can: a round on a can's top rim (radius 7) whose band reaches a
//!   boss of radius 2.7 on the top at `7 − 2.7 = 4.3`. Just under the bound and at it, it
//!   builds (`ring_round(7, r, convex, 2π)` removed; at the bound the top annulus is gone,
//!   5 faces); past it, refused naming a fit in `[4.3 (1 − 1e-3), 4.3]` that meets I4. The
//!   issue's second body (the bridged block) is not described enough to build: no case.
//!   So is #10843's collapsed offset.
//!
//! **Part 2** ([`PART_2`], SX-12): #14846 #15072 #15388 #16782 #20515 #21345 #23551 #24374
//! #24512 core#3298 core#3306 core#3426, from the public text of those issues
//! (`-R tangency-labs/solidcore` for `core#N`), reduced to planes and cylinders; #15072 and
//! #15388 re-express our own probe recipes. Each closed form is derived beside its body.
//! #20018 and #23594 have no case (only the reporter's design), nor #22150 (its text alone
//! does not fix the narrow face). Where the geometry says something other than the report,
//! the case follows the geometry: #20515's wall rounded back-first cannot take the front
//! round of 6 (a sized refusal), while front-first it builds (a closed form).
//!
//! `A(r) = r² (1 − π/4)`; `ring_round` and `ring_chamfer` are `suite::truth`'s (Pappus).
//!
//! **Measured at** scx `59563c0e47a609df98ed7aafd9ad393138411985` (main, 2026-12-04).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, PI, SQRT_2};

use scx_blend::{BlendOptions, TurnChoice};
use scx_boolean::BooleanOp;
use scx_brep::Brep;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{self, Region, Segment, Span};
use scx_testkit::relations::Known;

use crate::suite::bodies::{block_at, combine, cylinder_at, prism_in};
use crate::suite::judge::{CaseN, Expect, Tally, table_n};
use crate::suite::run::{Kind, asks, doc, mm, run, vol};
use crate::suite::truth::{
    ball_corner, integral, mitre_turn, ring_chamfer, ring_round, spandrel, straight_chamfer,
};

/// A stand-in: the issue, its group, what the case asks, and the case.
#[derive(Clone, Copy, Debug)]
pub struct Standin {
    /// `#N` in tangency-labs/solidcraft.
    pub issue: &'static str,
    /// The plan's issue group.
    pub group: &'static str,
    /// What is asked, in a line.
    pub what: &'static str,
    /// The case; its id is `<issue>-<short name>`.
    pub case: CaseN,
}

fn opts() -> BlendOptions {
    BlendOptions::default()
}

fn e(x: impl core::fmt::Debug) -> String {
    format!("{x:?}")
}

fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// The region of `segs` extruded `h` along `frame`'s z from its x, y plane, its volume
/// checked against `want` (the closed form) to `1e-12` relative.
fn extruded(frame: &Frame, segs: Vec<Segment>, h: f64, want: f64) -> Result<Brep, String> {
    let doc = doc();
    let region = Region::new(segs, vec![], doc.resolution()).map_err(e)?;
    let body = made::extrude(&region, frame, Span::new(mm(0.0), mm(h)), &doc)
        .map_err(e)?
        .body;
    checked(body, want)
}

/// `body`, its volume checked against `want` to `1e-12` relative: a stand-in scx builds
/// wrong is not set up, never a blend verdict.
fn checked(body: Brep, want: f64) -> Result<Brep, String> {
    let v = vol(&body)?;
    if (v - want).abs() > 1e-12 * want {
        return Err(format!("the stand-in measures {v}, not {want}"));
    }
    Ok(body)
}

/// The frame at `at` with the world's axes.
fn world_at(at: [f64; 3]) -> Result<Frame, String> {
    Frame::new(
        Point3::new(at[0], at[1], at[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .ok_or_else(|| "frame".into())
}

/// The rounded rectangle `w × l` centred at the origin, corner radius `rc`, counter-clockwise.
fn rounded_rect(w: f64, l: f64, rc: f64) -> Vec<Segment> {
    let (a, b) = (w / 2.0, l / 2.0);
    let (ia, ib) = (a - rc, b - rc);
    vec![
        Segment::line(p2(-ia, -b), p2(ia, -b)),
        Segment::arc(p2(ia, -ib), p2(ia, -b), p2(a, -ib), Sense::Forward),
        Segment::line(p2(a, -ib), p2(a, ib)),
        Segment::arc(p2(ia, ib), p2(a, ib), p2(ia, b), Sense::Forward),
        Segment::line(p2(ia, b), p2(-ia, b)),
        Segment::arc(p2(-ia, ib), p2(-ia, b), p2(-a, ib), Sense::Forward),
        Segment::line(p2(-a, ib), p2(-a, -ib)),
        Segment::arc(p2(-ia, -ib), p2(-a, -ib), p2(-ia, -b), Sense::Forward),
    ]
}

/// The area of the rounded rectangle `w × l`, corner radius `rc`.
fn rounded_rect_area(w: f64, l: f64, rc: f64) -> f64 {
    w * l - (4.0 - PI) * rc * rc
}

// ---- #431: the bar's top run -----------------------------------------------------------

/// The bar: `[5, 45] × [-5, 5]` with a half disc of radius 5 about (5, 0), 10 high.
fn bar() -> Result<Brep, String> {
    let segs = vec![
        Segment::line(p2(5.0, -5.0), p2(45.0, -5.0)),
        Segment::line(p2(45.0, -5.0), p2(45.0, 5.0)),
        Segment::line(p2(45.0, 5.0), p2(5.0, 5.0)),
        Segment::arc(p2(5.0, 0.0), p2(5.0, 5.0), p2(5.0, -5.0), Sense::Forward),
    ];
    extruded(&Frame::WORLD, segs, 10.0, bar_volume())
}

fn bar_volume() -> f64 {
    (400.0 + 12.5 * PI) * 10.0
}

/// The two 40 long sides and the half turn of radius 5, each ending square on the end
/// face: `80 A(1) + ring_round(5, 1, convex, π)`.
fn bar_run_round_1() -> f64 {
    bar_volume() - 80.0 * spandrel(1.0) - ring_round(5.0, 1.0, true, PI)
}

// ---- #3064: the rounded block's foot ---------------------------------------------------

fn can_3064_volume() -> f64 {
    80.0 * 100.0 + rounded_rect_area(30.0, 50.0, 8.0) * 28.1
}

/// A plate `80 × 100 × 1` and on it a `30 × 50` block with corners of radius 8, 28.1 high.
fn rounded_block_on_plate() -> Result<Brep, String> {
    let plate = block_at([-40.0, -50.0, 0.0], [80.0, 100.0, 1.0])?;
    let block = extruded(
        &world_at([0.0, 0.0, 1.0])?,
        rounded_rect(30.0, 50.0, 8.0),
        28.1,
        rounded_rect_area(30.0, 50.0, 8.0) * 28.1,
    )?;
    checked(
        combine(&plate, &block, BooleanOp::Union)?,
        can_3064_volume(),
    )
}

/// The foot loop: `2 (14 + 34) = 96` straight and four concave quarter turns of radius 8.
fn foot_round_6() -> f64 {
    can_3064_volume() + 96.0 * spandrel(6.0) + ring_round(8.0, 6.0, false, 2.0 * PI)
}

// ---- #4429: the hexagonal hole ---------------------------------------------------------

/// The hexagon's circumradius (its side).
const HEX: f64 = 4.0;

fn hex_area() -> f64 {
    1.5 * 3f64.sqrt() * HEX * HEX
}

fn hex_block_volume() -> f64 {
    30.0 * 27.0 * 20.0 - 27.0 * hex_area()
}

/// The block `[-15, 15] × [-27, 0] × [0, 20]` with a hexagonal hole of side 4 through it
/// along y, centred at (x, z) = (0, 10), two of its sides level.
fn hex_block() -> Result<Brep, String> {
    let block = block_at([-15.0, -27.0, 0.0], [30.0, 27.0, 20.0])?;
    // z along world y, x along world x: the frame's y is world -z
    let f = Frame::new(
        Point3::new(0.0, -28.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .ok_or("frame")?;
    let h = 3f64.sqrt() / 2.0 * HEX;
    let pts: Vec<[f64; 2]> = [
        [HEX, 0.0],
        [HEX / 2.0, h],
        [-HEX / 2.0, h],
        [-HEX, 0.0],
        [-HEX / 2.0, -h],
        [HEX / 2.0, -h],
    ]
    .iter()
    .map(|p| [p[0], -10.0 - p[1]])
    .collect();
    let hole = prism_in(&f, &pts, 29.0)?;
    checked(
        combine(&block, &hole, BooleanOp::Subtract)?,
        hex_block_volume(),
    )
}

/// The rim's six chamfers of 1, mitred at the reflex corners: the frustum between the
/// hexagon and its offset, `∫₀¹ (24 t + 2√3 t²) dt = 12 + 2√3/3`; the top edge, 30 long
/// between square ends, `30/2`.
fn hex_rim_chamfer_1() -> f64 {
    hex_block_volume() - (12.0 + 2.0 * 3f64.sqrt() / 3.0) - 15.0
}

// ---- #7662: the engraved strokes -------------------------------------------------------

fn engraved_volume() -> f64 {
    2000.0 - 2.0 * 0.3 - PI * 0.25
}

/// A plate `[-10, 10]² × [0, 5]` with a slot `2 × 0.3` and a round dot of radius 0.5 at
/// (4, 0), each cut 1 deep from the top.
fn engraved() -> Result<Brep, String> {
    let plate = block_at([-10.0, -10.0, 0.0], [20.0, 20.0, 5.0])?;
    let slot = block_at([-1.0, -0.15, 4.0], [2.0, 0.3, 2.0])?;
    let dot = cylinder_at([4.0, 0.0, 4.0], 0.5, 2.0)?;
    let cut = combine(&plate, &slot, BooleanOp::Subtract)?;
    checked(combine(&cut, &dot, BooleanOp::Subtract)?, engraved_volume())
}

/// The slot's rim (a 2 × 0.3 rectangle) chamfered 0.05 with four mitres,
/// `(L + W) d² + 4 d³/3`, and the dot's rim, `ring_chamfer(0.5, 0.05, hole rim, 2π)`.
fn engraved_chamfer() -> f64 {
    let d: f64 = 0.05;
    engraved_volume()
        - (2.3 * d * d + 4.0 * d * d * d / 3.0)
        - ring_chamfer(0.5, d, false, 2.0 * PI)
}

// ---- #9516: across the full top --------------------------------------------------------

fn rim_10() -> Result<Brep, String> {
    cylinder_at([0.0; 3], 10.0, 20.0)
}

fn rim_10_volume() -> f64 {
    2000.0 * PI
}

/// The dome: radius 10 across a top of radius 10.
fn dome() -> f64 {
    rim_10_volume() - ring_round(10.0, 10.0, true, 2.0 * PI)
}

/// No more than the triangle of the feet and the corner, swept: the G2 section lies in it.
fn dome_g2_lo() -> f64 {
    rim_10_volume() - ring_chamfer(10.0, 10.0, true, 2.0 * PI)
}

// ---- #10805: the slotted tube ----------------------------------------------------------

/// The area of the disc of radius `r` within `|x| < a`: `2 (a √(r² − a²) + r² asin(a/r))`.
fn strip_of_disc(r: f64, a: f64) -> f64 {
    2.0 * (a * (r * r - a * a).sqrt() + r * r * fmath::asin(a / r))
}

fn tube_volume() -> f64 {
    82.0 * PI * (400.0 - 289.0) - 6.0 * (strip_of_disc(20.0, 3.0) - strip_of_disc(17.0, 3.0))
}

/// A tube of radii 20 and 17, 82 high, with a slot `|x| < 3`, 6 deep, across its top.
fn slotted_tube() -> Result<Brep, String> {
    let outer = cylinder_at([0.0; 3], 20.0, 82.0)?;
    let inner = cylinder_at([0.0, 0.0, -1.0], 17.0, 84.0)?;
    let slot = block_at([-3.0, -25.0, 76.0], [6.0, 50.0, 7.0])?;
    let tube = combine(&outer, &inner, BooleanOp::Subtract)?;
    checked(combine(&tube, &slot, BooleanOp::Subtract)?, tube_volume())
}

/// No more than the body within 0.5 of the top and the outer wall.
fn tube_rim_lo() -> f64 {
    let ring = PI * (400.0 - 19.5 * 19.5) - (strip_of_disc(20.0, 3.0) - strip_of_disc(19.5, 3.0));
    tube_volume() - 0.5 * ring
}

/// At least the spandrel along both arcs where all of it stands clear of the slot,
/// `|cos φ| ≥ 3/19.5`.
fn tube_rim_hi() -> f64 {
    tube_volume() - ring_round(20.0, 0.5, true, 4.0 * fmath::acos(3.0 / 19.5))
}

// ---- #10843: the thin rounded plate ----------------------------------------------------

fn thin_plate_volume() -> f64 {
    rounded_rect_area(60.0, 40.0, 8.0) * 1.1
}

fn thin_plate() -> Result<Brep, String> {
    extruded(
        &Frame::WORLD,
        rounded_rect(60.0, 40.0, 8.0),
        1.1,
        thin_plate_volume(),
    )
}

fn thin_plate_round_1() -> f64 {
    thin_plate_volume() - 136.0 * spandrel(1.0) - ring_round(8.0, 1.0, true, 2.0 * PI)
}

/// The plate's side is 1.1 high.
fn plate_side() -> f64 {
    1.1
}

fn just_under_plate_side() -> f64 {
    1.1 * (1.0 - 1e-3)
}

// ---- #10971: the D block ---------------------------------------------------------------

/// The D's radius.
const D: f64 = 31.1225;

/// The D block (a cylinder of radius `D` and the box behind it, 60 high), less the opening
/// `z ∈ [3, 25]` in front of `y = 0` and a round cut of radius `r` along x at (y, z) =
/// (0, 14): the front half of the round cut lies in the opening.
fn d_volume(r: f64) -> f64 {
    let half_disc = PI * D * D / 2.0;
    60.0 * (half_disc + 2.0 * D * D) - 22.0 * half_disc - PI * r * r * D
}

fn d_block(r: f64) -> Result<Brep, String> {
    let cyl = cylinder_at([0.0; 3], D, 60.0)?;
    let back = block_at([-D, 0.0, 0.0], [2.0 * D, D, 60.0])?;
    let opening = block_at([-36.1225, -36.1225, 3.0], [72.245, 36.1225, 22.0])?;
    let along_x = Frame::new(
        Point3::new(-40.0, 0.0, 14.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .ok_or("frame")?;
    let bore = made::cylinder(&along_x, mm(r), mm(80.0), &doc())
        .map_err(e)?
        .body;
    let d = combine(&cyl, &back, BooleanOp::Union)?;
    let d = combine(&d, &opening, BooleanOp::Subtract)?;
    checked(combine(&d, &bore, BooleanOp::Subtract)?, d_volume(r))
}

/// The round cut stops 0.05 short of the opening's top and bottom.
fn d_block_sliver() -> Result<Brep, String> {
    d_block(10.95)
}

/// The issue's control: the round cut clear of the opening's faces.
fn d_block_clear() -> Result<Brep, String> {
    d_block(9.0)
}

/// No more than the half annulus `r ≤ ρ ≤ r + 1`, 1 deep, on the right side.
fn d_sliver_lo() -> f64 {
    d_volume(10.95) - PI * (2.0 * 10.95 + 1.0) / 2.0
}

/// At least the spandrel over the half turn.
fn d_sliver_hi() -> f64 {
    d_volume(10.95) - ring_round(10.95, 1.0, false, PI)
}

fn d_clear_round_1() -> f64 {
    d_volume(9.0) - ring_round(9.0, 1.0, false, PI)
}

// ---- #12030: three cylinders in a row --------------------------------------------------

/// The lens two discs of radius `r` share, centres `d` apart.
fn lens(d: f64, r: f64) -> f64 {
    2.0 * r * r * fmath::acos(d / (2.0 * r)) - d / 2.0 * (4.0 * r * r - d * d).sqrt()
}

/// The union of three discs of radius `r` centred at x = 0, 30, 60 (the first and the last
/// apart for `r < 30`).
fn three_discs(r: f64) -> f64 {
    3.0 * PI * r * r - 2.0 * lens(30.0, r)
}

fn three_cylinders() -> Result<Brep, String> {
    let a = cylinder_at([0.0; 3], 20.0, 40.0)?;
    let b = cylinder_at([30.0, 0.0, 0.0], 20.0, 40.0)?;
    let c = cylinder_at([60.0, 0.0, 0.0], 20.0, 40.0)?;
    let ab = combine(&a, &b, BooleanOp::Union)?;
    checked(
        combine(&ab, &c, BooleanOp::Union)?,
        40.0 * three_discs(20.0),
    )
}

/// No more than the top 2 within 2 of the outline: it lies outside the discs of radius 18.
fn three_tops_lo() -> f64 {
    40.0 * three_discs(20.0) - 2.0 * (three_discs(20.0) - three_discs(18.0))
}

/// At least the spandrel along the four arcs: `2 (π − acos ¾)` each for the end cylinders,
/// `2 (π − 2 acos ¾)` for the middle one.
fn three_tops_hi() -> f64 {
    let turn = 6.0 * PI - 8.0 * fmath::acos(0.75);
    40.0 * three_discs(20.0) - ring_round(20.0, 2.0, true, turn)
}

// ---- #12316: under the shelf -----------------------------------------------------------

/// An inverted L prism along x, 10 long: (y, z) = (0,0) (10,0) (10,15) (25,15) (25,20)
/// (0,20), a shelf 5 thick reaching 15 past a wall.
fn shelf() -> Result<Brep, String> {
    let f = Frame::new(
        Point3::ORIGIN,
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .ok_or("frame")?;
    let body = prism_in(
        &f,
        &[
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 15.0],
            [25.0, 15.0],
            [25.0, 20.0],
            [0.0, 20.0],
        ],
        10.0,
    )?;
    checked(body, 2750.0)
}

fn shelf_chamfer_1() -> f64 {
    2750.0 + 10.0 * 0.5
}

// ---- #13819: the bossed can ------------------------------------------------------------

fn bossed_can_volume() -> f64 {
    PI * 49.0 * 10.0 + PI * 2.7 * 2.7 * 5.0
}

/// A can of radius 7, 10 high, with a boss of radius 2.7, 5 high, on its top.
fn bossed_can() -> Result<Brep, String> {
    let can = cylinder_at([0.0; 3], 7.0, 10.0)?;
    let boss = cylinder_at([0.0, 0.0, 10.0], 2.7, 5.0)?;
    checked(combine(&can, &boss, BooleanOp::Union)?, bossed_can_volume())
}

fn can_rim(r: f64) -> f64 {
    bossed_can_volume() - ring_round(7.0, r, true, 2.0 * PI)
}

fn can_rim_4_299() -> f64 {
    can_rim(4.299)
}

fn can_rim_4_3() -> f64 {
    can_rim(4.3)
}

/// The band reaches the boss at `7 − 2.7`.
fn boss_bound() -> f64 {
    4.3
}

fn just_under_boss_bound() -> f64 {
    4.3 * (1.0 - 1e-3)
}

// ---- the table -------------------------------------------------------------------------

const fn standin(
    issue: &'static str,
    what: &'static str,
    id: &'static str,
    body: fn() -> Result<Brep, String>,
    asks: &'static [(&'static [[f64; 3]], Kind, f64)],
    expect: Expect,
) -> Standin {
    Standin {
        issue,
        group: "F3",
        what,
        case: CaseN {
            id,
            body,
            alters: &[],
            asks,
            opts,
            expect,
            full: true,
        },
    }
}

const fn bounds(lo: fn() -> f64, hi: fn() -> f64) -> Expect {
    Expect::Bounds { lo, hi }
}

const fn volume(mm3: fn() -> f64, faces: usize) -> Expect {
    Expect::Volume { mm3, faces }
}

/// The leftmost point of the bar's arc.
const BAR_ARC: &[[f64; 3]] = &[[0.0, 0.0, 10.0]];
/// The middle of the block's front foot.
const FOOT: &[[f64; 3]] = &[[0.0, -25.0, 1.0]];
/// The middles of the hexagon's six rim sides on the front face, and of the top front edge.
const HEX_RIM: &[[f64; 3]] = &[
    [3.0, -27.0, 10.0 + 1.732_050_807_568_877_2],
    [0.0, -27.0, 10.0 + 3.464_101_615_137_754_4],
    [-3.0, -27.0, 10.0 + 1.732_050_807_568_877_2],
    [-3.0, -27.0, 10.0 - 1.732_050_807_568_877_2],
    [0.0, -27.0, 10.0 - 3.464_101_615_137_754_4],
    [3.0, -27.0, 10.0 - 1.732_050_807_568_877_2],
    [0.0, -27.0, 20.0],
];
/// The slot's four rim edges and a point on the dot's rim.
const STROKES: &[[f64; 3]] = &[
    [0.0, -0.15, 5.0],
    [0.0, 0.15, 5.0],
    [-1.0, 0.0, 5.0],
    [1.0, 0.0, 5.0],
    [4.0, 0.5, 5.0],
];
const RIM_10: &[[f64; 3]] = &[[0.0, 10.0, 20.0]];
/// The tube's two outer top arcs, a sixth of a turn off the +x seam's vertex.
const TUBE_RIM: &[[f64; 3]] = &[[-20.0, 0.0, 82.0], [17.320_508_075_688_775, 10.0, 82.0]];
const PLATE_TOP: &[[f64; 3]] = &[[0.0, -20.0, 1.1]];
/// The top of each round cut's half-circle rim on the right side.
const D_SLIVER_ARC: &[[f64; 3]] = &[[D, 10.95, 14.0]];
const D_CLEAR_ARC: &[[f64; 3]] = &[[D, 9.0, 14.0]];
/// The four top arcs: the two end cylinders' outer arcs and the middle one's two.
const THREE_TOPS: &[[f64; 3]] = &[
    [-20.0, 0.0, 40.0],
    [80.0, 0.0, 40.0],
    [30.0, 20.0, 40.0],
    [30.0, -20.0, 40.0],
];
const UNDER_SHELF: &[[f64; 3]] = &[[5.0, 10.0, 15.0]];
const CAN_RIM: &[[f64; 3]] = &[[0.0, 7.0, 10.0]];

/// Part 1 (SX-11).
pub const PART_1: &[Standin] = &[
    standin(
        "#431",
        "round 1 along a top run of two lines and a half-round end, ending at sharp corners",
        "431-round-along-a-bar-top-run",
        bar,
        &[(BAR_ARC, Kind::Round, 1.0)],
        volume(bar_run_round_1, 9),
    ),
    standin(
        "#3064",
        "round 6 at the foot of a 28.1 high block with corners of radius 8, on a plate",
        "3064-round-at-a-rounded-block-foot",
        rounded_block_on_plate,
        &[(FOOT, Kind::Round, 6.0)],
        volume(foot_round_6, 23),
    ),
    standin(
        "#4429",
        "chamfer 1 on a hexagonal hole's rim and the face's top edge",
        "4429-chamfer-on-a-hex-hole-rim",
        hex_block,
        &[(HEX_RIM, Kind::Chamfer, 1.0)],
        volume(hex_rim_chamfer_1, 19),
    ),
    standin(
        "#7662",
        "chamfer 0.05 on the rims of strokes cut 1 deep",
        "7662-chamfer-on-engraved-strokes",
        engraved,
        &[(STROKES, Kind::Chamfer, 0.05)],
        volume(engraved_chamfer, 18),
    ),
    standin(
        "#9516",
        "round 10 on the top rim of a cylinder of radius 10",
        "9516-round-across-the-full-top",
        rim_10,
        &[(RIM_10, Kind::Round, 10.0)],
        volume(dome, 3),
    ),
    standin(
        "#9516",
        "G2 round 10 on the top rim of a cylinder of radius 10",
        "9516-g2-across-the-full-top",
        rim_10,
        &[(RIM_10, Kind::G2, 10.0)],
        bounds(dome_g2_lo, rim_10_volume),
    ),
    standin(
        "#10805",
        "round 0.5 on a tube's outer top rim, cut by a slot",
        "10805-round-on-a-slotted-tube-rim",
        slotted_tube,
        &[(TUBE_RIM, Kind::Round, 0.5)],
        bounds(tube_rim_lo, tube_rim_hi),
    ),
    standin(
        "#10843",
        "round 1.3 on the top loop of a rounded plate 1.1 thick",
        "10843-round-taller-than-the-plate",
        thin_plate,
        &[(PLATE_TOP, Kind::Round, 1.3)],
        Expect::Refused {
            at_least: just_under_plate_side,
            at_most: plate_side,
        },
    ),
    standin(
        "#10843",
        "round 1 on the top loop of a rounded plate 1.1 thick",
        "10843-round-inside-the-plate",
        thin_plate,
        &[(PLATE_TOP, Kind::Round, 1.0)],
        volume(thin_plate_round_1, 18),
    ),
    standin(
        "#10971",
        "round 1 on an arc ending 0.05 from an opening's face",
        "10971-round-on-an-arc-by-a-sliver",
        d_block_sliver,
        &[(D_SLIVER_ARC, Kind::Round, 1.0)],
        bounds(d_sliver_lo, d_sliver_hi),
    ),
    standin(
        "#10971",
        "round 1 on the same arc with the round cut clear of the opening",
        "10971-round-on-an-arc-clear-of-the-opening",
        d_block_clear,
        &[(D_CLEAR_ARC, Kind::Round, 1.0)],
        volume(d_clear_round_1, 13),
    ),
    standin(
        "#12030",
        "round 2 on the four top arcs of three joined cylinders",
        "12030-round-on-three-cylinders-top-arcs",
        three_cylinders,
        &[(THREE_TOPS, Kind::Round, 2.0)],
        bounds(three_tops_lo, three_tops_hi),
    ),
    standin(
        "#12316",
        "chamfer 1 on the concave edge under a shelf",
        "12316-chamfer-under-a-shelf",
        shelf,
        &[(UNDER_SHELF, Kind::Chamfer, 1.0)],
        volume(shelf_chamfer_1, 9),
    ),
    standin(
        "#13819",
        "round 4.299 on a can's rim, its band just short of a boss",
        "13819-round-just-under-the-boss-bound",
        bossed_can,
        &[(CAN_RIM, Kind::Round, 4.299)],
        volume(can_rim_4_299, 6),
    ),
    standin(
        "#13819",
        "round 4.3 on a can's rim, its band reaching the boss",
        "13819-round-at-the-boss-bound",
        bossed_can,
        &[(CAN_RIM, Kind::Round, 4.3)],
        volume(can_rim_4_3, 5),
    ),
    standin(
        "#13819",
        "round 4.31 on a can's rim, past the boss",
        "13819-round-past-the-boss-bound",
        bossed_can,
        &[(CAN_RIM, Kind::Round, 4.31)],
        Expect::Refused {
            at_least: just_under_boss_bound,
            at_most: boss_bound,
        },
    ),
];

/// Part 1's cases that do not meet their expectation at the scx commit in the module doc.
const KNOWN_PART_1: &[Known] = &[
    Known {
        case: "9516-g2-across-the-full-top",
        cause: "unsupported: plan_trace: along the edge, the station at t = pi is not proved (no Newton root), at the full width of the top",
        row: "I/9516-g2-across-the-full-top",
    },
    Known {
        case: "10843-round-taller-than-the-plate",
        cause: "unsupported: blend_unrolled (BL16): the overflow is not built, the face the round is off runs on smoothly across the edge; no size named",
        row: "I/10843-round-taller-than-the-plate",
    },
    Known {
        case: "10971-round-on-an-arc-by-a-sliver",
        cause: "unsupported: blend_unrolled (BL16): the overflow is not built, a rail does not end on the end face at the vertex (the 0.05 sliver)",
        row: "I/10971-round-on-an-arc-by-a-sliver",
    },
    Known {
        case: "12030-round-on-three-cylinders-top-arcs",
        cause: "unsupported: blend_via_setback (BL14g): the reflex corner where two rim rounds meet is a mitre turn whose round is not between two planes along a line",
        row: "I/12030-round-on-three-cylinders-top-arcs",
    },
    Known {
        case: "13819-round-just-under-the-boss-bound",
        cause: "defect: built, but the contract finds Undecided on a face; the band ends 0.001 short of the boss's foot",
        row: "I/13819-round-just-under-the-boss-bound",
    },
    Known {
        case: "13819-round-at-the-boss-bound",
        cause: "defect: blend_loop: a loop of the face does not close; the rail meets the boss's foot circle",
        row: "I/13819-round-at-the-boss-bound",
    },
    Known {
        case: "13819-round-past-the-boss-bound",
        cause: "defect: blend_crease (BL36c): chain 0's crease trim, a round's region has no face on the round; no size named",
        row: "I/13819-round-past-the-boss-bound",
    },
];

#[test]
fn fit_size_reports_part_1() {
    let cases: Vec<CaseN> = PART_1.iter().map(|s| s.case).collect();
    let mut tally = Tally::new(KNOWN_PART_1);
    table_n(&cases, |_| true, &mut tally);
    let report = tally.report("reported fit size, part 1");
    println!("{report}");
    for s in PART_1 {
        println!("  {} {} ({}): {}", s.issue, s.case.id, s.group, s.what);
    }
    assert!(tally.clean(), "{report}");
    // the guard: one test runs the whole table, so every entry must cover a case of it
    assert!(
        tally.unused().is_empty(),
        "known entries covering no case: {:?}",
        tally.unused()
    );
}

/// `b`, its volume checked against the closed form `want` to `1e-12` relative, `what` named
/// in the error.
fn checked_as(b: Brep, want: f64, what: &str) -> Result<Brep, String> {
    let v = vol(&b)?;
    if (v - want).abs() > 1e-12 * want {
        return Err(format!("{what} measures {v}, not {want}"));
    }
    Ok(b)
}

// ---- part 2: helpers ------------------------------------------------------------------------

/// `b` with `kind` of `size` on the picked edges (each with its smooth run), under `opts`: an
/// earlier feature of a stand-in's body.
fn blended(
    b: &Brep,
    picks: &[[f64; 3]],
    kind: Kind,
    size: f64,
    opts: &BlendOptions,
) -> Result<Brep, String> {
    let a = asks(b, picks, kind, size)?;
    run(b, &a, opts)
        .body()
        .cloned()
        .ok_or_else(|| format!("the earlier {} {size} does not build", kind.name()))
}

fn mitre() -> BlendOptions {
    BlendOptions {
        turn: TurnChoice::Mitre,
        ..BlendOptions::default()
    }
}

/// The cylinder of radius `r` along +x from `at`, `h` long.
fn cylinder_x(at: [f64; 3], r: f64, h: f64) -> Result<Brep, String> {
    let f = Frame::new(
        Point3::new(at[0], at[1], at[2]),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .ok_or("frame")?;
    made::cylinder(&f, mm(r), mm(h), &doc())
        .map(|m| m.body)
        .map_err(|e| format!("{e:?}"))
}

/// The prism on the polygon `pts` of the (x, z) plane, from y = 0 to y = `depth`: the frame
/// at (0, `depth`, 0) with z along −y and x along x has its y along +z.
fn prism_xz(pts: &[[f64; 2]], depth: f64) -> Result<Brep, String> {
    let f = Frame::new(
        Point3::new(0.0, depth, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .ok_or("frame")?;
    prism_in(&f, pts, depth)
}

/// `∫ₐᵇ √(r² − u²) du = [u √(r² − u²) + r² asin(u/r)] / 2`, for `−r ≤ a ≤ b ≤ r`.
fn seg(r: f64, a: f64, b: f64) -> f64 {
    let f = |u: f64| (u * (r * r - u * u).max(0.0).sqrt() + r * r * fmath::asin(u / r)) / 2.0;
    f(b) - f(a)
}

/// A size bound just under `s`: scx's fit search stops within `1e-3` relative below the open
/// bound (`too_large.rs`; `named_size.rs` takes the same).
fn under(s: f64) -> f64 {
    s * (1.0 - 1e-3)
}

const fn row(
    id: &'static str,
    body: fn() -> Result<Brep, String>,
    asks: &'static [(&'static [[f64; 3]], Kind, f64)],
    opts: fn() -> BlendOptions,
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

// ---- #14846: a named fit must build ------------------------------------------------------------

/// The plate `40 × 30 × 4`.
fn plate_4() -> Result<Brep, String> {
    checked_as(block_at([0.0; 3], [40.0, 30.0, 4.0])?, 4800.0, "the plate")
}

/// The four top edges and the front bottom edge: five edges, the front face 4 high taking a
/// round at its top and at its bottom.
const PLATE_FIVE: &[[f64; 3]] = &[
    [20.0, 0.0, 4.0],
    [20.0, 30.0, 4.0],
    [0.0, 15.0, 4.0],
    [40.0, 15.0, 4.0],
    [20.0, 0.0, 0.0],
];

/// Two rounds on the two rims of the front face, 4 high, meet at `r = 2`: nothing larger fits.
fn two() -> f64 {
    2.0
}

fn under_two() -> f64 {
    under(2.0)
}

// ---- #15072: a chamfer along a run over a concave round ---------------------------------------

/// The L: a base `10 × 12 × 4` and an upright `10 × 4 × 8` on its front, the concave edge
/// along x at (y, z) = (4, 4) rounded r 3 (our probe recipe for #15072).
fn l_rounded() -> Result<Brep, String> {
    let l = combine(
        &block_at([0.0; 3], [10.0, 12.0, 4.0])?,
        &block_at([0.0, 0.0, 4.0], [10.0, 4.0, 8.0])?,
        BooleanOp::Union,
    )?;
    let b = blended(&l, &[[5.0, 4.0, 4.0]], Kind::Round, 3.0, &opts())?;
    checked_as(b, 800.0 + 10.0 * spandrel(3.0), "the rounded L")
}

/// A chamfer 1 along the end face x = 0's run: the base's top line (5 long), the concave
/// round's quarter arc (radius 3, centre (y, z) = (7, 7)), the upright's back line (5 long).
/// The lines are square edges, `d²/2` each along their length; both ends meet a square face
/// (y = 12, z = 12) and stop flush. The arc lies on the end plane with the material outside
/// its circle, so by Pappus its triangle's centroid runs at `R + d/3`
/// ([`ring_chamfer`] concave). The L is `800 + 10 A(3)`.
fn l_chamfered() -> f64 {
    800.0 + 10.0 * spandrel(3.0)
        - 2.0 * straight_chamfer(1.0, 1.0, 5.0)
        - ring_chamfer(3.0, 1.0, false, FRAC_PI_2)
}

// ---- #15388: a round in the groove two overlapping boxes leave across a round ----------------

/// The groove's section: `∫₁₅¹⁹ (5 − √(25 − (x − 15)²)) dx = 20 − ∫₀⁴ √(25 − u²) du`, the
/// air between the cube's round (radius 5, centre (15, 5)) and the face x = 19 above y = 0.
fn groove() -> f64 {
    20.0 - seg(5.0, 0.0, 4.0)
}

/// The cube of 20, its upright edge (20, 0) rounded r 5, joined with the block
/// `[19, 40] × [0, 20] × [0, 20]` across the round (our probe recipe for #15388): the block
/// `40 × 20 × 20` less the groove, `16000 − 20 G`.
fn boxes_over_a_round() -> Result<Brep, String> {
    let cube = block_at([0.0; 3], [20.0, 20.0, 20.0])?;
    let a = blended(&cube, &[[20.0, 0.0, 10.0]], Kind::Round, 5.0, &opts())?;
    let b = combine(
        &a,
        &block_at([19.0, 0.0, 0.0], [21.0, 20.0, 20.0])?,
        BooleanOp::Union,
    )?;
    checked_as(b, 16000.0 - 20.0 * groove(), "the joined boxes")
}

fn boxes_over_a_round_v() -> f64 {
    16000.0 - 20.0 * groove()
}

/// A concave round adds material inside the groove only: at most the whole groove.
fn boxes_over_a_round_hi() -> f64 {
    16000.0
}

// ---- #16782: a rim round on a slot that crosses a foot round ---------------------------------

/// A plate `40 × 30 × 5` and a wall `[0, 40] × [20, 30] × [0, 20]`, the wall's foot along x
/// at (y, z) = (20, 5) rounded r 4, then a slot `[18, 22]` in x cut through everything from
/// the front to y = 26. Before the slot: `12000 + 40 A(4)`; the slot takes `4 (26·5 + 6·15 +
/// A(4))`.
fn slot_over_foot() -> Result<Brep, String> {
    let l = combine(
        &block_at([0.0; 3], [40.0, 30.0, 5.0])?,
        &block_at([0.0, 20.0, 0.0], [40.0, 10.0, 20.0])?,
        BooleanOp::Union,
    )?;
    let f = blended(&l, &[[20.0, 20.0, 5.0]], Kind::Round, 4.0, &opts())?;
    let s = combine(
        &f,
        &block_at([18.0, -1.0, -1.0], [4.0, 27.0, 32.0])?,
        BooleanOp::Subtract,
    )?;
    checked_as(s, 11120.0 + 36.0 * spandrel(4.0), "the slotted foot")
}

/// A round r 2 on the slot side x = 18's rim: the plate's top line (y 0 to 16), the foot
/// round's quarter arc (radius 4, centre (y, z) = (16, 9)), the wall's front line (z 9 to
/// 20). Every face along the run is square to the slot side, so the section is the spandrel;
/// on the arc the material lies outside the foot's circle, so Pappus takes `R + c`
/// ([`ring_round`] concave). Both ends meet a square face (y = 0, z = 20) and stop flush.
fn slot_rim_round() -> f64 {
    11120.0 + 36.0 * spandrel(4.0)
        - spandrel(2.0) * (16.0 + 11.0)
        - ring_round(4.0, 2.0, false, FRAC_PI_2)
}

// ---- #20515: a full round, an order of two rounds, a round onto a round -----------------------

/// The plate `40 × 20 × 10`.
fn plate_end() -> Result<Brep, String> {
    checked_as(block_at([0.0; 3], [40.0, 20.0, 10.0])?, 8000.0, "the plate")
}

/// The four edges around the end face y = 20.
const END_FACE: &[[f64; 3]] = &[
    [20.0, 20.0, 10.0],
    [20.0, 20.0, 0.0],
    [0.0, 20.0, 5.0],
    [40.0, 20.0, 5.0],
];

/// The four edges around the end face rounded `r ≤ 5`, mitred at the end face's four corners:
/// the four straight rounds, `A(r) (40 + 40 + 10 + 10)`, less what two rounds share at each
/// of the four square turns, [`mitre_turn`]. At `r = 5` the top and bottom rounds meet on a
/// half-cylinder and the end face is gone; the form holds, since in each corner cell the two
/// pairs of rounds share disjoint halves of it.
fn plate_end_round(r: f64) -> f64 {
    8000.0 - 100.0 * spandrel(r) + 4.0 * mitre_turn(r)
}

fn plate_end_4() -> f64 {
    plate_end_round(4.0)
}

fn plate_end_5() -> f64 {
    plate_end_round(5.0)
}

/// Any corner: at most the square prisms `r²` along the four edges.
fn plate_end_5_lo() -> f64 {
    8000.0 - 25.0 * 100.0
}

/// At least the top and bottom rounds' spandrels over the middle `x ∈ [10, 30]`.
fn plate_end_5_hi() -> f64 {
    8000.0 - 2.0 * 20.0 * spandrel(5.0)
}

/// The cube of 20.
fn cube() -> Result<Brep, String> {
    block_at([0.0; 3], [20.0, 20.0, 20.0])
}

/// The cube, its top edge along x at y = 0 rounded r 2.
fn cube_a2() -> Result<Brep, String> {
    let b = blended(&cube()?, &[[10.0, 0.0, 20.0]], Kind::Round, 2.0, &opts())?;
    checked_as(b, 8000.0 - 20.0 * spandrel(2.0), "the cube rounded 2")
}

/// The cube, the next top edge (along y at x = 20) and the upright edge at (20, 0) rounded
/// r 4 with a mitre at their square turn: `8000 − 40 A(4) + mitre_turn(4)`.
fn cube_bc4() -> Result<Brep, String> {
    let b = blended(
        &cube()?,
        &[[20.0, 10.0, 20.0], [20.0, 0.0, 10.0]],
        Kind::Round,
        4.0,
        &mitre(),
    )?;
    checked_as(b, cube_bc4_v(), "the cube rounded 4 twice")
}

fn cube_a2_v() -> f64 {
    8000.0 - 20.0 * spandrel(2.0)
}

fn cube_bc4_v() -> f64 {
    8000.0 - 40.0 * spandrel(4.0) + mitre_turn(4.0)
}

/// The two rounds 4 after the round 2: at most the square prisms `r²` along the two edges
/// and the corner cube `r³`.
fn cube_a2_then_bc4_lo() -> f64 {
    cube_a2_v() - 16.0 * 40.0 - 64.0
}

/// At least their spandrels over the ten units of each edge farthest from the corner.
fn cube_a2_then_bc4_hi() -> f64 {
    cube_a2_v() - 20.0 * spandrel(4.0)
}

/// The round 2 after the two rounds 4: at most `r²` along its edge and `r³`.
fn cube_bc4_then_a2_lo() -> f64 {
    cube_bc4_v() - 4.0 * 20.0 - 8.0
}

/// At least its spandrel over `x ∈ [0, 10]`, clear of the corner the rounds 4 leave at 16.
fn cube_bc4_then_a2_hi() -> f64 {
    cube_bc4_v() - 10.0 * spandrel(2.0)
}

/// The wall `20 × 10 × 20` (x, y, z), its back top edge (y = 10) rounded r 4.5.
fn wall_back() -> Result<Brep, String> {
    let w = block_at([0.0; 3], [20.0, 10.0, 20.0])?;
    let b = blended(&w, &[[10.0, 10.0, 20.0]], Kind::Round, 4.5, &opts())?;
    checked_as(
        b,
        4000.0 - 20.0 * spandrel(4.5),
        "the wall rounded at the back",
    )
}

/// The wall, its front top edge (y = 0) rounded r 6.
fn wall_front() -> Result<Brep, String> {
    let w = block_at([0.0; 3], [20.0, 10.0, 20.0])?;
    let b = blended(&w, &[[10.0, 0.0, 20.0]], Kind::Round, 6.0, &opts())?;
    checked_as(
        b,
        4000.0 - 20.0 * spandrel(6.0),
        "the wall rounded at the front",
    )
}

/// After the back round 4.5 the top face is `10 − 4.5 = 5.5` wide and meets that round
/// tangentially. A front round `r` touches the top at y = r; past 5.5 it must roll onto the
/// back round, touching it from inside where the line from its axis through the back axis
/// leaves it. The back axis is at y = 5.5, the front one at y = r, so for `r > 5.5` that
/// point lies past the back round's top (on its circle's far quarter), off the face: nothing
/// larger than 5.5 fits.
fn five_and_a_half() -> f64 {
    5.5
}

fn under_five_and_a_half() -> f64 {
    under(5.5)
}

/// The front round 6 first, then the back round 4.5, which must roll onto it (the top face
/// is 4 wide). In section (y, z) the front arc has centre (6, 14). The back arc's centre is at
/// y = 5.5 and `6 − 4.5 = 1.5` from the front centre (tangent inside it): z = 14 + √2. The
/// arcs meet at y = 6 − 4·0.5 = 4, at 109.47° on both circles, which lies on the front round
/// (90° to 180°) and on the back arc's upper half. The section's top is the front circle's
/// upper half over y ∈ [0, 4] and the back one's over y ∈ [4, 10]:
/// `A = 4·14 + ∫₋₆⁻² √(36 − u²) du + 6 (14 + √2) + ∫₋₁.₅^4.5 √(20.25 − u²) du`, and the
/// volume is `20 A` (both ends square).
fn wall_front_then_back() -> f64 {
    let zb = 14.0 + SQRT_2;
    20.0 * (56.0 + seg(6.0, -6.0, -2.0) + 6.0 * zb + seg(4.5, -1.5, 4.5))
}

// ---- #21345: two slope rounds meeting at a ridge, with and without a hair-thin top strip -----

/// The roof prism, 10 deep in y: the profile (−20, 0) (20, 0) (20, 5), 45° slopes up to a
/// top strip `w` wide at z = 25 − w/2, (−20, 5). `w = 0` is the plain ridge.
fn roof(w: f64) -> Result<Brep, String> {
    let top = 25.0 - w / 2.0;
    let pts: Vec<[f64; 2]> = if w == 0.0 {
        vec![
            [-20.0, 0.0],
            [20.0, 0.0],
            [20.0, 5.0],
            [0.0, 25.0],
            [-20.0, 5.0],
        ]
    } else {
        vec![
            [-20.0, 0.0],
            [20.0, 0.0],
            [20.0, 5.0],
            [w / 2.0, top],
            [-w / 2.0, top],
            [-20.0, 5.0],
        ]
    };
    checked_as(prism_xz(&pts, 10.0)?, roof_v(w), "the roof")
}

/// `10 (40·5 + (40 + w)/2 · (20 − w/2))`.
fn roof_v(w: f64) -> f64 {
    10.0 * (200.0 + (40.0 + w) / 2.0 * (20.0 - w / 2.0))
}

fn ridge() -> Result<Brep, String> {
    roof(0.0)
}

/// The strip of the report's scale: 0.02 wide.
const STRIP: f64 = 0.02;

fn strip() -> Result<Brep, String> {
    roof(STRIP)
}

/// The four slope edges on the front and back faces.
const RIDGE_SLOPES: &[[f64; 3]] = &[
    [-10.0, 0.0, 15.0],
    [10.0, 0.0, 15.0],
    [-10.0, 10.0, 15.0],
    [10.0, 10.0, 15.0],
];

/// The same with the strip 0.02 wide: the slopes' middles move by `w/4`.
const STRIP_SLOPES: &[[f64; 3]] = &[
    [-10.005, 0.0, 14.995],
    [10.005, 0.0, 14.995],
    [-10.005, 10.0, 14.995],
    [10.005, 10.0, 14.995],
];

/// Each slope round r 2 on the plain ridge, mitred at the apex: the spandrel prism between
/// the side face x = ∓20 and the mitre plane x = 0. Its centroid line is `(−20, 0, 5) +
/// t (1, 0, 1)/√2 + c (1, 0, −1)/√2 + c (0, 1, 0)`, with x = −20 + (t + c)/√2: from t = −c to
/// t = 20√2 − c, `20√2` long (Cavalieri: a prism cut by two planes holds its section times
/// its centroid line). Four rounds: `6000 − 4 A(2) 20√2`.
fn ridge_mitred() -> f64 {
    6000.0 - 4.0 * spandrel(2.0) * 20.0 * SQRT_2
}

/// Any turn at the apex: at most `r²` along each slope edge, two radii past its ends.
fn ridge_lo() -> f64 {
    let l = 20.0 * SQRT_2;
    6000.0 - 4.0 * 4.0 * (l + 4.0)
}

/// At least the spandrel over each slope edge less two radii at each end.
fn ridge_hi() -> f64 {
    let l = 20.0 * SQRT_2;
    6000.0 - 4.0 * spandrel(2.0) * (l - 8.0)
}

/// The strip's bounds as the ridge's, on the strip's slope edges `(20 − w/2) √2` long.
fn strip_lo() -> f64 {
    let l = (20.0 - STRIP / 2.0) * SQRT_2;
    roof_v(STRIP) - 4.0 * 4.0 * (l + 4.0)
}

fn strip_hi() -> f64 {
    let l = (20.0 - STRIP / 2.0) * SQRT_2;
    roof_v(STRIP) - 4.0 * spandrel(2.0) * (l - 8.0)
}

// ---- #23551: all twelve edges of a plate, up to the exact full round --------------------------

/// The plate `40 × 30 × 6`.
fn plate_6() -> Result<Brep, String> {
    checked_as(block_at([0.0; 3], [40.0, 30.0, 6.0])?, 7200.0, "the plate")
}

const PLATE_TWELVE: &[[f64; 3]] = &[
    [20.0, 0.0, 0.0],
    [20.0, 30.0, 0.0],
    [0.0, 15.0, 0.0],
    [40.0, 15.0, 0.0],
    [20.0, 0.0, 6.0],
    [20.0, 30.0, 6.0],
    [0.0, 15.0, 6.0],
    [40.0, 15.0, 6.0],
    [0.0, 0.0, 3.0],
    [40.0, 0.0, 3.0],
    [40.0, 30.0, 3.0],
    [0.0, 30.0, 3.0],
];

/// The box `a × b × c` with all twelve edges rounded `r ≤ c/2`, balls at the corners: the
/// inner box `a' b' c'` (each side less `2r`) swelled by `r` (Steiner): `a'b'c' + 2r (a'b' +
/// b'c' + c'a') + π r² (a' + b' + c') + 4π r³/3`. At `r = c/2` it is `4896 + 558π` for the
/// plate.
fn rounded_box(a: f64, b: f64, c: f64, r: f64) -> f64 {
    let (a, b, c) = (a - 2.0 * r, b - 2.0 * r, c - 2.0 * r);
    a * b * c
        + 2.0 * r * (a * b + b * c + c * a)
        + PI * r * r * (a + b + c)
        + 4.0 * PI * r * r * r / 3.0
}

fn plate_6_round_2_5() -> f64 {
    rounded_box(40.0, 30.0, 6.0, 2.5)
}

fn plate_6_round_3() -> f64 {
    rounded_box(40.0, 30.0, 6.0, 3.0)
}

// ---- #24374: a concave round wider than the strip beside its wall ------------------------------

/// An L step: a base `[−10, 1.5] × [−5, 0] × [0, 10]` and a wall `[−10, 0] × [0, 10] × [0, 10]`,
/// so a strip 1.5 wide (y = 0, x ∈ [0, 1.5]) lies in front of the wall's face x = 0.
fn l_step() -> Result<Brep, String> {
    let b = combine(
        &block_at([-10.0, -5.0, 0.0], [11.5, 5.0, 10.0])?,
        &block_at([-10.0, 0.0, 0.0], [10.0, 10.0, 10.0])?,
        BooleanOp::Union,
    )?;
    checked_as(b, 1575.0, "the L step")
}

/// The round r 3 at the wall's foot rolls over the strip's sharp rim (1.5, 0). In section its
/// centre is (3, k), `k² = 9 − 1.5²`; the fill under its lower arc is
/// `∫₀^1.5 (k − √(9 − (x − 3)²)) dx = 1.5 k − ∫₋₃⁻¹.⁵ √(9 − u²) du`, 10 high.
fn step_rolled() -> f64 {
    let k = (9.0f64 - 2.25).sqrt();
    1575.0 + 10.0 * (1.5 * k - seg(3.0, -3.0, -1.5))
}

/// The round r 1 stays on the strip: the spandrel, 10 high.
fn step_on_strip() -> f64 {
    1575.0 + 10.0 * spandrel(1.0)
}

// ---- #24512: a round ending where a taller cylinder's wall rises -------------------------------

/// A ring stand-in: the cylinder of radius 10, 19 high, joined with the frame block
/// `[0, 30] × [−10, 10] × [0, 15]`, whose sides y = ±10 run on tangentially into the
/// cylinder's wall: `1900π + 9000 − 750π`. The top face z = 15 narrows to a point at (0, ±10).
fn frame_and_ring() -> Result<Brep, String> {
    let b = combine(
        &cylinder_at([0.0; 3], 10.0, 19.0)?,
        &block_at([0.0, -10.0, 0.0], [30.0, 20.0, 15.0])?,
        BooleanOp::Union,
    )?;
    checked_as(b, frame_and_ring_v(), "the frame and ring")
}

fn frame_and_ring_v() -> f64 {
    9000.0 + 1150.0 * PI
}

/// At most the square prism `r²` along the whole edge, 30 long (plan 3.9's rule: where the
/// ball meets the cylinder's wall its end is not a closed form).
fn frame_and_ring_lo() -> f64 {
    frame_and_ring_v() - 30.0
}

/// At least the spandrel where the cylinder is out of reach: x > √(100 − 9²) = √19.
fn frame_and_ring_hi() -> f64 {
    frame_and_ring_v() - (30.0 - 19f64.sqrt()) * spandrel(1.0)
}

// ---- core#3298: a rib's foot on a thin plate -----------------------------------------------

/// A plate `30 × 30 × 0.4` with a rib `[14, 16] × [0, 30]`, 3.4 high, across it.
fn ribbed_plate() -> Result<Brep, String> {
    let b = combine(
        &block_at([0.0; 3], [30.0, 30.0, 0.4])?,
        &block_at([14.0, 0.0, 0.4], [2.0, 30.0, 3.4])?,
        BooleanOp::Union,
    )?;
    checked_as(b, 564.0, "the ribbed plate")
}

/// A concave round at the rib's foot adds the spandrel along it; its ends meet the plate's
/// square front and back and stop flush. The plate's thickness does not enter.
fn rib_foot(r: f64) -> f64 {
    564.0 + 30.0 * spandrel(r)
}

fn rib_foot_2() -> f64 {
    rib_foot(2.0)
}

fn rib_foot_0_3() -> f64 {
    rib_foot(0.3)
}

// ---- core#3306: the feet of a cross bore's bosses ---------------------------------------------

/// The cube `[−12, 12]³`, a boss of radius 7.5 along x through it from −16 to 16, bored
/// radius 5 through: `13824 + 450π − 800π`.
fn cross_bored() -> Result<Brep, String> {
    let b = combine(
        &block_at([-12.0; 3], [24.0; 3])?,
        &cylinder_x([-16.0, 0.0, 0.0], 7.5, 32.0)?,
        BooleanOp::Union,
    )?;
    let b = combine(
        &b,
        &cylinder_x([-17.0, 0.0, 0.0], 5.0, 34.0)?,
        BooleanOp::Subtract,
    )?;
    checked_as(b, 13824.0 - 350.0 * PI, "the cross-bored cube")
}

/// A round r 2 at both bosses' feet: two concave rims of radius 7.5 ([`ring_round`]).
fn cross_bored_feet() -> f64 {
    13824.0 - 350.0 * PI + 2.0 * ring_round(7.5, 2.0, false, 2.0 * PI)
}

/// Points on the feet, at 45° round the boss.
const BOSS_FEET: &[[f64; 3]] = &[
    [12.0, 5.303_300_858_899_106, 5.303_300_858_899_106],
    [-12.0, 5.303_300_858_899_106, 5.303_300_858_899_106],
];

// ---- core#3426: chamfers on side holes through a tube ------------------------------------------

/// A tube, radii 20 and 15, 40 high, with two holes of radius 3 along x at z = 10 and 30
/// through its +x wall.
fn tube_with_holes() -> Result<Brep, String> {
    let t = combine(
        &cylinder_at([0.0; 3], 20.0, 40.0)?,
        &cylinder_at([0.0, 0.0, -1.0], 15.0, 42.0)?,
        BooleanOp::Subtract,
    )?;
    let t = combine(
        &t,
        &cylinder_x([0.0, 0.0, 10.0], 3.0, 30.0)?,
        BooleanOp::Subtract,
    )?;
    let t = combine(
        &t,
        &cylinder_x([0.0, 0.0, 30.0], 3.0, 30.0)?,
        BooleanOp::Subtract,
    )?;
    checked_as(t, tube_with_holes_v(), "the tube with holes")
}

/// One hole's bite of the wall: over its disc y² + z² ≤ 9 the wall runs from √(225 − y²) to
/// √(400 − y²) in x: `∫₋₃³ 2√(9 − y²) (√(400 − y²) − √(225 − y²)) dy`, with y = 3 sin s.
fn hole_bite() -> f64 {
    integral(
        |s| {
            let (y, c) = (3.0 * fmath::sin(s), 3.0 * fmath::cos(s));
            2.0 * c * ((400.0 - y * y).sqrt() - (225.0 - y * y).sqrt()) * c
        },
        -FRAC_PI_2,
        FRAC_PI_2,
    )
}

fn tube_with_holes_v() -> f64 {
    175.0 * PI * 40.0 - 2.0 * hole_bite()
}

/// The length of a hole's outer rim: `(√(400 − 9 cos² t), 3 cos t, 3 sin t)` round the hole.
fn rim_length() -> f64 {
    integral(
        |t| {
            let (s, c) = (fmath::sin(t), fmath::cos(t));
            let dx = 9.0 * c * s / (400.0 - 9.0 * c * c).sqrt();
            (dx * dx + 9.0).sqrt()
        },
        0.0,
        2.0 * PI,
    )
}

/// An equal chamfer 1 on both outer rims: at most `d²` along each.
fn tube_chamfer_lo() -> f64 {
    tube_with_holes_v() - 2.0 * rim_length()
}

/// At least a quarter of `d²` along each (the faces meet at 81° and more; the rim curves with
/// radius 3, which shortens the triangle's centroid path by at most a ninth).
fn tube_chamfer_hi() -> f64 {
    tube_with_holes_v() - 2.0 * rim_length() / 4.0
}

/// Points on the two outer rims, a sixth of a turn up from the hole's +y point.
const TUBE_RIMS: &[[f64; 3]] = &[
    [19.943_670_675_179_13, 1.5, 12.598_076_211_353_316],
    [19.943_670_675_179_13, 1.5, 32.598_076_211_353_316],
];

// ---- the table -----------------------------------------------------------------------------

/// The stand-ins of part 2.
pub(crate) const PART_2: &[CaseN] = &[
    row(
        "14846-five-edges-of-a-thin-plate-name-a-size-that-builds",
        plate_4,
        &[(PLATE_FIVE, Kind::Round, 3.0)],
        opts,
        Expect::Refused {
            at_least: under_two,
            at_most: two,
        },
    ),
    row(
        "15072-chamfer-along-a-run-over-a-concave-round",
        l_rounded,
        &[(&[[0.0, 9.5, 4.0]], Kind::Chamfer, 1.0)],
        opts,
        volume(l_chamfered, 12),
    ),
    row(
        "15388-round-in-the-groove-of-boxes-joined-across-a-round",
        boxes_over_a_round,
        &[(&[[19.0, 2.0, 10.0]], Kind::Round, 1.0)],
        opts,
        bounds(boxes_over_a_round_v, boxes_over_a_round_hi),
    ),
    row(
        "16782-slot-rim-round-over-a-foot-round",
        slot_over_foot,
        &[(&[[18.0, 8.0, 5.0]], Kind::Round, 2.0)],
        opts,
        volume(slot_rim_round, 19),
    ),
    row(
        "20515-plate-end-rounded-4-mitred",
        plate_end,
        &[(END_FACE, Kind::Round, 4.0)],
        mitre,
        volume(plate_end_4, 10),
    ),
    // the full round: the volume is the closed form; whether the top and bottom halves of the
    // half-cylinder stay two faces is representation, so it is held as tight bounds
    row(
        "20515-plate-end-full-round-mitred",
        plate_end,
        &[(END_FACE, Kind::Round, 5.0)],
        mitre,
        bounds(plate_end_5, plate_end_5),
    ),
    row(
        "20515-plate-end-full-round",
        plate_end,
        &[(END_FACE, Kind::Round, 5.0)],
        opts,
        bounds(plate_end_5_lo, plate_end_5_hi),
    ),
    row(
        "20515-cube-round-2-then-4-at-its-corner",
        cube_a2,
        &[(&[[20.0, 10.0, 20.0], [20.0, 0.0, 10.0]], Kind::Round, 4.0)],
        opts,
        bounds(cube_a2_then_bc4_lo, cube_a2_then_bc4_hi),
    ),
    row(
        "20515-cube-round-4-then-2-at-its-corner",
        cube_bc4,
        &[(&[[8.0, 0.0, 20.0]], Kind::Round, 2.0)],
        opts,
        bounds(cube_bc4_then_a2_lo, cube_bc4_then_a2_hi),
    ),
    row(
        "20515-wall-back-4.5-then-front-6",
        wall_back,
        &[(&[[10.0, 0.0, 20.0]], Kind::Round, 6.0)],
        opts,
        Expect::Refused {
            at_least: under_five_and_a_half,
            at_most: five_and_a_half,
        },
    ),
    row(
        "20515-wall-front-6-then-back-4.5",
        wall_front,
        &[(&[[10.0, 10.0, 20.0]], Kind::Round, 4.5)],
        opts,
        volume(wall_front_then_back, 7),
    ),
    row(
        "21345-slope-rounds-meet-at-a-ridge-mitred",
        ridge,
        &[(RIDGE_SLOPES, Kind::Round, 2.0)],
        mitre,
        volume(ridge_mitred, 11),
    ),
    row(
        "21345-slope-rounds-meet-at-a-ridge",
        ridge,
        &[(RIDGE_SLOPES, Kind::Round, 2.0)],
        opts,
        bounds(ridge_lo, ridge_hi),
    ),
    row(
        "21345-slope-rounds-take-up-a-hair-thin-strip",
        strip,
        &[(STRIP_SLOPES, Kind::Round, 2.0)],
        opts,
        bounds(strip_lo, strip_hi),
    ),
    row(
        "23551-plate-twelve-edges-round-2.5",
        plate_6,
        &[(PLATE_TWELVE, Kind::Round, 2.5)],
        opts,
        volume(plate_6_round_2_5, 26),
    ),
    // the exact full round: as 20515's, the volume held, the face count left to the
    // representation
    row(
        "23551-plate-twelve-edges-full-round",
        plate_6,
        &[(PLATE_TWELVE, Kind::Round, 3.0)],
        opts,
        bounds(plate_6_round_3, plate_6_round_3),
    ),
    row(
        "24374-foot-round-rolls-over-a-strip-rim",
        l_step,
        &[(&[[0.0, 0.0, 5.0]], Kind::Round, 3.0)],
        opts,
        volume(step_rolled, 8),
    ),
    row(
        "24374-foot-round-on-the-strip",
        l_step,
        &[(&[[0.0, 0.0, 5.0]], Kind::Round, 1.0)],
        opts,
        volume(step_on_strip, 9),
    ),
    row(
        "24512-round-ends-where-a-taller-cylinder-rises",
        frame_and_ring,
        &[(&[[15.0, 10.0, 15.0]], Kind::Round, 1.0)],
        opts,
        bounds(frame_and_ring_lo, frame_and_ring_hi),
    ),
    row(
        "core3298-rib-foot-round-2-on-a-thin-plate",
        ribbed_plate,
        &[(&[[14.0, 15.0, 0.4]], Kind::Round, 2.0)],
        opts,
        volume(rib_foot_2, 11),
    ),
    row(
        "core3298-rib-foot-round-0.3-on-a-thin-plate",
        ribbed_plate,
        &[(&[[14.0, 15.0, 0.4]], Kind::Round, 0.3)],
        opts,
        volume(rib_foot_0_3, 11),
    ),
    row(
        "core3306-boss-feet-of-a-cross-bore",
        cross_bored,
        &[(BOSS_FEET, Kind::Round, 2.0)],
        opts,
        volume(cross_bored_feet, 13),
    ),
    row(
        "core3426-chamfer-on-side-holes-of-a-tube",
        tube_with_holes,
        &[(TUBE_RIMS, Kind::Chamfer, 1.0)],
        opts,
        bounds(tube_chamfer_lo, tube_chamfer_hi),
    ),
];

/// Both parts' stand-ins, for the report and the named-size sweep.
pub(crate) fn cases() -> Vec<CaseN> {
    PART_1
        .iter()
        .map(|s| s.case)
        .chain(PART_2.iter().copied())
        .collect()
}

/// Each part's rows judged into one tally against its own `KNOWN`, as its tests judge them:
/// what the suite's report (`suite_report`) reads.
pub(crate) fn tallies() -> Vec<(&'static str, Tally)> {
    let one: Vec<CaseN> = PART_1.iter().map(|s| s.case).collect();
    let mut part_1 = Tally::new(KNOWN_PART_1);
    table_n(&one, |_| true, &mut part_1);
    let mut part_2 = Tally::new(KNOWN_2);
    table_n(PART_2, |_| true, &mut part_2);
    vec![
        ("reported fit size, part 1", part_1),
        ("reported fit size, part 2", part_2),
    ]
}

/// Part 2's stand-ins that do not meet their expectation at the scx commit in the module doc.
const KNOWN_2: &[Known] = &[
    Known {
        case: "15388-round-in-the-groove-of-boxes-joined-across-a-round",
        cause: "unsupported: blend_unrolled (BL16): the overflow is not built: the chain is concave (the round rolls over the joined block's sharp rim at y = 0)",
        row: "I/15388-round-in-the-groove-of-boxes-joined-across-a-round",
    },
    Known {
        case: "20515-plate-end-full-round*",
        cause: "defect: blend_corner_solve: the corner at the vertex does not close: a rail of the edge does not cross the corner (the end face consumed at r = half the thickness)",
        row: "I/20515-plate-end-full-round",
    },
    Known {
        case: "20515-cube-round-4-then-2-at-its-corner",
        cause: "unsupported: plan_trace: along the edge the stations' planes fold at t = 0: the ball's centre runs back along its path (the round 2 starts at the mitre of the two rounds 4)",
        row: "I/20515-cube-round-4-then-2-at-its-corner",
    },
    Known {
        case: "20515-wall-back-4.5-then-front-6",
        cause: "refused, no size: blend_unrolled (BL16): the overflow is not built: the ball is larger than the cylinder face it rolls over onto (the fit is 5.5, the top face's width)",
        row: "I/20515-wall-back-4.5-then-front-6",
    },
    Known {
        case: "core3426-chamfer-on-side-holes-of-a-tube",
        cause: "defect: built, but the volume does not measure (scx_mass refuses the chamfered tube)",
        row: "I/core3426-chamfer-on-side-holes-of-a-tube",
    },
];

fn run_part_2(pick: impl Fn(&CaseN) -> bool, name: &str) {
    let mut tally = Tally::new(KNOWN_2);
    table_n(PART_2, pick, &mut tally);
    let report = tally.report(name);
    println!("{report}");
    assert!(tally.clean(), "{report}");
}

/// Part 2 runs in five tests, split by issue, so none in tier 1 runs long (docs/02 §8.2).
/// Every case falls in exactly one of them. core#3426's case alone takes about five minutes
/// before its known defect shows, so it is a wide sweep.
const PART_2_SPLIT: [&[&str]; 5] = [
    &["14846-", "15072-", "15388-", "16782-"],
    &["20515-"],
    &["21345-", "23551-", "24374-", "24512-"],
    &["core3298-", "core3306-"],
    &["core3426-"],
];

fn in_split(c: &CaseN, i: usize) -> bool {
    PART_2_SPLIT[i].iter().any(|p| c.id.starts_with(p))
}

#[test]
fn fit_size_reports_part_2_from_14846_to_16782() {
    run_part_2(
        |c| in_split(c, 0),
        "reported fit size, part 2, #14846 to #16782",
    );
}

#[test]
fn fit_size_reports_part_2_20515() {
    run_part_2(|c| in_split(c, 1), "reported fit size, part 2, #20515");
}

#[test]
fn fit_size_reports_part_2_from_21345_to_24512() {
    run_part_2(
        |c| in_split(c, 2),
        "reported fit size, part 2, #21345 to #24512",
    );
}

#[test]
fn fit_size_reports_part_2_core() {
    run_part_2(
        |c| in_split(c, 3),
        "reported fit size, part 2, core#3298 and core#3306",
    );
}

#[test]
#[ignore = "wide sweep: CI's slow tier"]
fn wide_fit_size_reports_part_2_core3426() {
    run_part_2(|c| in_split(c, 4), "reported fit size, part 2, core#3426");
}

#[test]
fn every_part_2_case_is_in_exactly_one_test() {
    for c in PART_2 {
        let n = (0..PART_2_SPLIT.len()).filter(|&i| in_split(c, i)).count();
        assert_eq!(n, 1, "{} is in {n} tests", c.id);
    }
}

#[test]
fn every_part_2_known_entry_covers_a_case() {
    let all = PART_2;
    for k in KNOWN_2 {
        assert!(
            all.iter().any(|c| k.covers(c.id)),
            "known {} covers no case of part 2",
            k.case
        );
    }
}

#[test]
fn the_part_2_closed_forms_agree_with_a_second_derivation() {
    let close = |a: f64, b: f64, tol: f64| {
        assert!((a - b).abs() <= tol * b.abs().max(1.0), "{a} != {b}");
    };
    // Steiner against the ball-corner form: `abc − 4 A(r) Σ(Lᵢ − 2r) − 8 ball_corner(r)`
    for r in [1.0, 2.5, 3.0] {
        let edges = 4.0 * (40.0 + 30.0 + 6.0 - 6.0 * r);
        close(
            rounded_box(40.0, 30.0, 6.0, r),
            7200.0 - spandrel(r) * edges - 8.0 * ball_corner(r),
            1e-12,
        );
    }
    close(plate_6_round_3(), 4896.0 + 558.0 * PI, 1e-12);
    // the segment integral by quadrature
    for (r, a, b) in [
        (5.0, 0.0, 4.0),
        (6.0, -6.0, -2.0),
        (4.5, -1.5, 4.5),
        (3.0, -3.0, -1.5),
    ] {
        let by_q = integral(
            |s| {
                let c = r * fmath::cos(s);
                c * c
            },
            fmath::asin(a / r),
            fmath::asin(b / r),
        );
        close(seg(r, a, b), by_q, 1e-12);
    }
    // the wall's section by quadrature of its top, y = 6 − 6 cos s and y = 5.5 + 4.5 sin s
    let zb = 14.0 + SQRT_2;
    let front = integral(
        |s| (14.0 + 6.0 * fmath::sin(s)) * 6.0 * fmath::sin(s),
        0.0,
        fmath::acos(2.0 / 6.0),
    );
    let back = integral(
        |s| (zb + 4.5 * fmath::cos(s)) * 4.5 * fmath::cos(s),
        fmath::asin(-1.5 / 4.5),
        FRAC_PI_2,
    );
    close(wall_front_then_back(), 20.0 * (front + back), 1e-12);
    // the plate's end at r = 5 by its corner cells: the middle 30 takes two spandrels, each
    // corner cell 5 × 5 × 10 keeps the quarter of the Steinmetz solid of radius 5 (4 r³/3)
    close(
        plate_end_5(),
        8000.0 - 30.0 * 2.0 * spandrel(5.0) - 2.0 * (250.0 - 4.0 * 125.0 / 3.0),
        1e-12,
    );
    // the strip's rolled fill against its own section, 1.5 k − (1.5π − 0.75 k)
    let k = (6.75f64).sqrt();
    close(step_rolled(), 1575.0 + 10.0 * (2.25 * k - 1.5 * PI), 1e-12);
    // a chamfer's ring as a ring of a round's form with the triangle: Pappus twice
    close(
        ring_chamfer(3.0, 1.0, false, FRAC_PI_2),
        FRAC_PI_2 * (3.0 + 1.0 / 3.0) * 0.5,
        1e-12,
    );
}
