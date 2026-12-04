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
//! `A(r) = r² (1 − π/4)`; `ring_round` and `ring_chamfer` are `suite::truth`'s (Pappus).
//!
//! **Measured at** scx `59563c0e47a609df98ed7aafd9ad393138411985` (main, 2026-12-04).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::BlendOptions;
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
use crate::suite::run::{Kind, doc, mm, vol};
use crate::suite::truth::{ring_chamfer, ring_round, spandrel};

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
        cause: "unsupported: plan_trace: along the edge, the station at t = pi is not proved (no Newton root); the G2 section's rail on the top meets the axis",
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
