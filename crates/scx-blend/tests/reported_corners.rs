// Written for solidcorex. Apache-2.0.
//! Family I, group F1 (plan 3.9): corners and vertices. Each row is a stand-in, the smallest
//! synthetic body that shows the geometry a public SolidCraft issue's text describes: a round
//! along a rim arc that ends at a notch and the notch's top loop, a run that turns from convex
//! to concave at a vertex where another face starts (a single pick the tangent chain carries
//! on), a chamfer where a rib's top meets a ring's wall, a tongue's foot that runs on past the
//! board as a convex edge, a concave arc foot and a convex upright meeting at one vertex, two
//! setback corners on one short edge, a rim chamfered to a point and every edge of a convex
//! polyhedron chamfered, a tangent chain over a corner cylinder split along its axis, and
//! every edge of a holed plate chamfered with a mixed corner beside it.
//!
//! Recipes: synthetic stand-ins from the public text of the issues each row names (read with
//! `gh issue view`); no reporter file, name, part or attachment coordinate is in any of them.
//! Truths are closed forms derived here or from `suite::truth`, or closed-form bounds; never
//! a kernel's output. `PART_1` is piece SX-15 (#5061 #12254 #12906 #12925 #13339 #13648
//! #13706 #15276 #15407).
//!
//! **Bounds** (plan 3.9, "anything else"): a blend changes the body only within the square
//! prism of its size along each picked edge (a convex edge loses at most `s²` of section per
//! length, a concave one gains at most that), except near a vertex where it ends or meets
//! another blend; there the change is allowed the cube `(2s)³` more. So
//! `lo = V₀ − s² Σ L_convex − n (2s)³` and `hi = V₀ + s² Σ L_concave + n (2s)³`, `n` the
//! vertices where a picked run ends off a square end face or meets another, and the
//! prism along an arc is its square section swept by Pappus (`turn · (R ∓ s/2) · s²`), or taken
//! on its far side (`turn · (R + s) · s²`) where that is simpler.
//!
//! `KNOWN` measured at scx `59563c0e47a609df98ed7aafd9ad393138411985` (the suite's base on
//! the fork's `blend-suite` branch).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_6, PI};

use scx_blend::BlendOptions;
use scx_boolean::BooleanOp;
use scx_brep::Brep;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_testkit::bodies::made::{self, Region, Segment, Span};
use scx_testkit::relations::Known;

use crate::suite::alter::Alter;
use crate::suite::bodies::{block_at, combine, cylinder_at, prism_in};
use crate::suite::judge::{CaseN, Expect, Tally, table_n};
use crate::suite::run::{Kind, doc, vol, with_cx};
use crate::suite::truth::{
    ball_corner, chamfer_mitre3, convex_volume, ring_chamfer, ring_round, spandrel, straight_round,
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

// ---- helpers --------------------------------------------------------------------------------

/// `body` if its volume is `want` to `1e-10` relative (the measure's own accuracy is `1e-12`;
/// leave it room on the curved bodies).
fn checked(body: Brep, want: f64, name: &str) -> Result<Brep, String> {
    let v = vol(&body)?;
    if (v - want).abs() > 1e-10 * want {
        return Err(format!("{name} measures {v}, not {want}"));
    }
    Ok(body)
}

fn opts() -> BlendOptions {
    BlendOptions::default()
}

fn pt(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn e(x: impl core::fmt::Debug) -> String {
    format!("{x:?}")
}

/// The plane region bounded by `segs` extruded along world z from 0 to `h`.
fn extruded(segs: Vec<Segment>, h: f64) -> Result<Brep, String> {
    let doc = doc();
    let region = Region::new(segs, vec![], doc.resolution()).map_err(e)?;
    made::extrude(
        &region,
        &Frame::WORLD,
        Span::new(Length::from_mm(0.0), Length::from_mm(h)),
        &doc,
    )
    .map(|m| m.body)
    .map_err(e)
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

/// Every edge of the octahedron chamfered 1, mitred: `truth::convex_volume` of its planes.
fn octa13706_chamfer() -> f64 {
    convex_volume(&octa_planes(1.0), [[-11.0; 3], [11.0; 3]])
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
        Segment::line(pt(5.0, 0.0), pt(35.0, 0.0)),
        Segment::arc(pt(35.0, 5.0), pt(35.0, 0.0), pt(40.0, 5.0), Sense::Forward),
        Segment::line(pt(40.0, 5.0), pt(40.0, 25.0)),
        Segment::arc(
            pt(35.0, 25.0),
            pt(40.0, 25.0),
            pt(35.0, 30.0),
            Sense::Forward,
        ),
        Segment::line(pt(35.0, 30.0), pt(5.0, 30.0)),
        Segment::arc(pt(5.0, 25.0), pt(5.0, 30.0), pt(0.0, 25.0), Sense::Forward),
        Segment::line(pt(0.0, 25.0), pt(0.0, 5.0)),
        Segment::arc(pt(5.0, 5.0), pt(0.0, 5.0), pt(5.0, 0.0), Sense::Forward),
    ];
    let b = extruded(segs, 10.0)?;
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

const fn volume(mm3: fn() -> f64, faces: usize) -> Expect {
    Expect::Volume { mm3, faces }
}

const fn bounds(lo: fn() -> f64, hi: fn() -> f64) -> Expect {
    Expect::Bounds { lo, hi }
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
        what: "every edge of an octahedron chamfered 1, four chamfers mitred at each vertex",
        case: row(
            "13706-chamfer-every-edge-of-an-octahedron",
            octa13706,
            &[(OCTA_EDGES, Kind::Chamfer, 1.0)],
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

/// Every case of the file's tables (SX-05's sweep and SX-27's report read it).
pub(crate) fn cases() -> Vec<CaseN> {
    PART_1.iter().map(|s| s.case).collect()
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
        cause: "wrong: volume off by 0 (the truth to 1e-9, and the unsplit round's); 19 faces once healed, not 18: the round over the split corner cylinder is two torus faces of major radii 3.9999999999999982 and 4.000000000000002, not one surface by ==, so the heal keeps both",
        row: "I/15276-round-a-top-loop-past-a-split-corner-cylinder",
    },
    Known {
        case: "15407-round-a-mixed-corner-at-a-block-s-foot",
        cause: "unsupported: blend_via_setback (BL14g): the vertex has more edges than the closed form takes, a hole the fill does not take yet",
        row: "I/15407-round-a-mixed-corner-at-a-block-s-foot",
    },
];

// ---- the tests ------------------------------------------------------------------------------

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

#[test]
fn the_corner_closed_forms_agree_with_a_second_derivation() {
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
fn every_part_1_row_names_its_issue_and_every_known_entry_covers_a_case() {
    let mut seen = std::collections::BTreeSet::new();
    assert_eq!(cases().len(), PART_1.len());
    for s in PART_1 {
        assert!(
            seen.insert(s.case.id),
            "{} is in the table twice",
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
    let unused: Vec<&str> = KNOWN
        .iter()
        .filter(|k| !PART_1.iter().any(|s| k.covers(s.case.id)))
        .map(|k| k.case)
        .collect();
    assert!(
        unused.is_empty(),
        "known entries that cover no case: {unused:?}"
    );
}
