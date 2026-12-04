// Written for solidcorex. Apache-2.0.
//! Family I, group F13 (plan 3.9, piece SX-21): blends reported as slow. Each row is a
//! stand-in, the smallest synthetic body that shows the geometry a public SolidCraft issue's
//! text describes: the rib roots of a grille, filleted all together (#2811, at 2, 4 and 8
//! ribs); a tube passing through a block, the two junction circles rounded (#8990); the top
//! rim and the foot of a stadium boss on a plate (#11995); the eight rims of a plate's four
//! holes and the four corner uprights of a plate with 24 holes (#13480); the top rim of a
//! rounded box, built as an extrusion and as a box with its uprights rounded (#13782); and a
//! cylinder's rim rounded and chamfered, the twelve edges of a block, and the rims of 25 holes
//! in a plate (#21435).
//!
//! **Gate on work, never on time.** Each row runs with `Settings::new().with_budget(B)`, where
//! `B` is the row's allowance, a closed form in the counts its recipe states:
//! `B = CALL + PER_EDGE · edges + PER_CORNER · corners` (the asked edges, and the vertices
//! where asked edges meet other than smoothly). It must build inside `B`, meet its closed-form
//! volume and healed face count, pass I1, and spend the same work twice with the same record
//! bytes. A row that runs out is `Class::Exhausted`. The allowance's three constants are its
//! scale in scx's budget units (`Report::work`; plan §8), fixed once below; they are not a
//! truth, and no expectation here is a kernel's output. Times are printed, never asserted.
//! The reports' own sizes (a grille of 16 ribs, 100 hole rims) run in `wide_*`, CI's slow
//! tier.
//!
//! Recipes: synthetic stand-ins from the public text of the issues each row names (read with
//! `gh issue view`); no reporter file, name, part or attachment coordinate is in any of them.
//! Truths are closed forms derived here or from `suite::truth`; the second derivation of each
//! is in `the_speed_closed_forms_agree_with_a_second_derivation`. Piece SX-21 (#2811 #8990
//! #9267 #11995 #13198 #13480 #13782 #16818 #18324 #21435). No row for #9267, #13198, #16818
//! and #18324: their text gives no geometry to build (#9267 and #18324 name only the attached
//! design; #13198 gives four picked edges and a radius; #16818 names a solidcore test's slot
//! case without its body). #8990's tube is swept round an arch; the stand-in's tube is
//! straight, so its junctions are circles with a closed form.
//!
//! `KNOWN` measured at scx `59563c0e47a609df98ed7aafd9ad393138411985` (the suite's base on
//! the fork's `blend-suite` branch).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, InsertError};
use scx_boolean::BooleanOp;
use scx_brep::Brep;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{self, Region, Segment, Span};
use scx_testkit::relations::Known;

use crate::suite::alter::apply;
use crate::suite::bodies::{block_at, combine, cylinder_at, prism_in};
use crate::suite::judge::{CaseN, Class, Expect, Invariant, Tally, Verdict, against_truth};
use crate::suite::run::{Kind, Outcome, asks, blend_raw, doc, mm, outcome, run, vol};
use crate::suite::truth::{integral, ring_chamfer, ring_round, spandrel};

/// One stand-in: the issue it stands in for, its group and what its body shows, the case,
/// and the counts its allowance is stated in.
pub(crate) struct Standin {
    /// `#N` (a SolidCraft issue).
    pub issue: &'static str,
    /// The issue group of plan 3.9.
    pub group: &'static str,
    /// What the body and the ask show, from the issue's text.
    pub what: &'static str,
    /// The case.
    pub case: CaseN,
    /// The edges asked, each smooth run counted whole.
    pub edges: u64,
    /// The vertices where asked edges meet other than smoothly (a ball or a mitre).
    pub corners: u64,
}

// ---- the allowance ------------------------------------------------------------------------

/// The allowance's scale, fixed once (2026-12-04, scx `59563c0e`): about eight times the
/// most scx spent an edge on these rows' plain edges, call included (134 units an edge on the
/// grille's roots; a cylinder rim 32, a block's edge with its corners 48). Not a truth; it is
/// what "linear in the edges, at a plain edge's cost" means in units.
///
/// What a call may spend before its first edge, in budget units.
const CALL: u64 = 1_000;
/// What each asked edge may spend: a straight edge or a circle between planes and coaxial
/// quadrics, with its ends.
const PER_EDGE: u64 = 1_000;
/// What each corner may spend on top of its edges.
const PER_CORNER: u64 = 1_000;

/// The allowance of `edges` asked edges meeting at `corners` corners, in budget units.
const fn allowance(edges: u64, corners: u64) -> u64 {
    CALL + PER_EDGE * edges + PER_CORNER * corners
}

// ---- bodies -------------------------------------------------------------------------------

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

/// The region with outer loop `outer` and the circular holes `holes` (centre, radius) in
/// `frame`'s x, y plane, extruded from `0` to `h`.
fn extruded(
    frame: &Frame,
    outer: Vec<Segment>,
    holes: &[([f64; 2], f64)],
    h: f64,
) -> Result<Brep, String> {
    let doc = doc();
    let holes = holes
        .iter()
        .map(|&(c, r)| vec![Segment::circle(pt(c[0], c[1]), r, Sense::Forward)])
        .collect();
    let region = Region::new(outer, holes, doc.resolution()).map_err(e)?;
    made::extrude(&region, frame, Span::new(mm(0.0), mm(h)), &doc)
        .map(|m| m.body)
        .map_err(e)
}

/// The rectangle `[0, w] × [0, d]` as four lines.
fn rectangle(w: f64, d: f64) -> Vec<Segment> {
    vec![
        Segment::line(pt(0.0, 0.0), pt(w, 0.0)),
        Segment::line(pt(w, 0.0), pt(w, d)),
        Segment::line(pt(w, d), pt(0.0, d)),
        Segment::line(pt(0.0, d), pt(0.0, 0.0)),
    ]
}

/// The frame at `(0, 0, z)` with the world's axes.
fn level(z: f64) -> Result<Frame, String> {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .ok_or_else(|| "frame".into())
}

// #2811: a grille, a plate between two walls with N ribs across, its 4N rib roots filleted.

/// The plate's thickness, the walls' width and height, the ribs' thickness, height above the
/// plate and pitch, and the plate's width (y).
const G_T: f64 = 3.0;
const G_WALL: f64 = 4.0;
const G_H: f64 = 15.0;
const G_RIB: f64 = 2.0;
const G_RIB_H: f64 = 8.0;
const G_PITCH: f64 = 6.0;
const G_W: f64 = 30.0;
/// The rib roots' radius.
const G_R: f64 = 1.5;

/// The grille's length for `n` ribs: rib `i` spans `x ∈ [4 + 6i, 6 + 6i]`, and the plate runs
/// 4 past the last.
fn grille_len(n: usize) -> f64 {
    G_PITCH * n as f64 + 4.0
}

/// The grille of `n` ribs: the channel `(y, z)` = (0,0) (30,0) (30,15) (26,15) (26,3) (4,3)
/// (4,15) (0,15) extruded along x, and `n` ribs `2 × 22 × 8` standing on its floor between
/// the walls, joined.
fn grille(n: usize) -> Result<Brep, String> {
    let l = grille_len(n);
    // (u, v) = (y, z): the frame's z is world x, its x world y
    let f = Frame::new(
        Point3::ORIGIN,
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .ok_or("frame")?;
    let (w, t, h, wall) = (G_W, G_T, G_H, G_WALL);
    let mut b = prism_in(
        &f,
        &[
            [0.0, 0.0],
            [w, 0.0],
            [w, h],
            [w - wall, h],
            [w - wall, t],
            [wall, t],
            [wall, h],
            [0.0, h],
        ],
        l,
    )?;
    for i in 0..n {
        let x = 4.0 + G_PITCH * i as f64;
        let rib = block_at([x, wall, t], [G_RIB, w - 2.0 * wall, G_RIB_H])?;
        b = combine(&b, &rib, BooleanOp::Union)?;
    }
    checked(b, grille_v0(n), "#2811's grille")
}

/// The grille's volume: the channel's section `30 · 3 + 2 · 4 · 12 = 186` along its length,
/// and the ribs `2 · 22 · 8 = 352` each.
fn grille_v0(n: usize) -> f64 {
    let section = G_W * G_T + 2.0 * G_WALL * (G_H - G_T);
    section * grille_len(n) + n as f64 * G_RIB * (G_W - 2.0 * G_WALL) * G_RIB_H
}

/// Each rib root is a concave upright `8` long between two square planes, ending on the floor
/// and on the rib's top, both square to it: a flat cap at each end, so each root adds
/// `A(r) · 8` exactly (the roots are 4 apart along the wall and 22 along the rib, far more
/// than `2r`, so no two meet).
fn grille_round(n: usize) -> f64 {
    grille_v0(n) + 4.0 * n as f64 * spandrel(G_R) * G_RIB_H
}

/// The grille's faces before and after: the bottom, the two outer sides, the two wall tops,
/// the two ends and the two wall insides, the floor in `n + 1` pieces, three faces a rib; then
/// one face a root.
const fn grille_faces(n: usize) -> usize {
    9 + (n + 1) + 3 * n + 4 * n
}

/// A point on each rib root, half way up: rib `i`'s two sides at its two walls.
const fn grille_picks<const K: usize>() -> [[f64; 3]; K] {
    let mut out = [[0.0; 3]; K];
    let mut i = 0;
    while i < K / 4 {
        let x = 4.0 + G_PITCH * i as f64;
        let z = G_T + G_RIB_H / 2.0;
        out[4 * i] = [x, G_WALL, z];
        out[4 * i + 1] = [x + G_RIB, G_WALL, z];
        out[4 * i + 2] = [x, G_W - G_WALL, z];
        out[4 * i + 3] = [x + G_RIB, G_W - G_WALL, z];
        i += 1;
    }
    out
}

const GRILLE_2: [[f64; 3]; 8] = grille_picks();
const GRILLE_4: [[f64; 3]; 16] = grille_picks();
const GRILLE_8: [[f64; 3]; 32] = grille_picks();
const GRILLE_16: [[f64; 3]; 64] = grille_picks();

fn grille2() -> Result<Brep, String> {
    grille(2)
}
fn grille4() -> Result<Brep, String> {
    grille(4)
}
fn grille8() -> Result<Brep, String> {
    grille(8)
}
fn grille16() -> Result<Brep, String> {
    grille(16)
}
fn grille2_round() -> f64 {
    grille_round(2)
}
fn grille4_round() -> f64 {
    grille_round(4)
}
fn grille8_round() -> f64 {
    grille_round(8)
}
fn grille16_round() -> f64 {
    grille_round(16)
}

// #8990: a tube meeting a block, the junction edges filleted.

/// The tube's radius and the junction round's.
const TUBE_R: f64 = 4.0;
const TUBE_ROUND: f64 = 1.5;

/// The block `[0, 30] × [0, 20] × [0, 20]` and the tube of radius 4 along y through it, its
/// axis at `x = 15, z = 10`, from `y = −10` to `y = 30`, joined.
fn tube_block() -> Result<Brep, String> {
    let f = Frame::new(
        Point3::new(15.0, -10.0, 10.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .ok_or("frame")?;
    let tube = made::cylinder(&f, mm(TUBE_R), mm(40.0), &doc())
        .map(|m| m.body)
        .map_err(e)?;
    let b = combine(
        &block_at([0.0; 3], [30.0, 20.0, 20.0])?,
        &tube,
        BooleanOp::Union,
    )?;
    checked(b, tube_v0(), "#8990's tube and block")
}

/// The block and the tube's two 10 long ends outside it.
fn tube_v0() -> f64 {
    30.0 * 20.0 * 20.0 + PI * TUBE_R * TUBE_R * 20.0
}

/// Each junction is a concave foot of the tube on a face square to it: by Pappus the spandrel
/// on the ring of radius `4 + c(r)`.
fn tube_round() -> f64 {
    tube_v0() + 2.0 * ring_round(TUBE_R, TUBE_ROUND, false, 2.0 * PI)
}

// #11995: a fillet round a structure: a stadium boss on a plate.

/// The stadium's straight length, its ends' radius, its height and its centre line `y`.
const ST_L: f64 = 12.0;
const ST_R: f64 = 4.0;
const ST_H: f64 = 6.0;
const ST_Y: f64 = 15.0;
/// The plate's thickness.
const ST_T: f64 = 2.0;

/// The plate `[0, 40] × [0, 30] × [0, 2]` and the stadium boss on it: two lines `x ∈ [14, 26]`
/// at `y = 11, 19`, two half circles of radius 4 about `(14, 15)` and `(26, 15)`, 6 high.
fn stadium() -> Result<Brep, String> {
    let (a, b) = (14.0, 14.0 + ST_L);
    let (lo, hi) = (ST_Y - ST_R, ST_Y + ST_R);
    let segs = vec![
        Segment::line(pt(a, lo), pt(b, lo)),
        Segment::arc(pt(b, ST_Y), pt(b, lo), pt(b, hi), Sense::Forward),
        Segment::line(pt(b, hi), pt(a, hi)),
        Segment::arc(pt(a, ST_Y), pt(a, hi), pt(a, lo), Sense::Forward),
    ];
    let boss = extruded(&level(ST_T)?, segs, &[], ST_H)?;
    let body = combine(
        &block_at([0.0; 3], [40.0, 30.0, ST_T])?,
        &boss,
        BooleanOp::Union,
    )?;
    checked(body, stadium_v0(), "#11995's stadium boss")
}

fn stadium_v0() -> f64 {
    40.0 * 30.0 * ST_T + (ST_L * 2.0 * ST_R + PI * ST_R * ST_R) * ST_H
}

/// The top rim, a closed smooth run of two lines and two half circles, rounded `r`: the
/// lines take `A(r)` along their length, the half circles together a whole convex ring of
/// radius `4 − c(r)` (their ends are planes through the axis, so each piece is exact).
fn stadium_top(r: f64) -> f64 {
    stadium_v0() - 2.0 * ST_L * spandrel(r) - ring_round(ST_R, r, true, 2.0 * PI)
}

/// The foot, rounded `r`, adds as the top takes, on a concave ring of radius `4 + c(r)`.
fn stadium_foot(r: f64) -> f64 {
    stadium_v0() + 2.0 * ST_L * spandrel(r) + ring_round(ST_R, r, false, 2.0 * PI)
}

fn stadium_top_r2() -> f64 {
    stadium_top(2.0)
}
fn stadium_foot_r1() -> f64 {
    stadium_foot(1.0)
}

// #13480: a plate 60 × 40 × 5 with holes.

const PLATE_T: f64 = 5.0;

/// The four hole centres of the reported plate.
const FOUR_HOLES: [[f64; 2]; 4] = [[15.0, 10.0], [45.0, 10.0], [15.0, 30.0], [45.0, 30.0]];
/// Their radius (diameter 5).
const FOUR_R: f64 = 2.5;

/// The plate `60 × 40 × 5` with `holes` of radius `r` through it.
fn holed_plate(w: f64, d: f64, holes: &[[f64; 2]], r: f64) -> Result<Brep, String> {
    let holes: Vec<([f64; 2], f64)> = holes.iter().map(|&c| (c, r)).collect();
    let b = extruded(&level(0.0)?, rectangle(w, d), &holes, PLATE_T)?;
    checked(
        b,
        holed_v0(w, d, holes.len(), r),
        "a plate with holes through it",
    )
}

fn holed_v0(w: f64, d: f64, holes: usize, r: f64) -> f64 {
    (w * d - holes as f64 * PI * r * r) * PLATE_T
}

/// A hole's rim rounded `r` takes the spandrel on a ring of radius `R + c(r)`: the material is
/// outside the hole, so the centroid lies `c` outside its wall (`ring_round`'s concave sense).
fn hole_rims(holes: usize, big_r: f64, r: f64) -> f64 {
    holes as f64 * ring_round(big_r, r, false, 2.0 * PI)
}

fn four_holes() -> Result<Brep, String> {
    holed_plate(60.0, 40.0, &FOUR_HOLES, FOUR_R)
}

/// The eight rims, top and bottom, rounded 1: each hole's wall is 5 high, so the two rounds
/// on it leave 3 between them.
fn four_holes_rims_r1() -> f64 {
    holed_v0(60.0, 40.0, 4, FOUR_R) - hole_rims(8, FOUR_R, 1.0)
}

/// A point on each rim, a quarter turn from its seam, top then bottom.
const FOUR_RIMS: [[f64; 3]; 8] = {
    let mut out = [[0.0; 3]; 8];
    let mut i = 0;
    while i < 4 {
        let [x, y] = FOUR_HOLES[i];
        out[i] = [x, y + FOUR_R, PLATE_T];
        out[i + 4] = [x, y + FOUR_R, 0.0];
        i += 1;
    }
    out
};

/// `K` hole centres on a grid of `cols` columns from `(x0, y0)` at `pitch`.
const fn grid<const K: usize>(cols: usize, x0: f64, y0: f64, pitch: f64) -> [[f64; 2]; K] {
    let mut out = [[0.0; 2]; K];
    let mut i = 0;
    while i < K {
        out[i] = [
            x0 + pitch * (i % cols) as f64,
            y0 + pitch * (i / cols) as f64,
        ];
        i += 1;
    }
    out
}

/// 24 holes of diameter 4 on a 6 × 4 grid from `(10, 8)` at a pitch of 8: the nearest is
/// 10 from a corner upright, far past its round's reach.
const HOLES_24: [[f64; 2]; 24] = grid(6, 10.0, 8.0, 8.0);
const HOLES_24_R: f64 = 2.0;
/// The corner uprights' radius.
const UPRIGHT_R: f64 = 3.0;

fn holes24() -> Result<Brep, String> {
    holed_plate(60.0, 40.0, &HOLES_24, HOLES_24_R)
}

/// The four corner uprights, 5 long between the square top and bottom, rounded 3.
fn holes24_uprights_r3() -> f64 {
    holed_v0(60.0, 40.0, 24, HOLES_24_R) - 4.0 * PLATE_T * spandrel(UPRIGHT_R)
}

// #13782: a rounded box 60 × 40 × 30, its uprights rounded 5, then its top rim rounded 3.

const RB: [f64; 3] = [60.0, 40.0, 30.0];
const RB_CORNER: f64 = 5.0;
const RB_RIM: f64 = 3.0;

/// The rounded box as one extrusion: the rectangle `60 × 40` with its corners rounded 5.
fn rounded_box() -> Result<Brep, String> {
    let ([w, d, h], r) = (RB, RB_CORNER);
    let segs = vec![
        Segment::line(pt(r, 0.0), pt(w - r, 0.0)),
        Segment::arc(pt(w - r, r), pt(w - r, 0.0), pt(w, r), Sense::Forward),
        Segment::line(pt(w, r), pt(w, d - r)),
        Segment::arc(pt(w - r, d - r), pt(w, d - r), pt(w - r, d), Sense::Forward),
        Segment::line(pt(w - r, d), pt(r, d)),
        Segment::arc(pt(r, d - r), pt(r, d), pt(0.0, d - r), Sense::Forward),
        Segment::line(pt(0.0, d - r), pt(0.0, r)),
        Segment::arc(pt(r, r), pt(0.0, r), pt(r, 0.0), Sense::Forward),
    ];
    let b = extruded(&level(0.0)?, segs, &[], h)?;
    checked(b, rounded_box_v0(), "#13782's rounded box")
}

/// The same solid as the issue builds it: the box, its four uprights rounded 5 by `blend`.
fn rounded_box_by_blend() -> Result<Brep, String> {
    let [w, d, h] = RB;
    let bx = block_at([0.0; 3], RB)?;
    let a = asks(
        &bx,
        &[
            [0.0, 0.0, h / 2.0],
            [w, 0.0, h / 2.0],
            [0.0, d, h / 2.0],
            [w, d, h / 2.0],
        ],
        Kind::Round,
        RB_CORNER,
    )?;
    let b = run(&bx, &a, &opts())
        .body()
        .cloned()
        .ok_or("the uprights' round does not build")?;
    checked(
        b,
        rounded_box_v0(),
        "#13782's box with its uprights rounded",
    )
}

/// The box less four uprights `30` long rounded 5.
fn rounded_box_v0() -> f64 {
    let [w, d, h] = RB;
    w * d * h - 4.0 * h * spandrel(RB_CORNER)
}

/// The top rim, one smooth run of four lines (50, 30, 50, 30) and four quarter circles of
/// radius 5, rounded 3: the lines take `A(3)` along their length and the quarters together a
/// whole convex ring of radius `5 − c(3)`.
fn rounded_box_rim_r3() -> f64 {
    let [w, d, _] = RB;
    let lines = 2.0 * (w - 2.0 * RB_CORNER) + 2.0 * (d - 2.0 * RB_CORNER);
    rounded_box_v0() - lines * spandrel(RB_RIM) - ring_round(RB_CORNER, RB_RIM, true, 2.0 * PI)
}

// #21435: a cylinder's rim; a block's twelve edges; a plate's hole rims.

const CYL: (f64, f64) = (5.0, 10.0);

fn cylinder() -> Result<Brep, String> {
    let b = cylinder_at([0.0; 3], CYL.0, CYL.1)?;
    checked(b, PI * CYL.0 * CYL.0 * CYL.1, "#21435's cylinder")
}

fn cylinder_rim_r1() -> f64 {
    PI * CYL.0 * CYL.0 * CYL.1 - ring_round(CYL.0, 1.0, true, 2.0 * PI)
}

fn cylinder_rim_c1() -> f64 {
    PI * CYL.0 * CYL.0 * CYL.1 - ring_chamfer(CYL.0, 1.0, true, 2.0 * PI)
}

const BLOCK: [f64; 3] = [40.0, 30.0, 20.0];
const BLOCK_R: f64 = 2.0;

fn block() -> Result<Brep, String> {
    block_at([0.0; 3], BLOCK)
}

/// Every edge of the block rounded 2, the corners on balls: each edge's straight round stops
/// `r` from each end, and each corner cell `r³` loses all but the ball's octant,
/// `V − A(r) · 4 (a + b + c − 6r) − 8 r³ (1 − π/6)`.
fn block_every_edge_r2() -> f64 {
    let [a, b, c] = BLOCK;
    let r = BLOCK_R;
    a * b * c - spandrel(r) * 4.0 * (a + b + c - 6.0 * r) - 8.0 * r * r * r * (1.0 - PI / 6.0)
}

/// The middle of each of the block's twelve edges.
const BLOCK_EDGES: [[f64; 3]; 12] = [
    [20.0, 0.0, 0.0],
    [20.0, 30.0, 0.0],
    [20.0, 0.0, 20.0],
    [20.0, 30.0, 20.0],
    [0.0, 15.0, 0.0],
    [40.0, 15.0, 0.0],
    [0.0, 15.0, 20.0],
    [40.0, 15.0, 20.0],
    [0.0, 0.0, 10.0],
    [40.0, 0.0, 10.0],
    [0.0, 30.0, 10.0],
    [40.0, 30.0, 10.0],
];

/// The hole rims' radius and the holes' radius for the 25 and 100 hole plates.
const RIM_R: f64 = 0.5;
const RIM_HOLE: f64 = 2.0;
const HOLES_25: [[f64; 2]; 25] = grid(5, 10.0, 10.0, 10.0);
const HOLES_100: [[f64; 2]; 100] = grid(10, 10.0, 10.0, 10.0);

/// A point on each hole's top rim, a quarter turn from its seam.
const fn top_rims<const K: usize>(holes: &[[f64; 2]; K]) -> [[f64; 3]; K] {
    let mut out = [[0.0; 3]; K];
    let mut i = 0;
    while i < K {
        out[i] = [holes[i][0], holes[i][1] + RIM_HOLE, PLATE_T];
        i += 1;
    }
    out
}

const RIMS_25: [[f64; 3]; 25] = top_rims(&HOLES_25);
const RIMS_100: [[f64; 3]; 100] = top_rims(&HOLES_100);

fn holes25() -> Result<Brep, String> {
    holed_plate(60.0, 60.0, &HOLES_25, RIM_HOLE)
}

fn holes100() -> Result<Brep, String> {
    holed_plate(110.0, 110.0, &HOLES_100, RIM_HOLE)
}

fn holes25_rims() -> f64 {
    holed_v0(60.0, 60.0, 25, RIM_HOLE) - hole_rims(25, RIM_HOLE, RIM_R)
}

fn holes100_rims() -> f64 {
    holed_v0(110.0, 110.0, 100, RIM_HOLE) - hole_rims(100, RIM_HOLE, RIM_R)
}

// ---- the table ----------------------------------------------------------------------------

const fn row(
    issue: &'static str,
    what: &'static str,
    id: &'static str,
    body: fn() -> Result<Brep, String>,
    asks: &'static [(&'static [[f64; 3]], Kind, f64)],
    expect: Expect,
    edges: u64,
    corners: u64,
) -> Standin {
    Standin {
        issue,
        group: "F13",
        what,
        case: CaseN {
            id,
            body,
            alters: &[],
            asks,
            opts,
            expect,
            full: false,
        },
        edges,
        corners,
    }
}

/// The rows of SX-21.
pub(crate) const PART_1: &[Standin] = &[
    row(
        "#2811",
        "a grille of 2 ribs between two walls on a plate, its 8 concave rib roots filleted 1.5 in one call",
        "2811-grille-2-ribs-roots-round",
        grille2,
        &[(&GRILLE_2, Kind::Round, G_R)],
        Expect::Volume {
            mm3: grille2_round,
            faces: grille_faces(2),
        },
        8,
        0,
    ),
    row(
        "#2811",
        "the grille of 4 ribs, 16 roots",
        "2811-grille-4-ribs-roots-round",
        grille4,
        &[(&GRILLE_4, Kind::Round, G_R)],
        Expect::Volume {
            mm3: grille4_round,
            faces: grille_faces(4),
        },
        16,
        0,
    ),
    row(
        "#2811",
        "the grille of 8 ribs, 32 roots: the report's first timed size",
        "2811-grille-8-ribs-roots-round",
        grille8,
        &[(&GRILLE_8, Kind::Round, G_R)],
        Expect::Volume {
            mm3: grille8_round,
            faces: grille_faces(8),
        },
        32,
        0,
    ),
    row(
        "#8990",
        "a tube through a block, the two junction circles where it meets the block's faces filleted 1.5",
        "8990-tube-through-a-block-junctions-round",
        tube_block,
        &[(
            &[[15.0, 0.0, 10.0 + TUBE_R], [15.0, 20.0, 10.0 + TUBE_R]],
            Kind::Round,
            TUBE_ROUND,
        )],
        Expect::Volume {
            mm3: tube_round,
            faces: 12,
        },
        2,
        0,
    ),
    row(
        "#11995",
        "a fillet round a structure: a stadium boss on a plate, its top rim (two lines, two half circles, one smooth run) rounded 2",
        "11995-stadium-boss-top-rim-round",
        stadium,
        &[(&[[20.0, ST_Y - ST_R, ST_T + ST_H]], Kind::Round, 2.0)],
        Expect::Volume {
            mm3: stadium_top_r2,
            faces: 15,
        },
        4,
        0,
    ),
    row(
        "#11995",
        "the same boss's foot, where it meets the plate, rounded 1",
        "11995-stadium-boss-foot-round",
        stadium,
        &[(&[[20.0, ST_Y - ST_R, ST_T]], Kind::Round, 1.0)],
        Expect::Volume {
            mm3: stadium_foot_r1,
            faces: 15,
        },
        4,
        0,
    ),
    row(
        "#13480",
        "a plate 60 × 40 × 5 with four holes of diameter 5, the eight hole rims rounded 1",
        "13480-plate-four-holes-eight-rims-round",
        four_holes,
        &[(&FOUR_RIMS, Kind::Round, 1.0)],
        Expect::Volume {
            mm3: four_holes_rims_r1,
            faces: 6 + 4 + 8,
        },
        8,
        0,
    ),
    row(
        "#13480",
        "a plate 60 × 40 × 5 with 24 holes, its four corner uprights rounded 3",
        "13480-plate-24-holes-four-uprights-round",
        holes24,
        &[(
            &[
                [0.0, 0.0, PLATE_T / 2.0],
                [60.0, 0.0, PLATE_T / 2.0],
                [0.0, 40.0, PLATE_T / 2.0],
                [60.0, 40.0, PLATE_T / 2.0],
            ],
            Kind::Round,
            UPRIGHT_R,
        )],
        Expect::Volume {
            mm3: holes24_uprights_r3,
            faces: 6 + 24 + 4,
        },
        4,
        0,
    ),
    row(
        "#13782",
        "a box 60 × 40 × 30 with its uprights rounded 5, built as one extrusion; its top rim (one smooth run of eight edges) rounded 3",
        "13782-rounded-box-top-rim-round",
        rounded_box,
        &[(&[[30.0, 0.0, 30.0]], Kind::Round, RB_RIM)],
        Expect::Volume {
            mm3: rounded_box_rim_r3,
            faces: 10 + 8,
        },
        8,
        0,
    ),
    row(
        "#13782",
        "the same box built as the issue builds it, its uprights rounded 5 by a blend; the top rim rounded 3",
        "13782-rounded-box-by-blend-top-rim-round",
        rounded_box_by_blend,
        &[(&[[30.0, 0.0, 30.0]], Kind::Round, RB_RIM)],
        Expect::Volume {
            mm3: rounded_box_rim_r3,
            faces: 10 + 8,
        },
        8,
        0,
    ),
    row(
        "#21435",
        "a cylinder of radius 5 and height 10, its top rim rounded 1",
        "21435-cylinder-rim-round",
        cylinder,
        &[(&[[0.0, CYL.0, CYL.1]], Kind::Round, 1.0)],
        Expect::Volume {
            mm3: cylinder_rim_r1,
            faces: 4,
        },
        1,
        0,
    ),
    row(
        "#21435",
        "the same rim chamfered 1",
        "21435-cylinder-rim-chamfer",
        cylinder,
        &[(&[[0.0, CYL.0, CYL.1]], Kind::Chamfer, 1.0)],
        Expect::Volume {
            mm3: cylinder_rim_c1,
            faces: 4,
        },
        1,
        0,
    ),
    row(
        "#21435",
        "a block 40 × 30 × 20, its twelve edges rounded 2 in one call, the corners on balls",
        "21435-block-twelve-edges-round",
        block,
        &[(&BLOCK_EDGES, Kind::Round, BLOCK_R)],
        Expect::Volume {
            mm3: block_every_edge_r2,
            faces: 6 + 12 + 8,
        },
        12,
        8,
    ),
    row(
        "#21435",
        "a plate 60 × 60 × 5 with 25 holes of radius 2, their top rims rounded 0.5 in one call",
        "21435-plate-25-hole-rims-round",
        holes25,
        &[(&RIMS_25, Kind::Round, RIM_R)],
        Expect::Volume {
            mm3: holes25_rims,
            faces: 6 + 25 + 25,
        },
        25,
        0,
    ),
];

/// The reports' own sizes: CI's slow tier.
pub(crate) const WIDE: &[Standin] = &[
    row(
        "#2811",
        "the grille of 16 ribs, 64 roots: the report's second timed size",
        "2811-grille-16-ribs-roots-round",
        grille16,
        &[(&GRILLE_16, Kind::Round, G_R)],
        Expect::Volume {
            mm3: grille16_round,
            faces: grille_faces(16),
        },
        64,
        0,
    ),
    row(
        "#21435",
        "a plate 110 × 110 × 5 with 100 holes of radius 2, their top rims rounded 0.5 in one call",
        "21435-plate-100-hole-rims-round",
        holes100,
        &[(&RIMS_100, Kind::Round, RIM_R)],
        Expect::Volume {
            mm3: holes100_rims,
            faces: 6 + 100 + 100,
        },
        100,
        0,
    ),
];

/// The family's cases, for the sweeps that read every table (they run under the suite's
/// whole budget, not the allowance).
pub(crate) fn cases() -> Vec<CaseN> {
    PART_1.iter().chain(WIDE).map(|s| s.case).collect()
}

/// Cases that do not meet their expectation at the scx commit in the module doc.
const KNOWN: &[Known] = &[Known {
    case: "13782-rounded-box-*",
    cause: "exhausted: geom_exhausted, chain 0's faces: the rim's eight edges spend 44,769 (box rounded by blend) and 52,200 (extrusion) units against an allowance of 9,000, about 6,000 an edge where a plain edge spends under 140; the run takes 1.2-2.3 s before the budget runs out, 1.9-4.0 s to build (the volume then meets its closed form)",
    row: "I/13782-rounded-box",
}];

// ---- the driver ---------------------------------------------------------------------------

/// The work a run spent, or the error it gave: what two runs must agree on.
fn spend(r: &Result<scx_blend::Blended, InsertError>) -> Result<(u64, Vec<u8>), String> {
    match r {
        Ok(b) => scx_record::encode(&b.done.body)
            .map(|bytes| (b.done.report.work, bytes))
            .map_err(|x| format!("encode: {x:?}")),
        Err(x) => Err(x.to_string()),
    }
}

/// Judges `s` under its allowance into `tally`: built inside it, its closed form and I1 met,
/// and a second run spending the same work with the same record bytes (or refusing alike).
/// Prints the work against the allowance and the time.
#[allow(clippy::disallowed_types)] // a wall-clock time, printed and never asserted
fn judge_speed(s: &Standin, tally: &mut Tally) {
    let c = &s.case;
    let budget = allowance(s.edges, s.corners);
    let set_up = (c.body)().and_then(|b| apply(&b, c.alters)).and_then(|b| {
        let mut all: Vec<BlendAsk> = Vec::new();
        for &(picks, kind, size) in c.asks {
            all.extend(asks(&b, picks, kind, size)?);
        }
        Ok((b, all))
    });
    let (body, a) = match set_up {
        Ok(x) => x,
        Err(why) => {
            println!("{}: not set up: {why}", c.id);
            tally.judge(c.id, Verdict::new(Class::NotJudged, why));
            return;
        }
    };
    let asked = a.iter().map(|x| x.edges.len()).sum::<usize>() as u64;
    if asked != s.edges {
        tally.faults.push(format!(
            "{}: the recipe states {} edges, the picks ask {asked}",
            c.id, s.edges
        ));
    }
    let opts = (c.opts)();
    let t0 = std::time::Instant::now();
    let first = blend_raw(&body, &a, &opts, budget);
    let ms = t0.elapsed().as_secs_f64() * 1e3;
    let second = blend_raw(&body, &a, &opts, budget);
    let (again, other) = (spend(&first), spend(&second));
    let out = outcome(first);
    if let Outcome::Built { sound, .. } = &out {
        tally.count(Invariant::Contract, sound.is_ok());
    }
    let mut v = against_truth(&out, &c.expect);
    if out.body().is_some() {
        tally.count(Invariant::Truth, v.class.passes());
    }
    let same = match (&again, &other) {
        (Ok((w0, b0)), Ok((w1, b1))) if w0 != w1 || b0 != b1 => Err(format!(
            "two runs spend {w0} and {w1} units{}",
            if b0 == b1 {
                ""
            } else {
                ", with different record bytes"
            }
        )),
        (Ok(_), Ok(_)) => Ok(()),
        (Err(x), Err(y)) if x == y => Ok(()),
        (x, y) => Err(format!("two runs differ: {x:?} then {y:?}")),
    };
    tally.count(Invariant::Determinism, same.is_ok());
    if let Err(why) = same {
        if v.class.passes() {
            v = Verdict::new(Class::Defect, why);
        } else {
            v.why = format!("{}; {why}", v.why);
        }
    }
    let work = match &out {
        Outcome::Built { work, .. } => format!("{work}"),
        _ => "-".into(),
    };
    println!(
        "{}: {} ({}), work {work} of {budget}, {ms:.1} ms",
        c.id,
        v.class.tag(),
        v.why
    );
    tally.judge(c.id, v);
}

fn run_rows(rows: &[&Standin], name: &str) {
    let mut tally = Tally::new(KNOWN);
    for s in rows {
        judge_speed(s, &mut tally);
    }
    let report = tally.report(name);
    println!("{report}");
    assert!(tally.clean(), "{report}");
}

fn rows_of(issues: &[&str]) -> Vec<&'static Standin> {
    PART_1
        .iter()
        .filter(|s| issues.contains(&s.issue))
        .collect()
}

#[test]
fn speed_reports_grille_rib_roots_finish_inside_their_allowance() {
    run_rows(
        &rows_of(&["#2811"]),
        "reported: speed, #2811 grille rib roots",
    );
}

#[test]
fn speed_reports_rims_and_rounded_boxes_finish_inside_their_allowance() {
    run_rows(
        &rows_of(&["#8990", "#11995", "#13782"]),
        "reported: speed, #8990 #11995 #13782 rims and rounded boxes",
    );
}

#[test]
fn speed_reports_plates_cylinders_and_blocks_finish_inside_their_allowance() {
    run_rows(
        &rows_of(&["#13480", "#21435"]),
        "reported: speed, #13480 #21435 plates, a cylinder and a block",
    );
}

#[test]
#[ignore = "wide sweep: CI's slow tier"]
fn wide_speed_reports_at_the_reported_sizes_finish_inside_their_allowance() {
    run_rows(
        &WIDE.iter().collect::<Vec<_>>(),
        "reported: speed, the reports' own sizes",
    );
}

#[test]
fn the_speed_closed_forms_agree_with_a_second_derivation() {
    let close = |a: f64, b: f64, what: &str| {
        assert!(
            (a - b).abs() <= 1e-11 * b.abs().max(1.0),
            "{what}: {a} != {b}"
        );
    };
    // a ring by Pappus against the ring summed over the spandrel: at the depth `u = r sin θ`
    // from the far side of the square, the spandrel is `r − r cos θ` wide and `s = r − u`
    // from the wall, so the ring is `∫ 2π (R ∓ s) (r − r cos θ) r cos θ dθ` over `[0, π/2]`
    for (big_r, r) in [(2.5, 1.0), (4.0, 2.0), (4.0, 1.5), (5.0, 3.0), (2.0, 0.5)] {
        for convex in [true, false] {
            let sign = if convex { -1.0 } else { 1.0 };
            let summed = integral(
                |t| {
                    let s = r - r * fmath::sin(t);
                    2.0 * PI * (big_r + sign * s) * (r - r * fmath::cos(t)) * r * fmath::cos(t)
                },
                0.0,
                PI / 2.0,
            );
            close(
                ring_round(big_r, r, convex, 2.0 * PI),
                summed,
                "a ring by Pappus",
            );
        }
    }
    // the block with every edge rounded is the inner block grown by r: the inner block, a
    // slab r thick on each face, a quarter cylinder on each edge and an eighth ball at each
    // corner
    {
        let [a, b, c] = BLOCK.map(|x| x - 2.0 * BLOCK_R);
        let r = BLOCK_R;
        let grown = a * b * c
            + 2.0 * r * (a * b + b * c + a * c)
            + PI * r * r * (a + b + c)
            + 4.0 * PI * r * r * r / 3.0;
        close(
            block_every_edge_r2(),
            grown,
            "the block with every edge rounded",
        );
    }
    // the grille as its bounding box less the channel's hollow, plus the ribs back
    for n in [2, 4, 8, 16] {
        let l = grille_len(n);
        let hollow = l * (G_W - 2.0 * G_WALL) * (G_H - G_T);
        let ribs = n as f64 * G_RIB * (G_W - 2.0 * G_WALL) * G_RIB_H;
        close(grille_v0(n), l * G_W * G_H - hollow + ribs, "the grille");
    }
    // the rounded box: the rectangle less four corner squares, plus four quarter discs
    {
        let [w, d, h] = RB;
        let r = RB_CORNER;
        close(
            rounded_box_v0(),
            h * (w * d - 4.0 * r * r + PI * r * r),
            "the rounded box",
        );
    }
    // the stadium's plan: a rectangle 12 × 8 and a disc of radius 4
    close(
        stadium_v0() - 40.0 * 30.0 * ST_T,
        ST_H * (ST_L * 2.0 * ST_R + PI * ST_R * ST_R),
        "the stadium",
    );
    // the allowance is linear in the edges: twice the roots, twice their share
    assert_eq!(
        allowance(32, 0) - allowance(16, 0),
        allowance(16, 0) - allowance(0, 0)
    );
}

#[test]
fn every_speed_row_names_its_issue_and_every_known_entry_covers_a_case() {
    let mut seen = std::collections::BTreeSet::new();
    assert_eq!(cases().len(), PART_1.len() + WIDE.len());
    for s in PART_1.iter().chain(WIDE) {
        assert!(
            seen.insert(s.case.id),
            "{} is in the tables twice",
            s.case.id
        );
        let n = s.issue.trim_start_matches('#');
        assert!(
            s.case.id.starts_with(&format!("{n}-")),
            "{}: the id does not start with its issue {}",
            s.case.id,
            s.issue
        );
        assert_eq!(s.group, "F13", "{}", s.case.id);
        assert!(!s.what.is_empty(), "{}", s.case.id);
        assert!(s.edges > 0, "{}: no edges", s.case.id);
    }
    for s in PART_1 {
        assert!(
            !WIDE.iter().any(|w| w.case.id == s.case.id),
            "{}",
            s.case.id
        );
    }
    let unused: Vec<&str> = KNOWN
        .iter()
        .filter(|k| !seen.iter().any(|id| k.covers(id)))
        .map(|k| k.case)
        .collect();
    assert!(unused.is_empty(), "KNOWN entries cover no case: {unused:?}");
}
