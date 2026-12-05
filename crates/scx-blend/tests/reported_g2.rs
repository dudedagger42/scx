// Written for solidcorex. Apache-2.0.
//! Family I, group F10 (plan 3.9): curvature-continuous (G2) rounds. Each row is a stand-in,
//! the smallest synthetic body that shows the geometry a public issue's text describes:
//!
//! - #2708: a G2 round on the top loop of a rounded-rectangle prism (the report's refusal
//!   asked for a planar end face square to the edge at each end), and on a straight edge
//!   whose end faces lean away from square.
//! - #13383: G2 rounds on a plate's circular edges, which the report finds very slow: a
//!   boss's top rim at two radii, the rim of a bore in the boss, the boss's concave root.
//! - #13730: a G2 round on a cylinder's rim just short of the full width (r 9.99 on R 10).
//! - #14427: three G2 rounds at a box corner, set back 3.5595 (the setback the report gives)
//!   and 4.5, also with the corner's G2 fill demanded; the circular rounds' twin as control.
//! - #21178: a G2 round on the concave edge inside a notch cut in a cylinder, at the radii
//!   the report's table names, the notch at the top and at the foot.
//!
//! Recipes: synthetic stand-ins from the public text of the issues each row names (read with
//! `gh issue view`); no reporter file, name, part or attachment coordinate is in any of
//! them. The table is piece SX-25 (#2708 #13383 #13730 #14427 #21178).
//!
//! **Truths.** scx's default G2 section is `Fullness::EqualArea`: in each station plane
//! (square to the spine) the area between the section and the corner equals the circular
//! round's, `A(r)`, and the section runs between the ball's feet, `r` from a square edge
//! along each face. So on a straight square edge between planes with square end faces a G2
//! round takes exactly `A(r)` per unit length, as a circular round does: a closed form, a
//! `Volume` row (the control of #2708). Where the stations' area is swept along a path that
//! depends on where the area lies (a circular edge, by Pappus; an end face that leans; a
//! support that is a cylinder), the truth is `Bounds`: the taken (or added) region lies in
//! the `r × r` square at the edge, so its centroid lies in that square and the volume lies
//! between the sweeps at the square's two sides. Every circular-round twin has its exact
//! closed form. Never a kernel's output.
//!
//! **Telling G2 from a circle.** The volumes alone cannot: a circular twin's exact volume
//! lies inside every G2 bound, and on a straight edge between square end faces the two take
//! the same volume. So each family has a curvature probe at the feet
//! (`g2_sections_bend_as_their_supports_at_the_feet_and_circles_do_not`). G2 contact means
//! the made face's second fundamental form at a foot is its support's: both principal
//! curvatures 0 on a plane, `1/R` round and 0 along on a cylinder of radius `R` (convex
//! positive out of the material, as `scx_bodyq::principal_curvatures` reads them). The
//! circle's twin bends `±1/r` across there, also a closed form. Both are read at the same
//! feet, so the probe shows it can tell them apart.
//!
//! **The demanded G2 corner** (`ContinuityDemand::RefuseBelowG2`, #14427's rows) is checked
//! only as far as scx states it: the demand refuses a corner beside a face that is not a
//! plane, and the box's corner has only planes, so those rows show that the demand does not
//! refuse a corner scx can fill for G2. The fill's own continuity is scx's
//! `FillContinuity::G2Unproven`, never asserted and not exposed by `Blended::fills`; it is
//! not checked here. The rounds' G2 feet beside the fill are (the corner probe).
//!
//! `KNOWN` measured at scx `59563c0e47a609df98ed7aafd9ad393138411985` (the suite's base on
//! the fork's `blend-suite` branch).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_blend::{BlendOptions, ContinuityDemand, SetBack};
use scx_boolean::BooleanOp;
use scx_brep::{Brep, VertexId};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_testkit::bodies::made::{self, Region, Segment, Span};
use scx_testkit::relations::Known;

use crate::suite::bodies::{block_at, combine, cylinder_at};
use crate::suite::judge::{CaseN, Expect, Tally, table_n};
use crate::suite::run::{Kind, doc, edge_at, mm, vol};
use crate::suite::truth::{integral, ring_round, spandrel, spandrel_centroid, straight_round};

/// One stand-in: the issue it stands in for, its group and what its body shows, and the case.
pub(crate) struct Standin {
    /// `#N`, a SolidCraft issue.
    pub issue: &'static str,
    /// The issue group of plan 3.9: `F10` (G2 rounds).
    pub group: &'static str,
    /// What the body and the ask show, from the issue's text.
    pub what: &'static str,
    /// The case.
    pub case: CaseN,
}

/// `body` if its volume is `want` to `1e-12` relative (as `bodies::base`).
fn checked(body: Brep, want: f64, name: &str) -> Result<Brep, String> {
    let v = vol(&body)?;
    if (v - want).abs() > 1e-12 * want {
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

/// The prism on the closed run of `segs` in the world `x, y` plane, from `z = 0` to `h`.
fn extruded(segs: Vec<Segment>, h: f64) -> Result<Brep, String> {
    let doc = doc();
    let region = Region::new(segs, vec![], doc.resolution()).map_err(|e| format!("{e:?}"))?;
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(h)), &doc)
        .map(|m| m.body)
        .map_err(|e| format!("{e:?}"))
}

/// The region a G2 round takes (or adds) at a circular edge of radius `rho0`, swept a turn
/// of `turn` radians: the area `A(r)` at every station, its centroid at a distance from the
/// axis between `near` and `far`. Returns `(least, most)`.
fn ring_bounds(near: f64, far: f64, r: f64, turn: f64) -> (f64, f64) {
    (turn * near * spandrel(r), turn * far * spandrel(r))
}

// ---- #2708: a rounded-rectangle prism's top loop; a straight edge whose ends lean ------------

/// The rounded rectangle: 100 × 60, its corners rounded 10, 10 high.
const RR_W: f64 = 100.0;
const RR_D: f64 = 60.0;
const RR_R: f64 = 10.0;
const RR_H: f64 = 10.0;

/// The straight sides' total length: `2 (W − 2R) + 2 (D − 2R)`.
const RR_STRAIGHT: f64 = 2.0 * (RR_W - 2.0 * RR_R) + 2.0 * (RR_D - 2.0 * RR_R);

/// The plan: the rectangle less its four corner spandrels.
fn rr_v0() -> f64 {
    RR_H * (RR_W * RR_D - 4.0 * spandrel(RR_R))
}

fn rounded_rect() -> Result<Brep, String> {
    let (w, d, r) = (RR_W, RR_D, RR_R);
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
    let b = extruded(segs, RR_H)?;
    checked(b, rr_v0(), "#2708's rounded rectangle")
}

/// A circular round `r` on the top loop: the straight sides and four convex quarter rims of
/// radius `R` (Pappus, `truth::ring_round`).
fn rr_round_r3() -> f64 {
    rr_v0() - straight_round(3.0, RR_STRAIGHT) - 4.0 * ring_round(RR_R, 3.0, true, FRAC_PI_2)
}

/// A G2 round 3 on the top loop: exact along the straight sides; at each quarter rim the
/// region lies between `R − r` and `R` from the corner's axis.
fn rr_g2_r3_lo() -> f64 {
    rr_v0()
        - straight_round(3.0, RR_STRAIGHT)
        - 4.0 * ring_bounds(RR_R - 3.0, RR_R, 3.0, FRAC_PI_2).1
}

fn rr_g2_r3_hi() -> f64 {
    rr_v0()
        - straight_round(3.0, RR_STRAIGHT)
        - 4.0 * ring_bounds(RR_R - 3.0, RR_R, 3.0, FRAC_PI_2).0
}

/// The leaning prism: the trapezoid (0, 0) (60, 0) (50, 30) (10, 30) in plan, 10 high. Its
/// back top edge runs 40 along x at `y = 30, z = 10`; its end faces `x = y/3` and
/// `x = 60 − y/3` stand upright but lean in plan, 108.4° from the edge inside the top face.
const LEAN: [[f64; 2]; 4] = [[0.0, 0.0], [60.0, 0.0], [50.0, 30.0], [10.0, 30.0]];

fn lean_v0() -> f64 {
    10.0 * (60.0 + 40.0) / 2.0 * 30.0
}

fn leaning() -> Result<Brep, String> {
    let segs = (0..4)
        .map(|i| {
            let (a, b) = (LEAN[i], LEAN[(i + 1) % 4]);
            Segment::line(pt(a[0], a[1]), pt(b[0], b[1]))
        })
        .collect();
    let b = extruded(segs, 10.0)?;
    checked(b, lean_v0(), "#2708's leaning prism")
}

/// The round's run between the end faces at the depth `b` from the back face (`y = 30 − b`):
/// `60 − 2y/3 = 40 + 2b/3`. A round's section stands in the planes square to the edge, so
/// it takes `∫ (40 + 2b/3) dA` over its section: `A · (40 + 2 b̄/3)`, `b̄` the section's
/// centroid's depth from the back face.
fn lean_run(b: f64) -> f64 {
    40.0 + 2.0 * b / 3.0
}

/// The circular round 3: the spandrel's centroid lies `c(3)` from the back face.
fn lean_round_r3() -> f64 {
    lean_v0() - spandrel(3.0) * lean_run(spandrel_centroid(3.0))
}

/// The G2 round 3: its section's centroid lies 0 to 3 deep.
fn lean_g2_r3_lo() -> f64 {
    lean_v0() - spandrel(3.0) * lean_run(3.0)
}

fn lean_g2_r3_hi() -> f64 {
    lean_v0() - spandrel(3.0) * lean_run(0.0)
}

/// The box 40 × 30 × 20 at the origin.
fn box40() -> Result<Brep, String> {
    let b = block_at([0.0; 3], [40.0, 30.0, 20.0])?;
    checked(b, 24000.0, "the box")
}

/// A G2 round 3 on the box's top front edge (40 long, square end faces): the equal-area
/// section takes `A(3)` at every station.
fn box_g2_r3() -> f64 {
    24000.0 - straight_round(3.0, 40.0)
}

// ---- #13383: a plate's circular edges ----------------------------------------------------

/// The plate 80 × 50 × 8; a boss of radius 12 on it, centred at (40, 25), its top at
/// z = 22; a bore of radius 6 down its axis from the top, 10 deep.
fn plate_v0() -> f64 {
    80.0 * 50.0 * 8.0 + PI * 144.0 * 14.0 - PI * 36.0 * 10.0
}

fn plate13383() -> Result<Brep, String> {
    let plate = block_at([0.0; 3], [80.0, 50.0, 8.0])?;
    let boss = cylinder_at([40.0, 25.0, 8.0], 12.0, 14.0)?;
    let bore = cylinder_at([40.0, 25.0, 12.0], 6.0, 10.0)?;
    let b = combine(
        &combine(&plate, &boss, BooleanOp::Union)?,
        &bore,
        BooleanOp::Subtract,
    )?;
    checked(b, plate_v0(), "#13383's plate")
}

/// A circular round 2 on the boss's top rim (convex, radius 12).
fn plate_rim_round_r2() -> f64 {
    plate_v0() - ring_round(12.0, 2.0, true, 2.0 * PI)
}

/// A G2 round `r` on the boss's top rim: the region lies `12 − r` to 12 from the axis.
fn plate_rim_g2(r: f64) -> (f64, f64) {
    let (least, most) = ring_bounds(12.0 - r, 12.0, r, 2.0 * PI);
    (plate_v0() - most, plate_v0() - least)
}

fn plate_rim_g2_r2_lo() -> f64 {
    plate_rim_g2(2.0).0
}

fn plate_rim_g2_r2_hi() -> f64 {
    plate_rim_g2(2.0).1
}

fn plate_rim_g2_r3_lo() -> f64 {
    plate_rim_g2(3.0).0
}

fn plate_rim_g2_r3_hi() -> f64 {
    plate_rim_g2(3.0).1
}

/// A G2 round 2 on the bore's top rim: the material outside the bore, 6 to 8 from the axis.
fn plate_bore_g2_r2_lo() -> f64 {
    plate_v0() - ring_bounds(6.0, 8.0, 2.0, 2.0 * PI).1
}

fn plate_bore_g2_r2_hi() -> f64 {
    plate_v0() - ring_bounds(6.0, 8.0, 2.0, 2.0 * PI).0
}

/// A G2 round 2 at the boss's root (concave): it adds the region 12 to 14 from the axis.
fn plate_root_g2_r2_lo() -> f64 {
    plate_v0() + ring_bounds(12.0, 14.0, 2.0, 2.0 * PI).0
}

fn plate_root_g2_r2_hi() -> f64 {
    plate_v0() + ring_bounds(12.0, 14.0, 2.0, 2.0 * PI).1
}

// ---- #13730: a cylinder's rim just short of the full width -------------------------------

/// The cylinder of radius 10, 20 high.
fn cyl_v0() -> f64 {
    PI * 100.0 * 20.0
}

fn cyl13730() -> Result<Brep, String> {
    let b = cylinder_at([0.0; 3], 10.0, 20.0)?;
    checked(b, cyl_v0(), "#13730's cylinder")
}

/// A circular round 9.99 on the top rim: its top foot is a circle of radius 0.01.
fn cyl_round_r999() -> f64 {
    cyl_v0() - ring_round(10.0, 9.99, true, 2.0 * PI)
}

fn cyl_g2(r: f64) -> (f64, f64) {
    let (least, most) = ring_bounds(10.0 - r, 10.0, r, 2.0 * PI);
    (cyl_v0() - most, cyl_v0() - least)
}

fn cyl_g2_r999_lo() -> f64 {
    cyl_g2(9.99).0
}

fn cyl_g2_r999_hi() -> f64 {
    cyl_g2(9.99).1
}

fn cyl_g2_r5_lo() -> f64 {
    cyl_g2(5.0).0
}

fn cyl_g2_r5_hi() -> f64 {
    cyl_g2(5.0).1
}

// ---- #14427: three G2 rounds set back at a box corner -------------------------------------

/// The corner (40, 30, 20) of [`box40`] and a point inside each of its three edges.
const CORNER: [f64; 3] = [40.0, 30.0, 20.0];
const CORNER_EDGES: &[[f64; 3]] = &[[20.0, 30.0, 20.0], [40.0, 15.0, 20.0], [40.0, 30.0, 10.0]];

/// The setback the report names.
const SB_REPORTED: f64 = 3.5595;

/// The vertex at `q`.
fn vertex_at(body: &Brep, q: [f64; 3]) -> Result<VertexId, String> {
    let p = Point3::new(q[0], q[1], q[2]);
    body.vertices()
        .find(|v| (v.point() - p).length() < 1e-9)
        .map(scx_brep::Vertex::id)
        .ok_or_else(|| format!("no vertex at {q:?}"))
}

/// Each of the corner's three edges set back `s` at the corner, on a fresh build of
/// [`box40`] (the row's own build: the same calls give the same ids, which
/// `the_setback_options_name_the_edges_of_the_rows_box` checks).
fn corner_setbacks(s: f64, continuity: ContinuityDemand) -> BlendOptions {
    let b = box40().expect("the box");
    let v = vertex_at(&b, CORNER).expect("the corner");
    BlendOptions {
        setbacks: CORNER_EDGES
            .iter()
            .map(|&q| SetBack {
                edge: edge_at(&b, q),
                vertex: Some(v),
                distance: mm(s),
            })
            .collect(),
        continuity,
        ..BlendOptions::default()
    }
}

fn sb_reported() -> BlendOptions {
    corner_setbacks(SB_REPORTED, ContinuityDemand::AcceptG1Fill)
}

fn sb_reported_g2_demanded() -> BlendOptions {
    corner_setbacks(SB_REPORTED, ContinuityDemand::RefuseBelowG2)
}

fn sb_45_g2_demanded() -> BlendOptions {
    corner_setbacks(4.5, ContinuityDemand::RefuseBelowG2)
}

/// Three rounds 3 (circular or G2) on the edges at the corner, each set back `s > 3` there.
/// Outside the corner cube of side `s` each round is its plain section all along (`A(3)` a
/// unit length, the G2 section by its equal area), and its far end is a square end face, so
/// the straight parts take exactly `A(3) (40 + 30 + 20 − 3s)`, and the corner's fill takes
/// something more or nothing inside the cube (`hi`). At most it takes all the rounds and the
/// fill can reach: the three `3 × 3` square prisms along the edges, whose union is
/// `90 · 9 − 2 · 27`, and the cube `s³`, less the prisms' part inside the cube,
/// `3 · 9 s − 2 · 27`: `810 + s³ − 27 s` (`lo`).
fn corner_bounds(s: f64) -> (f64, f64) {
    let r = 3.0;
    let lo = 24000.0 - (90.0 * r * r + s * s * s - 3.0 * r * r * s);
    let hi = 24000.0 - spandrel(r) * (90.0 - 3.0 * s);
    (lo, hi)
}

fn sb_reported_lo() -> f64 {
    corner_bounds(SB_REPORTED).0
}

fn sb_reported_hi() -> f64 {
    corner_bounds(SB_REPORTED).1
}

fn sb_45_lo() -> f64 {
    corner_bounds(4.5).0
}

fn sb_45_hi() -> f64 {
    corner_bounds(4.5).1
}

// ---- #21178: a notch's inside edge in a cylinder -----------------------------------------

/// The cylinder's radius; it is 30 high.
const NOTCH_R: f64 = 9.5;

/// The notch: the block x 5 to 13, y −10 to 10, cut 4 deep from the top (z 26 to 30) or
/// from the foot (z 0 to 4). Its inside edge runs along y at x = 5, where the notch's floor
/// (or ceiling) meets its wall, and ends on the cylinder at `y = ±√(9.5² − 5²)`.
fn notch_v0() -> f64 {
    let r2 = NOTCH_R * NOTCH_R;
    let segment = r2 * fmath::acos(5.0 / NOTCH_R) - 5.0 * (r2 - 25.0).sqrt();
    PI * r2 * 30.0 - 4.0 * segment
}

fn notched(top: bool) -> Result<Brep, String> {
    let cyl = cylinder_at([0.0; 3], NOTCH_R, 30.0)?;
    let z = if top { 26.0 } else { -2.0 };
    let cut = block_at([5.0, -10.0, z], [8.0, 20.0, 6.0])?;
    let b = combine(&cyl, &cut, BooleanOp::Subtract)?;
    checked(b, notch_v0(), "#21178's notched cylinder")
}

fn notched_top() -> Result<Brep, String> {
    notched(true)
}

fn notched_foot() -> Result<Brep, String> {
    notched(false)
}

/// The cylinder's chord at `x`, `2 √(9.5² − x²)`: the run of a station of the round at `x`
/// (the round is a prism along y, trimmed by the cylinder).
fn chord(x: f64) -> f64 {
    2.0 * (NOTCH_R * NOTCH_R - x * x).sqrt()
}

/// A circular round `r` on the notch's inside edge adds its spandrel's points, each run the
/// chord at its x: at `x = 5 + t` the spandrel stands `h = r − √(r² − (r − t)²)` tall.
/// With `r − t = r cos φ`: `t = r (1 − cos φ)`, `h = r (1 − sin φ)`, `dt = r sin φ dφ`,
/// `φ` from 0 to π/2 (a smooth integrand, `truth::integral`).
fn notch_round(r: f64) -> f64 {
    let added = integral(
        |phi: f64| {
            let (s, c) = (fmath::sin(phi), fmath::cos(phi));
            r * (1.0 - s) * chord(5.0 + r * (1.0 - c)) * r * s
        },
        0.0,
        FRAC_PI_2,
    );
    notch_v0() + added
}

fn notch_round_r1() -> f64 {
    notch_round(1.0)
}

fn notch_round_r2() -> f64 {
    notch_round(2.0)
}

/// A G2 round `r` on the notch's inside edge adds `A(r)` at every station, its points 5 to
/// `5 + r` from the axis's plane `x = 0`; the chord falls with x.
fn notch_g2(r: f64) -> (f64, f64) {
    (
        notch_v0() + spandrel(r) * chord(5.0 + r),
        notch_v0() + spandrel(r) * chord(5.0),
    )
}

fn notch_g2_r05_lo() -> f64 {
    notch_g2(0.5).0
}

fn notch_g2_r05_hi() -> f64 {
    notch_g2(0.5).1
}

fn notch_g2_r1_lo() -> f64 {
    notch_g2(1.0).0
}

fn notch_g2_r1_hi() -> f64 {
    notch_g2(1.0).1
}

fn notch_g2_r15_lo() -> f64 {
    notch_g2(1.5).0
}

fn notch_g2_r15_hi() -> f64 {
    notch_g2(1.5).1
}

fn notch_g2_r2_lo() -> f64 {
    notch_g2(2.0).0
}

fn notch_g2_r2_hi() -> f64 {
    notch_g2(2.0).1
}

fn notch_g2_r25_lo() -> f64 {
    notch_g2(2.5).0
}

fn notch_g2_r25_hi() -> f64 {
    notch_g2(2.5).1
}

// ---- the table ----------------------------------------------------------------------------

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

const fn with_opts(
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

const fn volume(mm3: fn() -> f64, faces: usize) -> Expect {
    Expect::Volume { mm3, faces }
}

const fn bounds(lo: fn() -> f64, hi: fn() -> f64) -> Expect {
    Expect::Bounds { lo, hi }
}

const RR_LOOP: &[[f64; 3]] = &[[50.0, 0.0, 10.0]];
const LEAN_EDGE: &[[f64; 3]] = &[[30.0, 30.0, 10.0]];
const BOX_FRONT: &[[f64; 3]] = &[[20.0, 0.0, 20.0]];
const BOSS_RIM: &[[f64; 3]] = &[[28.0, 25.0, 22.0]];
const BORE_RIM: &[[f64; 3]] = &[[34.0, 25.0, 22.0]];
const BOSS_ROOT: &[[f64; 3]] = &[[28.0, 25.0, 8.0]];
const CYL_RIM: &[[f64; 3]] = &[[0.0, 10.0, 20.0]];
const NOTCH_TOP_EDGE: &[[f64; 3]] = &[[5.0, 0.0, 26.0]];
const NOTCH_FOOT_EDGE: &[[f64; 3]] = &[[5.0, 0.0, 4.0]];

/// The table (SX-25).
pub(crate) const PART_1: &[Standin] = &[
    // #2708
    Standin {
        issue: "#2708",
        group: "F10",
        what: "control: a G2 round 3 on a box's straight top edge with square end faces; the equal-area section takes the circular round's area",
        case: row(
            "2708-g2-square-end-faces-control",
            box40,
            &[(BOX_FRONT, Kind::G2, 3.0)],
            volume(box_g2_r3, 7),
        ),
    },
    Standin {
        issue: "#2708",
        group: "F10",
        what: "a G2 round 3 on a straight top edge whose end faces lean 18.4° from square in plan",
        case: row(
            "2708-g2-leaning-end-faces",
            leaning,
            &[(LEAN_EDGE, Kind::G2, 3.0)],
            bounds(lean_g2_r3_lo, lean_g2_r3_hi),
        ),
    },
    Standin {
        issue: "#2708",
        group: "F10",
        what: "control: the circular round 3 on the same leaning edge",
        case: row(
            "2708-round-leaning-end-faces-control",
            leaning,
            &[(LEAN_EDGE, Kind::Round, 3.0)],
            volume(lean_round_r3, 7),
        ),
    },
    Standin {
        issue: "#2708",
        group: "F10",
        what: "a G2 round 3 on the whole top loop of a rounded-rectangle prism (corners 10)",
        case: row(
            "2708-g2-on-a-rounded-rectangle",
            rounded_rect,
            &[(RR_LOOP, Kind::G2, 3.0)],
            bounds(rr_g2_r3_lo, rr_g2_r3_hi),
        ),
    },
    Standin {
        issue: "#2708",
        group: "F10",
        what: "control: the circular round 3 on the same loop",
        case: row(
            "2708-round-on-a-rounded-rectangle-control",
            rounded_rect,
            &[(RR_LOOP, Kind::Round, 3.0)],
            volume(rr_round_r3, 18),
        ),
    },
    // #13383
    Standin {
        issue: "#13383",
        group: "F10",
        what: "control: the circular round 2 on a plate's boss's top rim (radius 12)",
        case: row(
            "13383-round-boss-top-rim-control",
            plate13383,
            &[(BOSS_RIM, Kind::Round, 2.0)],
            volume(plate_rim_round_r2, 11),
        ),
    },
    Standin {
        issue: "#13383",
        group: "F10",
        what: "a G2 round 2 on the boss's top rim",
        case: row(
            "13383-g2-boss-top-rim-r2",
            plate13383,
            &[(BOSS_RIM, Kind::G2, 2.0)],
            bounds(plate_rim_g2_r2_lo, plate_rim_g2_r2_hi),
        ),
    },
    Standin {
        issue: "#13383",
        group: "F10",
        what: "a G2 round 3 on the boss's top rim (the report's redefined radius)",
        case: row(
            "13383-g2-boss-top-rim-r3",
            plate13383,
            &[(BOSS_RIM, Kind::G2, 3.0)],
            bounds(plate_rim_g2_r3_lo, plate_rim_g2_r3_hi),
        ),
    },
    Standin {
        issue: "#13383",
        group: "F10",
        what: "a G2 round 2 on the top rim of a bore (radius 6) in the boss",
        case: row(
            "13383-g2-bore-top-rim",
            plate13383,
            &[(BORE_RIM, Kind::G2, 2.0)],
            bounds(plate_bore_g2_r2_lo, plate_bore_g2_r2_hi),
        ),
    },
    Standin {
        issue: "#13383",
        group: "F10",
        what: "a G2 round 2 at the boss's root on the plate (a concave circular edge)",
        case: row(
            "13383-g2-boss-root",
            plate13383,
            &[(BOSS_ROOT, Kind::G2, 2.0)],
            bounds(plate_root_g2_r2_lo, plate_root_g2_r2_hi),
        ),
    },
    // #13730
    Standin {
        issue: "#13730",
        group: "F10",
        what: "a G2 round 9.99 on the top rim of a cylinder of radius 10, just short of the full width",
        case: row(
            "13730-g2-rim-just-short-of-full-width",
            cyl13730,
            &[(CYL_RIM, Kind::G2, 9.99)],
            bounds(cyl_g2_r999_lo, cyl_g2_r999_hi),
        ),
    },
    Standin {
        issue: "#13730",
        group: "F10",
        what: "control: the circular round 9.99 on the same rim",
        case: row(
            "13730-round-rim-just-short-of-full-width-control",
            cyl13730,
            &[(CYL_RIM, Kind::Round, 9.99)],
            volume(cyl_round_r999, 4),
        ),
    },
    Standin {
        issue: "#13730",
        group: "F10",
        what: "control: a G2 round 5 on the same rim, half the width",
        case: row(
            "13730-g2-rim-half-width-control",
            cyl13730,
            &[(CYL_RIM, Kind::G2, 5.0)],
            bounds(cyl_g2_r5_lo, cyl_g2_r5_hi),
        ),
    },
    // #14427
    Standin {
        issue: "#14427",
        group: "F10",
        what: "three G2 rounds 3 at a box corner, each set back 3.5595 there",
        case: with_opts(
            "14427-g2-corner-set-back-3.5595",
            box40,
            &[(CORNER_EDGES, Kind::G2, 3.0)],
            sb_reported,
            bounds(sb_reported_lo, sb_reported_hi),
        ),
    },
    Standin {
        issue: "#14427",
        group: "F10",
        what: "the same with a G2 corner demanded (the report's curvature corners)",
        case: with_opts(
            "14427-g2-corner-set-back-3.5595-g2-demanded",
            box40,
            &[(CORNER_EDGES, Kind::G2, 3.0)],
            sb_reported_g2_demanded,
            bounds(sb_reported_lo, sb_reported_hi),
        ),
    },
    Standin {
        issue: "#14427",
        group: "F10",
        what: "the same set back 4.5, a G2 corner demanded (the report's open question: a setback above 3.5595)",
        case: with_opts(
            "14427-g2-corner-set-back-4.5-g2-demanded",
            box40,
            &[(CORNER_EDGES, Kind::G2, 3.0)],
            sb_45_g2_demanded,
            bounds(sb_45_lo, sb_45_hi),
        ),
    },
    Standin {
        issue: "#14427",
        group: "F10",
        what: "control: three circular rounds 3 at the corner set back 3.5595 (the report's plain path)",
        case: with_opts(
            "14427-round-corner-set-back-3.5595-control",
            box40,
            &[(CORNER_EDGES, Kind::Round, 3.0)],
            sb_reported,
            bounds(sb_reported_lo, sb_reported_hi),
        ),
    },
    // #21178
    Standin {
        issue: "#21178",
        group: "F10",
        what: "control: the circular round 1 on the inside edge of a notch cut 4 deep in a cylinder's top",
        case: row(
            "21178-round-notch-top-r1-control",
            notched_top,
            &[(NOTCH_TOP_EDGE, Kind::Round, 1.0)],
            volume(notch_round_r1, 6),
        ),
    },
    Standin {
        issue: "#21178",
        group: "F10",
        what: "a G2 round 0.5 on the notch's inside edge (a radius the report finds builds)",
        case: row(
            "21178-g2-notch-top-r0.5",
            notched_top,
            &[(NOTCH_TOP_EDGE, Kind::G2, 0.5)],
            bounds(notch_g2_r05_lo, notch_g2_r05_hi),
        ),
    },
    Standin {
        issue: "#21178",
        group: "F10",
        what: "a G2 round 1 on the notch's inside edge (a radius the report finds fails)",
        case: row(
            "21178-g2-notch-top-r1",
            notched_top,
            &[(NOTCH_TOP_EDGE, Kind::G2, 1.0)],
            bounds(notch_g2_r1_lo, notch_g2_r1_hi),
        ),
    },
    Standin {
        issue: "#21178",
        group: "F10",
        what: "a G2 round 1.5 on the notch's inside edge (fails in the report)",
        case: row(
            "21178-g2-notch-top-r1.5",
            notched_top,
            &[(NOTCH_TOP_EDGE, Kind::G2, 1.5)],
            bounds(notch_g2_r15_lo, notch_g2_r15_hi),
        ),
    },
    Standin {
        issue: "#21178",
        group: "F10",
        what: "a G2 round 2 on the notch's inside edge (builds in the report)",
        case: row(
            "21178-g2-notch-top-r2",
            notched_top,
            &[(NOTCH_TOP_EDGE, Kind::G2, 2.0)],
            bounds(notch_g2_r2_lo, notch_g2_r2_hi),
        ),
    },
    Standin {
        issue: "#21178",
        group: "F10",
        what: "a G2 round 2.5 on the notch's inside edge (fails in the report)",
        case: row(
            "21178-g2-notch-top-r2.5",
            notched_top,
            &[(NOTCH_TOP_EDGE, Kind::G2, 2.5)],
            bounds(notch_g2_r25_lo, notch_g2_r25_hi),
        ),
    },
    Standin {
        issue: "#21178",
        group: "F10",
        what: "control: the circular round 2 on the inside edge of the notch cut at the cylinder's foot",
        case: row(
            "21178-round-notch-foot-r2-control",
            notched_foot,
            &[(NOTCH_FOOT_EDGE, Kind::Round, 2.0)],
            volume(notch_round_r2, 6),
        ),
    },
    Standin {
        issue: "#21178",
        group: "F10",
        what: "a G2 round 1 on the foot notch's inside edge (fails in the report)",
        case: row(
            "21178-g2-notch-foot-r1",
            notched_foot,
            &[(NOTCH_FOOT_EDGE, Kind::G2, 1.0)],
            bounds(notch_g2_r1_lo, notch_g2_r1_hi),
        ),
    },
    Standin {
        issue: "#21178",
        group: "F10",
        what: "a G2 round 1.5 on the foot notch's inside edge (fails in the report)",
        case: row(
            "21178-g2-notch-foot-r1.5",
            notched_foot,
            &[(NOTCH_FOOT_EDGE, Kind::G2, 1.5)],
            bounds(notch_g2_r15_lo, notch_g2_r15_hi),
        ),
    },
    Standin {
        issue: "#21178",
        group: "F10",
        what: "a G2 round 2.5 on the foot notch's inside edge (builds in the report)",
        case: row(
            "21178-g2-notch-foot-r2.5",
            notched_foot,
            &[(NOTCH_FOOT_EDGE, Kind::G2, 2.5)],
            bounds(notch_g2_r25_lo, notch_g2_r25_hi),
        ),
    },
];

/// Every case of the file's table (SX-05's sweep and SX-27's report read it).
pub(crate) fn cases() -> Vec<CaseN> {
    PART_1.iter().map(|s| s.case).collect()
}

/// Cases scx does not meet at the commit in the module doc.
const KNOWN: &[Known] = &[
    Known {
        case: "13730-g2-rim-just-short-of-full-width",
        cause: "unsupported: plan_trace: along the rim the march stalls at t = 4.2412, its step shrunk to 1.6e-5 and the leg takes too many spans (r 9.99 on R 10)",
        row: "I/13730-g2-rim-just-short-of-full-width",
    },
    Known {
        case: "13730-round-rim-just-short-of-full-width-control",
        cause: "unsupported: plan_trace: along the rim the march stalls at t = 4.2412, its step shrunk to 1.6e-5 and the leg takes too many spans (the circular round fails as the G2 one does)",
        row: "I/13730-round-rim-just-short-of-full-width-control",
    },
    Known {
        case: "13730-g2-rim-half-width-control",
        cause: "defect: built, but the contract's mass check is Unsupported (SignUndecided on shell 0)",
        row: "I/13730-g2-rim-half-width-control",
    },
];

// ---- the tests ----------------------------------------------------------------------------

/// Every row of the file judged into one tally against its `KNOWN`, as its tests judge them
/// slice by slice: what the suite's report (`suite_report`) reads.
pub(crate) fn tallies() -> Vec<(&'static str, Tally)> {
    let mut tally = Tally::new(KNOWN);
    table_n(&cases(), |_| true, &mut tally);
    vec![("reported: F10 G2", tally)]
}

/// The rows of `issue` that `pick` takes, run into one tally, reported. Every `KNOWN` entry
/// for one of those rows must have covered it (`Tally::unused` over this test's slice).
fn run_issue_rows(issue: &str, pick: impl Fn(&str) -> bool, name: &str) {
    let mut tally = Tally::new(KNOWN);
    let rows: Vec<CaseN> = PART_1
        .iter()
        .filter(|s| s.issue == issue && pick(s.case.id))
        .map(|s| s.case)
        .collect();
    assert!(!rows.is_empty(), "no rows for {issue}");
    table_n(&rows, |_| true, &mut tally);
    let report = tally.report(name);
    println!("{report}");
    assert!(tally.clean(), "{report}");
    let stale: Vec<&str> = tally
        .unused()
        .into_iter()
        .filter(|k| rows.iter().any(|c| c.id == *k))
        .collect();
    assert!(
        stale.is_empty(),
        "known entries that met their rows unused: {stale:?}"
    );
}

fn run_issue(issue: &str, name: &str) {
    run_issue_rows(issue, |_| true, name);
}

/// #13730's half-width control (r 5): fast, so in the quick tier.
const CYL_HALF_WIDTH: &str = "13730-g2-rim-half-width-control";

#[test]
fn g2_rounds_on_a_rounded_rectangle_and_between_leaning_end_faces_meet_their_truths() {
    run_issue("#2708", "reported: F10 G2, #2708");
}

#[test]
fn g2_rounds_on_a_plates_circular_edges_meet_their_bounds() {
    run_issue("#13383", "reported: F10 G2, #13383");
}

/// About 20 minutes: the march along the r 9.99 rim stalls only after a long run.
#[test]
#[ignore = "wide sweep: CI's slow tier"]
fn wide_a_g2_round_just_short_of_a_cylinders_full_width_meets_its_bounds() {
    run_issue_rows(
        "#13730",
        |id| id != CYL_HALF_WIDTH,
        "reported: F10 G2, #13730 r 9.99",
    );
}

#[test]
fn a_g2_round_on_half_a_cylinders_width_meets_its_bounds() {
    run_issue_rows(
        "#13730",
        |id| id == CYL_HALF_WIDTH,
        "reported: F10 G2, #13730 r 5",
    );
}

#[test]
fn g2_rounds_set_back_at_a_box_corner_meet_their_bounds() {
    run_issue("#14427", "reported: F10 G2, #14427");
}

#[test]
fn g2_rounds_on_a_notchs_inside_edge_meet_their_bounds_at_every_radius() {
    run_issue("#21178", "reported: F10 G2, #21178");
}

#[test]
fn the_setback_options_name_the_edges_of_the_rows_box() {
    let b = box40().unwrap();
    let o = sb_reported();
    let v = vertex_at(&b, CORNER).unwrap();
    for (s, &q) in o.setbacks.iter().zip(CORNER_EDGES) {
        assert_eq!(s.edge, edge_at(&b, q), "the edge through {q:?}");
        assert_eq!(s.vertex, Some(v));
    }
    assert_eq!(o.setbacks.len(), 3);
}

#[test]
fn the_g2_closed_forms_agree_with_a_second_derivation() {
    let close = |a: f64, b: f64, what: &str| {
        assert!(
            (a - b).abs() <= 1e-11 * b.abs().max(1.0),
            "{what}: {a} != {b}"
        );
    };
    // the leaning prism's round by the spandrel's moment about the back face: a square end
    // plus `cot β` times the moment at each end, `cot β = 1/3` (the end face's run in x per
    // unit depth)
    close(
        lean_round_r3(),
        lean_v0()
            - straight_round(3.0, 40.0)
            - 2.0 / 3.0 * crate::suite::truth::spandrel_moment(3.0),
        "leaning round by moment",
    );
    // the notch's segment by quadrature of the chord, `x = R cos θ`
    let t0 = fmath::acos(5.0 / NOTCH_R);
    close(
        notch_v0(),
        PI * NOTCH_R * NOTCH_R * 30.0
            - 4.0
                * integral(
                    |t| chord(NOTCH_R * fmath::cos(t)) * NOTCH_R * fmath::sin(t),
                    0.0,
                    t0,
                ),
        "notch volume by quadrature",
    );
    // the notch's round in the other order: at the height `s` over the floor the spandrel
    // runs from the wall `x = 5` to `5 + r − √(r² − (r − s)²)`, and the chord's integral
    // has the antiderivative `x √(R² − x²) + R² asin(x/R)`; `s = r (1 − cos ψ)`
    for r in [1.0_f64, 2.0] {
        let big = NOTCH_R * NOTCH_R;
        let f = |x: f64| x * (big - x * x).sqrt() + big * fmath::asin(x / NOTCH_R);
        let by_z = integral(
            |psi| {
                let s = fmath::sin(psi);
                (f(5.0 + r - r * s) - f(5.0)) * r * s
            },
            0.0,
            FRAC_PI_2,
        );
        close(notch_round(r) - notch_v0(), by_z, "notch round by height");
    }
    // the corner's union of prisms and cube by inclusion and exclusion over the cube's three
    // `3 × 3 × s` prism pieces (pairwise in `3 × 3 × 3`, all three in `3³`)
    let s = SB_REPORTED;
    let prisms = 9.0 * 90.0 - 3.0 * 27.0 + 27.0;
    let inside = 3.0 * 9.0 * s - 3.0 * 27.0 + 27.0;
    close(
        24000.0 - corner_bounds(s).0,
        prisms + s * s * s - inside,
        "corner union",
    );
    // a circular round's truth lies in its G2 twin's bounds (its section is one of those
    // the bounds hold)
    let inside_of = |v: f64, lo: f64, hi: f64, what: &str| {
        assert!(lo < v && v < hi, "{what}: {v} not in [{lo}, {hi}]");
    };
    inside_of(lean_round_r3(), lean_g2_r3_lo(), lean_g2_r3_hi(), "lean");
    inside_of(rr_round_r3(), rr_g2_r3_lo(), rr_g2_r3_hi(), "loop");
    inside_of(
        plate_rim_round_r2(),
        plate_rim_g2_r2_lo(),
        plate_rim_g2_r2_hi(),
        "boss rim",
    );
    inside_of(cyl_round_r999(), cyl_g2_r999_lo(), cyl_g2_r999_hi(), "rim");
    inside_of(
        notch_round_r1(),
        notch_g2_r1_lo(),
        notch_g2_r1_hi(),
        "notch 1",
    );
    inside_of(
        notch_round_r2(),
        notch_g2_r2_lo(),
        notch_g2_r2_hi(),
        "notch 2",
    );
    // every bounded row's bounds are ordered
    for c in cases() {
        if let Expect::Bounds { lo, hi } = c.expect {
            assert!(lo() < hi(), "{}: bounds out of order", c.id);
        }
    }
}

#[test]
fn every_g2_row_names_its_issue_and_every_known_entry_covers_a_case() {
    let mut seen = std::collections::BTreeSet::new();
    for s in PART_1 {
        assert!(
            seen.insert(s.case.id),
            "{} is in the table twice",
            s.case.id
        );
        let n = s.issue.trim_start_matches('#');
        assert!(
            s.case.id.starts_with(&format!("{n}-")),
            "{}: the id does not start with its issue {}",
            s.case.id,
            s.issue
        );
        assert_eq!(s.group, "F10", "{}", s.case.id);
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

// ---- telling G2 from a circle: the bend at the feet ----------------------------------------

/// A foot of a probed round and the principal curvatures `[k1, k2]` (`k1 >= k2`, 1/mm,
/// convex positive out of the material) its made face has there: the G2 section's are the
/// support's own (G2 contact), the circle's are its twin's closed form.
struct Foot {
    at: [f64; 3],
    g2: [f64; 2],
    circle: [f64; 2],
}

/// One probe: a row's body and picks, read with the G2 section and with the circle.
struct Probe {
    row: &'static str,
    body: fn() -> Result<Brep, String>,
    picks: &'static [[f64; 3]],
    size: f64,
    opts: fn() -> BlendOptions,
    feet: &'static [Foot],
}

/// A plane foot of a convex round `r`: the circle bends `1/r` across, 0 along.
const fn flat_convex(at: [f64; 3], r: f64) -> Foot {
    Foot {
        at,
        g2: [0.0, 0.0],
        circle: [1.0 / r, 0.0],
    }
}

/// A plane foot of a concave round `r`: the circle bends `-1/r` across.
const fn flat_concave(at: [f64; 3], r: f64) -> Foot {
    Foot {
        at,
        g2: [0.0, 0.0],
        circle: [0.0, -1.0 / r],
    }
}

/// How far a probed curvature may stray from its closed form, 1/mm: a two-thousandth of the
/// smallest circle's bend probed (`1/5`). scx's G2 faces read within about `1e-6` of it.
const BEND_TOL: f64 = 1e-4;

/// One probe per family: the straight edges (#2708's box control, its leaning edge and its
/// rounded rectangle's sides), the circular rims (#13383's boss rim, bore rim and root,
/// #13730's half-width rim), #14427's set-back corner and #21178's notch.
const PROBES: &[Probe] = &[
    Probe {
        row: "2708-g2-square-end-faces-control",
        body: box40,
        picks: BOX_FRONT,
        size: 3.0,
        opts,
        feet: &[
            flat_convex([20.0, 3.0, 20.0], 3.0),
            flat_convex([20.0, 0.0, 17.0], 3.0),
        ],
    },
    Probe {
        row: "2708-g2-leaning-end-faces",
        body: leaning,
        picks: LEAN_EDGE,
        size: 3.0,
        opts,
        feet: &[flat_convex([30.0, 27.0, 10.0], 3.0)],
    },
    Probe {
        row: "2708-g2-on-a-rounded-rectangle",
        body: rounded_rect,
        picks: RR_LOOP,
        size: 3.0,
        opts,
        feet: &[flat_convex([50.0, 3.0, 10.0], 3.0)],
    },
    // the boss rim, R 12, r 2: the top foot on the plane at radius 10; the side foot on the
    // boss's cylinder (1/12 round), where the circle's torus bends 1/2 across
    Probe {
        row: "13383-g2-boss-top-rim-r2",
        body: plate13383,
        picks: BOSS_RIM,
        size: 2.0,
        opts,
        feet: &[
            flat_convex([30.0, 25.0, 22.0], 2.0),
            Foot {
                at: [28.0, 25.0, 20.0],
                g2: [1.0 / 12.0, 0.0],
                circle: [0.5, 1.0 / 12.0],
            },
        ],
    },
    // the bore rim, R 6, r 2: the wall seen from the material bends -1/6 round; the circle's
    // torus at its inner equator, 1/2 across and -1/6 along
    Probe {
        row: "13383-g2-bore-top-rim",
        body: plate13383,
        picks: BORE_RIM,
        size: 2.0,
        opts,
        feet: &[
            flat_convex([32.0, 25.0, 22.0], 2.0),
            Foot {
                at: [34.0, 25.0, 20.0],
                g2: [0.0, -1.0 / 6.0],
                circle: [0.5, -1.0 / 6.0],
            },
        ],
    },
    // the root, concave: on the plate at radius 14; on the boss's cylinder at z 10, where
    // the circle's torus (material outside its tube) bends -1/2 across and 1/12 along
    Probe {
        row: "13383-g2-boss-root",
        body: plate13383,
        picks: BOSS_ROOT,
        size: 2.0,
        opts,
        feet: &[
            flat_concave([26.0, 25.0, 8.0], 2.0),
            Foot {
                at: [28.0, 25.0, 10.0],
                g2: [1.0 / 12.0, 0.0],
                circle: [1.0 / 12.0, -0.5],
            },
        ],
    },
    Probe {
        row: CYL_HALF_WIDTH,
        body: cyl13730,
        picks: CYL_RIM,
        size: 5.0,
        opts,
        feet: &[
            flat_convex([0.0, 5.0, 20.0], 5.0),
            Foot {
                at: [0.0, 10.0, 15.0],
                g2: [0.1, 0.0],
                circle: [0.2, 0.1],
            },
        ],
    },
    // the round along x at the corner, away from the fill; and the upright round's foot
    Probe {
        row: "14427-g2-corner-set-back-3.5595",
        body: box40,
        picks: CORNER_EDGES,
        size: 3.0,
        opts: sb_reported,
        feet: &[
            flat_convex([20.0, 27.0, 20.0], 3.0),
            flat_convex([40.0, 27.0, 10.0], 3.0),
        ],
    },
    Probe {
        row: "21178-g2-notch-top-r2",
        body: notched_top,
        picks: NOTCH_TOP_EDGE,
        size: 2.0,
        opts,
        feet: &[
            flat_concave([7.0, 0.0, 26.0], 2.0),
            flat_concave([5.0, 0.0, 28.0], 2.0),
        ],
    },
];

/// The principal curvatures `[k1, k2]` of the faces `made` at `q`: of every made face whose
/// surface passes within `1e-6` of `q`, which must agree.
fn bend_at(body: &Brep, made: &[scx_brep::FaceId], q: [f64; 3]) -> Result<[f64; 2], String> {
    let p = Point3::new(q[0], q[1], q[2]);
    let mut got: Vec<[f64; 2]> = Vec::new();
    for &f in made {
        let read = scx_bodyq::principal_curvatures(
            body,
            f,
            p,
            &mut scx_num::budget::Budget::unlimited(),
            &scx_num::budget::Stop::new(),
        );
        if let Ok(k) = read
            && (k.point - p).length() < 1e-6
        {
            got.push([k.k1, k.k2]);
        }
    }
    let Some(&first) = got.first() else {
        return Err(format!("no made face passes through {q:?}"));
    };
    if got
        .iter()
        .any(|k| (k[0] - first[0]).abs() > BEND_TOL || (k[1] - first[1]).abs() > BEND_TOL)
    {
        return Err(format!("the made faces at {q:?} disagree: {got:?}"));
    }
    Ok(first)
}

/// What `probe` with `kind` gives at each foot, against `want` (the foot's G2 or circle
/// truth); `Err` names the first foot off its truth, or the refusal.
fn probe_feet(
    probe: &Probe,
    kind: Kind,
    want: impl Fn(&Foot) -> [f64; 2],
) -> Result<Vec<String>, String> {
    let body = (probe.body)()?;
    let asks = crate::suite::run::asks(&body, probe.picks, kind, probe.size)?;
    let done =
        crate::suite::run::blend_raw(&body, &asks, &(probe.opts)(), crate::suite::run::BUDGET)
            .map_err(|e| format!("{} {}: refused: {e}", probe.row, kind.name()))?;
    let made: Vec<scx_brep::FaceId> = done.made.iter().map(scx_blend::MadeFace::face).collect();
    let mut lines = Vec::new();
    for foot in probe.feet {
        let k = bend_at(&done.done.body, &made, foot.at)?;
        let w = want(foot);
        let line = format!(
            "{} {} at {:?}: [{:.6}, {:.6}], truth [{:.6}, {:.6}]",
            probe.row,
            kind.name(),
            foot.at,
            k[0],
            k[1],
            w[0],
            w[1]
        );
        if (k[0] - w[0]).abs() > BEND_TOL || (k[1] - w[1]).abs() > BEND_TOL {
            return Err(line);
        }
        lines.push(line);
    }
    Ok(lines)
}

#[test]
fn g2_sections_bend_as_their_supports_at_the_feet_and_circles_do_not() {
    let mut faults = Vec::new();
    for probe in PROBES {
        assert!(
            PART_1.iter().any(|s| s.case.id == probe.row),
            "{}: not a row",
            probe.row
        );
        for (kind, want) in [
            (Kind::G2, (|f: &Foot| f.g2) as fn(&Foot) -> [f64; 2]),
            (Kind::Round, |f: &Foot| f.circle),
        ] {
            match probe_feet(probe, kind, want) {
                Ok(lines) => lines.iter().for_each(|l| println!("{l}")),
                Err(e) => {
                    println!("OFF {e}");
                    faults.push(e);
                }
            }
        }
    }
    assert!(faults.is_empty(), "{faults:#?}");
}

#[test]
fn every_probe_tells_its_g2_truth_from_its_circle() {
    for probe in PROBES {
        for foot in probe.feet {
            let gap = (foot.g2[0] - foot.circle[0])
                .abs()
                .max((foot.g2[1] - foot.circle[1]).abs());
            assert!(
                gap > 25.0 * BEND_TOL,
                "{} at {:?}: G2 and circle differ by {gap} only",
                probe.row,
                foot.at
            );
        }
    }
}
