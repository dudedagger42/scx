// Written for solidcorex. Apache-2.0.
//! Family I, groups F4 and F5 (plan 3.9; the issues split between them as blend-track
//! DESIGN.md's table does): a round's rail that must be trimmed where it meets another face's
//! edge (F4), and a closed surface's seam, or a split line, inside the band a round takes
//! (F5). Each row is a stand-in, the smallest synthetic body that shows the geometry a public
//! issue's text describes:
//!
//! - F4: a round on a step whose riser is lower than the round (the rail runs into the
//!   concave corner below it, or lands exactly on it); a slot's rim round on a web narrower
//!   than two bands; chamfers and a round on a rounded rectangle's top loop up to, at and past
//!   its corner radius (the conical chamfers' top rails shrink to the corners' axes); a round
//!   at a radius a few zones wide (these rows gate on the healed face count only: the round
//!   takes about 3e-8 mm³, 5e-12 of the box, far under the volume's tolerance); the outline loop of a prism's
//!   end face, its corners turned; a barrel's rim (a sphere band) rounded whole and as a ring
//!   of six edges split through the axis.
//! - F5: a boss's foot round, concentric and with the boss off centre until its foot circle
//!   touches the base's rim (the maintainer's reading of the report's design, in the issue's
//!   comments: the boss stands 7.5 off centre and the shell and cut play no part); rounds on
//!   a bored sphere's rim (the bore's and the band's seams, and planes through the axis, cross
//!   the round), on a bore of 15 where 6 cannot fit (a synthetic boundary case: the report's
//!   part, a sphere cut off its centre by a cylinder, is rebuilt in its comments with room up
//!   to 7.52) and on one of 7 where the report's 6 and 8 fit; a
//!   cylinder's rim round beside a notch, the wall's seam inside, on and just outside the
//!   notch; a socket's rim round where the channel above it has its seam on a sliver.
//!
//! Recipes: synthetic stand-ins from the public text of the issues each row names (read with
//! `gh issue view`, and `-R tangency-labs/solidcore` for `core#N`); no reporter file, name,
//! part or attachment coordinate is in any of them. Truths are closed forms derived here or
//! in `suite::truth`, or closed-form bounds; never a kernel's output. The bodies of
//! revolution are built by `scx_make::revolve` and their truths are Pappus's, by Green's
//! theorem on the section's lines and arcs ([`swept`]); a second derivation by triangle,
//! sector and segment centroids checks them. The table is piece SX-17 (#3462 #3982 #12127
//! #16404 #17224 #18376 #21939 core#3245 core#3311 core#3422).
//!
//! Not written: a chamfer on one straight piece of a tangent chain alone (#12127's
//! `tangent_chain: false` row): the suite's picks always ask a pick's whole smooth run.
//!
//! `KNOWN` measured at scx `59563c0e47a609df98ed7aafd9ad393138411985` (the suite's base on
//! the fork's `blend-suite` branch).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI};

use scx_blend::{BlendOptions, TurnChoice};
use scx_boolean::BooleanOp;
use scx_brep::Brep;
use scx_brep::op::PlainCx;
use scx_make::{Turn, revolve};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{self, Region, Segment, Span};
use scx_testkit::relations::Known;

use crate::suite::alter::Alter;
use crate::suite::bodies::{block_at, combine, cylinder_at, prism_in};
use crate::suite::judge::{CaseN, Expect, Tally, table_n};
use crate::suite::run::{Kind, doc, mm, vol};
use crate::suite::truth::{
    integral, mitre_turn, ring_chamfer, ring_round, spandrel, straight_chamfer, straight_round,
};

/// One stand-in: the issue it stands in for, its group and what its body shows, and the case.
pub(crate) struct Standin {
    /// `#N` (a SolidCraft issue) or `core#N`.
    pub issue: &'static str,
    /// The issue group of plan 3.9: `F4` (rail trim) or `F5` (a seam inside the round).
    pub group: &'static str,
    /// What the body and the ask show, from the issue's text.
    pub what: &'static str,
    /// The case.
    pub case: CaseN,
}

// ---- sections in the (rho, z) half-plane ---------------------------------------------------

/// A piece of a section's boundary in the `(rho, z)` half-plane, from the end of the piece
/// before it.
#[derive(Clone, Copy)]
enum Piece {
    /// A straight line to this point.
    To([f64; 2]),
    /// An arc about `centre` to `to`, counter-clockwise when `ccw`.
    Arc {
        centre: [f64; 2],
        to: [f64; 2],
        ccw: bool,
    },
}

/// The angles an arc piece runs between, from `p` about `c` to `q`, the end unwrapped so the
/// arc runs the asked way (less than a whole turn).
fn arc_angles(p: [f64; 2], c: [f64; 2], q: [f64; 2], ccw: bool) -> (f64, f64) {
    let a0 = fmath::atan2(p[1] - c[1], p[0] - c[0]);
    let mut a1 = fmath::atan2(q[1] - c[1], q[0] - c[0]);
    if ccw && a1 < a0 {
        a1 += 2.0 * PI;
    }
    if !ccw && a1 > a0 {
        a1 -= 2.0 * PI;
    }
    (a0, a1)
}

/// The volume the section bounded by `start` and `pieces` (back to `start`, counter-clockwise)
/// sweeps in a whole turn about the `z` axis: `∬ 2π ρ dA`, which Green's theorem turns into
/// `π ∮ ρ² dz`. A line from `p` to `q` gives `(q_z − p_z)(p_ρ² + p_ρ q_ρ + q_ρ²)/3`. An arc of
/// radius `r` about `c` (`ρ = c_ρ + r cos t`, `z = c_z + r sin t`, `dz = r cos t dt`) gives
/// `F(t₁) − F(t₀)` with
/// `F(t) = r (c_ρ² sin t + c_ρ r (t + sin t cos t) + r² (sin t − sin³ t / 3))`.
fn swept(start: [f64; 2], pieces: &[Piece]) -> f64 {
    let mut p = start;
    let mut sum = 0.0;
    for piece in pieces {
        match *piece {
            Piece::To(q) => {
                sum += (q[1] - p[1]) * (p[0] * p[0] + p[0] * q[0] + q[0] * q[0]) / 3.0;
                p = q;
            }
            Piece::Arc {
                centre: c,
                to: q,
                ccw,
            } => {
                let r = fmath::hypot(p[0] - c[0], p[1] - c[1]);
                let (a0, a1) = arc_angles(p, c, q, ccw);
                let f = |t: f64| {
                    let (s, co) = (fmath::sin(t), fmath::cos(t));
                    r * (c[0] * c[0] * s + c[0] * r * (t + s * co) + r * r * (s - s * s * s / 3.0))
                };
                sum += f(a1) - f(a0);
                p = q;
            }
        }
    }
    PI * sum
}

/// The section bounded by `start` and `pieces` turned a whole turn about world z by
/// `scx_make::revolve` (the region's `(x, y)` is `(ρ, z)`; the seam at angle 0, along +x).
fn turned(start: [f64; 2], pieces: &[Piece]) -> Result<Brep, String> {
    let pt = |q: [f64; 2]| Point2::new(q[0], q[1]);
    let mut p = start;
    let mut segs = Vec::new();
    for piece in pieces {
        match *piece {
            Piece::To(q) => {
                segs.push(Segment::line(pt(p), pt(q)));
                p = q;
            }
            Piece::Arc { centre, to, ccw } => {
                let sense = if ccw { Sense::Forward } else { Sense::Reversed };
                segs.push(Segment::arc(pt(centre), pt(p), pt(to), sense));
                p = to;
            }
        }
    }
    let doc = doc();
    let region = Region::new(segs, vec![], doc.resolution()).map_err(|e| format!("{e:?}"))?;
    // the frame's y axis is world z: z = -y, x = x, so y = z cross x = +z
    let axis = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .ok_or("frame")?;
    revolve(&region, &axis, Turn::Full, &mut PlainCx::new().cx(&doc))
        .map(|m| m.body)
        .map_err(|e| format!("revolve: {e:?}"))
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

fn opts() -> BlendOptions {
    BlendOptions::default()
}

fn mitre() -> BlendOptions {
    BlendOptions {
        turn: TurnChoice::Mitre,
        ..BlendOptions::default()
    }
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

// ---- #3462: a round on a step whose riser is lower than the round --------------------------

/// The step's section in `(y, z)`: the top `z = 10` back to the riser `y = 39.2`, the riser
/// down to the ledge `z = 9.2`, the ledge 0.8 wide to the back `y = 40`.
const STEP: [[f64; 2]; 6] = [
    [0.0, 0.0],
    [40.0, 0.0],
    [40.0, 9.2],
    [39.2, 9.2],
    [39.2, 10.0],
    [0.0, 10.0],
];

fn step3462_v0() -> f64 {
    30.0 * (40.0 * 9.2 + 39.2 * 0.8)
}

/// #3462's step, 30 long along x.
fn step3462() -> Result<Brep, String> {
    let f = Frame::new(
        Point3::ORIGIN,
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .ok_or("frame")?;
    let b = prism_in(&f, &STEP, 30.0)?;
    checked(b, step3462_v0(), "#3462's step")
}

/// A round `r` on the step's top edge, which runs 30 between the square end faces.
fn step3462_round(r: f64) -> f64 {
    step3462_v0() - straight_round(r, 30.0)
}

fn step3462_r05() -> f64 {
    step3462_round(0.5)
}

/// At 0.8, the riser's height, the round's rail on the riser is the riser's foot: the riser
/// is gone and the round meets the ledge at its concave edge.
fn step3462_r08() -> f64 {
    step3462_round(0.8)
}

fn step3462_c08() -> f64 {
    step3462_v0() - straight_chamfer(0.8, 0.8, 30.0)
}

/// The riser is 0.8 high: past it a round's or chamfer's band on the riser runs into the
/// ledge below.
fn riser() -> f64 {
    0.8
}

fn just_under_riser() -> f64 {
    0.8 * (1.0 - 1e-3)
}

// ---- #3982: a slot's rim on a thin web -----------------------------------------------------

/// The slot: a stadium through the plate 50 × 30 × 3, its straight sides 20 long from x 15 to
/// 35, its ends half circles of radius 2 about (15, 3) and (35, 3); so the web between the
/// slot and the plate's front face `y = 0` is 1 wide.
fn slot3982_v0() -> f64 {
    3.0 * (50.0 * 30.0 - (20.0 * 4.0 + PI * 4.0))
}

fn plate3982() -> Result<Brep, String> {
    let doc = doc();
    let outer = vec![
        Segment::line(pt(0.0, 0.0), pt(50.0, 0.0)),
        Segment::line(pt(50.0, 0.0), pt(50.0, 30.0)),
        Segment::line(pt(50.0, 30.0), pt(0.0, 30.0)),
        Segment::line(pt(0.0, 30.0), pt(0.0, 0.0)),
    ];
    let slot = vec![
        Segment::line(pt(15.0, 1.0), pt(35.0, 1.0)),
        Segment::arc(pt(35.0, 3.0), pt(35.0, 1.0), pt(35.0, 5.0), Sense::Forward),
        Segment::line(pt(35.0, 5.0), pt(15.0, 5.0)),
        Segment::arc(pt(15.0, 3.0), pt(15.0, 5.0), pt(15.0, 1.0), Sense::Forward),
    ];
    let region = Region::new(outer, vec![slot], doc.resolution()).map_err(|e| format!("{e:?}"))?;
    let b = made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(3.0)), &doc)
        .map(|m| m.body)
        .map_err(|e| format!("{e:?}"))?;
    checked(b, slot3982_v0(), "#3982's plate")
}

/// A round `r` on the slot's top loop: its two straight sides (20 each) and its two half
/// circles, a hole's rim of radius 2 (the material outside it, so the spandrel's centroid
/// lies `c(r)` outside the rim: `truth::ring_round` with `convex` false).
fn slot3982_loop(r: f64) -> f64 {
    straight_round(r, 40.0) + ring_round(2.0, r, false, 2.0 * PI)
}

fn slot3982_r1() -> f64 {
    slot3982_v0() - slot3982_loop(1.0)
}

fn slot3982_r05() -> f64 {
    slot3982_v0() - slot3982_loop(0.5)
}

/// The slot's loop and the plate's front top edge (50, between square ends) at 0.3: the two
/// bands leave 0.4 of the web between them.
fn slot3982_both_r03() -> f64 {
    slot3982_v0() - slot3982_loop(0.3) - straight_round(0.3, 50.0)
}

/// The web is 1 wide: two bands on it meet at half that.
fn half_web() -> f64 {
    0.5
}

fn just_under_half_web() -> f64 {
    0.5 * (1.0 - 1e-3)
}

// ---- #12127: chamfers on a rounded rectangle's top loop ------------------------------------

/// The rounded rectangle: 40 × 20, its corners rounded 2.5, 10 high.
const RR_W: f64 = 40.0;
const RR_D: f64 = 20.0;
const RR_R: f64 = 2.5;
const RR_H: f64 = 10.0;

/// The plan's area: the rectangle less four corner spandrels.
fn rr_area() -> f64 {
    RR_W * RR_D - 4.0 * spandrel(RR_R)
}

fn rr_v0() -> f64 {
    RR_H * rr_area()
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
    checked(b, rr_v0(), "#12127's rounded rectangle")
}

/// What an equal chamfer `d <= R` on the whole top loop takes. At the height `s` above the
/// chamfer's foot on the wall (`z = H − d + s`) the section left is the plan inset by `s`:
/// the rectangle `(W − 2s)(D − 2s)` with its corners rounded `R − s`, so the chamfer takes
/// the plan less it, `2s (W + D − (4 − π) R) − π s²`, and integrated over `s` from 0 to `d`:
/// `d² (W + D − (4 − π) R) − π d³ / 3`. (Its second
/// derivation, the straight chamfers and four conical quarter rings, is in the test below.)
fn rr_chamfer_taken(d: f64) -> f64 {
    d * d * (RR_W + RR_D - (4.0 - PI) * RR_R) - PI * d * d * d / 3.0
}

fn rr_c2() -> f64 {
    rr_v0() - rr_chamfer_taken(2.0)
}

fn rr_c249() -> f64 {
    rr_v0() - rr_chamfer_taken(2.49)
}

/// At the corner radius the conical chamfers' top rails shrink to the corners' axes.
fn rr_c25() -> f64 {
    rr_v0() - rr_chamfer_taken(RR_R)
}

/// A round `r < R` on the top loop: the straight sides (35 and 15, twice) and four convex
/// quarter rims of radius `R`.
fn rr_round(r: f64) -> f64 {
    rr_v0()
        - straight_round(r, 2.0 * (RR_W - 2.0 * RR_R) + 2.0 * (RR_D - 2.0 * RR_R))
        - 4.0 * ring_round(RR_R, r, true, FRAC_PI_2)
}

fn rr_r249() -> f64 {
    rr_round(2.49)
}

/// A chamfer `d` past the corner radius, which the report expects to build: its foot on the
/// top face is the plan inset by `d`, a sharp-cornered rectangle. However the corners are
/// made, the chamfer takes at least the straight sides' triangles `d²/2` (35 and 15 long,
/// twice) and at most everything above its foot outside that rectangle,
/// `d (A₀ − (W − 2d)(D − 2d))`.
fn rr_c3_lo() -> f64 {
    let d = 3.0;
    rr_v0() - d * (rr_area() - (RR_W - 2.0 * d) * (RR_D - 2.0 * d))
}

fn rr_c3_hi() -> f64 {
    rr_v0()
        - straight_chamfer(
            3.0,
            3.0,
            2.0 * (RR_W - 2.0 * RR_R) + 2.0 * (RR_D - 2.0 * RR_R),
        )
}

// ---- #16404: a boss's foot round where the base's top face narrows ---------------------------

/// The base: a cylinder of radius 25, 15 high; the boss: radius 17.5, 25 high on it, its axis
/// `e` from the base's in y.
fn boss16404(e: f64) -> Result<Brep, String> {
    let b = combine(
        &cylinder_at([0.0; 3], 25.0, 15.0)?,
        &cylinder_at([0.0, e, 15.0], 17.5, 25.0)?,
        BooleanOp::Union,
    )?;
    checked(b, boss16404_v0(), "#16404's base and boss")
}

/// The boss stands wholly on the base's top, wherever its axis.
fn boss16404_v0() -> f64 {
    PI * (625.0 * 15.0 + 17.5 * 17.5 * 25.0)
}

fn boss16404_concentric() -> Result<Brep, String> {
    boss16404(0.0)
}

/// The foot circle 2 inside the base's rim at its nearest (25 − 17.5 − 5.5).
fn boss16404_off55() -> Result<Brep, String> {
    boss16404(5.5)
}

/// The foot circle touching the base's rim at one point (17.5 + 7.5 = 25): the base's top
/// face narrows to nothing there.
fn boss16404_off75() -> Result<Brep, String> {
    boss16404(7.5)
}

/// The concave foot round `r` all round the boss: by Pappus, its centroid `c(r)` outside the
/// boss's radius 17.5 (`truth::ring_round` with `convex` false); the round adds it. Where the
/// base's top is at least `r` wide all round, the axis's offset does not change it.
fn boss16404_round(r: f64) -> f64 {
    boss16404_v0() + ring_round(17.5, r, false, 2.0 * PI)
}

fn boss16404_r2() -> f64 {
    boss16404_round(2.0)
}

fn boss16404_r15() -> f64 {
    boss16404_round(1.5)
}

/// Where the top face narrows to nothing, the round must taper there: it adds material, and
/// no more than the full ring would. These bounds do not tell a taper from a full ring that
/// hangs past the rim (that adds exactly the upper bound): I1 and the bounds are the gate.
fn boss16404_taper_lo() -> f64 {
    boss16404_v0()
}

fn boss16404_taper_hi() -> f64 {
    boss16404_round(2.0)
}

// ---- #17224: a round on a bored sphere's rim -------------------------------------------------

/// The bored sphere: radius 25 less a coaxial bore of radius `b` along z, so its rims are
/// the circles of radius `b` at `z = ±z₀`, `z₀ = √(625 − b²)`, and the sphere is a band with
/// no pole. The bores are 15 (`z₀` 20) and 7 (`z₀` 24).
fn bored_section(b: f64) -> ([f64; 2], [Piece; 2]) {
    let z0 = (625.0 - b * b).sqrt();
    (
        [b, -z0],
        [
            Piece::Arc {
                centre: [0.0, 0.0],
                to: [b, z0],
                ccw: true,
            },
            Piece::To([b, -z0]),
        ],
    )
}

fn bored(b: f64) -> Result<Brep, String> {
    let (s, p) = bored_section(b);
    checked(turned(s, &p)?, bored_v0(b), "#17224's bored sphere")
}

fn bored_v0(b: f64) -> f64 {
    let (s, p) = bored_section(b);
    swept(s, &p)
}

fn bored17224() -> Result<Brep, String> {
    bored(15.0)
}

fn bored17224_narrow() -> Result<Brep, String> {
    bored(7.0)
}

/// The section a round `r` takes off the top rim `P = (b, z₀)`: the ball touches the bore
/// (its centre at `ρ = b + r`) and the sphere from inside (`25 − r` from the centre), so its
/// centre is `C = (b + r, √((25 − r)² − (b + r)²))`, the bore's touch `(b, C_z)` and the
/// sphere's `C · 25 / (25 − r)`. The loop: down the bore from `P`, over the ball's top to the
/// sphere, up the sphere to `P`. The ball fits up to `25 − r = b + r`, where `C_z = 0`: 5 in
/// the bore of 15, 9 in the bore of 7.
fn bored_round_section(b: f64, r: f64) -> ([f64; 2], [Piece; 3]) {
    let z0 = (625.0 - b * b).sqrt();
    let c = [b + r, ((25.0 - r) * (25.0 - r) - (b + r) * (b + r)).sqrt()];
    let k = 25.0 / (25.0 - r);
    (
        [b, z0],
        [
            Piece::To([b, c[1]]),
            Piece::Arc {
                centre: c,
                to: [k * c[0], k * c[1]],
                ccw: false,
            },
            Piece::Arc {
                centre: [0.0, 0.0],
                to: [b, z0],
                ccw: true,
            },
        ],
    )
}

fn bored_round(b: f64, r: f64) -> f64 {
    let (s, p) = bored_round_section(b, r);
    bored_v0(b) - swept(s, &p)
}

fn bored17224_r2() -> f64 {
    bored_round(15.0, 2.0)
}

fn bored17224_r45() -> f64 {
    bored_round(15.0, 4.5)
}

fn bored17224_narrow_r6() -> f64 {
    bored_round(7.0, 6.0)
}

fn bored17224_narrow_r8() -> f64 {
    bored_round(7.0, 8.0)
}

/// The largest ball that touches the bore and the sphere: `25 − r = 15 + r`.
fn five() -> f64 {
    5.0
}

fn just_under_five() -> f64 {
    5.0 * (1.0 - 1e-3)
}

// ---- core#3422: a round on a barrel's rim ---------------------------------------------------

/// The barrel: a sphere of radius 20 between the planes `z = ±16`, its rims circles of radius
/// 12 and its sphere a band with no pole.
fn barrel_section() -> ([f64; 2], [Piece; 4]) {
    (
        [0.0, -16.0],
        [
            Piece::To([12.0, -16.0]),
            Piece::Arc {
                centre: [0.0, 0.0],
                to: [12.0, 16.0],
                ccw: true,
            },
            Piece::To([0.0, 16.0]),
            Piece::To([0.0, -16.0]),
        ],
    )
}

fn barrel3422() -> Result<Brep, String> {
    let (s, p) = barrel_section();
    checked(turned(s, &p)?, barrel3422_v0(), "core#3422's barrel")
}

fn barrel3422_v0() -> f64 {
    let (s, p) = barrel_section();
    swept(s, &p)
}

/// The section a round `r` takes off the top rim `P = (12, 16)`: the ball under the top
/// (its centre at `z = 16 − r`) touching the sphere from inside (`20 − r` from the centre),
/// so `C = (√((20 − r)² − (16 − r)²), 16 − r)`, the top's touch `(C_ρ, 16)` and the sphere's
/// `C · 20 / (20 − r)`. The loop: along the top from `P` inward, round the ball to the sphere,
/// up the sphere to `P`.
fn barrel_round_section(r: f64) -> ([f64; 2], [Piece; 3]) {
    let c = [
        ((20.0 - r) * (20.0 - r) - (16.0 - r) * (16.0 - r)).sqrt(),
        16.0 - r,
    ];
    let k = 20.0 / (20.0 - r);
    (
        [12.0, 16.0],
        [
            Piece::To([c[0], 16.0]),
            Piece::Arc {
                centre: c,
                to: [k * c[0], k * c[1]],
                ccw: false,
            },
            Piece::Arc {
                centre: [0.0, 0.0],
                to: [12.0, 16.0],
                ccw: true,
            },
        ],
    )
}

fn barrel3422_r1() -> f64 {
    let (s, p) = barrel_round_section(1.0);
    barrel3422_v0() - swept(s, &p)
}

/// The barrel's band split by the three planes through its axis at 15°, 75° and 135°, so its
/// top rim is six arcs (seven with the seam's vertex at 0°). A plane splits only the face it
/// names: the second and third planes each cut both pieces the one before left.
const BARREL_SPLITS: &[Alter] = &[
    Alter::Plane {
        face_at: [-20.0, 0.0, 0.0],
        origin: [0.0, 0.0, 0.0],
        normal: [-0.258_819_045_102_520_74, 0.965_925_826_289_068_3, 0.0],
    },
    Alter::Plane {
        face_at: [-5.176_380_902_050_415, 19.318_516_525_781_366, 0.0],
        origin: [0.0, 0.0, 0.0],
        normal: [-0.965_925_826_289_068_3, 0.258_819_045_102_520_74, 0.0],
    },
    Alter::Plane {
        face_at: [5.176_380_902_050_415, -19.318_516_525_781_366, 0.0],
        origin: [0.0, 0.0, 0.0],
        normal: [-0.965_925_826_289_068_3, 0.258_819_045_102_520_74, 0.0],
    },
    Alter::Plane {
        face_at: [-19.318_516_525_781_366, 5.176_380_902_050_415, 0.0],
        origin: [0.0, 0.0, 0.0],
        normal: [-1.0, -1.0, 0.0],
    },
    Alter::Plane {
        face_at: [19.318_516_525_781_366, -5.176_380_902_050_415, 0.0],
        origin: [0.0, 0.0, 0.0],
        normal: [-1.0, -1.0, 0.0],
    },
];

// ---- #18376: a rim round beside a notch at the wall's seam -----------------------------------

/// The area of the disc of radius `a` about the origin that the disc of radius `b` about a
/// point `d` from it covers (`|a − b| < d < a + b`): each disc's sector to the two crossing
/// points less the kite between the centres and those points,
/// `b² acos((d² + b² − a²)/(2db)) + a² acos((d² + a² − b²)/(2da)) − ½ √((−d+a+b)(d+a−b)(d−a+b)(d+a+b))`.
fn lens(a: f64, b: f64, d: f64) -> f64 {
    let kite = ((-d + a + b) * (d + a - b) * (d - a + b) * (d + a + b)).sqrt() / 2.0;
    b * b * fmath::acos((d * d + b * b - a * a) / (2.0 * d * b))
        + a * a * fmath::acos((d * d + a * a - b * b) / (2.0 * d * a))
        - kite
}

/// The cylinder: radius 30, 25 high, its wall's seam along +x. The notch: a cylinder of
/// radius 1.9 centred on the rim at the angle `t`, cut 12.5 down from the top.
fn notched18376(t: f64) -> Result<Brep, String> {
    let at = [30.0 * fmath::cos(t), 30.0 * fmath::sin(t), 12.5];
    let b = combine(
        &cylinder_at([0.0; 3], 30.0, 25.0)?,
        &cylinder_at(at, 1.9, 13.0)?,
        BooleanOp::Subtract,
    )?;
    checked(b, notched18376_v0(), "#18376's notched cylinder")
}

fn notched18376_v0() -> f64 {
    PI * 900.0 * 25.0 - 12.5 * lens(30.0, 1.9, 30.0)
}

/// The notch far from the seam.
fn notched18376_far() -> Result<Brep, String> {
    notched18376(PI)
}

/// The seam at the notch's centre.
fn notched18376_seam_inside() -> Result<Brep, String> {
    notched18376(0.0)
}

/// The notch turned so its circle passes `gap` outside the seam's point (30, 0): the seam
/// is `2 · 30 · sin(t/2)` from the notch's centre.
fn notch_angle(gap: f64) -> f64 {
    2.0 * fmath::asin((1.9 + gap) / 60.0)
}

fn notched18376_seam_on() -> Result<Brep, String> {
    notched18376(notch_angle(0.0))
}

/// The report's offset: the seam 2e-5 outside the notch, one tolerance of the app's.
fn notched18376_seam_2e5() -> Result<Brep, String> {
    notched18376(notch_angle(2e-5))
}

fn notched18376_seam_05() -> Result<Brep, String> {
    notched18376(notch_angle(0.5))
}

/// The rim round 1 runs from the notch round to it. Far from the notch (outside the angle
/// `β = (1.9 + 2)/29` either side of it: the notch's radius and twice the round's, on the
/// round's inner radius 29) it is the ring's section exactly; near it, it takes no more than
/// the ring and no less than nothing. So the body lies between the cylinder less the whole
/// ring (`truth::ring_round` on the convex rim) and less the ring outside that angle.
fn notched18376_lo() -> f64 {
    notched18376_v0() - ring_round(30.0, 1.0, true, 2.0 * PI)
}

fn notched18376_hi() -> f64 {
    let beta = 3.9 / 29.0;
    notched18376_v0() - ring_round(30.0, 1.0, true, 2.0 * PI - 2.0 * beta)
}

// ---- #21939: a socket's rim round under a channel with its seam on a sliver ------------------

/// The channel's axis lies 0.5 outside the face `y = 0`; its radius is 0.9.
const CH_D: f64 = 0.5;
const CH_R: f64 = 0.9;

/// The block `[−5, 5] × [0, 5] × [0, 10]`, a socket (a sphere of radius 1 about (0, 0, 5))
/// cut in its face `y = 0`, and a channel of radius 0.9 cut from the socket's centre up
/// through the top, its axis at (0, −0.5) and its seam at the angle `seam` about it.
fn socket21939(seam: f64) -> Result<Brep, String> {
    let doc = doc();
    let f = Frame::new(
        Point3::new(0.0, -CH_D, 5.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(fmath::cos(seam), fmath::sin(seam), 0.0),
    )
    .ok_or("frame")?;
    let channel = made::cylinder(&f, mm(CH_R), mm(6.0), &doc)
        .map_err(|e| format!("{e:?}"))?
        .body;
    // the ball's poles on the y axis, so the rim in the face y = 0 is its equator
    let ball = made::sphere(
        &Frame::new(
            Point3::new(0.0, 0.0, 5.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .ok_or("frame")?,
        mm(1.0),
        &doc,
    )
    .map_err(|e| format!("{e:?}"))?
    .body;
    let b = combine(
        &block_at([-5.0, 0.0, 0.0], [10.0, 5.0, 10.0])?,
        &channel,
        BooleanOp::Subtract,
    )?;
    let b = combine(&b, &ball, BooleanOp::Subtract)?;
    let v = vol(&b)?;
    let (lo, hi) = socket21939_v0_bounds();
    if v < lo || v > hi {
        return Err(format!("#21939's block measures {v}, outside [{lo}, {hi}]"));
    }
    Ok(b)
}

/// The channel's section inside the block: the segment of its circle beyond the chord `y = 0`,
/// `R² acos(d/R) − d √(R² − d²)`.
fn channel_segment() -> f64 {
    CH_R * CH_R * fmath::acos(CH_D / CH_R) - CH_D * (CH_R * CH_R - CH_D * CH_D).sqrt()
}

/// The block less the half ball `2π/3` and the channel's 5 above the socket's centre, which
/// share at most the channel's section over the ball's top 1: so the block lies between the
/// two.
fn socket21939_v0_bounds() -> (f64, f64) {
    let base = 500.0 - 2.0 * PI / 3.0 - 5.0 * channel_segment();
    (base, base + channel_segment())
}

/// The channel's seam where it lies outside the block (`y < 0`): the wall is one face.
fn socket21939_seam_out() -> Result<Brep, String> {
    socket21939(-FRAC_PI_2)
}

/// The angle about the channel's axis where its wall leaves the face `y = 0`.
fn channel_exit() -> f64 {
    fmath::asin(CH_D / CH_R)
}

/// The seam 1.38° past where the wall leaves the face: a sliver of wall between it and the
/// face (the issue's measure).
fn socket21939_seam_sliver() -> Result<Brep, String> {
    socket21939(channel_exit() + 1.38f64.to_radians())
}

/// The seam 1e-3 rad past it: a sliver a hair wide.
fn socket21939_seam_hair() -> Result<Brep, String> {
    socket21939(channel_exit() + 1e-3)
}

/// The seam in the middle of the wall, opposite the face.
fn socket21939_seam_mid() -> Result<Brep, String> {
    socket21939(FRAC_PI_2)
}

/// The rim round 0.2 takes material, no more than the square prism `r²` along its run (the
/// plan's rule for bounds): the rim's circle `2π`, and the two curves the channel cuts in the
/// ball, each on the channel's wall within the ball's top 1, so shorter than `2π · 0.9 + 2`.
fn socket21939_lo() -> f64 {
    let run = 2.0 * PI + 2.0 * (2.0 * PI * CH_R + 2.0);
    socket21939_v0_bounds().0 - 0.04 * run
}

fn socket21939_hi() -> f64 {
    socket21939_v0_bounds().1
}

// ---- core#3245: a round a few zones wide ----------------------------------------------------

fn box3245() -> Result<Brep, String> {
    block_at([0.0; 3], [10.0, 20.0, 30.0])
}

/// The box's edge at `x = 10, z = 30`, 20 long between square ends, rounded `r`. At these
/// radii the round takes about 3e-8 mm³ (5e-12 of the box), far under the volume's tolerance: the healed face
/// count (7: the round is there) is what the row gates on.
fn box3245_round(r: f64) -> f64 {
    6000.0 - straight_round(r, 20.0)
}

fn box3245_at_limit() -> f64 {
    box3245_round(8e-5 * (1.0 - 1e-6))
}

fn box3245_8e5() -> f64 {
    box3245_round(8e-5)
}

fn box3245_12e5() -> f64 {
    box3245_round(1.2e-4)
}

// ---- core#3311: the outline loop of a prism's end face ---------------------------------------

/// The outline: the rectangle `[0, 60] × [−10, 10]` with a half circle of radius 10 about
/// (60, 0) on its right; the prism 10 high.
fn outline3311() -> Result<Brep, String> {
    let segs = vec![
        Segment::line(pt(0.0, -10.0), pt(60.0, -10.0)),
        Segment::arc(
            pt(60.0, 0.0),
            pt(60.0, -10.0),
            pt(60.0, 10.0),
            Sense::Forward,
        ),
        Segment::line(pt(60.0, 10.0), pt(0.0, 10.0)),
        Segment::line(pt(0.0, 10.0), pt(0.0, -10.0)),
    ];
    let b = extruded(segs, 10.0)?;
    checked(b, outline3311_v0(), "core#3311's prism")
}

fn outline3311_v0() -> f64 {
    10.0 * (1200.0 + 50.0 * PI)
}

/// The flat end's top edge alone (20, between square ends) at 2.
fn outline3311_one() -> f64 {
    outline3311_v0() - straight_round(2.0, 20.0)
}

/// The whole top loop at 2 with mitred turns: each straight round counted to the corners
/// (20 + 60 + 60), the half ring on the convex rim of radius 10, and at each of the two square
/// turns the overlap of the two straight counts given back (`truth::mitre_turn`).
fn outline3311_mitre() -> f64 {
    outline3311_v0() - straight_round(2.0, 140.0) - ring_round(10.0, 2.0, true, PI)
        + 2.0 * mitre_turn(2.0)
}

/// The same with the default turn: each round is exact farther than `r` from a turn, and
/// takes no more than its straight count to the corner.
fn outline3311_lo() -> f64 {
    outline3311_v0() - straight_round(2.0, 140.0) - ring_round(10.0, 2.0, true, PI)
}

fn outline3311_hi() -> f64 {
    outline3311_v0() - straight_round(2.0, 140.0 - 8.0) - ring_round(10.0, 2.0, true, PI)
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

const fn altered(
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

const fn same(of: &'static str) -> Expect {
    Expect::Same { of }
}

const STEP_EDGE: &[[f64; 3]] = &[[15.0, 39.2, 10.0]];
const SLOT_LOOP: &[[f64; 3]] = &[[25.0, 1.0, 3.0]];
const SLOT_AND_FRONT: &[[f64; 3]] = &[[25.0, 1.0, 3.0], [25.0, 0.0, 3.0]];
const RR_LOOP: &[[f64; 3]] = &[[20.0, 0.0, 10.0]];
const BORED_RIM: &[[f64; 3]] = &[[-15.0, 0.0, 20.0]];
const NARROW_BORED_RIM: &[[f64; 3]] = &[[-7.0, 0.0, 24.0]];
const BARREL_RIM: &[[f64; 3]] = &[[-12.0, 0.0, 16.0]];
const NOTCHED_RIM: &[[f64; 3]] = &[[0.0, 30.0, 25.0]];
/// The socket's rim at 225° in the face, off the ball's seam at (1, 0, 5).
const SOCKET_RIM: &[[f64; 3]] = &[[-FRAC_1_SQRT_2, 0.0, 5.0 - FRAC_1_SQRT_2]];
const BOX3245_EDGE: &[[f64; 3]] = &[[10.0, 10.0, 30.0]];
const OUTLINE_END: &[[f64; 3]] = &[[0.0, 0.0, 10.0]];
const OUTLINE_LOOP: &[[f64; 3]] = &[[0.0, 0.0, 10.0], [30.0, -10.0, 10.0]];

/// The table (SX-17).
pub(crate) const PART_1: &[Standin] = &[
    // #3462
    Standin {
        issue: "#3462",
        group: "F4",
        what: "control: a round 0.5 on a step's top edge whose riser is 0.8 high",
        case: row(
            "3462-control-round-fits-the-riser",
            step3462,
            &[(STEP_EDGE, Kind::Round, 0.5)],
            volume(step3462_r05, 9),
        ),
    },
    Standin {
        issue: "#3462",
        group: "F4",
        what: "a round as large as the riser is high: its rail lands on the riser's foot, the concave edge with the ledge",
        case: row(
            "3462-round-rail-lands-on-the-concave-edge",
            step3462,
            &[(STEP_EDGE, Kind::Round, 0.8)],
            volume(step3462_r08, 8),
        ),
    },
    Standin {
        issue: "#3462",
        group: "F4",
        what: "a round 1 on the step: larger than the 0.8 riser, its band runs into the ledge below",
        case: row(
            "3462-round-into-material",
            step3462,
            &[(STEP_EDGE, Kind::Round, 1.0)],
            refused(just_under_riser, riser),
        ),
    },
    Standin {
        issue: "#3462",
        group: "F4",
        what: "a chamfer 0.8 on the step, its rail on the riser's foot",
        case: row(
            "3462-chamfer-rail-lands-on-the-concave-edge",
            step3462,
            &[(STEP_EDGE, Kind::Chamfer, 0.8)],
            volume(step3462_c08, 8),
        ),
    },
    Standin {
        issue: "#3462",
        group: "F4",
        what: "a chamfer 1 on the step: larger than the riser",
        case: row(
            "3462-chamfer-into-material",
            step3462,
            &[(STEP_EDGE, Kind::Chamfer, 1.0)],
            refused(just_under_riser, riser),
        ),
    },
    // #3982
    Standin {
        issue: "#3982",
        group: "F4",
        what: "a slot's top loop of lines and half circles rounded 1: along the 1 mm web its band on the top reaches the plate's front edge, so its rail lands on that edge",
        case: row(
            "3982-slot-rim-round",
            plate3982,
            &[(SLOT_LOOP, Kind::Round, 1.0)],
            volume(slot3982_r1, 14),
        ),
    },
    Standin {
        issue: "#3982",
        group: "F4",
        what: "control: the slot's loop alone at 0.5, its band clear of the front edge",
        case: row(
            "3982-control-slot-rim-round-clear-of-the-edge",
            plate3982,
            &[(SLOT_LOOP, Kind::Round, 0.5)],
            volume(slot3982_r05, 14),
        ),
    },
    Standin {
        issue: "#3982",
        group: "F4",
        what: "the slot's loop and the plate's front edge at 1: the 1 mm web between them holds two bands of 0.5 at most",
        case: row(
            "3982-slot-and-front-edge-on-a-thin-web",
            plate3982,
            &[(SLOT_AND_FRONT, Kind::Round, 1.0)],
            refused(just_under_half_web, half_web),
        ),
    },
    Standin {
        issue: "#3982",
        group: "F4",
        what: "control: the slot's loop and the front edge at 0.3, which the web holds",
        case: row(
            "3982-control-slot-and-front-edge-fit-the-web",
            plate3982,
            &[(SLOT_AND_FRONT, Kind::Round, 0.3)],
            volume(slot3982_both_r03, 15),
        ),
    },
    // #12127
    Standin {
        issue: "#12127",
        group: "F4",
        what: "control: a chamfer 2 on a rounded rectangle's top loop, its corners rounded 2.5",
        case: row(
            "12127-control-chamfer-under-the-corner-radius",
            rounded_rect,
            &[(RR_LOOP, Kind::Chamfer, 2.0)],
            volume(rr_c2, 18),
        ),
    },
    Standin {
        issue: "#12127",
        group: "F4",
        what: "a chamfer 2.49, just under the corner radius: the corners' conical chamfers' top rails are 0.01 from their axes",
        case: row(
            "12127-chamfer-just-under-the-corner-radius",
            rounded_rect,
            &[(RR_LOOP, Kind::Chamfer, 2.49)],
            volume(rr_c249, 18),
        ),
    },
    Standin {
        issue: "#12127",
        group: "F4",
        what: "a chamfer 2.5, the corner radius: the conical chamfers' top rails shrink to points",
        case: row(
            "12127-chamfer-at-the-corner-radius",
            rounded_rect,
            &[(RR_LOOP, Kind::Chamfer, 2.5)],
            volume(rr_c25, 18),
        ),
    },
    Standin {
        issue: "#12127",
        group: "F4",
        what: "a chamfer 3, past the corner radius: its foot on the top face comes to sharp corners (the report expects it to build)",
        case: row(
            "12127-chamfer-past-the-corner-radius",
            rounded_rect,
            &[(RR_LOOP, Kind::Chamfer, 3.0)],
            bounds(rr_c3_lo, rr_c3_hi),
        ),
    },
    Standin {
        issue: "#12127",
        group: "F4",
        what: "a round 2.49 on the same loop, just under the corner radius",
        case: row(
            "12127-round-just-under-the-corner-radius",
            rounded_rect,
            &[(RR_LOOP, Kind::Round, 2.49)],
            volume(rr_r249, 18),
        ),
    },
    // #16404
    Standin {
        issue: "#16404",
        group: "F5",
        what: "control: the foot of a boss standing concentric on a wider cylinder, rounded 2",
        case: row(
            "16404-control-concentric-boss-foot-round",
            boss16404_concentric,
            &[(&[[-17.5, 0.0, 15.0]], Kind::Round, 2.0)],
            volume(boss16404_r2, 6),
        ),
    },
    Standin {
        issue: "#16404",
        group: "F5",
        what: "the boss 5.5 off centre, the base's top 2 wide at its narrowest; rounded 1.5",
        case: row(
            "16404-offset-boss-foot-round-fits",
            boss16404_off55,
            &[(&[[-17.5, 5.5, 15.0]], Kind::Round, 1.5)],
            volume(boss16404_r15, 6),
        ),
    },
    Standin {
        issue: "#16404",
        group: "F5",
        what: "the same rounded 2: the round's rail on the top touches the base's rim at one point",
        case: row(
            "16404-offset-boss-foot-round-rail-touches-the-rim",
            boss16404_off55,
            &[(&[[-17.5, 5.5, 15.0]], Kind::Round, 2.0)],
            volume(boss16404_r2, 6),
        ),
    },
    Standin {
        issue: "#16404",
        group: "F5",
        what: "the boss 7.5 off centre (the report's design, by the maintainer's comment), its foot circle touching the base's rim: the top face narrows to a point, where the round must taper to nothing",
        case: row(
            "16404-boss-foot-touches-the-base-rim",
            boss16404_off75,
            &[(&[[-17.5, 7.5, 15.0]], Kind::Round, 2.0)],
            bounds(boss16404_taper_lo, boss16404_taper_hi),
        ),
    },
    // #17224
    Standin {
        issue: "#17224",
        group: "F5",
        what: "a sphere bored through by a coaxial cylinder, its rim rounded 2: the bore's and the band's seams cross the round",
        case: row(
            "17224-bored-sphere-rim-round-r2",
            bored17224,
            &[(BORED_RIM, Kind::Round, 2.0)],
            volume(bored17224_r2, 3),
        ),
    },
    Standin {
        issue: "#17224",
        group: "F5",
        what: "the same rounded 4.5, near the largest ball that fits",
        case: row(
            "17224-bored-sphere-rim-round-r4.5",
            bored17224,
            &[(BORED_RIM, Kind::Round, 4.5)],
            volume(bored17224_r45, 3),
        ),
    },
    Standin {
        issue: "#17224",
        group: "F5",
        what: "the same rounded 6, a synthetic boundary case: no ball of 6 touches both the bore and the sphere (5 is the largest); the bore of 7 carries the report's 6 and 8",
        case: row(
            "17224-bored-sphere-rim-round-r6",
            bored17224,
            &[(BORED_RIM, Kind::Round, 6.0)],
            refused(just_under_five, five),
        ),
    },
    Standin {
        issue: "#17224",
        group: "F5",
        what: "a sphere bored by a narrower cylinder (radius 7), its rim rounded 6, which fits there",
        case: row(
            "17224-narrow-bored-sphere-rim-round-r6",
            bored17224_narrow,
            &[(NARROW_BORED_RIM, Kind::Round, 6.0)],
            volume(bored17224_narrow_r6, 3),
        ),
    },
    Standin {
        issue: "#17224",
        group: "F5",
        what: "the narrower bore's rim rounded 8 (9 is the largest ball there)",
        case: row(
            "17224-narrow-bored-sphere-rim-round-r8",
            bored17224_narrow,
            &[(NARROW_BORED_RIM, Kind::Round, 8.0)],
            volume(bored17224_narrow_r8, 3),
        ),
    },
    Standin {
        issue: "#17224",
        group: "F5",
        what: "the rim round 2 with the sphere band split along two meridians by a plane through the axis",
        case: altered(
            "17224-bored-sphere-rim-round-band-split",
            bored17224,
            &[Alter::Plane {
                face_at: [-25.0, 0.0, 0.0],
                origin: [0.0, 0.0, 0.0],
                normal: [1.0, 0.0, 0.0],
            }],
            &[(BORED_RIM, Kind::Round, 2.0)],
            volume(bored17224_r2, 3),
        ),
    },
    Standin {
        issue: "#17224",
        group: "F5",
        what: "the rim round 2 with the bore split along two of its lines by a plane through the axis",
        case: altered(
            "17224-bored-sphere-rim-round-bore-split",
            bored17224,
            &[Alter::Plane {
                face_at: [-15.0, 0.0, 0.0],
                origin: [0.0, 0.0, 0.0],
                normal: [1.0, 0.0, 0.0],
            }],
            &[(BORED_RIM, Kind::Round, 2.0)],
            volume(bored17224_r2, 3),
        ),
    },
    // #18376
    Standin {
        issue: "#18376",
        group: "F5",
        what: "a cylinder's top rim rounded 1 from a notch round to it, the notch far from the wall's seam",
        case: row(
            "18376-rim-round-beside-a-notch",
            notched18376_far,
            &[(NOTCHED_RIM, Kind::Round, 1.0)],
            bounds(notched18376_lo, notched18376_hi),
        ),
    },
    Standin {
        issue: "#18376",
        group: "F5",
        what: "the same with the notch centred on the wall's seam",
        case: row(
            "18376-rim-round-beside-a-notch-seam-inside",
            notched18376_seam_inside,
            &[(NOTCHED_RIM, Kind::Round, 1.0)],
            same("18376-rim-round-beside-a-notch"),
        ),
    },
    Standin {
        issue: "#18376",
        group: "F5",
        what: "the same with the seam on the notch's circle",
        case: row(
            "18376-rim-round-beside-a-notch-seam-on-it",
            notched18376_seam_on,
            &[(NOTCHED_RIM, Kind::Round, 1.0)],
            same("18376-rim-round-beside-a-notch"),
        ),
    },
    Standin {
        issue: "#18376",
        group: "F5",
        what: "the same with the seam 2e-5 outside the notch: a rim edge 2e-5 long beside it",
        case: row(
            "18376-rim-round-beside-a-notch-seam-2e-5-out",
            notched18376_seam_2e5,
            &[(NOTCHED_RIM, Kind::Round, 1.0)],
            same("18376-rim-round-beside-a-notch"),
        ),
    },
    Standin {
        issue: "#18376",
        group: "F5",
        what: "the same with the seam 0.5 outside the notch",
        case: row(
            "18376-rim-round-beside-a-notch-seam-0.5-out",
            notched18376_seam_05,
            &[(NOTCHED_RIM, Kind::Round, 1.0)],
            same("18376-rim-round-beside-a-notch"),
        ),
    },
    // #21939
    Standin {
        issue: "#21939",
        group: "F5",
        what: "a socket's rim in a block's face rounded 0.2 under a channel whose axis is 0.5 outside the face, the channel's seam off the block",
        case: row(
            "21939-socket-rim-round-channel-seam-off-the-block",
            socket21939_seam_out,
            &[(SOCKET_RIM, Kind::Round, 0.2)],
            bounds(socket21939_lo, socket21939_hi),
        ),
    },
    Standin {
        issue: "#21939",
        group: "F5",
        what: "the same with the channel's seam 1.38° past the face: a sliver of the channel's wall beside the face",
        case: row(
            "21939-socket-rim-round-channel-seam-on-a-sliver",
            socket21939_seam_sliver,
            &[(SOCKET_RIM, Kind::Round, 0.2)],
            same("21939-socket-rim-round-channel-seam-off-the-block"),
        ),
    },
    Standin {
        issue: "#21939",
        group: "F5",
        what: "the same with the channel's seam 1e-3 rad past the face: a sliver a hair wide",
        case: row(
            "21939-socket-rim-round-channel-seam-on-a-hair",
            socket21939_seam_hair,
            &[(SOCKET_RIM, Kind::Round, 0.2)],
            same("21939-socket-rim-round-channel-seam-off-the-block"),
        ),
    },
    Standin {
        issue: "#21939",
        group: "F5",
        what: "the same with the channel's seam in the middle of its wall",
        case: row(
            "21939-socket-rim-round-channel-seam-mid-wall",
            socket21939_seam_mid,
            &[(SOCKET_RIM, Kind::Round, 0.2)],
            same("21939-socket-rim-round-channel-seam-off-the-block"),
        ),
    },
    // core#3245
    Standin {
        issue: "core#3245",
        group: "F4",
        what: "a box's edge rounded at 8 zones less a millionth",
        case: row(
            "core3245-round-at-eight-zones-less-a-millionth",
            box3245,
            &[(BOX3245_EDGE, Kind::Round, 8e-5 * (1.0 - 1e-6))],
            volume(box3245_at_limit, 7),
        ),
    },
    Standin {
        issue: "core#3245",
        group: "F4",
        what: "the same at 8 zones",
        case: row(
            "core3245-round-at-eight-zones",
            box3245,
            &[(BOX3245_EDGE, Kind::Round, 8e-5)],
            volume(box3245_8e5, 7),
        ),
    },
    Standin {
        issue: "core#3245",
        group: "F4",
        what: "control: the same at 12 zones, above the limit",
        case: row(
            "core3245-round-at-twelve-zones",
            box3245,
            &[(BOX3245_EDGE, Kind::Round, 1.2e-4)],
            volume(box3245_12e5, 7),
        ),
    },
    // core#3311
    Standin {
        issue: "core#3311",
        group: "F4",
        what: "one straight edge of a prism's end-face outline rounded 2",
        case: row(
            "core3311-one-outline-edge",
            outline3311,
            &[(OUTLINE_END, Kind::Round, 2.0)],
            volume(outline3311_one, 7),
        ),
    },
    Standin {
        issue: "core#3311",
        group: "F4",
        what: "the whole end-face outline (lines and a half circle) rounded 2, its two square turns mitred",
        case: CaseN {
            id: "core3311-whole-outline-mitred",
            body: outline3311,
            alters: &[],
            asks: &[(OUTLINE_LOOP, Kind::Round, 2.0)],
            opts: mitre,
            expect: volume(outline3311_mitre, 10),
            full: true,
        },
    },
    Standin {
        issue: "core#3311",
        group: "F4",
        what: "the same with the default turn",
        case: row(
            "core3311-whole-outline",
            outline3311,
            &[(OUTLINE_LOOP, Kind::Round, 2.0)],
            bounds(outline3311_lo, outline3311_hi),
        ),
    },
    // core#3422
    Standin {
        issue: "core#3422",
        group: "F4",
        what: "a barrel (a sphere between two planes) with its top rim rounded 1",
        case: row(
            "core3422-barrel-rim-round",
            barrel3422,
            &[(BARREL_RIM, Kind::Round, 1.0)],
            volume(barrel3422_r1, 4),
        ),
    },
    Standin {
        issue: "core#3422",
        group: "F4",
        what: "the same with the band split by three planes through the axis, so the rim is a ring of six edges",
        case: altered(
            "core3422-barrel-rim-round-ring-of-six",
            barrel3422,
            BARREL_SPLITS,
            &[(BARREL_RIM, Kind::Round, 1.0)],
            volume(barrel3422_r1, 4),
        ),
    },
    Standin {
        issue: "core#3422",
        group: "F4",
        what: "the same with the band's seam turned a quarter",
        case: altered(
            "core3422-barrel-rim-round-seam-turned",
            barrel3422,
            &[Alter::Seam {
                face_at: [-20.0, 0.0, 0.0],
                by: 0.25,
            }],
            &[(BARREL_RIM, Kind::Round, 1.0)],
            volume(barrel3422_r1, 4),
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
        case: "3462-round-into-material",
        cause: "wrong: built where no round 1 fits the 0.8 riser (volume off by 1: no body). The body is valid: the round's cylinder runs on below the ledge's top and meets it in a crease 0.02 short of the riser, which it takes away; volume 11974.4022, not a refusal naming 0.8",
        row: "I/3462-round-into-material",
    },
    Known {
        case: "3462-chamfer-into-material",
        cause: "wrong: built where no chamfer 1 fits the 0.8 riser (volume off by 1: no body). The body is valid: the chamfer takes its whole triangle, its foot 0.2 below the ledge's top, and leaves a 0.2 step of the riser's plane against the ledge; volume 11965.8, not a refusal naming 0.8",
        row: "I/3462-chamfer-into-material",
    },
    Known {
        case: "3982-slot-rim-round",
        cause: "unsupported: blend_unrolled (BL16): the overflow is not built: the corner at the vertex is no turn of two rounds or end face; along the 1 mm web the round's rail lands on the plate's front edge (the same loop at 0.5 builds right)",
        row: "I/3982-slot-rim-round",
    },
    Known {
        case: "3982-slot-and-front-edge-on-a-thin-web",
        cause: "unsupported: blend_unrolled (BL16): the overflow is not built: chain 1 changes the same faces; the truth is a refusal naming the web's half, 0.5",
        row: "I/3982-slot-and-front-edge-on-a-thin-web",
    },
    Known {
        case: "12127-chamfer-past-the-corner-radius",
        cause: "refused, buildable: plan_trace: the face curves tighter than the offset 3 off it at the edge: an offset below 2.5 fits (the corner's radius, in the text only, no size); the report expects the chamfer to take up the corners and come to sharp corners on the top",
        row: "I/12127-chamfer-past-the-corner-radius",
    },
    Known {
        case: "12127-round-just-under-the-corner-radius",
        cause: "defect: the round builds with the truth's 18 faces, healed and sound, but scx_mass::volume refuses it: Defect(StepControl) at a corner's blend face (a quarter ring of tube-centre radius 0.01, built as a procedural blend surface)",
        row: "I/12127-round-just-under-the-corner-radius",
    },
    Known {
        case: "16404-boss-foot-touches-the-base-rim",
        cause: "unsupported: blend_corner (BL12): the corner at the vertex is a join of two rounds ending on a cliff, where the base's top face narrows to the point the foot circle touches the rim; the truth is a round that tapers to nothing there",
        row: "I/16404-boss-foot-touches-the-base-rim",
    },
    Known {
        case: "17224-bored-sphere-rim-round-r6",
        cause: "unsupported: plan_trace: along the edge the station at t = π is not proved (residual 2.0); the truth is a refusal naming 5, the largest ball touching the bore and the sphere",
        row: "I/17224-bored-sphere-rim-round-r6",
    },
    Known {
        case: "17224-bored-sphere-rim-round-*-split",
        cause: "wrong: volume off by 0 (the truth's, as unsplit), but 4 faces once healed against 3: the round comes in two pieces, one per piece of the split rim, two tori that are not one surface by == (on the bore split their centres' heights differ in the last bits), so the heal does not merge them",
        row: "I/17224-bored-sphere-rim-round-split",
    },
    Known {
        case: "18376-rim-round-beside-a-notch-seam-*-out",
        cause: "differs from unsplit: 7 faces once healed against 6, the volume the same: the short rim piece between the notch and the wall's seam vertex (2e-5 or 0.5 long) gets a torus of its own, not one surface by == with the long piece's, so the heal leaves two (the reference, its seam vertex far from the notch, heals to one)",
        row: "I/18376-rim-round-beside-a-notch",
    },
];

// ---- the tests ----------------------------------------------------------------------------

/// Every row of the file judged into one tally against its `KNOWN`, as its tests judge them
/// slice by slice: what the suite's report (`suite_report`) reads.
pub(crate) fn tallies() -> Vec<(&'static str, Tally)> {
    let mut tally = Tally::new(KNOWN);
    table_n(&cases(), |_| true, &mut tally);
    vec![("reported: F4 rail trim, F5 a seam inside the round", tally)]
}

/// The rows of `table`, run into one tally, reported.
fn run_part(table: &[&Standin], name: &str) {
    let mut tally = Tally::new(KNOWN);
    let rows: Vec<CaseN> = table.iter().map(|s| s.case).collect();
    table_n(&rows, |_| true, &mut tally);
    let report = tally.report(name);
    println!("{report}");
    assert!(tally.clean(), "{report}");
}

fn of_group(group: &str) -> Vec<&'static Standin> {
    PART_1.iter().filter(|s| s.group == group).collect()
}

#[test]
fn rail_and_seam_reports_f4_rail_trim() {
    run_part(&of_group("F4"), "reported: F4 rail trim");
}

#[test]
fn rail_and_seam_reports_f5_seam_inside_the_round() {
    run_part(&of_group("F5"), "reported: F5 a seam inside the round");
}

/// Pappus by centroids: the signed area and the centroid's `ρ` of the triangle `a b c`.
fn triangle(a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> (f64, f64) {
    let area = ((b[0] - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (b[1] - a[1])) / 2.0;
    (area, (a[0] + b[0] + c[0]) / 3.0)
}

/// The sector of the circle about `c` of radius `r` from the angle `a0` to `a1` (signed by
/// the turn): its area `r² (a₁ − a₀)/2`, its centroid on the bisector `4r sin(α/2)/(3α)` from
/// `c`, `α = |a₁ − a₀|`.
fn sector(c: [f64; 2], r: f64, a0: f64, a1: f64) -> (f64, f64) {
    let alpha = (a1 - a0).abs();
    let mid = (a0 + a1) / 2.0;
    let d = 4.0 * r * fmath::sin(alpha / 2.0) / (3.0 * alpha);
    (r * r * (a1 - a0) / 2.0, c[0] + d * fmath::cos(mid))
}

/// The segment of the circle about the origin of radius `r` between the angles `a0 < a1`
/// and their chord: its area `r² (α − sin α)/2`, its centroid on the bisector
/// `4r sin³(α/2) / (3 (α − sin α))` from the centre.
fn segment(r: f64, a0: f64, a1: f64) -> (f64, f64) {
    let alpha = a1 - a0;
    let mid = (a0 + a1) / 2.0;
    let area = r * r * (alpha - fmath::sin(alpha)) / 2.0;
    let s = fmath::sin(alpha / 2.0);
    let d = 4.0 * r * s * s * s / (3.0 * (alpha - fmath::sin(alpha)));
    (area, d * fmath::cos(mid))
}

/// The volume a fillet section sweeps by Pappus on its pieces: the quadrilateral `P, T₁, C,
/// T₂` (two triangles), less the ball's sector from `T₁` to `T₂` (signed: it turns clockwise),
/// plus the outer sphere's segment between `T₂` and `P`.
fn pappus_fillet(p: [f64; 2], t1: [f64; 2], c: [f64; 2], t2: [f64; 2], big: f64) -> f64 {
    let ang = |q: [f64; 2], o: [f64; 2]| fmath::atan2(q[1] - o[1], q[0] - o[0]);
    let r = fmath::hypot(t1[0] - c[0], t1[1] - c[1]);
    let parts = [
        triangle(p, t1, c),
        triangle(p, c, t2),
        sector(c, r, ang(t1, c), ang(t2, c)),
        segment(big, ang(t2, [0.0, 0.0]), ang(p, [0.0, 0.0])),
    ];
    2.0 * PI * parts.iter().map(|(a, rho)| a * rho).sum::<f64>()
}

#[test]
fn the_rail_and_seam_closed_forms_agree_with_a_second_derivation() {
    let close = |a: f64, b: f64, what: &str| {
        assert!(
            (a - b).abs() <= 1e-11 * b.abs().max(1.0),
            "{what}: {a} != {b}"
        );
    };
    // the bored sphere is a napkin ring 40 high: π h³ / 6, whatever the sphere's radius
    close(bored_v0(15.0), PI * 64000.0 / 6.0, "napkin ring");
    close(
        bored_v0(7.0),
        PI * 48.0 * 48.0 * 48.0 / 6.0,
        "napkin ring 48 high",
    );
    // the barrel: the ball less two caps 4 high, π h² (3R − h)/3 each
    close(
        barrel3422_v0(),
        4.0 / 3.0 * PI * 8000.0 - 2.0 * PI * 16.0 * 56.0 / 3.0,
        "barrel",
    );
    // the fillet sections by Pappus on triangles, a sector and a segment
    for (b, z0, r) in [
        (15.0_f64, 20.0, 2.0_f64),
        (15.0, 20.0, 4.5),
        (7.0, 24.0, 6.0),
        (7.0, 24.0, 8.0),
    ] {
        let c = [b + r, ((25.0 - r) * (25.0 - r) - (b + r) * (b + r)).sqrt()];
        let k = 25.0 / (25.0 - r);
        let (s, p) = bored_round_section(b, r);
        close(
            swept(s, &p),
            pappus_fillet([b, z0], [b, c[1]], c, [k * c[0], k * c[1]], 25.0),
            "bored sphere's fillet",
        );
    }
    let r = 1.0_f64;
    let c = [
        ((20.0 - r) * (20.0 - r) - (16.0 - r) * (16.0 - r)).sqrt(),
        16.0 - r,
    ];
    let k = 20.0 / (20.0 - r);
    let (s, p) = barrel_round_section(r);
    close(
        swept(s, &p),
        pappus_fillet([12.0, 16.0], [c[0], 16.0], c, [k * c[0], k * c[1]], 20.0),
        "barrel's fillet",
    );
    // `swept` against `truth::ring_round` on a hole's rim (radius 2, the plate's top z = 3):
    // down the bore, round the ball to the top, back along the top
    let rim = swept(
        [2.0, 3.0],
        &[
            Piece::To([2.0, 2.0]),
            Piece::Arc {
                centre: [3.0, 2.0],
                to: [3.0, 3.0],
                ccw: false,
            },
            Piece::To([2.0, 3.0]),
        ],
    );
    close(rim, ring_round(2.0, 1.0, false, 2.0 * PI), "hole rim");
    // the rounded rectangle's chamfer: by the straight chamfers and four conical quarter
    // rings, and by quadrature of the inset plan
    for d in [2.0, 2.49, 2.5] {
        let straight = 2.0 * (RR_W - 2.0 * RR_R) + 2.0 * (RR_D - 2.0 * RR_R);
        close(
            rr_chamfer_taken(d),
            straight_chamfer(d, d, straight) + 4.0 * ring_chamfer(RR_R, d, true, FRAC_PI_2),
            "chamfer by pieces",
        );
        let inset =
            |s: f64| (RR_W - 2.0 * s) * (RR_D - 2.0 * s) - (4.0 - PI) * (RR_R - s) * (RR_R - s);
        close(
            rr_chamfer_taken(d),
            integral(|s| rr_area() - inset(s), 0.0, d),
            "chamfer by quadrature",
        );
    }
    // the chamfer past the corner radius: the roof (the inset plan's layer cake) lies inside
    // its bounds
    let roof = rr_v0()
        - rr_chamfer_taken(RR_R)
        - integral(
            |s| rr_area() - (RR_W - 2.0 * s) * (RR_D - 2.0 * s),
            RR_R,
            3.0,
        );
    assert!(rr_c3_lo() < roof && roof < rr_c3_hi());
    // the lens: two equal circles a radius apart overlap in (2π/3 − √3/2) r²
    close(
        lens(2.0, 2.0, 2.0),
        (2.0 * PI / 3.0 - 3f64.sqrt() / 2.0) * 4.0,
        "equal lens",
    );
    // and a small circle centred on a big one's rim covers a little under half its disc
    let l = lens(30.0, 1.9, 30.0);
    assert!(l < PI * 1.9 * 1.9 / 2.0 && l > PI * 1.9 * 1.9 / 2.0 - 0.1);
    // the notch's seam gaps: the seam (30, 0) is 1.9 + gap from the notch's centre
    for gap in [0.0, 2e-5, 0.5] {
        let t = notch_angle(gap);
        close(
            fmath::hypot(30.0 * fmath::cos(t) - 30.0, 30.0 * fmath::sin(t)),
            1.9 + gap,
            "seam gap",
        );
    }
    // the barrel's split planes each hold the axis and pass between their faces' points
    for a in BARREL_SPLITS {
        if let Alter::Plane {
            face_at, normal, ..
        } = a
        {
            close(fmath::hypot(face_at[0], face_at[1]), 20.0, "on the band");
            let off = (face_at[0] * normal[0] + face_at[1] * normal[1])
                / fmath::hypot(normal[0], normal[1]);
            assert!(off.abs() > 1.0, "the face's point is on its own split");
        }
    }
    // every bounded row's bounds are ordered
    for c in cases() {
        if let Expect::Bounds { lo, hi } = c.expect {
            assert!(lo() < hi(), "{}: bounds out of order", c.id);
        }
    }
}

#[test]
fn every_rail_and_seam_row_names_its_issue_and_every_known_entry_covers_a_case() {
    let mut seen = std::collections::BTreeSet::new();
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
        assert!(
            s.group == "F4" || s.group == "F5",
            "{}: group {}",
            s.case.id,
            s.group
        );
        assert!(!s.what.is_empty(), "{}", s.case.id);
    }
    // the two group tests run every row once between them (each row is F4 or F5), so an entry
    // that covers no row of the table covers no case of either tally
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
