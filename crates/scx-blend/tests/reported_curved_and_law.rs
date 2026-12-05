// Written for solidcorex. Apache-2.0.
//! Family I, groups F8 and F9 (plan 3.9): blends on curved edges between curved faces (F8),
//! and variable-radius rounds (F9). Each row is a stand-in, the smallest synthetic body that
//! shows the geometry a public issue's text describes:
//!
//! - F8: a boss's foot on a round plate, upright and tilted 30° (the foot is an ellipse);
//!   a spherical dimple's rim, and in a 30° wedge of a revolve its track arcs on the caps,
//!   which run down to a pole on the axis; a cylinder's two end circles rounded just under
//!   and at its full radius; a sphere with a slot across its top, chamfered and rounded on
//!   the slot's arcs and lines; a sphere bored through its centre (upright, tilted 20°, the
//!   same body turned) and off its centre (the hole's rim is no plane curve); an arch, a
//!   sphere less a slot from below, rounded where the sphere meets the slot's walls and
//!   ceiling; a turned roller's step, its concave foot and convex collar rim; a lens prism (two
//!   cylinders intersected) rounded and chamfered on each of its two twin cusp edges.
//! - F9: linear radius laws on a half cylinder's top arc, on a half-round notch's rim and on
//!   a half boss's foot (each run ends square in a plane through the axis, so the law's
//!   sections are whole), a law closing to a point, laws on box edges each way, and
//!   B-spline laws with a narrow peak and a kink inside the edge.
//!
//! Recipes: synthetic stand-ins from the public text of the issues each row names (read with
//! `gh issue view`, and `-R tangency-labs/solidcore` for `core#N`); no reporter file, name,
//! part, pick point or attachment coordinate is in any of them, and every size is the
//! suite's own. Truths are closed forms derived here or in `suite::truth`, exact integrals
//! of exact section areas (`truth::integral`), or closed-form bounds; never a kernel's
//! output. The table is piece SX-24 (#7720 #7859 #12843 #13406 #15133 #18506 core#3327
//! core#3333 #2375 #12376 #15482 #15600 #15657 #16446).
//!
//! **Where a truth is a bound.** A blend on an edge whose section varies (a tilted foot, a
//! track arc ending at a pole, a chamfer whose setbacks scx holds along a non-analytic
//! wedge) has no closed form here. Its body is judged by I1 and by [`reach`]: a convex
//! blend takes material only within `2d` of its edges (the feet of a round or chamfer of
//! size `d` on a wedge of at least 60° lie within `d cot 30° < 2d` of the edge), a concave
//! one adds material only there, and a capsule of radius `2d` about a run of length `L` is at
//! most `π (2d)² (L + 2·2d)`.
//!
//! **Laws.** scx's law runs over the edge's parameter (`EdgeLaw`'s docs), and a circle's
//! parameter is its angle, so a linear law on an arc is linear in the angle. A
//! `LawRound::CrossSection` round's section at each station is the circle of the law's
//! radius in the plane of the ball's centre and feet: square to a straight edge between
//! planes, and the meridian plane on a circle between a plane and a coaxial cylinder. So a
//! law round removes `∫ A(r) dl` on a straight edge and `∫ (R ∓ c(r)) A(r) dθ` on a circle
//! ([`law_ring`]).
//!
//! Not written: #12843's Boolean cut after the rounds (no blend; the rounds are here); the
//! performance of #15482 (its stand-in is the taper it names, judged by its volume) and the
//! certificates of #15657 and #16446 (their stand-ins are the law rounds they name, judged
//! by closed-form volumes to `1e-9`, which a rail off its contact line by `T` would miss by
//! far more).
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
use std::sync::Arc;

use scx_blend::{BlendAsk, BlendOptions, EdgeLaw, Size};
use scx_boolean::BooleanOp;
use scx_brep::Brep;
use scx_brep::op::PlainCx;
use scx_make::{Turn, revolve};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{LawRound, Measure, Section};
use scx_testkit::bodies::made::{self, Region, Segment};
use scx_testkit::relations::Known;

use crate::suite::bodies::{block_at, combine};
use crate::suite::judge::{
    CaseN, Class, Expect, Invariant, Tally, Verdict, against_truth, table_n, twice,
};
use crate::suite::run::{Kind, Outcome, doc, edge_at, mm, run, vol};
use crate::suite::truth::{integral, ring_round, spandrel, spandrel_centroid};

/// One stand-in: the issue it stands in for, its group and what its body shows, and the case.
pub(crate) struct Standin {
    /// `#N` (a SolidCraft issue) or `core#N`.
    pub issue: &'static str,
    /// The issue group of plan 3.9: `F8` (curved on curved) or `F9` (variable radius).
    pub group: &'static str,
    /// What the body and the ask show, from the issue's text.
    pub what: &'static str,
    /// The case.
    pub case: CaseN,
}

// ---- sections by Green's theorem ----------------------------------------------------------

/// A piece of a section's boundary, from the end of the piece before it.
#[derive(Clone, Copy)]
enum Piece {
    /// A straight line to this point.
    To([f64; 2]),
    /// The shorter arc about `centre` to `to` (every arc of these sections is under a half
    /// turn).
    Arc { centre: [f64; 2], to: [f64; 2] },
}

/// The angles of the shorter arc from `p` about `c` to `q`.
fn short_arc(p: [f64; 2], c: [f64; 2], q: [f64; 2]) -> (f64, f64) {
    let a0 = fmath::atan2(p[1] - c[1], p[0] - c[0]);
    let mut d = fmath::atan2(q[1] - c[1], q[0] - c[0]) - a0;
    if d > PI {
        d -= 2.0 * PI;
    }
    if d < -PI {
        d += 2.0 * PI;
    }
    (a0, a0 + d)
}

/// The closed boundary `start`, `pieces` (back to `start`) in a plane `(x, y)`: its area
/// `½ ∮ (x dy − y dx)` and, read as the half-plane `(ρ, z)`, the volume it sweeps in a whole
/// turn about the `z` axis, `∬ 2π ρ dA = π ∮ ρ² dz`. Both are signed by the turn
/// (counter-clockwise positive). A line from `p` to `q` gives `(p_x q_y − q_x p_y)/2` and
/// `π (q_z − p_z)(p_ρ² + p_ρ q_ρ + q_ρ²)/3`. An arc of radius `r` about `c` (`x = c_x + r cos t`,
/// `y = c_y + r sin t`) gives `½ [r² t + r (c_x sin t − c_y cos t)]` and
/// `π r [c_x² sin t + c_x r (t + sin t cos t) + r² (sin t − sin³ t / 3)]` between its angles.
fn green(start: [f64; 2], pieces: &[Piece]) -> (f64, f64) {
    let (mut p, mut area, mut swept) = (start, 0.0, 0.0);
    for piece in pieces {
        match *piece {
            Piece::To(q) => {
                area += (p[0] * q[1] - q[0] * p[1]) / 2.0;
                swept += (q[1] - p[1]) * (p[0] * p[0] + p[0] * q[0] + q[0] * q[0]) / 3.0;
                p = q;
            }
            Piece::Arc { centre: c, to: q } => {
                let r = fmath::hypot(p[0] - c[0], p[1] - c[1]);
                let (a0, a1) = short_arc(p, c, q);
                let fa = |t: f64| r * r * t + r * (c[0] * fmath::sin(t) - c[1] * fmath::cos(t));
                let fv = |t: f64| {
                    let (s, co) = (fmath::sin(t), fmath::cos(t));
                    r * (c[0] * c[0] * s + c[0] * r * (t + s * co) + r * r * (s - s * s * s / 3.0))
                };
                area += (fa(a1) - fa(a0)) / 2.0;
                swept += fv(a1) - fv(a0);
                p = q;
            }
        }
    }
    (area, PI * swept)
}

/// A simple section's area (its magnitude: the sections here are simple closed curves).
fn area(start: [f64; 2], pieces: &[Piece]) -> f64 {
    green(start, pieces).0.abs()
}

/// The volume a simple section on one side of the axis sweeps in a whole turn.
fn swept(start: [f64; 2], pieces: &[Piece]) -> f64 {
    green(start, pieces).1.abs()
}

fn scale(p: [f64; 2], o: [f64; 2], k: f64) -> [f64; 2] {
    [o[0] + (p[0] - o[0]) * k, o[1] + (p[1] - o[1]) * k]
}

/// The section a round `r` takes at the rim of a spherical dimple: the plane `z = h` (the
/// material below) meets the sphere of radius `a` about `(0, h)` (the material outside it)
/// square at `E = (a, h)`. The ball stands `r` below the plane and `a + r` from the sphere's
/// centre, `C = (√((a + r)² − r²), h − r)`; its feet are `(C_ρ, h)` and the sphere's point
/// on the line to `C`. Returns the edge point, the section's pieces and `C`.
fn dimple_rim(a: f64, h: f64, r: f64) -> ([f64; 2], Vec<Piece>, [f64; 2]) {
    let o = [0.0, h];
    let c = [((a + r) * (a + r) - r * r).sqrt(), h - r];
    let ts = scale(c, o, a / (a + r));
    let e = [a, h];
    let pieces = vec![
        Piece::To([c[0], h]),
        Piece::Arc { centre: c, to: ts },
        Piece::Arc { centre: o, to: e },
    ];
    (e, pieces, c)
}

/// The section a round `r` takes at the rim of a spherical cap: the plane `z = h` (the
/// material below) meets the sphere of radius `big` about the origin (the material inside)
/// at `E = (√(big² − h²), h)`. The ball stands `r` below the plane and `big − r` from the
/// centre, `C = (√((big − r)² − (h − r)²), h − r)`; its feet are `(C_ρ, h)` and `C big / (big − r)`.
fn cap_rim(big: f64, h: f64, r: f64) -> ([f64; 2], Vec<Piece>, [f64; 2]) {
    let c = [((big - r) * (big - r) - (h - r) * (h - r)).sqrt(), h - r];
    let ts = scale(c, [0.0, 0.0], big / (big - r));
    let e = [(big * big - h * h).sqrt(), h];
    let pieces = vec![
        Piece::To([c[0], h]),
        Piece::Arc { centre: c, to: ts },
        Piece::Arc {
            centre: [0.0, 0.0],
            to: e,
        },
    ];
    (e, pieces, c)
}

/// The section a round `r` takes at the rim of a bore of radius `a` through the centre of a
/// sphere of radius `big`: the bore's wall `ρ = a` (the material outside it) meets the sphere
/// (the material inside) at `E = (a, √(big² − a²))`. The ball stands `r` off the wall and
/// `big − r` from the centre, `C = (a + r, √((big − r)² − (a + r)²))`; its feet are
/// `(a, C_z)` and `C big / (big − r)`.
fn bore_rim(a: f64, big: f64, r: f64) -> ([f64; 2], Vec<Piece>, [f64; 2]) {
    let c = [a + r, ((big - r) * (big - r) - (a + r) * (a + r)).sqrt()];
    let ts = scale(c, [0.0, 0.0], big / (big - r));
    let e = [a, (big * big - a * a).sqrt()];
    let pieces = vec![
        Piece::To([a, c[1]]),
        Piece::Arc { centre: c, to: ts },
        Piece::Arc {
            centre: [0.0, 0.0],
            to: e,
        },
    ];
    (e, pieces, c)
}

/// The section a round `r` takes at a cusp of the lens of two discs of radius `big` about
/// `A = (−e, 0)` and `B = (e, 0)`: the cusp `P = (0, √(big² − e²))`; the ball inside both,
/// `big − r` from each centre, `C = (0, √((big − r)² − e²))`; its feet `A + (C − A) big/(big − r)`
/// on circle A (right of the axis, where circle A bounds the lens) and the same on circle B.
fn lens_cusp(big: f64, e: f64, r: f64) -> ([f64; 2], Vec<Piece>, [f64; 2]) {
    let (a, b) = ([-e, 0.0], [e, 0.0]);
    let c = [0.0, ((big - r) * (big - r) - e * e).sqrt()];
    let k = big / (big - r);
    let (ta, tb) = (scale(c, a, k), scale(c, b, k));
    let p = [0.0, (big * big - e * e).sqrt()];
    let pieces = vec![
        Piece::Arc { centre: a, to: ta },
        Piece::Arc { centre: c, to: tb },
        Piece::Arc { centre: b, to: p },
    ];
    (p, pieces, c)
}

// ---- closed forms ------------------------------------------------------------------------

/// The capsule of radius `2d` about runs of total length `len`, an upper bound on what a
/// blend of size `d` takes or adds (module docs): `π (2d)² (len + 4d)`.
fn reach(d: f64, len: f64) -> f64 {
    PI * 4.0 * d * d * (len + 4.0 * d)
}

/// What a linear radius law from `r0` to `r1` takes or adds on a circular edge of radius
/// `big` through `turn` radians, its sections the spandrels `A(r)` in the meridian planes
/// (module docs): `∫ (R ∓ c(r)) A(r) dθ`. With `A(r) = k r²`, `c(r) = m r` and `r` linear in
/// `θ`, `∫ r² = turn (r0² + r0 r1 + r1²)/3` and `∫ r³ = turn (r0 + r1)(r0² + r1²)/4`. `inside`
/// as [`ring_round`]'s `convex`: the spandrel's centroid lies `c` inside the circle.
fn law_ring(big: f64, r0: f64, r1: f64, turn: f64, inside: bool) -> f64 {
    let k = spandrel(1.0);
    let m = spandrel_centroid(1.0);
    let sq = turn * (r0 * r0 + r0 * r1 + r1 * r1) / 3.0;
    let cube = turn * (r0 + r1) * (r0 * r0 + r1 * r1) / 4.0;
    let moment = k * m * cube;
    if inside {
        big * k * sq - moment
    } else {
        big * k * sq + moment
    }
}

/// What a linear radius law from `r0` to `r1` takes along a straight square edge `len` long:
/// `∫ A(r) = k len (r0² + r0 r1 + r1²)/3`.
fn law_straight(r0: f64, r1: f64, len: f64) -> f64 {
    spandrel(1.0) * len * (r0 * r0 + r0 * r1 + r1 * r1) / 3.0
}

/// The circular segment of a disc of radius `rho` beyond a chord `h` from its centre:
/// `ρ² acos(h/ρ) − h √(ρ² − h²)`.
fn segment(rho: f64, h: f64) -> f64 {
    rho * rho * fmath::acos(h / rho) - h * (rho * rho - h * h).sqrt()
}

// ---- building ----------------------------------------------------------------------------

fn e(x: impl core::fmt::Debug) -> String {
    format!("{x:?}")
}

fn opts() -> BlendOptions {
    BlendOptions::default()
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

fn p3(q: [f64; 3]) -> Point3 {
    Point3::new(q[0], q[1], q[2])
}

fn v3(q: [f64; 3]) -> Vec3 {
    Vec3::new(q[0], q[1], q[2])
}

/// The cylinder of radius `r`, `h` long, its base centred at `at`, its axis `axis`, its seam
/// on the side `seam` (square to the axis).
fn cyl(at: [f64; 3], axis: [f64; 3], seam: [f64; 3], r: f64, h: f64) -> Result<Brep, String> {
    let f = Frame::new(p3(at), v3(axis), v3(seam)).ok_or("frame")?;
    Ok(made::cylinder(&f, mm(r), mm(h), &doc()).map_err(e)?.body)
}

/// The upright cylinder of radius `r`, `h` high, its base centred at `at`, its seam on `seam`.
fn upright(at: [f64; 3], seam: [f64; 3], r: f64, h: f64) -> Result<Brep, String> {
    cyl(at, [0.0, 0.0, 1.0], seam, r, h)
}

/// The sphere of radius `r` about the origin (its seam meridian at `y = 0`, `x > 0`).
fn ball(r: f64) -> Result<Brep, String> {
    Ok(made::sphere(&Frame::WORLD, mm(r), &doc()).map_err(e)?.body)
}

/// The region of `start`, `pieces` (lines and the shorter arcs) in the `(ρ, z)` half-plane
/// turned about world z by `turn`, by `scx_make::revolve` (the region's plane is `y = 0`,
/// `x ≥ 0`; angle 0 there, turning toward +y).
fn turned(start: [f64; 2], pieces: &[Piece], turn: Turn) -> Result<Brep, String> {
    let pt = |q: [f64; 2]| Point2::new(q[0], q[1]);
    let mut p = start;
    let mut segs = Vec::new();
    for piece in pieces {
        match *piece {
            Piece::To(q) => {
                segs.push(Segment::line(pt(p), pt(q)));
                p = q;
            }
            Piece::Arc { centre, to } => {
                let (a0, a1) = short_arc(p, centre, to);
                let sense = if a1 > a0 {
                    Sense::Forward
                } else {
                    Sense::Reversed
                };
                segs.push(Segment::arc(pt(centre), pt(p), pt(to), sense));
                p = to;
            }
        }
    }
    let doc = doc();
    let region = Region::new(segs, vec![], doc.resolution()).map_err(e)?;
    // the frame's y axis is world z: z = −Y, x = X, so y = z × x = +Z
    let axis = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .ok_or("frame")?;
    revolve(&region, &axis, turn, &mut PlainCx::new().cx(&doc))
        .map(|m| m.body)
        .map_err(|x| format!("revolve: {x:?}"))
}

/// The unit vector at `deg` degrees from +z toward +x.
fn tilt(deg: f64) -> [f64; 3] {
    let t = deg.to_radians();
    [fmath::sin(t), 0.0, fmath::cos(t)]
}

/// The unit vector square to [`tilt`] in the xz plane (`x` at 0°).
fn tilt_x(deg: f64) -> [f64; 3] {
    let t = deg.to_radians();
    [fmath::cos(t), 0.0, -fmath::sin(t)]
}

// ---- #7720: a boss on a round plate, upright and tilted -----------------------------------

/// The plate: radius 30, 10 thick.
const PLATE: f64 = 9000.0 * PI;

fn boss7720_upright_v0() -> f64 {
    // the boss, radius 5 from z = 5 to 35, stands 25 above the plate
    PLATE + 25.0 * PI * 25.0
}

fn boss7720_upright() -> Result<Brep, String> {
    let b = combine(
        &upright([0.0; 3], [1.0, 0.0, 0.0], 30.0, 10.0)?,
        &upright([0.0, 0.0, 5.0], [1.0, 0.0, 0.0], 5.0, 30.0)?,
        BooleanOp::Union,
    )?;
    checked(b, boss7720_upright_v0(), "the upright boss on the plate")
}

fn boss7720_upright_foot_r2() -> f64 {
    boss7720_upright_v0() + ring_round(5.0, 2.0, false, 2.0 * PI)
}

/// The boss tilted 30° from z toward x, its base centred at `(0, 0, 5)` and 30 long: its base
/// disc lies inside the plate (`z` from 2.5 to 7.5) and its top above it. The plate's top
/// `z = 10` cuts the axis `5 / cos 30°` along it; a plane through a cylinder takes the same
/// volume as the square cut through that point, so `π 5² (30 − 5 / cos 30°)` stands above.
fn boss7720_tilted_v0() -> f64 {
    PLATE + 25.0 * PI * (30.0 - 5.0 / fmath::cos(30f64.to_radians()))
}

fn boss7720_tilted() -> Result<Brep, String> {
    let b = combine(
        &upright([0.0; 3], [1.0, 0.0, 0.0], 30.0, 10.0)?,
        &cyl([0.0, 0.0, 5.0], tilt(30.0), [0.0, 1.0, 0.0], 5.0, 30.0)?,
        BooleanOp::Union,
    )?;
    checked(b, boss7720_tilted_v0(), "the tilted boss on the plate")
}

/// The tilted boss's foot: the ellipse of semi-axes `5 / cos 30°` and 5, its perimeter by
/// quadrature.
fn foot7720_len() -> f64 {
    let (a, b) = (5.0 / fmath::cos(30f64.to_radians()), 5.0);
    integral(
        |t| fmath::hypot(a * fmath::sin(t), b * fmath::cos(t)),
        0.0,
        2.0 * PI,
    )
}

fn boss7720_tilted_v0_lo() -> f64 {
    boss7720_tilted_v0()
}

fn boss7720_tilted_foot_r1_hi() -> f64 {
    boss7720_tilted_v0() + reach(1.0, foot7720_len())
}

/// The tilted boss's top rim: its cap is square to its axis, so the round is the ring of
/// Pappus about the tilted axis.
fn boss7720_tilted_top_r2() -> f64 {
    boss7720_tilted_v0() - ring_round(5.0, 2.0, true, 2.0 * PI)
}

// ---- #7859: a spherical dimple, whole and in a 30° wedge ----------------------------------

/// The section: `ρ` from 0 to 20, `z` from 0 to 10, less the quarter disc of radius 6 about
/// `(0, 10)`: the dimple's face is a sphere centred on the axis.
const DIMPLE_START: [f64; 2] = [0.0, 0.0];
const DIMPLE: [Piece; 5] = [
    Piece::To([20.0, 0.0]),
    Piece::To([20.0, 10.0]),
    Piece::To([6.0, 10.0]),
    Piece::Arc {
        centre: [0.0, 10.0],
        to: [0.0, 4.0],
    },
    Piece::To([0.0, 0.0]),
];

/// The disc 20 × 10 less the half ball of radius 6: `4000π − 144π`.
fn dimple7859_v0() -> f64 {
    3856.0 * PI
}

fn dimple7859() -> Result<Brep, String> {
    let b = turned(DIMPLE_START, &DIMPLE, Turn::Full)?;
    checked(b, dimple7859_v0(), "the dimpled disc")
}

fn dimple7859_rim_r1() -> f64 {
    let (e, pieces, _) = dimple_rim(6.0, 10.0, 1.0);
    dimple7859_v0() - swept(e, &pieces)
}

fn wedge7859_v0() -> f64 {
    dimple7859_v0() / 12.0
}

fn wedge7859() -> Result<Brep, String> {
    let b = turned(
        DIMPLE_START,
        &DIMPLE,
        Turn::Partial {
            from: 0.0,
            to: FRAC_PI_6,
        },
    )?;
    checked(b, wedge7859_v0(), "the dimpled wedge")
}

/// A track arc: a quarter of the dimple's circle on a cap.
fn track7859_len() -> f64 {
    6.0 * FRAC_PI_2
}

fn wedge7859_one_arc_lo() -> f64 {
    wedge7859_v0() - reach(1.0, track7859_len())
}

fn wedge7859_two_arcs_lo() -> f64 {
    wedge7859_v0() - reach(1.0, 2.0 * track7859_len())
}

fn wedge7859_v0_hi() -> f64 {
    wedge7859_v0()
}

// ---- #12843: a cylinder's ends rounded just under and at its full radius ------------------

fn rod12843_v0() -> f64 {
    PI * 6.75 * 6.75 * 60.0
}

fn rod12843() -> Result<Brep, String> {
    checked(
        upright([0.0; 3], [1.0, 0.0, 0.0], 6.75, 60.0)?,
        rod12843_v0(),
        "the rod",
    )
}

/// Both ends rounded `r`: two rings of Pappus (a full round, `r` = 6.75, is the capsule:
/// the second derivation checks the two agree there).
fn rod12843_ends(r: f64) -> f64 {
    rod12843_v0() - 2.0 * ring_round(6.75, r, true, 2.0 * PI)
}

fn rod12843_r674() -> f64 {
    rod12843_ends(6.74)
}

fn rod12843_r675() -> f64 {
    rod12843_ends(6.75)
}

// ---- #13406: a sphere with a slot across its top ------------------------------------------

/// The ball of radius 20 less the slot `|x| ≤ 3, z ≥ 12`: in each plane `x`, the disc of
/// radius `√(400 − x²)` loses its segment beyond the chord `z = 12`.
fn slot13406_v0() -> f64 {
    4.0 / 3.0 * PI * 8000.0 - integral(|x| segment((400.0 - x * x).sqrt(), 12.0), -3.0, 3.0)
}

fn slot13406() -> Result<Brep, String> {
    let b = combine(
        &ball(20.0)?,
        &block_at([-3.0, -25.0, 12.0], [6.0, 50.0, 14.0])?,
        BooleanOp::Subtract,
    )?;
    checked(b, slot13406_v0(), "the slotted ball")
}

/// A wall's arc: the circle of radius `√391` in the plane `x = ±3`, above `z = 12`.
fn slot13406_wall_len() -> f64 {
    let rho = 391f64.sqrt();
    2.0 * rho * fmath::acos(12.0 / rho)
}

/// A floor's arc: the circle of radius 16 in `z = 12`, for `|x| ≤ 3`.
fn slot13406_floor_arc_len() -> f64 {
    2.0 * 16.0 * fmath::asin(3.0 / 16.0)
}

/// A floor's line: `x = ±3`, `z = 12`, inside the ball.
fn slot13406_line_len() -> f64 {
    2.0 * 247f64.sqrt()
}

fn slot13406_rim_c1_lo() -> f64 {
    slot13406_v0() - reach(1.0, 2.0 * slot13406_wall_len())
}

fn slot13406_v0_hi() -> f64 {
    slot13406_v0()
}

/// The two floor lines rounded 1: each fillet is the spandrel prism along its line (the
/// square `[2, 3] × [12, 13]` at the wall `x = 3` less the quarter disc about `(2, 13)`),
/// cut off where it meets the sphere, so in each plane point `(x, z)` of the spandrel it
/// spans `2 √(400 − x² − z²)` in y. The square by a double integral, the quarter disc in
/// polar form about its centre; the two lines are mirror images.
fn slot13406_lines_r1() -> f64 {
    let depth = |x: f64, z: f64| 2.0 * (400.0 - x * x - z * z).sqrt();
    let square = integral(|x| integral(|z| depth(x, z), 12.0, 13.0), 2.0, 3.0);
    let quarter = integral(
        |a| {
            integral(
                |s| s * depth(2.0 + s * fmath::cos(a), 13.0 - s * fmath::sin(a)),
                0.0,
                1.0,
            )
        },
        0.0,
        FRAC_PI_2,
    );
    slot13406_v0() + 2.0 * (square - quarter)
}

fn slot13406_all_c1_lo() -> f64 {
    slot13406_v0()
        - reach(
            1.0,
            2.0 * (slot13406_wall_len() + slot13406_floor_arc_len()),
        )
}

fn slot13406_all_c1_hi() -> f64 {
    slot13406_v0() + reach(1.0, 2.0 * slot13406_line_len())
}

// ---- #15133: a sphere bored through and off its centre ------------------------------------

const BORE_R: f64 = 50.0;

/// The ball of radius 50 bored through its centre by a hole of radius 10: the napkin ring
/// `π h³ / 6`, `h = 2 √(50² − 10²)`, at any tilt (the body is turned, not changed).
fn bore15133_v0() -> f64 {
    let h = 2.0 * 2400f64.sqrt();
    PI * h * h * h / 6.0
}

/// The bore through the centre with its axis `axis` (its seam on `seam`).
fn bored(axis: [f64; 3], seam: [f64; 3], off: [f64; 3]) -> Result<Brep, String> {
    let at = [
        off[0] - 60.0 * axis[0],
        off[1] - 60.0 * axis[1],
        off[2] - 60.0 * axis[2],
    ];
    combine(
        &ball(BORE_R)?,
        &cyl(at, axis, seam, 10.0, 120.0)?,
        BooleanOp::Subtract,
    )
}

fn bore15133_axial() -> Result<Brep, String> {
    let b = bored([0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0; 3])?;
    checked(b, bore15133_v0(), "the ball bored along z")
}

fn bore15133_tilted() -> Result<Brep, String> {
    let b = bored(tilt(20.0), tilt_x(20.0), [0.0; 3])?;
    checked(b, bore15133_v0(), "the ball bored at 20°")
}

/// One rim rounded 2: the ring of [`bore_rim`]'s section.
fn bore15133_rim_r2() -> f64 {
    let (e, pieces, _) = bore_rim(10.0, BORE_R, 2.0);
    bore15133_v0() - swept(e, &pieces)
}

fn bore15133_rim_c1_lo() -> f64 {
    bore15133_v0() - reach(1.0, 2.0 * PI * 10.0)
}

fn bore15133_v0_hi() -> f64 {
    bore15133_v0()
}

/// The off-centre bore's axis passes 12 from the centre (along y, square to the axis).
const OFF: f64 = 12.0;

/// The ball less the hole of radius 10 whose axis passes `OFF` from its centre: in polar
/// coordinates `(s, φ)` about the axis, the hole's chord through the ball at distance
/// `|q|² = s² + OFF² + 2 OFF s sin φ` from the centre is `2 √(R² − |q|²)`.
fn off15133_v0() -> f64 {
    let hole = integral(
        |phi| {
            integral(
                |s| {
                    let q2 = s * s + OFF * OFF + 2.0 * OFF * s * fmath::sin(phi);
                    2.0 * s * (BORE_R * BORE_R - q2).sqrt()
                },
                0.0,
                10.0,
            )
        },
        0.0,
        2.0 * PI,
    );
    4.0 / 3.0 * PI * BORE_R * BORE_R * BORE_R - hole
}

fn off15133() -> Result<Brep, String> {
    let b = bored(tilt(20.0), tilt_x(20.0), [0.0, OFF, 0.0])?;
    checked(b, off15133_v0(), "the ball bored off its centre")
}

/// The off-centre hole's top rim: at angle `φ` about the axis, the wall's point
/// `q = (10 cos φ, OFF + 10 sin φ)` across the axis and `w = √(R² − |q|²)` along it, so
/// `w' = −(q · q')/w = −10 OFF cos φ / w` and the length is `∫ √(10² + w'²) dφ`.
fn off15133_rim_len() -> f64 {
    integral(
        |phi| {
            let q2 = 100.0 + OFF * OFF + 20.0 * OFF * fmath::sin(phi);
            let w = (BORE_R * BORE_R - q2).sqrt();
            fmath::hypot(10.0, 10.0 * OFF * fmath::cos(phi) / w)
        },
        0.0,
        2.0 * PI,
    )
}

fn off15133_rim_c1_lo() -> f64 {
    off15133_v0() - reach(1.0, off15133_rim_len())
}

fn off15133_v0_hi() -> f64 {
    off15133_v0()
}

// ---- #18506: an arch, a sphere less a slot from below ------------------------------------

/// The cap `z ≤ −3` of the ball of radius 10: `π h² (3R − h)/3`, `h = 7`.
fn cap18506_v0() -> f64 {
    PI * 49.0 * 23.0 / 3.0
}

fn cap18506() -> Result<Brep, String> {
    let b = combine(
        &ball(10.0)?,
        &block_at([-11.0, -11.0, -3.0], [22.0, 22.0, 14.0])?,
        BooleanOp::Subtract,
    )?;
    checked(b, cap18506_v0(), "the cap")
}

fn cap18506_rim_r1() -> f64 {
    let (e, pieces, _) = cap_rim(10.0, -3.0, 1.0);
    cap18506_v0() - swept(e, &pieces)
}

/// The ball of radius 10 less the slot `|y| ≤ 3, z ≤ 4`: in each plane `y`, the disc of
/// radius `√(100 − y²)` keeps only its segment beyond `z = 4`.
fn arch18506_v0() -> f64 {
    4.0 / 3.0 * PI * 1000.0
        - integral(
            |y| {
                let rho2 = 100.0 - y * y;
                PI * rho2 - segment(rho2.sqrt(), 4.0)
            },
            -3.0,
            3.0,
        )
}

fn arch18506() -> Result<Brep, String> {
    let b = combine(
        &ball(10.0)?,
        &block_at([-11.0, -3.0, -11.0], [22.0, 6.0, 15.0])?,
        BooleanOp::Subtract,
    )?;
    checked(b, arch18506_v0(), "the arch")
}

/// A wall's arc: the circle of radius `√91` in `y = ±3`, below `z = 4`.
fn arch18506_wall_len() -> f64 {
    let rho = 91f64.sqrt();
    rho * (2.0 * PI - 2.0 * fmath::acos(4.0 / rho))
}

/// A ceiling's arc: the circle of radius `√84` in `z = 4`, for `|y| ≤ 3`.
fn arch18506_ceiling_len() -> f64 {
    let rho = 84f64.sqrt();
    2.0 * rho * fmath::asin(3.0 / rho)
}

fn arch18506_wall_r1_lo() -> f64 {
    arch18506_v0() - reach(1.0, arch18506_wall_len())
}

fn arch18506_wall_r025_lo() -> f64 {
    arch18506_v0() - reach(0.25, arch18506_wall_len())
}

fn arch18506_three_r1_lo() -> f64 {
    arch18506_v0() - reach(1.0, 2.0 * arch18506_wall_len() + arch18506_ceiling_len())
}

fn arch18506_v0_hi() -> f64 {
    arch18506_v0()
}

// ---- core#3327: a turned roller's step ---------------------------------------------------

/// A collar of radius 10, 20 long, and a shaft of radius 5 to `z = 60`, turned.
const ROLLER: [Piece; 6] = [
    Piece::To([10.0, 0.0]),
    Piece::To([10.0, 20.0]),
    Piece::To([5.0, 20.0]),
    Piece::To([5.0, 60.0]),
    Piece::To([0.0, 60.0]),
    Piece::To([0.0, 0.0]),
];

fn roller3327_v0() -> f64 {
    PI * (100.0 * 20.0 + 25.0 * 40.0)
}

fn roller3327() -> Result<Brep, String> {
    let b = turned([0.0, 0.0], &ROLLER, Turn::Full)?;
    checked(b, roller3327_v0(), "the roller")
}

fn roller3327_foot_r2() -> f64 {
    roller3327_v0() + ring_round(5.0, 2.0, false, 2.0 * PI)
}

fn roller3327_rim_r2() -> f64 {
    roller3327_v0() - ring_round(10.0, 2.0, true, 2.0 * PI)
}

fn roller3327_both_r2() -> f64 {
    roller3327_v0() + ring_round(5.0, 2.0, false, 2.0 * PI) - ring_round(10.0, 2.0, true, 2.0 * PI)
}

// ---- core#3333: a lens prism, two cylinders intersected ----------------------------------

/// The lens of two discs of radius 10, 8 apart: `2 (R² acos(e/R) − e √(R² − e²))`, `e = 4`.
fn lens_area() -> f64 {
    2.0 * (100.0 * fmath::acos(0.4) - 4.0 * 84f64.sqrt())
}

fn lens3333_v0() -> f64 {
    20.0 * lens_area()
}

fn lens3333() -> Result<Brep, String> {
    let b = combine(
        &upright([-4.0, 0.0, 0.0], [1.0, 0.0, 0.0], 10.0, 20.0)?,
        &upright([4.0, 0.0, 0.0], [1.0, 0.0, 0.0], 10.0, 20.0)?,
        BooleanOp::Intersect,
    )?;
    checked(b, lens3333_v0(), "the lens prism")
}

/// One cusp rounded 1: the section of [`lens_cusp`] all along the straight edge, 20 long,
/// between the square end planes.
fn lens3333_cusp_r1() -> f64 {
    let (p, pieces, _) = lens_cusp(10.0, 4.0, 1.0);
    lens3333_v0() - 20.0 * area(p, &pieces)
}

fn lens3333_cusp_c1_lo() -> f64 {
    lens3333_v0() - reach(1.0, 20.0)
}

fn lens3333_v0_hi() -> f64 {
    lens3333_v0()
}

// ---- #2375, #12376, #15482, #15657: laws on arcs ending square in a plane ----------------

/// The half cylinder of radius 20, 10 high, `x ≥ 0`: its top arc runs from `(0, −20, 10)` to
/// `(0, 20, 10)`, and the flat `x = 0` holds the axis, so a round on the arc ends square in it.
fn d2375_v0() -> f64 {
    2000.0 * PI
}

fn d2375() -> Result<Brep, String> {
    let b = combine(
        &upright([0.0; 3], [-1.0, 0.0, 0.0], 20.0, 10.0)?,
        &block_at([0.0, -21.0, -1.0], [21.0, 42.0, 12.0])?,
        BooleanOp::Intersect,
    )?;
    checked(b, d2375_v0(), "the half cylinder")
}

fn d2375_law_15_to_3() -> f64 {
    d2375_v0() - law_ring(20.0, 1.5, 3.0, PI, true)
}

fn d2375_r2() -> f64 {
    d2375_v0() - ring_round(20.0, 2.0, true, PI)
}

fn d15482_law_0_to_3() -> f64 {
    d2375_v0() - law_ring(20.0, 0.0, 3.0, PI, true)
}

/// The block `[−30, 30] × [0, 30] × [0, 10]` less the half disc of radius 15 about the origin
/// (a half-round notch in its front face `y = 0`, which holds the notch's axis).
fn notch12376_v0() -> f64 {
    18000.0 - 1125.0 * PI
}

fn notch12376() -> Result<Brep, String> {
    let b = combine(
        &block_at([-30.0, 0.0, 0.0], [60.0, 30.0, 10.0])?,
        &upright([0.0, 0.0, -1.0], [0.0, -1.0, 0.0], 15.0, 12.0)?,
        BooleanOp::Subtract,
    )?;
    checked(b, notch12376_v0(), "the notched block")
}

/// The notch's rim: the material lies outside the circle, so the spandrel's centroid lies
/// `c` outside it.
fn notch12376_law_15_to_3() -> f64 {
    notch12376_v0() - law_ring(15.0, 1.5, 3.0, PI, false)
}

fn notch12376_r2() -> f64 {
    notch12376_v0() - ring_round(15.0, 2.0, false, PI)
}

/// The plate `[0, 40] × [−30, 30] × [0, 10]` with a half boss of radius 15, 20 high, `x ≥ 0`,
/// its flat flush with the plate's side `x = 0`.
fn dboss15657_v0() -> f64 {
    24000.0 + 2250.0 * PI
}

fn dboss15657() -> Result<Brep, String> {
    let half = combine(
        &upright([0.0, 0.0, 10.0], [-1.0, 0.0, 0.0], 15.0, 20.0)?,
        &block_at([0.0, -16.0, 9.0], [16.0, 32.0, 22.0])?,
        BooleanOp::Intersect,
    )?;
    let b = combine(
        &block_at([0.0, -30.0, 0.0], [40.0, 60.0, 10.0])?,
        &half,
        BooleanOp::Union,
    )?;
    checked(b, dboss15657_v0(), "the plate with a half boss")
}

fn dboss15657_law_1_to_2() -> f64 {
    dboss15657_v0() + law_ring(15.0, 1.0, 2.0, PI, false)
}

fn dboss15657_r2() -> f64 {
    dboss15657_v0() + ring_round(15.0, 2.0, false, PI)
}

// ---- #15482, #15600, #16446: laws on box edges --------------------------------------------

fn box40() -> Result<Brep, String> {
    checked(
        block_at([0.0; 3], [40.0, 30.0, 20.0])?,
        24000.0,
        "the block 40 × 30 × 20",
    )
}

fn box10() -> Result<Brep, String> {
    checked(
        block_at([0.0; 3], [10.0, 20.0, 30.0])?,
        6000.0,
        "the block 10 × 20 × 30",
    )
}

fn box40_law_0_to_3() -> f64 {
    24000.0 - law_straight(0.0, 3.0, 40.0)
}

fn box10_upright_law_4_to_2() -> f64 {
    6000.0 - law_straight(4.0, 2.0, 30.0)
}

fn box10_top_law_1_to_4() -> f64 {
    6000.0 - law_straight(1.0, 4.0, 10.0)
}

// ---- the table ---------------------------------------------------------------------------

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

const fn volume(mm3: fn() -> f64, faces: usize) -> Expect {
    Expect::Volume { mm3, faces }
}

const fn bounds(lo: fn() -> f64, hi: fn() -> f64) -> Expect {
    Expect::Bounds { lo, hi }
}

const fn same(of: &'static str) -> Expect {
    Expect::Same { of }
}

// points on the picked edges, off their vertices and the closed faces' seams
const FOOT_UPRIGHT: &[[f64; 3]] = &[[3.0, 4.0, 10.0]];
const FOOT_TILTED: &[[f64; 3]] = &[[6.006_188_163_315_588_5, 4.207_354_924_039_483, 10.0]];
const TOP_TILTED: &[[f64; 3]] = &[[
    11.356_323_753_044_258,
    2.701_511_529_340_699,
    33.084_439_575_552_9,
]];
const DIMPLE_RIM: &[[f64; 3]] = &[[3.6, 4.8, 10.0]];
const TRACK_START: &[[f64; 3]] = &[[4.242_640_687_119_286, 0.0, 5.757_359_312_880_714]];
const TRACK_BOTH: &[[f64; 3]] = &[
    [4.242_640_687_119_286, 0.0, 5.757_359_312_880_714],
    [
        3.674_234_614_174_767_7,
        2.121_320_343_559_642_4,
        5.757_359_312_880_714,
    ],
];
const ROD_ENDS: &[[f64; 3]] = &[[4.05, 5.4, 0.0], [4.05, 5.4, 60.0]];
const SLOT_WALLS: &[[f64; 3]] = &[
    [3.0, 5.0, 19.131_126_469_708_992],
    [-3.0, 5.0, 19.131_126_469_708_992],
];
const SLOT_LINES: &[[f64; 3]] = &[[3.0, 5.0, 12.0], [-3.0, 5.0, 12.0]];
const SLOT_ALL: &[[f64; 3]] = &[
    [3.0, 5.0, 19.131_126_469_708_992],
    [-3.0, 5.0, 19.131_126_469_708_992],
    [1.0, 15.968_719_422_671_311, 12.0],
    [1.0, -15.968_719_422_671_311, 12.0],
    [3.0, 5.0, 12.0],
    [-3.0, 5.0, 12.0],
];
const BORE_TOP: &[[f64; 3]] = &[[6.0, 8.0, 48.989_794_855_663_56]];
const BORE_TOP_TILTED: &[[f64; 3]] = &[[
    21.832_677_556_208_175,
    8.414_709_848_078_965,
    44.187_405_998_760_4,
]];
const BORE_TOP_OFF: &[[f64; 3]] = &[[
    20.578_079_279_234_174,
    20.414_709_848_078_964,
    40.740_425_562_287_655,
]];
const CAP_RIM: &[[f64; 3]] = &[[5.154_155_501_835_875, 8.027_121_592_631_756, -3.0]];
const ARCH_WALL: &[[f64; 3]] = &[[8.124_038_404_635_96, 3.0, -5.0]];
const ARCH_THREE: &[[f64; 3]] = &[
    [8.124_038_404_635_96, 3.0, -5.0],
    [8.124_038_404_635_96, -3.0, -5.0],
    [-9.110_433_579_144_3, 1.0, 4.0],
];
const ROLLER_FOOT: &[[f64; 3]] = &[[3.0, 4.0, 20.0]];
const ROLLER_RIM: &[[f64; 3]] = &[[6.0, 8.0, 20.0]];
const LENS_UP: &[[f64; 3]] = &[[0.0, 9.165_151_389_911_68, 10.0]];
const LENS_DOWN: &[[f64; 3]] = &[[0.0, -9.165_151_389_911_68, 10.0]];
const D_ARC: &[[f64; 3]] = &[[12.0, 16.0, 10.0]];
const NOTCH_RIM: &[[f64; 3]] = &[[9.0, 12.0, 10.0]];
const DBOSS_FOOT: &[[f64; 3]] = &[[12.0, 9.0, 10.0]];
const BOX40_TOP_FRONT: &[[f64; 3]] = &[[20.0, 0.0, 20.0]];
const BOX10_UPRIGHT: &[[f64; 3]] = &[[0.0, 0.0, 15.0]];
const BOX10_TOP_FRONT: &[[f64; 3]] = &[[5.0, 0.0, 30.0]];

/// The stand-ins, piece SX-24.
pub(crate) const PART_1: &[Standin] = &[
    // #7720
    Standin {
        issue: "#7720",
        group: "F8",
        what: "control: an upright boss's foot on a round plate, rounded 2",
        case: row(
            "7720-control-upright-boss-foot-round",
            boss7720_upright,
            &[(FOOT_UPRIGHT, Kind::Round, 2.0)],
            volume(boss7720_upright_foot_r2, 6),
        ),
    },
    Standin {
        issue: "#7720",
        group: "F8",
        what: "a boss tilted 30° on a round plate: its foot, an ellipse where the wedge runs from 60° to 120°, rounded 1",
        case: row(
            "7720-tilted-boss-foot-round",
            boss7720_tilted,
            &[(FOOT_TILTED, Kind::Round, 1.0)],
            bounds(boss7720_tilted_v0_lo, boss7720_tilted_foot_r1_hi),
        ),
    },
    Standin {
        issue: "#7720",
        group: "F8",
        what: "the tilted boss's top rim, its cap square to its axis, rounded 2",
        case: row(
            "7720-tilted-boss-top-rim-round",
            boss7720_tilted,
            &[(TOP_TILTED, Kind::Round, 2.0)],
            volume(boss7720_tilted_top_r2, 6),
        ),
    },
    // #7859
    Standin {
        issue: "#7859",
        group: "F8",
        what: "control: a turned disc with a spherical dimple centred on its axis, the dimple's rim rounded 1",
        case: row(
            "7859-control-dimple-rim-round",
            dimple7859,
            &[(DIMPLE_RIM, Kind::Round, 1.0)],
            volume(dimple7859_rim_r1, 5),
        ),
    },
    Standin {
        issue: "#7859",
        group: "F8",
        what: "the dimpled section turned 30°: a track arc on a cap, between the cap and the sphere, down to the pole on the axis, rounded 1",
        case: row(
            "7859-wedge-track-arc-round",
            wedge7859,
            &[(TRACK_START, Kind::Round, 1.0)],
            bounds(wedge7859_one_arc_lo, wedge7859_v0_hi),
        ),
    },
    Standin {
        issue: "#7859",
        group: "F8",
        what: "the wedge's track arc chamfered 1, the report's ask",
        case: row(
            "7859-wedge-track-arc-chamfer",
            wedge7859,
            &[(TRACK_START, Kind::Chamfer, 1.0)],
            bounds(wedge7859_one_arc_lo, wedge7859_v0_hi),
        ),
    },
    Standin {
        issue: "#7859",
        group: "F8",
        what: "both caps' track arcs rounded 1: they meet at the pole on the axis",
        case: row(
            "7859-wedge-both-track-arcs-round",
            wedge7859,
            &[(TRACK_BOTH, Kind::Round, 1.0)],
            bounds(wedge7859_two_arcs_lo, wedge7859_v0_hi),
        ),
    },
    // #12843
    Standin {
        issue: "#12843",
        group: "F8",
        what: "a rod of radius 6.75, both end circles rounded 6.74 (the tori's tube centres 0.01 from the axis)",
        case: row(
            "12843-rod-ends-rounded-just-under-full",
            rod12843,
            &[(ROD_ENDS, Kind::Round, 6.74)],
            volume(rod12843_r674, 5),
        ),
    },
    Standin {
        issue: "#12843",
        group: "F8",
        what: "the rod's ends rounded at its full radius 6.75: two half balls",
        case: row(
            "12843-rod-ends-rounded-full",
            rod12843,
            &[(ROD_ENDS, Kind::Round, 6.75)],
            volume(rod12843_r675, 3),
        ),
    },
    // #13406
    Standin {
        issue: "#13406",
        group: "F8",
        what: "a ball with a slot across its top: the two arcs where the slot's walls meet the sphere chamfered 1",
        case: row(
            "13406-slot-rim-chamfer",
            slot13406,
            &[(SLOT_WALLS, Kind::Chamfer, 1.0)],
            bounds(slot13406_rim_c1_lo, slot13406_v0_hi),
        ),
    },
    Standin {
        issue: "#13406",
        group: "F8",
        what: "the slot's two floor lines rounded 1: each fillet ends where it meets the sphere",
        case: row(
            "13406-slot-floor-lines-round",
            slot13406,
            &[(SLOT_LINES, Kind::Round, 1.0)],
            volume(slot13406_lines_r1, 6),
        ),
    },
    Standin {
        issue: "#13406",
        group: "F8",
        what: "the slot's six edges, its sphere arcs and its floor lines, chamfered 1 in one ask",
        case: row(
            "13406-slot-all-edges-chamfer",
            slot13406,
            &[(SLOT_ALL, Kind::Chamfer, 1.0)],
            bounds(slot13406_all_c1_lo, slot13406_all_c1_hi),
        ),
    },
    // #15133
    Standin {
        issue: "#15133",
        group: "F8",
        what: "control: a ball bored through its centre along z, the hole's top rim rounded 2",
        case: row(
            "15133-control-bore-rim-round",
            bore15133_axial,
            &[(BORE_TOP, Kind::Round, 2.0)],
            volume(bore15133_rim_r2, 3),
        ),
    },
    Standin {
        issue: "#15133",
        group: "F8",
        what: "the bore tilted 20° (its outline on the sphere is no circle in a view along z; the body is the control turned), top rim rounded 2",
        case: row(
            "15133-tilted-bore-rim-round",
            bore15133_tilted,
            &[(BORE_TOP_TILTED, Kind::Round, 2.0)],
            volume(bore15133_rim_r2, 3),
        ),
    },
    Standin {
        issue: "#15133",
        group: "F8",
        what: "control: the upright bore's top rim chamfered 1",
        case: row(
            "15133-control-bore-rim-chamfer",
            bore15133_axial,
            &[(BORE_TOP, Kind::Chamfer, 1.0)],
            bounds(bore15133_rim_c1_lo, bore15133_v0_hi),
        ),
    },
    Standin {
        issue: "#15133",
        group: "F8",
        what: "the tilted bore's top rim chamfered 1, the report's ask: the control turned",
        case: row(
            "15133-tilted-bore-rim-chamfer",
            bore15133_tilted,
            &[(BORE_TOP_TILTED, Kind::Chamfer, 1.0)],
            same("15133-control-bore-rim-chamfer"),
        ),
    },
    Standin {
        issue: "#15133",
        group: "F8",
        what: "a tilted bore 12 off the ball's centre: its rim is no plane curve, chamfered 1",
        case: row(
            "15133-off-centre-bore-rim-chamfer",
            off15133,
            &[(BORE_TOP_OFF, Kind::Chamfer, 1.0)],
            bounds(off15133_rim_c1_lo, off15133_v0_hi),
        ),
    },
    // #18506
    Standin {
        issue: "#18506",
        group: "F8",
        what: "control: a ball's cap 3 from its centre, the rim between the cap's plane and the sphere rounded 1",
        case: row(
            "18506-control-cap-rim-round",
            cap18506,
            &[(CAP_RIM, Kind::Round, 1.0)],
            volume(cap18506_rim_r1, 3),
        ),
    },
    Standin {
        issue: "#18506",
        group: "F8",
        what: "an arch, a ball less a slot 6 wide from below to 4 above its centre: one wall's arc with the sphere rounded 1",
        case: row(
            "18506-arch-wall-arc-round",
            arch18506,
            &[(ARCH_WALL, Kind::Round, 1.0)],
            bounds(arch18506_wall_r1_lo, arch18506_v0_hi),
        ),
    },
    Standin {
        issue: "#18506",
        group: "F8",
        what: "the arch's wall arc rounded 0.25 (the report: small rounds refused as if the bands overlapped)",
        case: row(
            "18506-arch-wall-arc-small-round",
            arch18506,
            &[(ARCH_WALL, Kind::Round, 0.25)],
            bounds(arch18506_wall_r025_lo, arch18506_v0_hi),
        ),
    },
    Standin {
        issue: "#18506",
        group: "F8",
        what: "the arch's three edges with the sphere, both walls' arcs and one ceiling arc, rounded 1",
        case: row(
            "18506-arch-three-edges-round",
            arch18506,
            &[(ARCH_THREE, Kind::Round, 1.0)],
            bounds(arch18506_three_r1_lo, arch18506_v0_hi),
        ),
    },
    // core#3327
    Standin {
        issue: "core#3327",
        group: "F8",
        what: "a turned roller, a collar of radius 10 and a shaft of 5: the concave circle at the step rounded 2",
        case: row(
            "core3327-roller-step-foot-round",
            roller3327,
            &[(ROLLER_FOOT, Kind::Round, 2.0)],
            volume(roller3327_foot_r2, 6),
        ),
    },
    Standin {
        issue: "core#3327",
        group: "F8",
        what: "the roller's collar rim rounded 2",
        case: row(
            "core3327-roller-collar-rim-round",
            roller3327,
            &[(ROLLER_RIM, Kind::Round, 2.0)],
            volume(roller3327_rim_r2, 6),
        ),
    },
    Standin {
        issue: "core#3327",
        group: "F8",
        what: "the roller's step foot and collar rim rounded 2 together, on one annulus",
        case: row(
            "core3327-roller-foot-and-rim-round",
            roller3327,
            &[
                (ROLLER_FOOT, Kind::Round, 2.0),
                (ROLLER_RIM, Kind::Round, 2.0),
            ],
            volume(roller3327_both_r2, 7),
        ),
    },
    // core#3333
    Standin {
        issue: "core#3333",
        group: "F8",
        what: "a lens prism (two cylinders of radius 10, 8 apart, intersected; 4 faces): one cylinder-cylinder edge, a 133° wedge, rounded 1",
        case: row(
            "core3333-lens-cusp-round",
            lens3333,
            &[(LENS_UP, Kind::Round, 1.0)],
            volume(lens3333_cusp_r1, 5),
        ),
    },
    Standin {
        issue: "core#3333",
        group: "F8",
        what: "the lens's twin cylinder-cylinder edge rounded 1",
        case: row(
            "core3333-lens-twin-cusp-round",
            lens3333,
            &[(LENS_DOWN, Kind::Round, 1.0)],
            volume(lens3333_cusp_r1, 5),
        ),
    },
    Standin {
        issue: "core#3333",
        group: "F8",
        what: "one cylinder-cylinder edge chamfered 1, the report's ask",
        case: row(
            "core3333-lens-cusp-chamfer",
            lens3333,
            &[(LENS_UP, Kind::Chamfer, 1.0)],
            bounds(lens3333_cusp_c1_lo, lens3333_v0_hi),
        ),
    },
    Standin {
        issue: "core#3333",
        group: "F8",
        what: "its twin chamfered 1: the mirror image, so the same as the first",
        case: row(
            "core3333-lens-twin-cusp-chamfer",
            lens3333,
            &[(LENS_DOWN, Kind::Chamfer, 1.0)],
            same("core3333-lens-cusp-chamfer"),
        ),
    },
    // #2375
    Standin {
        issue: "#2375",
        group: "F9",
        what: "a half cylinder's top arc (the faces at its ends: the flat, a plane through the axis) with a linear law from 1.5 to 3",
        case: row(
            "2375-half-cylinder-arc-law-round",
            d2375,
            &[(D_ARC, Kind::Law { from: 1.0, to: 2.0 }, 1.5)],
            volume(d2375_law_15_to_3, 5),
        ),
    },
    Standin {
        issue: "#2375",
        group: "F9",
        what: "control: the half cylinder's top arc rounded 2",
        case: row(
            "2375-control-half-cylinder-arc-round",
            d2375,
            &[(D_ARC, Kind::Round, 2.0)],
            volume(d2375_r2, 5),
        ),
    },
    // #12376
    Standin {
        issue: "#12376",
        group: "F9",
        what: "a half-round notch in a block's front face: its top rim (curved, its material outside the circle) with a linear law from 1.5 to 3",
        case: row(
            "12376-notch-rim-law-round",
            notch12376,
            &[(NOTCH_RIM, Kind::Law { from: 1.0, to: 2.0 }, 1.5)],
            volume(notch12376_law_15_to_3, 9),
        ),
    },
    Standin {
        issue: "#12376",
        group: "F9",
        what: "control: the notch's rim rounded 2 (the report: a constant radius works)",
        case: row(
            "12376-control-notch-rim-round",
            notch12376,
            &[(NOTCH_RIM, Kind::Round, 2.0)],
            volume(notch12376_r2, 9),
        ),
    },
    // #15482
    Standin {
        issue: "#15482",
        group: "F9",
        what: "a law from 0 to 3 along a box edge: the round closes to a point at the edge's first vertex",
        case: row(
            "15482-box-edge-law-closing-to-a-point",
            box40,
            &[(BOX40_TOP_FRONT, Kind::Law { from: 0.0, to: 1.0 }, 3.0)],
            volume(box40_law_0_to_3, 7),
        ),
    },
    Standin {
        issue: "#15482",
        group: "F9",
        what: "a law from 0 to 3 along the half cylinder's top arc, closing to a point at its first end",
        case: row(
            "15482-half-cylinder-arc-law-closing-to-a-point",
            d2375,
            &[(D_ARC, Kind::Law { from: 0.0, to: 1.0 }, 3.0)],
            volume(d15482_law_0_to_3, 5),
        ),
    },
    // #15600
    Standin {
        issue: "#15600",
        group: "F9",
        what: "a law from 4 down to 2 along a block's upright edge 30 long: its rails on the law's contact lines (the volume to 1e-9 holds them)",
        case: row(
            "15600-box-edge-law-4-to-2",
            box10,
            &[(BOX10_UPRIGHT, Kind::Law { from: 1.0, to: 0.5 }, 4.0)],
            volume(box10_upright_law_4_to_2, 7),
        ),
    },
    Standin {
        issue: "#15600",
        group: "F9",
        what: "a law from 1 up to 4 along the block's top front edge 10 long",
        case: row(
            "15600-box-edge-law-1-to-4",
            box10,
            &[(
                BOX10_TOP_FRONT,
                Kind::Law {
                    from: 0.25,
                    to: 1.0,
                },
                4.0,
            )],
            volume(box10_top_law_1_to_4, 7),
        ),
    },
    // #15657
    Standin {
        issue: "#15657",
        group: "F9",
        what: "a law on another pair of faces: a half boss's concave foot on a plate, from 1 to 2",
        case: row(
            "15657-half-boss-foot-law-round",
            dboss15657,
            &[(DBOSS_FOOT, Kind::Law { from: 0.5, to: 1.0 }, 2.0)],
            volume(dboss15657_law_1_to_2, 9),
        ),
    },
    Standin {
        issue: "#15657",
        group: "F9",
        what: "control: the half boss's foot rounded 2",
        case: row(
            "15657-control-half-boss-foot-round",
            dboss15657,
            &[(DBOSS_FOOT, Kind::Round, 2.0)],
            volume(dboss15657_r2, 9),
        ),
    },
];

/// Every case of the file's table (SX-05's sweep and SX-27's report read it). The B-spline
/// law rows ([`PEAKS`]) take a law `Kind` cannot name and run in their own test.
pub(crate) fn cases() -> Vec<CaseN> {
    PART_1.iter().map(|s| s.case).collect()
}

// ---- #16446: B-spline laws with a narrow peak and a kink ----------------------------------

/// A degree-1 B-spline law on the block 40 × 30 × 20's top front edge (40 long, from its
/// vertex at `x = 0`), and its truth.
struct Peak {
    /// `#N`.
    issue: &'static str,
    /// The case id.
    id: &'static str,
    /// What the law shows.
    what: &'static str,
    /// The clamped knots.
    knots: &'static [f64],
    /// The control values, mm: a degree-1 law's values at its knots.
    values: &'static [f64],
    /// The truth.
    expect: Expect,
}

/// The volume a piecewise-linear law takes along the edge 40 long: `Σ ∫ A(r)` over its
/// pieces, each [`law_straight`].
fn piecewise(knots: &[f64], values: &[f64]) -> f64 {
    let inner = &knots[1..knots.len() - 1];
    inner
        .windows(2)
        .zip(values.windows(2))
        .map(|(k, v)| law_straight(v[0], v[1], 40.0 * (k[1] - k[0])))
        .sum()
}

const PEAK_KNOTS: &[f64] = &[0.0, 0.0, 0.45, 0.5, 0.55, 1.0, 1.0];
const PEAK_VALUES: &[f64] = &[2.0, 2.0, 4.0, 2.0, 2.0];
const KINK_KNOTS: &[f64] = &[0.0, 0.0, 0.3, 1.0, 1.0];
const KINK_VALUES: &[f64] = &[2.0, 4.0, 3.0];

fn peak16446() -> f64 {
    24000.0 - piecewise(PEAK_KNOTS, PEAK_VALUES)
}

fn kink16446() -> f64 {
    24000.0 - piecewise(KINK_KNOTS, KINK_VALUES)
}

/// The B-spline law rows. scx cuts the edge at the law's breaks and makes each piece's round
/// its own face (`EdgeLaw`'s docs), on its own surface: the box's 6 faces and one per piece.
const PEAKS: &[Peak] = &[
    Peak {
        issue: "#16446",
        id: "16446-box-edge-law-with-a-narrow-peak",
        what: "a law of 2 rising to 4 and back over a twentieth of the edge in its middle: a peak narrower than a quarter of any span a sampled skin would take",
        knots: PEAK_KNOTS,
        values: PEAK_VALUES,
        expect: volume(peak16446, 10),
    },
    Peak {
        issue: "#16446",
        id: "16446-box-edge-law-with-a-kink",
        what: "a law of 2 rising to 4 at three tenths of the edge, then falling to 3: a kink inside the edge",
        knots: KINK_KNOTS,
        values: KINK_VALUES,
        expect: volume(kink16446, 8),
    },
];

/// The ask of `p` on the block's top front edge, its law from the edge's end at `x = 0`.
fn peak_ask(body: &Brep, p: &Peak) -> Result<BlendAsk, String> {
    let edge = edge_at(body, BOX40_TOP_FRONT[0]);
    let ends = body.edge(edge).ok_or("edge gone")?.ends();
    let at = |v| body.vertex(v).map_or(f64::NAN, |x| x.point().x);
    let from = if at(ends[0]) < at(ends[1]) {
        ends[0]
    } else {
        ends[1]
    };
    let values: Vec<_> = p.values.iter().map(|&v| mm(v)).collect();
    let law = EdgeLaw::bspline(
        Measure::Radius,
        LawRound::CrossSection,
        1,
        p.knots,
        &values,
        from,
    )
    .map_err(|x| format!("law: {x:?}"))?;
    Ok(BlendAsk {
        edges: vec![edge],
        size: Size::Law(Arc::new(law)),
        section: Section::Circle,
    })
}

/// Runs `p` into `tally`: I1, I2 against its truth, and I6.
fn judge_peak(p: &Peak, tally: &mut Tally) {
    let body = match box40() {
        Ok(b) => b,
        Err(x) => {
            tally.judge(p.id, Verdict::new(Class::NotJudged, x));
            return;
        }
    };
    let ask = match peak_ask(&body, p) {
        Ok(a) => vec![a],
        Err(x) => {
            tally.judge(p.id, Verdict::new(Class::NotJudged, x));
            return;
        }
    };
    let out = run(&body, &ask, &opts());
    if let Outcome::Built { sound, .. } = &out {
        tally.count(Invariant::Contract, sound.is_ok());
    }
    let mut v = against_truth(&out, &p.expect);
    if out.body().is_some() {
        tally.count(Invariant::Truth, v.class.passes());
    }
    let d = twice(&body, &ask, &opts());
    tally.count(Invariant::Determinism, d.is_ok());
    if let Err(x) = d {
        if v.class.passes() {
            v = Verdict::new(Class::Defect, x);
        } else {
            v.why = format!("{}; {x}", v.why);
        }
    }
    tally.judge(p.id, v);
}

/// Cases scx does not meet at the commit in the module doc.
const KNOWN: &[Known] = &[
    Known {
        case: "7859-wedge-track-arc-*",
        cause: "unsupported: blend_via_setback (BL14g): the track arc's end at the pole on the axis is a vertex with more edges than the vertex blend's closed form takes",
        row: "I/7859-wedge-track-arc",
    },
    Known {
        case: "7859-wedge-both-track-arcs-round",
        cause: "unsupported: blend_via_setback (BL14g): the two track arcs meet at the pole as a mitre turn, and a round there is not between two planes along a line",
        row: "I/7859-wedge-both-track-arcs-round",
    },
    Known {
        case: "12843-rod-ends-rounded-just-under-full",
        cause: "unsupported: plan_trace: the march along the end circle stalls (its step shrinks to 2e-5 and the leg takes too many spans) when the torus's tube centres lie 0.01 from the axis",
        row: "I/12843-rod-ends-rounded-just-under-full",
    },
    Known {
        case: "13406-slot-all-edges-chamfer",
        cause: "unsupported: blend_corner (BL9): where a wall's sphere arc, a floor arc and a floor line meet, three or more blends meet at one vertex",
        row: "I/13406-slot-all-edges-chamfer",
    },
    Known {
        case: "15133-off-centre-bore-rim-chamfer",
        cause: "refused, buildable: plan_trace: the chain turns at the vertex, the one vertex of the off-centre hole's closed rim, which is smooth there",
        row: "I/15133-off-centre-bore-rim-chamfer",
    },
    Known {
        case: "18506-arch-three-edges-round",
        cause: "unsupported: blend_via_setback (BL14g): a wall's arc meets the ceiling's arc as a mitre turn, and a round there is not between two planes along a line",
        row: "I/18506-arch-three-edges-round",
    },
];

// ---- the tests ----------------------------------------------------------------------------

/// Every row of the file judged into one tally against its `KNOWN`, as its tests judge them
/// slice by slice: what the suite's report (`suite_report`) reads.
pub(crate) fn tallies() -> Vec<(&'static str, Tally)> {
    let mut tally = Tally::new(KNOWN);
    table_n(&cases(), |_| true, &mut tally);
    for p in PEAKS {
        judge_peak(p, &mut tally);
    }
    vec![("reported: F8 curved on curved, F9 variable radius", tally)]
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

/// The F8 issues whose bodies are a ball with a slot, a bore or a cap: the slowest rows,
/// run in their own test (docs/02 §8.2).
const ON_A_BALL: &[&str] = &["#13406", "#15133", "#18506"];

/// F8's rows on a ball (`on_a_ball`) or on the other bodies.
fn of_f8(on_a_ball: bool) -> Vec<&'static Standin> {
    of_group("F8")
        .into_iter()
        .filter(|s| ON_A_BALL.contains(&s.issue) == on_a_ball)
        .collect()
}

#[test]
fn curved_and_law_reports_f8_curved_on_curved_turned_and_joined() {
    run_part(
        &of_f8(false),
        "reported: F8 curved-on-curved edges, turned and joined bodies",
    );
}

#[test]
fn curved_and_law_reports_f8_curved_on_curved_on_a_ball() {
    run_part(
        &of_f8(true),
        "reported: F8 curved-on-curved edges on a ball",
    );
}

#[test]
fn curved_and_law_reports_f9_variable_radius() {
    run_part(&of_group("F9"), "reported: F9 variable radius");
}

#[test]
fn curved_and_law_reports_f9_laws_with_breaks() {
    let mut tally = Tally::new(KNOWN);
    for p in PEAKS {
        judge_peak(p, &mut tally);
    }
    let report = tally.report("reported: F9 B-spline laws");
    println!("{report}");
    assert!(tally.clean(), "{report}");
}

#[test]
fn every_curved_and_law_row_names_its_issue_and_every_known_entry_covers_a_case() {
    assert_eq!(cases().len(), PART_1.len());
    let mut seen = std::collections::BTreeSet::new();
    let ids = PART_1
        .iter()
        .map(|s| (s.issue, s.group, s.what, s.case.id))
        .chain(PEAKS.iter().map(|p| (p.issue, "F9", p.what, p.id)));
    for (issue, group, what, id) in ids {
        assert!(seen.insert(id), "{id} is in the tables twice");
        let n = issue.trim_start_matches('#').replace("core#", "core");
        assert!(
            id.starts_with(&format!("{n}-")),
            "{id}: the id does not start with its issue {issue}"
        );
        assert!(group == "F8" || group == "F9", "{id}: group {group}");
        assert!(!what.is_empty(), "{id}");
    }
    // the four tests run every row once between them, so an entry that covers no row of
    // the tables covers no case of any tally
    let unused: Vec<&str> = KNOWN
        .iter()
        .filter(|k| !seen.iter().any(|id| k.covers(id)))
        .map(|k| k.case)
        .collect();
    assert!(
        unused.is_empty(),
        "known entries that cover no case: {unused:?}"
    );
}

/// The removed section by horizontal slices, for the second derivation: between `x_in(z)`
/// and `x_out(z)` for `z` in `[z0, z1]`, its area and the volume it sweeps,
/// `∫ (x_out − x_in) dz` and `∫ π (x_out² − x_in²) dz`.
fn slices(x_in: impl Fn(f64) -> f64, x_out: impl Fn(f64) -> f64, z0: f64, z1: f64) -> (f64, f64) {
    (
        integral(|z| x_out(z) - x_in(z), z0, z1),
        integral(|z| PI * (x_out(z) * x_out(z) - x_in(z) * x_in(z)), z0, z1),
    )
}

/// `∫ f(z) dz` over the ball arc's span `[c_z + r sin u0, c_z + r]`, substituted
/// `z = c_z + r sin u` so the arc's `√(r² − (z − c_z)²) = r cos u` is smooth.
fn over_ball(f: impl Fn(f64, f64) -> f64, cz: f64, r: f64, z0: f64) -> f64 {
    let u0 = fmath::asin(((z0 - cz) / r).clamp(-1.0, 1.0));
    integral(
        |u| {
            let z = cz + r * fmath::sin(u);
            f(z, r * fmath::cos(u)) * r * fmath::cos(u)
        },
        u0,
        FRAC_PI_2,
    )
}

#[test]
fn the_curved_and_law_closed_forms_agree_with_a_second_derivation() {
    let close = |a: f64, b: f64, what: &str| {
        assert!(
            (a - b).abs() <= 1e-10 * b.abs().max(1.0),
            "{what}: {a} != {b}"
        );
    };
    // Green on a square edge's spandrel and its ring: suite::truth's closed forms
    for r in [0.5, 1.0, 2.0] {
        let pieces = [
            Piece::To([10.0, 0.0]),
            Piece::To([10.0, r]),
            Piece::Arc {
                centre: [10.0 - r, r],
                to: [10.0 - r, 0.0],
            },
        ];
        close(
            area([10.0 - r, 0.0], &pieces),
            spandrel(r),
            "spandrel by Green",
        );
        close(
            swept([10.0 - r, 0.0], &pieces),
            ring_round(10.0, r, true, 2.0 * PI),
            "rim ring by Green",
        );
    }
    // the sections' volumes by horizontal slices: between the ball's outer arc and a sphere
    let (e, pieces, c) = cap_rim(10.0, -3.0, 1.0);
    let ts_z = c[1] * 10.0 / 9.0;
    let ball_part = over_ball(
        |z, half| PI * ((100.0 - z * z) - (c[0] + half) * (c[0] + half)),
        c[1],
        1.0,
        ts_z,
    );
    close(swept(e, &pieces), ball_part, "cap rim by slices");
    let (e, pieces, c) = dimple_rim(6.0, 10.0, 1.0);
    let ts_z = 10.0 + (c[1] - 10.0) * 6.0 / 7.0;
    let ball_part = over_ball(
        |z, half| PI * ((c[0] - half) * (c[0] - half) - (36.0 - (z - 10.0) * (z - 10.0))),
        c[1],
        1.0,
        ts_z,
    );
    close(swept(e, &pieces), ball_part, "dimple rim by slices");
    // the bore: between the wall and the ball's inner half over the ball's height, between
    // the ball's outer half and the sphere above the sphere's foot, then between the wall and
    // the sphere above the ball
    let (e, pieces, c) = bore_rim(10.0, 50.0, 2.0);
    let ts_z = c[1] * 50.0 / 48.0;
    let inner = over_ball(
        |_, half| PI * ((c[0] - half) * (c[0] - half) - 100.0),
        c[1],
        2.0,
        c[1],
    );
    let outer = over_ball(
        |z, half| PI * ((2500.0 - z * z) - (c[0] + half) * (c[0] + half)),
        c[1],
        2.0,
        ts_z,
    );
    let high = slices(|_| 10.0, |z| (2500.0 - z * z).sqrt(), c[1] + 2.0, e[1]).1;
    close(
        swept(e, &pieces),
        inner + outer + high,
        "bore rim by slices",
    );
    // the lens's cusp section by vertical slices, each side of the axis: between the ball's
    // top arc and the circle that bounds the lens there
    let (p, pieces, c) = lens_cusp(10.0, 4.0, 1.0);
    let ta_x = -4.0 + 4.0 * 10.0 / 9.0;
    let side = |sign: f64| {
        integral(
            |x| {
                let bound = (100.0 - (x + sign * 4.0) * (x + sign * 4.0)).sqrt();
                bound - (c[1] + (1.0 - x * x).sqrt())
            },
            0.0,
            ta_x,
        )
    };
    close(
        area(p, &pieces),
        2.0 * side(1.0),
        "lens cusp by slices (mirror halves)",
    );
    // the lens by slices, and the napkin ring, the cap and the arch's slot by their formulas
    // (`x + 4 = 10 sin u` keeps the chord's square root off the quadrature's ends)
    close(
        lens_area(),
        2.0 * integral(
            |u| 200.0 * fmath::cos(u) * fmath::cos(u),
            fmath::asin(0.4),
            FRAC_PI_2,
        ),
        "lens",
    );
    close(
        bore15133_v0(),
        4.0 / 3.0 * PI * 125_000.0
            - integral(|s| 2.0 * PI * s * 2.0 * (2500.0 - s * s).sqrt(), 0.0, 10.0),
        "napkin ring",
    );
    close(
        off15133_v0(),
        4.0 / 3.0 * PI * 125_000.0
            - integral(
                |u| {
                    // the hole's chord at `y = OFF + 10 sin u` across the axis, then along x
                    // across it
                    let (y, half) = (OFF + 10.0 * fmath::sin(u), 10.0 * fmath::cos(u));
                    integral(|x| 2.0 * (2500.0 - x * x - y * y).sqrt(), -half, half) * half
                },
                -FRAC_PI_2,
                FRAC_PI_2,
            ),
        "off-centre bore by Cartesian slices",
    );
    close(
        cap18506_v0(),
        integral(|z| PI * (100.0 - z * z), -10.0, -3.0),
        "cap",
    );
    // a full round of the rod's ends is a capsule
    close(
        rod12843_r675(),
        PI * 6.75 * 6.75 * (60.0 - 13.5) + 4.0 / 3.0 * PI * 6.75 * 6.75 * 6.75,
        "capsule",
    );
    // the laws by quadrature of their sections
    for (big, r0, r1, inside) in [
        (20.0, 1.5, 3.0, true),
        (20.0, 0.0, 3.0, true),
        (15.0, 1.5, 3.0, false),
        (15.0, 1.0, 2.0, false),
    ] {
        let s = if inside { -1.0 } else { 1.0 };
        let q = integral(
            |t| {
                let r = r0 + (r1 - r0) * t / PI;
                (big + s * spandrel_centroid(r)) * spandrel(r)
            },
            0.0,
            PI,
        );
        close(law_ring(big, r0, r1, PI, inside), q, "law on an arc");
    }
    close(
        law_straight(4.0, 2.0, 30.0),
        integral(|z| spandrel(4.0 - 2.0 * z / 30.0), 0.0, 30.0),
        "law on a line",
    );
    // the peak law piece by piece: 2 to x = 18, up to 4 at 20, down to 2 at 22, 2 to 40
    let up = integral(|x| spandrel(2.0 + (x - 18.0)), 18.0, 20.0);
    let down = integral(|x| spandrel(4.0 - (x - 20.0)), 20.0, 22.0);
    close(
        piecewise(PEAK_KNOTS, PEAK_VALUES),
        spandrel(2.0) * 36.0 + up + down,
        "the peak law",
    );
    // the foot's ellipse lies between the circles of its semi-axes
    let l = foot7720_len();
    assert!(l > 2.0 * PI * 5.0 && l < 2.0 * PI * 5.0 / fmath::cos(30f64.to_radians()));
}
