// Written for solidcorex. Apache-2.0.
//! Family I, group F3 (plan 3.9): reported blends refused for their size ("larger than the
//! faces beside its edges allow", a named fit that does not build or is too small), each as a
//! small synthetic stand-in with a geometric expectation. Part 2 ([`PART_2`], SX-12) holds
//! #14846 #15072 #15388 #16782 #20515 #21345 #23551 #24374 #24512 and solidcore core#3298
//! core#3306 core#3426.
//!
//! Recipes: synthetic stand-ins from the public text of those issues
//! (`gh issue view <n> -R tangency-labs/solidcraft`, `-R tangency-labs/solidcore` for
//! `core#N`), reduced to planes and cylinders; #15072 and #15388 re-express our own probe
//! recipes. No reporter file, attachment, name or measurement is in any case, and no truth is
//! a kernel's output: each is a closed form derived beside it (or in `suite::truth`), a
//! closed-form bound, or a refusal bounded by the geometry. Three issues of the batch have
//! no case because their text does not give the geometry: #20018 and #23594 (only the
//! reporter's design), #22150 (the design is the reporter's own, inline; its text alone does
//! not fix the narrow face).
//!
//! Where the geometry says something other than the report, the case follows the geometry:
//! #20515's wall rounded back-first cannot take the front round of 6 (the case is a sized
//! refusal), while front-first it builds (a closed form).
//!
//! `KNOWN_2` measured at scx `59563c0e47a609df98ed7aafd9ad393138411985` (the suite's base on
//! the fork's `blend-suite` branch).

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
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;
use scx_testkit::relations::Known;

use crate::suite::bodies::{block_at, combine, cylinder_at, prism_in};
use crate::suite::judge::{CaseN, Expect, Tally, table_n};
use crate::suite::run::{Kind, asks, doc, mm, run, vol};
use crate::suite::truth::{
    ball_corner, integral, mitre_turn, ring_chamfer, ring_round, spandrel, straight_chamfer,
};

// ---- helpers --------------------------------------------------------------------------------

/// `b`, its volume checked against the closed form `want` to `1e-12` relative.
fn checked(b: Brep, want: f64, what: &str) -> Result<Brep, String> {
    let v = vol(&b)?;
    if (v - want).abs() > 1e-12 * want {
        return Err(format!("{what} measures {v}, not {want}"));
    }
    Ok(b)
}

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

fn opts() -> BlendOptions {
    BlendOptions::default()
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
    checked(block_at([0.0; 3], [40.0, 30.0, 4.0])?, 4800.0, "the plate")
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
    checked(b, 800.0 + 10.0 * spandrel(3.0), "the rounded L")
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
    checked(b, 16000.0 - 20.0 * groove(), "the joined boxes")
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
    checked(s, 11120.0 + 36.0 * spandrel(4.0), "the slotted foot")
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
    checked(block_at([0.0; 3], [40.0, 20.0, 10.0])?, 8000.0, "the plate")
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
    checked(b, 8000.0 - 20.0 * spandrel(2.0), "the cube rounded 2")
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
    checked(b, cube_bc4_v(), "the cube rounded 4 twice")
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
    checked(
        b,
        4000.0 - 20.0 * spandrel(4.5),
        "the wall rounded at the back",
    )
}

/// The wall, its front top edge (y = 0) rounded r 6.
fn wall_front() -> Result<Brep, String> {
    let w = block_at([0.0; 3], [20.0, 10.0, 20.0])?;
    let b = blended(&w, &[[10.0, 0.0, 20.0]], Kind::Round, 6.0, &opts())?;
    checked(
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
    checked(prism_xz(&pts, 10.0)?, roof_v(w), "the roof")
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
    checked(block_at([0.0; 3], [40.0, 30.0, 6.0])?, 7200.0, "the plate")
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
    checked(b, 1575.0, "the L step")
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
    checked(b, frame_and_ring_v(), "the frame and ring")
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
    checked(b, 564.0, "the ribbed plate")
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
    checked(b, 13824.0 - 350.0 * PI, "the cross-bored cube")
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
    checked(t, tube_with_holes_v(), "the tube with holes")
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

const fn volume(mm3: fn() -> f64, faces: usize) -> Expect {
    Expect::Volume { mm3, faces }
}

const fn bounds(lo: fn() -> f64, hi: fn() -> f64) -> Expect {
    Expect::Bounds { lo, hi }
}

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

/// Every stand-in of this file, for the report and the named-size sweep.
pub(crate) fn cases() -> Vec<CaseN> {
    PART_2.to_vec()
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
    let all = cases();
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
