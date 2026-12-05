// Written for solidcorex. Apache-2.0.
//! Family S: the 102 split rows. A face beside a blended edge is split by planes (outside the
//! blend's band, at its rail, in strips inside it, slanted across it, across the picked edge
//! itself), and the blend must give the body it gives with no split: a split changes the
//! face structure, never the solid, so every row's truth is its base's closed form.
//!
//! Six bases at one size each (`Box`, `LBlock`, `Corner3` 4; `CylRim`, `BossFoot` 3;
//! `TwoEdges` 6), each transform as a round and as an equal chamfer (50 transforms twice, and
//! two across a closed rim as a chamfer only). Every row runs through `suite::judge::table`:
//! its closed-form volume and healed face count (I2), the same body as the unsplit run on
//! the 90 rows with a split (I3), the contract (I1), two runs alike (I6) and the asks in any
//! order alike (I7).
//!
//! **Origin.** Ported row for row from the blend track's split suite (`SPLIT_ROWS` in
//! `solidcore-ops/tests/tangent_rollover.rs` on `blendtrack/blend-track`, from its
//! `EXPERIMENT.md`): the same ids, splits and picks, written fresh for scx. Synthetic
//! recipes; no reporter file or measurement. History: on that track's solidcore baseline 24
//! of the 102 failed at one level or both (14 refused at both, 10 failed inside the corner
//! step at one level or both), and none built a wrong body. scx's own figure is `KNOWN` below, measured at the
//! commit in `suite`'s module doc: 36 rows right, 58 unsupported by name (48 `blend_unrolled`,
//! BL16, a split line inside the band; 10 a rail at a seam or a crossing on a slanted cut) and
//! 8 built with the right volume but one or three faces more once healed (the pieces of a
//! chamfer, or of a round at the corner, over a split edge get one surface in frames or cone
//! radii that differ by rounding, or by 6e-7 mm on the short piece, so `Draft::heal` keeps them apart).
//! Those 8 are the `wrong` of the report's classes line; none of them, and no other row,
//! builds a wrong volume (`the_rows_known_for_extra_faces_still_give_the_closed_form_volume`). The healed face counts worked by hand hold on
//! every `none` row.
//!
//! scx does not propagate an ask along tangent edges: `suite::run::asks` chains each pick over
//! the pieces of a split edge, and the `across*` rows list both pieces anyway.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::BlendOptions;
use scx_testkit::relations::Known;

use crate::suite::alter::{Alter, apply};
use crate::suite::bodies::{Base, Build, base};
use crate::suite::judge::{Case, Expect, Tally, table};
use crate::suite::run::{Kind, Outcome, asks, run};
use crate::suite::truth::{
    ball_corner, chamfer_mitre3, ring_chamfer, ring_round, straight_chamfer, straight_round,
};

// ------------------------------------------------------------------------- closed forms

/// `24000 − 40 A(4)`: the box's top front edge rounded.
fn box_round() -> f64 {
    24000.0 - straight_round(4.0, 40.0)
}

/// `24000 − 40 · 4²/2`.
fn box_chamfer() -> f64 {
    24000.0 - straight_chamfer(4.0, 4.0, 40.0)
}

/// `4500π − 2π (15 − c(3)) A(3)`: the cylinder's top rim rounded.
fn cyl_round() -> f64 {
    4500.0 * PI - ring_round(15.0, 3.0, true, 2.0 * PI)
}

/// `4500π − 2π (15 − 1) · 3²/2`.
fn cyl_chamfer() -> f64 {
    4500.0 * PI - ring_chamfer(15.0, 3.0, true, 2.0 * PI)
}

/// `20000 + 40 A(4)`: the L-block's concave edge rounded (a fillet adds material).
fn l_round() -> f64 {
    20000.0 + straight_round(4.0, 40.0)
}

/// `20000 + 40 · 4²/2`.
fn l_chamfer() -> f64 {
    20000.0 + straight_chamfer(4.0, 4.0, 40.0)
}

/// `36000 + 1500π + 2π (10 + c(3)) A(3)`: the boss's foot filleted.
fn boss_round() -> f64 {
    36000.0 + 1500.0 * PI + ring_round(10.0, 3.0, false, 2.0 * PI)
}

/// `36000 + 1500π + 2π (10 + 1) · 3²/2`.
fn boss_chamfer() -> f64 {
    36000.0 + 1500.0 * PI + ring_chamfer(10.0, 3.0, false, 2.0 * PI)
}

/// `24000 − A(4) (36 + 26 + 16) − 4³ (1 − π/6)`: three rounds meeting on a ball at the corner
/// (0, 0, 20), each straight to `r` from it.
fn corner_round() -> f64 {
    24000.0 - straight_round(4.0, 36.0 + 26.0 + 16.0) - ball_corner(4.0)
}

/// `24000 − 8 (40 + 30 + 20) + 3 · 4³/4`: three chamfers mitred at the corner
/// (`ChamferCorner::Mitre`, the default).
fn corner_chamfer() -> f64 {
    24000.0 - straight_chamfer(4.0, 4.0, 90.0) + chamfer_mitre3(4.0)
}

/// `24000 − 80 A(6)`: the two long top edges rounded.
fn two_round() -> f64 {
    24000.0 - straight_round(6.0, 80.0)
}

/// `24000 − 80 · 6²/2`.
fn two_chamfer() -> f64 {
    24000.0 - straight_chamfer(6.0, 6.0, 80.0)
}

/// What every row of `base` blended as `kind` gives: its closed form and its faces once
/// healed (the base's faces, one per blended edge, and the ball at the round corner).
const fn closed(base: Base, kind: Kind) -> Expect {
    let round = matches!(kind, Kind::Round);
    let (mm3, faces): (fn() -> f64, usize) = match base {
        Base::Box if round => (box_round, 7),
        Base::Box => (box_chamfer, 7),
        Base::CylRim if round => (cyl_round, 4),
        Base::CylRim => (cyl_chamfer, 4),
        Base::LBlock if round => (l_round, 9),
        Base::LBlock => (l_chamfer, 9),
        Base::BossFoot if round => (boss_round, 9),
        Base::BossFoot => (boss_chamfer, 9),
        Base::Corner3 if round => (corner_round, 10),
        Base::Corner3 => (corner_chamfer, 9),
        Base::TwoEdges if round => (two_round, 8),
        Base::TwoEdges => (two_chamfer, 8),
        _ => panic!("not a base of the split rows"),
    };
    Expect::Volume { mm3, faces }
}

/// The base's blend size.
const fn size_of(base: Base) -> f64 {
    match base {
        Base::CylRim | Base::BossFoot => 3.0,
        Base::TwoEdges => 6.0,
        _ => 4.0,
    }
}

const fn row(
    id: &'static str,
    base: Base,
    kind: Kind,
    alters: &'static [Alter],
    picks: &'static [[f64; 3]],
) -> Case {
    Case::new(
        id,
        base,
        alters,
        picks,
        kind,
        size_of(base),
        closed(base, kind),
    )
}

/// The face through `face_at` split by the plane through `origin` with `normal`.
const fn split(face_at: [f64; 3], origin: [f64; 3], normal: [f64; 3]) -> Alter {
    Alter::Plane {
        face_at,
        origin,
        normal,
    }
}

// ------------------------------------------------------------------ faces, axes, picks

const X: [f64; 3] = [1.0, 0.0, 0.0];
const Y: [f64; 3] = [0.0, 1.0, 0.0];
const Z: [f64; 3] = [0.0, 0.0, 1.0];

/// The box's top.
const TOP: [f64; 3] = [20.0, 15.0, 20.0];
/// The box's front (y = 0).
const FRONT: [f64; 3] = [20.0, 0.0, 5.0];
/// The cylinder's wall.
const SIDE: [f64; 3] = [0.0, 15.0, 10.0];
/// The cylinder's top.
const DISC: [f64; 3] = [0.0, 0.0, 20.0];
/// The L-block's floor (z = 10).
const FLOOR: [f64; 3] = [20.0, 10.0, 10.0];
/// The L-block's wall (y = 20).
const WALL: [f64; 3] = [20.0, 20.0, 20.0];
/// The boss's wall.
const BOSS: [f64; 3] = [30.0, 40.0, 20.0];

const BOX_E: &[[f64; 3]] = &[[20.0, 0.0, 20.0]];
const RIM_E: &[[f64; 3]] = &[[0.0, 15.0, 20.0]];
/// The rim at 90° and at 10°: off the seam vertex at 0°.
const RIM_E2: &[[f64; 3]] = &[
    [0.0, 15.0, 20.0],
    [14.772_116_295_183_121, 2.604_722_665_003_955, 20.0],
];
const L_E: &[[f64; 3]] = &[[20.0, 20.0, 10.0]];
const FOOT_E: &[[f64; 3]] = &[[30.0, 40.0, 10.0]];
const C3_E: &[[f64; 3]] = &[[20.0, 0.0, 20.0], [0.0, 15.0, 20.0], [0.0, 0.0, 10.0]];
const C3_TOP: &[[f64; 3]] = &[
    [20.0, 0.0, 20.0],
    [0.0, 15.0, 20.0],
    [0.0, 0.0, 10.0],
    [0.0, 1.0, 20.0],
];
const C3_FAR: &[[f64; 3]] = &[
    [20.0, 0.0, 20.0],
    [0.0, 15.0, 20.0],
    [0.0, 0.0, 10.0],
    [0.0, 3.0, 20.0],
];
const C3_FRONT: &[[f64; 3]] = &[
    [20.0, 0.0, 20.0],
    [0.0, 15.0, 20.0],
    [0.0, 0.0, 10.0],
    [0.0, 0.0, 19.0],
];
const TWO_E: &[[f64; 3]] = &[[20.0, 0.0, 20.0], [20.0, 30.0, 20.0]];
const BOX_HALVES: &[[f64; 3]] = &[[7.0, 0.0, 20.0], [30.0, 0.0, 20.0]];
const L_HALVES: &[[f64; 3]] = &[[7.0, 20.0, 10.0], [30.0, 20.0, 10.0]];
const BOX_SHORT: &[[f64; 3]] = &[[20.0, 0.0, 20.0], [39.85, 0.0, 20.0]];
const BOX_HALF: &[[f64; 3]] = &[[30.0, 0.0, 20.0]];

// -------------------------------------------------------------------------- the rows

/// The rows, `<base>-<transform>-<round|chamfer>`, each at its base's size with its base's
/// closed form.
#[rustfmt::skip]
const CASES: &[Case] = {
    use Base::{BossFoot, Box as Bx, Corner3, CylRim, LBlock, TwoEdges};
    use Kind::{Chamfer as C, Round as R};
    &[
    // no split
    row("box-none-round", Bx, R, &[], BOX_E),
    row("box-none-chamfer", Bx, C, &[], BOX_E),
    row("cylrim-none-round", CylRim, R, &[], RIM_E),
    row("cylrim-none-chamfer", CylRim, C, &[], RIM_E),
    row("lblock-none-round", LBlock, R, &[], L_E),
    row("lblock-none-chamfer", LBlock, C, &[], L_E),
    row("bossfoot-none-round", BossFoot, R, &[], FOOT_E),
    row("bossfoot-none-chamfer", BossFoot, C, &[], FOOT_E),
    row("corner3-none-round", Corner3, R, &[], C3_E),
    row("corner3-none-chamfer", Corner3, C, &[], C3_E),
    row("twoedges-none-round", TwoEdges, R, &[], TWO_E),
    row("twoedges-none-chamfer", TwoEdges, C, &[], TWO_E),
    // splits outside the band
    row("box-out-round", Bx, R, &[split(TOP, [0.0, 8.0, 0.0], Y)], BOX_E),
    row("box-out-chamfer", Bx, C, &[split(TOP, [0.0, 8.0, 0.0], Y)], BOX_E),
    row("cylrim-out-round", CylRim, R, &[split(SIDE, [0.0, 0.0, 12.0], Z)], RIM_E),
    row("cylrim-out-chamfer", CylRim, C, &[split(SIDE, [0.0, 0.0, 12.0], Z)], RIM_E),
    row("lblock-out-round", LBlock, R, &[split(FLOOR, [0.0, 10.0, 0.0], Y)], L_E),
    row("lblock-out-chamfer", LBlock, C, &[split(FLOOR, [0.0, 10.0, 0.0], Y)], L_E),
    row("bossfoot-out-round", BossFoot, R, &[split(BOSS, [0.0, 0.0, 20.0], Z)], FOOT_E),
    row("bossfoot-out-chamfer", BossFoot, C, &[split(BOSS, [0.0, 0.0, 20.0], Z)], FOOT_E),
    row("box-2out-round", Bx, R, &[split(TOP, [0.0, 8.0, 0.0], Y), split(TOP, [0.0, 12.0, 0.0], Y)], BOX_E),
    row("box-2out-chamfer", Bx, C, &[split(TOP, [0.0, 8.0, 0.0], Y), split(TOP, [0.0, 12.0, 0.0], Y)], BOX_E),
    row("cylrim-2out-round", CylRim, R, &[split(SIDE, [0.0, 0.0, 12.0], Z), split(SIDE, [0.0, 0.0, 8.0], Z)], RIM_E),
    row("cylrim-2out-chamfer", CylRim, C, &[split(SIDE, [0.0, 0.0, 12.0], Z), split(SIDE, [0.0, 0.0, 8.0], Z)], RIM_E),
    // a split at the rail, just before it and just past it
    row("box-at-rail-round", Bx, R, &[split(TOP, [0.0, 4.0, 0.0], Y)], BOX_E),
    row("box-at-rail-chamfer", Bx, C, &[split(TOP, [0.0, 4.0, 0.0], Y)], BOX_E),
    row("box-before-rail-round", Bx, R, &[split(TOP, [0.0, 3.999, 0.0], Y)], BOX_E),
    row("box-before-rail-chamfer", Bx, C, &[split(TOP, [0.0, 3.999, 0.0], Y)], BOX_E),
    row("box-past-rail-round", Bx, R, &[split(TOP, [0.0, 4.001, 0.0], Y)], BOX_E),
    row("box-past-rail-chamfer", Bx, C, &[split(TOP, [0.0, 4.001, 0.0], Y)], BOX_E),
    row("cylrim-at-rail-round", CylRim, R, &[split(SIDE, [0.0, 0.0, 17.0], Z)], RIM_E),
    row("cylrim-at-rail-chamfer", CylRim, C, &[split(SIDE, [0.0, 0.0, 17.0], Z)], RIM_E),
    row("lblock-at-rail-round", LBlock, R, &[split(FLOOR, [0.0, 16.0, 0.0], Y)], L_E),
    row("lblock-at-rail-chamfer", LBlock, C, &[split(FLOOR, [0.0, 16.0, 0.0], Y)], L_E),
    // one strip inside the band
    row("box-1strip-round", Bx, R, &[split(TOP, [0.0, 2.0, 0.0], Y)], BOX_E),
    row("box-1strip-chamfer", Bx, C, &[split(TOP, [0.0, 2.0, 0.0], Y)], BOX_E),
    row("cylrim-1strip-round", CylRim, R, &[split(SIDE, [0.0, 0.0, 18.5], Z)], RIM_E),
    row("cylrim-1strip-chamfer", CylRim, C, &[split(SIDE, [0.0, 0.0, 18.5], Z)], RIM_E),
    row("lblock-1strip-floor-round", LBlock, R, &[split(FLOOR, [0.0, 18.0, 0.0], Y)], L_E),
    row("lblock-1strip-floor-chamfer", LBlock, C, &[split(FLOOR, [0.0, 18.0, 0.0], Y)], L_E),
    row("lblock-1strip-wall-round", LBlock, R, &[split(WALL, [0.0, 0.0, 12.0], Z)], L_E),
    row("lblock-1strip-wall-chamfer", LBlock, C, &[split(WALL, [0.0, 0.0, 12.0], Z)], L_E),
    row("bossfoot-1strip-round", BossFoot, R, &[split(BOSS, [0.0, 0.0, 11.5], Z)], FOOT_E),
    row("bossfoot-1strip-chamfer", BossFoot, C, &[split(BOSS, [0.0, 0.0, 11.5], Z)], FOOT_E),
    // one strip inside the band and one outside
    row("box-1in-1out-round", Bx, R, &[split(TOP, [0.0, 2.0, 0.0], Y), split(TOP, [0.0, 8.0, 0.0], Y)], BOX_E),
    row("box-1in-1out-chamfer", Bx, C, &[split(TOP, [0.0, 2.0, 0.0], Y), split(TOP, [0.0, 8.0, 0.0], Y)], BOX_E),
    row("lblock-1in-1out-round", LBlock, R, &[split(FLOOR, [0.0, 18.0, 0.0], Y), split(FLOOR, [0.0, 10.0, 0.0], Y)], L_E),
    row("lblock-1in-1out-chamfer", LBlock, C, &[split(FLOOR, [0.0, 18.0, 0.0], Y), split(FLOOR, [0.0, 10.0, 0.0], Y)], L_E),
    row("bossfoot-1in-1out-round", BossFoot, R, &[split(BOSS, [0.0, 0.0, 11.5], Z), split(BOSS, [0.0, 0.0, 18.0], Z)], FOOT_E),
    row("bossfoot-1in-1out-chamfer", BossFoot, C, &[split(BOSS, [0.0, 0.0, 11.5], Z), split(BOSS, [0.0, 0.0, 18.0], Z)], FOOT_E),
    // strips inside a convex rim's band on the cylinder's wall
    row("cylrim-2strips-side-round", CylRim, R, &[split(SIDE, [0.0, 0.0, 19.0], Z), split(SIDE, [0.0, 0.0, 18.0], Z)], RIM_E),
    row("cylrim-2strips-side-chamfer", CylRim, C, &[split(SIDE, [0.0, 0.0, 19.0], Z), split(SIDE, [0.0, 0.0, 18.0], Z)], RIM_E),
    row("cylrim-3strips-side-round", CylRim, R, &[split(SIDE, [0.0, 0.0, 19.0], Z), split(SIDE, [0.0, 0.0, 18.2], Z), split(SIDE, [0.0, 0.0, 17.5], Z)], RIM_E),
    row("cylrim-3strips-side-chamfer", CylRim, C, &[split(SIDE, [0.0, 0.0, 19.0], Z), split(SIDE, [0.0, 0.0, 18.2], Z), split(SIDE, [0.0, 0.0, 17.5], Z)], RIM_E),
    // a slanted split crossing a concave rail partway, on a plane
    row("lblock-slant-floor-round", LBlock, R, &[split(FLOOR, [0.0, 18.0, 0.0], [0.1, 1.0, 0.0])], L_E),
    row("lblock-slant-floor-chamfer", LBlock, C, &[split(FLOOR, [0.0, 18.0, 0.0], [0.1, 1.0, 0.0])], L_E),
    row("lblock-slant-wall-round", LBlock, R, &[split(WALL, [20.0, 0.0, 14.0], [0.1, 0.0, 1.0])], L_E),
    row("lblock-slant-wall-chamfer", LBlock, C, &[split(WALL, [20.0, 0.0, 14.0], [0.1, 0.0, 1.0])], L_E),
    // a split that reaches the picked edge
    row("box-across-round", Bx, R, &[split(TOP, [15.0, 0.0, 0.0], X)], BOX_HALVES),
    row("box-across-chamfer", Bx, C, &[split(TOP, [15.0, 0.0, 0.0], X)], BOX_HALVES),
    row("lblock-across-round", LBlock, R, &[split(FLOOR, [15.0, 0.0, 0.0], X)], L_HALVES),
    row("lblock-across-chamfer", LBlock, C, &[split(FLOOR, [15.0, 0.0, 0.0], X)], L_HALVES),
    row("box-across-1pick-round", Bx, R, &[split(TOP, [15.0, 0.0, 0.0], X)], BOX_HALF),
    row("box-across-1pick-chamfer", Bx, C, &[split(TOP, [15.0, 0.0, 0.0], X)], BOX_HALF),
    row("box-across-short-round", Bx, R, &[split(TOP, [39.7, 0.0, 0.0], X)], BOX_SHORT),
    row("box-across-short-chamfer", Bx, C, &[split(TOP, [39.7, 0.0, 0.0], X)], BOX_SHORT),
    row("cylrim-chord-round", CylRim, R, &[split(DISC, [13.5, 0.0, 0.0], X)], RIM_E2),
    row("cylrim-chord-chamfer", CylRim, C, &[split(DISC, [13.5, 0.0, 0.0], X)], RIM_E2),
    // two bands
    row("twoedges-between-bands-round", TwoEdges, R, &[split(TOP, [0.0, 15.0, 0.0], Y)], TWO_E),
    row("twoedges-between-bands-chamfer", TwoEdges, C, &[split(TOP, [0.0, 15.0, 0.0], Y)], TWO_E),
    row("twoedges-in-one-band-round", TwoEdges, R, &[split(TOP, [0.0, 3.0, 0.0], Y)], TWO_E),
    row("twoedges-in-one-band-chamfer", TwoEdges, C, &[split(TOP, [0.0, 3.0, 0.0], Y)], TWO_E),
    // a corner's split outside its bands
    row("corner3-corner-strip-far-round", Corner3, R, &[split(TOP, [0.0, 6.0, 0.0], Y)], C3_FAR),
    row("corner3-corner-strip-far-chamfer", Corner3, C, &[split(TOP, [0.0, 6.0, 0.0], Y)], C3_FAR),
    // two and three strips in a convex band
    row("box-2strips-round", Bx, R, &[split(TOP, [0.0, 1.0, 0.0], Y), split(TOP, [0.0, 2.5, 0.0], Y)], BOX_E),
    row("box-2strips-chamfer", Bx, C, &[split(TOP, [0.0, 1.0, 0.0], Y), split(TOP, [0.0, 2.5, 0.0], Y)], BOX_E),
    row("box-3strips-round", Bx, R, &[split(TOP, [0.0, 1.0, 0.0], Y), split(TOP, [0.0, 2.0, 0.0], Y), split(TOP, [0.0, 3.0, 0.0], Y)], BOX_E),
    row("box-3strips-chamfer", Bx, C, &[split(TOP, [0.0, 1.0, 0.0], Y), split(TOP, [0.0, 2.0, 0.0], Y), split(TOP, [0.0, 3.0, 0.0], Y)], BOX_E),
    // two and three strips in a concave band
    row("lblock-2strips-floor-round", LBlock, R, &[split(FLOOR, [0.0, 19.0, 0.0], Y), split(FLOOR, [0.0, 17.5, 0.0], Y)], L_E),
    row("lblock-2strips-floor-chamfer", LBlock, C, &[split(FLOOR, [0.0, 19.0, 0.0], Y), split(FLOOR, [0.0, 17.5, 0.0], Y)], L_E),
    row("lblock-3strips-floor-round", LBlock, R, &[split(FLOOR, [0.0, 19.0, 0.0], Y), split(FLOOR, [0.0, 18.0, 0.0], Y), split(FLOOR, [0.0, 17.0, 0.0], Y)], L_E),
    row("lblock-3strips-floor-chamfer", LBlock, C, &[split(FLOOR, [0.0, 19.0, 0.0], Y), split(FLOOR, [0.0, 18.0, 0.0], Y), split(FLOOR, [0.0, 17.0, 0.0], Y)], L_E),
    row("lblock-2strips-wall-round", LBlock, R, &[split(WALL, [0.0, 0.0, 11.0], Z), split(WALL, [0.0, 0.0, 12.5], Z)], L_E),
    row("lblock-2strips-wall-chamfer", LBlock, C, &[split(WALL, [0.0, 0.0, 11.0], Z), split(WALL, [0.0, 0.0, 12.5], Z)], L_E),
    // strips in a cylinder's wall at a foot
    row("bossfoot-2strips-cyl-round", BossFoot, R, &[split(BOSS, [0.0, 0.0, 11.0], Z), split(BOSS, [0.0, 0.0, 12.0], Z)], FOOT_E),
    row("bossfoot-2strips-cyl-chamfer", BossFoot, C, &[split(BOSS, [0.0, 0.0, 11.0], Z), split(BOSS, [0.0, 0.0, 12.0], Z)], FOOT_E),
    row("bossfoot-3strips-cyl-round", BossFoot, R, &[split(BOSS, [0.0, 0.0, 11.0], Z), split(BOSS, [0.0, 0.0, 11.8], Z), split(BOSS, [0.0, 0.0, 12.5], Z)], FOOT_E),
    row("bossfoot-3strips-cyl-chamfer", BossFoot, C, &[split(BOSS, [0.0, 0.0, 11.0], Z), split(BOSS, [0.0, 0.0, 11.8], Z), split(BOSS, [0.0, 0.0, 12.5], Z)], FOOT_E),
    // slanted, across a rail
    row("box-slant-round", Bx, R, &[split(TOP, [0.0, 2.0, 0.0], [-0.1, 1.0, 0.0])], BOX_E),
    row("box-slant-chamfer", Bx, C, &[split(TOP, [0.0, 2.0, 0.0], [-0.1, 1.0, 0.0])], BOX_E),
    row("cylrim-slant-side-round", CylRim, R, &[split(SIDE, [0.0, 0.0, 17.0], [-0.05, 0.0, 1.0])], RIM_E),
    row("cylrim-slant-side-chamfer", CylRim, C, &[split(SIDE, [0.0, 0.0, 17.0], [-0.05, 0.0, 1.0])], RIM_E),
    row("bossfoot-slant-cyl-round", BossFoot, R, &[split(BOSS, [30.0, 30.0, 13.0], [0.05, 0.0, 1.0])], FOOT_E),
    row("bossfoot-slant-cyl-chamfer", BossFoot, C, &[split(BOSS, [30.0, 30.0, 13.0], [0.05, 0.0, 1.0])], FOOT_E),
    row("twoedges-slant-both-round", TwoEdges, R, &[split(TOP, [0.0, 2.0, 0.0], [-0.65, 1.0, 0.0])], TWO_E),
    row("twoedges-slant-both-chamfer", TwoEdges, C, &[split(TOP, [0.0, 2.0, 0.0], [-0.65, 1.0, 0.0])], TWO_E),
    // a strip at a three-edge corner
    row("corner3-corner-strip-top-round", Corner3, R, &[split(TOP, [0.0, 2.0, 0.0], Y)], C3_TOP),
    row("corner3-corner-strip-top-chamfer", Corner3, C, &[split(TOP, [0.0, 2.0, 0.0], Y)], C3_TOP),
    row("corner3-corner-strip-front-round", Corner3, R, &[split(FRONT, [0.0, 0.0, 18.0], Z)], C3_FRONT),
    row("corner3-corner-strip-front-chamfer", Corner3, C, &[split(FRONT, [0.0, 0.0, 18.0], Z)], C3_FRONT),
    // a split across a closed rim, chamfer only
    row("cylrim-across-top-chamfer", CylRim, C, &[split(DISC, [5.0, 0.0, 0.0], X)], RIM_E2),
    row("cylrim-across-top-1pick-chamfer", CylRim, C, &[split(DISC, [5.0, 0.0, 0.0], X)], RIM_E),
    ]
};

/// The family's table, for the sweeps that read every family (`named_size`, `suite_report`).
#[allow(dead_code, reason = "read by the sweeps that land after this family")]
pub(crate) fn cases() -> &'static [Case] {
    CASES
}

/// Rows that do not meet their expectation at the scx commit in `suite`'s module doc.
const KNOWN: &[Known] = &[
    Known {
        case: "box-before-rail-*",
        cause: "unsupported: blend_unrolled (BL16): the overflow is not built: the face the round is off runs on smoothly across the edge (a split line inside the band)",
        row: "S/box-before-rail",
    },
    Known {
        case: "box-1strip-*",
        cause: "unsupported: blend_unrolled (BL16): the overflow is not built: the face the round is off runs on smoothly across the edge (a split line inside the band)",
        row: "S/box-1strip",
    },
    Known {
        case: "box-1in-1out-*",
        cause: "unsupported: blend_unrolled (BL16): the overflow is not built: the face the round is off runs on smoothly across the edge (a split line inside the band)",
        row: "S/box-1in-1out",
    },
    Known {
        case: "box-2strips-*",
        cause: "unsupported: blend_unrolled (BL16): the overflow is not built: the face the round is off runs on smoothly across the edge (a split line inside the band)",
        row: "S/box-2strips",
    },
    Known {
        case: "box-3strips-*",
        cause: "unsupported: blend_unrolled (BL16): the overflow is not built: the face the round is off runs on smoothly across the edge (a split line inside the band)",
        row: "S/box-3strips",
    },
    Known {
        case: "box-slant-*",
        cause: "unsupported: blend_unrolled (BL16): the overflow is not built: the face the round is off runs on smoothly across the edge (a split line inside the band)",
        row: "S/box-slant",
    },
    Known {
        case: "cylrim-1strip-*",
        cause: "unsupported: blend_unrolled (BL16): the overflow is not built: the face the round is off runs on smoothly across the edge (a split line inside the band)",
        row: "S/cylrim-1strip",
    },
    Known {
        case: "cylrim-2strips-side-*",
        cause: "unsupported: blend_unrolled (BL16): the overflow is not built: the face the round is off runs on smoothly across the edge (a split line inside the band)",
        row: "S/cylrim-2strips-side",
    },
    Known {
        case: "cylrim-3strips-side-*",
        cause: "unsupported: blend_unrolled (BL16): the overflow is not built: the face the round is off runs on smoothly across the edge (a split line inside the band)",
        row: "S/cylrim-3strips-side",
    },
    Known {
        case: "cylrim-chord-*",
        cause: "unsupported: blend_unrolled (BL16): the overflow is not built: the face the round is off runs on smoothly across the edge (a split line inside the band)",
        row: "S/cylrim-chord",
    },
    Known {
        case: "twoedges-in-one-band-*",
        cause: "unsupported: blend_unrolled (BL16): the overflow is not built: the face the round is off runs on smoothly across the edge (a split line inside the band)",
        row: "S/twoedges-in-one-band",
    },
    Known {
        case: "corner3-corner-strip-top-*",
        cause: "unsupported: blend_unrolled (BL16): the overflow is not built: the face the round is off runs on smoothly across the edge (a split line inside the band)",
        row: "S/corner3-corner-strip-top",
    },
    Known {
        case: "corner3-corner-strip-front-*",
        cause: "unsupported: blend_unrolled (BL16): the overflow is not built: the face the round is off runs on smoothly across the edge (a split line inside the band)",
        row: "S/corner3-corner-strip-front",
    },
    Known {
        case: "lblock-1strip-floor-*",
        cause: "unsupported: blend_unrolled (BL16): the overflow is not built: the chain is concave (a split line inside the band)",
        row: "S/lblock-1strip-floor",
    },
    Known {
        case: "lblock-1strip-wall-*",
        cause: "unsupported: blend_unrolled (BL16): the overflow is not built: the chain is concave (a split line inside the band)",
        row: "S/lblock-1strip-wall",
    },
    Known {
        case: "lblock-1in-1out-*",
        cause: "unsupported: blend_unrolled (BL16): the overflow is not built: the chain is concave (a split line inside the band)",
        row: "S/lblock-1in-1out",
    },
    Known {
        case: "lblock-slant-floor-*",
        cause: "unsupported: blend_unrolled (BL16): the overflow is not built: the chain is concave (a split line inside the band)",
        row: "S/lblock-slant-floor",
    },
    Known {
        case: "lblock-2strips-floor-*",
        cause: "unsupported: blend_unrolled (BL16): the overflow is not built: the chain is concave (a split line inside the band)",
        row: "S/lblock-2strips-floor",
    },
    Known {
        case: "lblock-3strips-floor-*",
        cause: "unsupported: blend_unrolled (BL16): the overflow is not built: the chain is concave (a split line inside the band)",
        row: "S/lblock-3strips-floor",
    },
    Known {
        case: "lblock-2strips-wall-*",
        cause: "unsupported: blend_unrolled (BL16): the overflow is not built: the chain is concave (a split line inside the band)",
        row: "S/lblock-2strips-wall",
    },
    Known {
        case: "bossfoot-1strip-*",
        cause: "unsupported: blend_unrolled (BL16): the overflow is not built: the chain is concave (a split line inside the band)",
        row: "S/bossfoot-1strip",
    },
    Known {
        case: "bossfoot-1in-1out-*",
        cause: "unsupported: blend_unrolled (BL16): the overflow is not built: the chain is concave (a split line inside the band)",
        row: "S/bossfoot-1in-1out",
    },
    Known {
        case: "bossfoot-2strips-cyl-*",
        cause: "unsupported: blend_unrolled (BL16): the overflow is not built: the chain is concave (a split line inside the band)",
        row: "S/bossfoot-2strips-cyl",
    },
    Known {
        case: "bossfoot-3strips-cyl-*",
        cause: "unsupported: blend_unrolled (BL16): the overflow is not built: the chain is concave (a split line inside the band)",
        row: "S/bossfoot-3strips-cyl",
    },
    Known {
        case: "cylrim-at-rail-*",
        cause: "unsupported: blend_rail_at_seam: a closed edge's rail on the face meets its seam with no crossing found (a cut on the wall at the rail)",
        row: "S/cylrim-at-rail",
    },
    Known {
        case: "cylrim-slant-side-*",
        cause: "unsupported: geom_rail_at_seam: the rail along the closed edge stops at the face's seam instead of running on across it (a slanted cut on the cylinder)",
        row: "S/cylrim-slant-side",
    },
    Known {
        case: "bossfoot-slant-cyl-*",
        cause: "unsupported: geom_rail_at_seam: the rail along the closed edge stops at the face's seam instead of running on across it (a slanted cut on the cylinder)",
        row: "S/bossfoot-slant-cyl",
    },
    Known {
        case: "lblock-slant-wall-*",
        cause: "unsupported: geom_crossing: the end faces' shared edge does not cross the round along the edge at one point (a slanted cut crossing the rail)",
        row: "S/lblock-slant-wall",
    },
    Known {
        case: "twoedges-slant-both-*",
        cause: "unsupported: geom_crossing: the end faces' shared edge does not cross the round along the edge at one point (a slanted cut crossing the rail)",
        row: "S/twoedges-slant-both",
    },
    Known {
        case: "box-across-chamfer",
        cause: "wrong: volume off by 0 (within 1e-9); 8 faces once healed, not 7: the two chamfer planes over the split edge's pieces are one plane whose frames' origins differ by rounding (x 1.5e-22 against 1.4e-14), so `Draft::heal`, which merges faces on one surface by `==`, keeps both",
        row: "S/box-across",
    },
    Known {
        case: "box-across-1pick-chamfer",
        cause: "wrong: volume off by 0 (within 1e-9); 8 faces once healed, not 7: the two chamfer planes over the split edge's pieces are one plane whose frames' origins differ by rounding (x 1.5e-22 against 1.4e-14), so `Draft::heal`, which merges faces on one surface by `==`, keeps both",
        row: "S/box-across-1pick",
    },
    Known {
        case: "box-across-short-chamfer",
        cause: "wrong: volume off by 0 (within 1e-9); 8 faces once healed, not 7: the two chamfer planes over the split edge's pieces are one plane whose frames' origins differ along the edge by 6.0e-7 mm (x 2.6e-23 against 6.0e-7), more than rounding, so `Draft::heal`, which merges faces on one surface by `==`, keeps both",
        row: "S/box-across-short",
    },
    Known {
        case: "lblock-across-chamfer",
        cause: "wrong: volume off by 0 (within 1e-9); 10 faces once healed, not 9: the two chamfer planes over the split edge's pieces are one plane whose frames' origins differ by rounding (x 1.5e-22 against 1.4e-14), so `Draft::heal`, which merges faces on one surface by `==`, keeps both",
        row: "S/lblock-across",
    },
    Known {
        case: "cylrim-across-top-chamfer",
        cause: "wrong: volume off by 0 (within 1e-9); 7 faces once healed, not 4: the chamfer over the rim's pieces comes out as four cone faces of one cone whose radii differ by rounding (15, 15.000000000000002 twice, not side by side, and 15.000000000000004), so `Draft::heal`, which merges neighbouring faces on one surface by `==`, keeps all four; the top's two pieces do merge",
        row: "S/cylrim-across-top",
    },
    Known {
        case: "cylrim-across-top-1pick-chamfer",
        cause: "wrong: volume off by 0 (within 1e-9); 7 faces once healed, not 4: the chamfer over the rim's pieces comes out as four cone faces of one cone whose radii differ by rounding (15, 15.000000000000002 twice, not side by side, and 15.000000000000004), so `Draft::heal`, which merges neighbouring faces on one surface by `==`, keeps all four; the top's two pieces do merge",
        row: "S/cylrim-across-top-1pick",
    },
    Known {
        case: "corner3-corner-strip-far-round",
        cause: "wrong: volume off by 0 (within 1e-9); 11 faces once healed, not 10: the two round cylinders over the split top edge's pieces are one cylinder whose frames' origins differ by rounding (y 0 against 4.4e-16), so `Draft::heal`, which merges faces on one surface by `==`, keeps both",
        row: "S/corner3-corner-strip-far",
    },
    Known {
        case: "corner3-corner-strip-far-chamfer",
        cause: "wrong: volume off by 0 (within 1e-9); 10 faces once healed, not 9: the two chamfer planes over the split top edge's pieces are one plane whose frames' origins differ by rounding (y 1.6e-22 against 4.4e-16), so `Draft::heal`, which merges faces on one surface by `==`, keeps both",
        row: "S/corner3-corner-strip-far",
    },
];

/// Every row of the family judged into one tally against its `KNOWN`, as its tests judge
/// them slice by slice: what the suite's report (`suite_report`) reads.
pub(crate) fn tallies() -> Vec<(&'static str, Tally)> {
    let mut tally = Tally::new(KNOWN);
    table(CASES, |_| true, &mut tally);
    vec![("split rows", tally)]
}

/// The bases of the six tests, one each.
const TESTED: [Base; 6] = [
    Base::Box,
    Base::CylRim,
    Base::LBlock,
    Base::BossFoot,
    Base::Corner3,
    Base::TwoEdges,
];

/// The rows on `base`, judged; the test fails on a new break or a stale `KNOWN` entry.
fn rows_on(base: Base, name: &str) {
    let mut tally = Tally::new(KNOWN);
    table(CASES, |c| c.base == base, &mut tally);
    let report = tally.report(name);
    println!("{report}");
    assert!(tally.clean(), "{report}");
}

#[test]
fn a_split_support_changes_no_blend_on_the_box() {
    rows_on(Base::Box, "split rows, box");
}

#[test]
fn a_split_support_changes_no_blend_on_the_cylinder_rim() {
    rows_on(Base::CylRim, "split rows, cylinder rim");
}

#[test]
fn a_split_support_changes_no_blend_on_the_l_block() {
    rows_on(Base::LBlock, "split rows, l-block");
}

#[test]
fn a_split_support_changes_no_blend_at_the_boss_foot() {
    rows_on(Base::BossFoot, "split rows, boss foot");
}

#[test]
fn a_split_support_changes_no_blend_at_a_three_edge_corner() {
    rows_on(Base::Corner3, "split rows, three-edge corner");
}

#[test]
fn a_split_support_changes_no_blend_of_two_edges() {
    rows_on(Base::TwoEdges, "split rows, two edges");
}

/// Every row is on a base one of the six tests runs, the table holds the 102 rows (50
/// transforms twice and two chamfer-only), and every `KNOWN` entry covers a row: the six
/// tests run every row, so an entry no row matches is one no tally uses.
#[test]
fn every_split_row_is_in_a_test() {
    for c in CASES {
        assert!(TESTED.contains(&c.base), "{} is in no test", c.id);
    }
    assert_eq!(CASES.len(), 102);
    let rounds = CASES.iter().filter(|c| c.kind == Kind::Round).count();
    assert_eq!(rounds, 50);
    for c in CASES.iter().filter(|c| c.kind == Kind::Round) {
        let twin = c.id.replace("-round", "-chamfer");
        assert!(
            CASES.iter().any(|d| d.id == twin
                && d.kind == Kind::Chamfer
                && d.base == c.base
                && d.alters == c.alters
                && d.picks == c.picks),
            "{} has no chamfer twin",
            c.id
        );
    }
    let unused: Vec<&str> = KNOWN
        .iter()
        .filter(|k| !CASES.iter().any(|c| k.covers(c.id)))
        .map(|k| k.case)
        .collect();
    assert!(
        unused.is_empty(),
        "KNOWN entries covering no row: {unused:?}"
    );
    // a tally takes the first entry that covers a row, so a second one would never be used
    for c in CASES {
        let n = KNOWN.iter().filter(|k| k.covers(c.id)).count();
        assert!(n <= 1, "{} is covered by {n} KNOWN entries", c.id);
    }
}

/// The rows known as `wrong:` for their healed face count alone (`volume off by 0`) still
/// build the base's closed-form volume, pass the contract and have no more healed faces than
/// their cause states: the class `wrong` covers a volume error and any face count, so without this
/// a wrong volume or a further face on one of them would count as known.
#[test]
fn the_rows_known_for_extra_faces_still_give_the_closed_form_volume() {
    let rows: Vec<&Case> = CASES
        .iter()
        .filter(|c| {
            KNOWN
                .iter()
                .any(|k| k.cause.starts_with("wrong: volume off by 0 ") && k.covers(c.id))
        })
        .collect();
    assert_eq!(rows.len(), 8);
    for c in rows {
        let cause = KNOWN.iter().find(|k| k.covers(c.id)).unwrap().cause;
        // "...; <n> faces once healed, not <m>: ..."
        let stated: usize = cause
            .split_once("; ")
            .and_then(|(_, t)| t.split_once(' '))
            .and_then(|(n, _)| n.parse().ok())
            .unwrap_or_else(|| panic!("{}: no face count in the cause", c.id));
        let body = apply(&base(c.base, Build::Direct).unwrap(), c.alters).unwrap();
        let a = asks(&body, c.picks, c.kind, c.size).unwrap();
        let Outcome::Built {
            volume,
            sound,
            healed_faces,
            ..
        } = run(&body, &a, &BlendOptions::default())
        else {
            panic!("{} no longer builds", c.id);
        };
        sound.unwrap_or_else(|e| panic!("{}: {e}", c.id));
        let Expect::Volume { mm3, faces } = c.expect else {
            panic!("{} has no closed-form volume", c.id);
        };
        let want = mm3();
        assert!(
            (volume - want).abs() <= 1e-9 * want,
            "{}: volume {volume}, truth {want}: a wrong body, not only extra faces",
            c.id
        );
        // fewer extra faces is scx getting better; more is a new break
        let healed = healed_faces.unwrap_or_else(|| panic!("{}: the heal refuses it", c.id));
        assert!(
            healed > faces && healed <= stated,
            "{}: {healed} faces once healed, truth {faces}, known as {stated}",
            c.id
        );
    }
}
