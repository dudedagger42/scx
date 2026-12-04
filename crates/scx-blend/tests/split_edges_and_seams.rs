// Written for solidcorex. Apache-2.0.
//! Family E of the blend suite: changes of representation other than a face split, each
//! judged against the same blend on the unchanged solid (I3). An edge cut in two where it is
//! picked, a closed rim cut at one or two points, an unpicked edge a rail ends on cut inside
//! and outside the band, a cylinder's seam turned by sixteenths, and the same solid built
//! by a union in place of one constructor (also with a face then split in the band). Two
//! sets of placements close it: a sphere cut flat across each of the six half axes, its
//! flat's rim rounded, and a cylinder notched at four places round its seam, the rim
//! opposite the notch rounded; each set must blend alike wherever it sits.
//!
//! Every unchanged reference has the closed form of plan 3.2; the placements gate on mutual
//! equality and on closed-form bounds (plan 3.3). Synthetic; written for scx from the
//! blend-track split suite (plan §3.3). `KNOWN` was measured at scx
//! `59563c0e47a609df98ed7aafd9ad393138411985` (main, 2026-12-04), the suite's commit.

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
use scx_num::frame::Frame;
use scx_testkit::bodies::made;
use scx_testkit::relations::Known;

use crate::suite::alter::Alter;
use crate::suite::bodies::{Base, Build, base, block_at, combine};
use crate::suite::judge::{CaseN, Expect, Tally, table_n};
use crate::suite::run::{Kind, doc, mm};
use crate::suite::truth::{
    ball_corner, chamfer_mitre3, ring_chamfer, ring_round, spandrel, straight_chamfer,
    straight_round,
};

// ---------------------------------------------------------------------------------------
// Bodies

fn box_direct() -> Result<Brep, String> {
    base(Base::Box, Build::Direct)
}

fn box_joined() -> Result<Brep, String> {
    base(Base::Box, Build::Joined)
}

fn cyl_direct() -> Result<Brep, String> {
    base(Base::CylRim, Build::Direct)
}

fn cyl_joined() -> Result<Brep, String> {
    base(Base::CylRim, Build::Joined)
}

fn lblock_direct() -> Result<Brep, String> {
    base(Base::LBlock, Build::Direct)
}

fn lblock_joined() -> Result<Brep, String> {
    base(Base::LBlock, Build::Joined)
}

fn bossfoot() -> Result<Brep, String> {
    base(Base::BossFoot, Build::Joined)
}

/// The sphere of diameter 30 about the origin less everything beyond 8 from its centre
/// along `axis` (0, 1, 2 for x, y, z) on the side `sign`: one flat, a circle of radius √161.
fn sphere_flat(axis: usize, sign: f64) -> Result<Brep, String> {
    let ball = made::sphere(&Frame::WORLD, mm(15.0), &doc())
        .map_err(|e| format!("sphere: {e:?}"))?
        .body;
    let mut at = [-20.0; 3];
    let mut size = [40.0; 3];
    at[axis] = if sign > 0.0 { 8.0 } else { -20.0 };
    size[axis] = 12.0;
    let flat = combine(&ball, &block_at(at, size)?, BooleanOp::Subtract)?;
    check_volume(&flat, cut_sphere(), "the cut sphere")
}

fn sphere_px() -> Result<Brep, String> {
    sphere_flat(0, 1.0)
}
fn sphere_nx() -> Result<Brep, String> {
    sphere_flat(0, -1.0)
}
fn sphere_py() -> Result<Brep, String> {
    sphere_flat(1, 1.0)
}
fn sphere_ny() -> Result<Brep, String> {
    sphere_flat(1, -1.0)
}
fn sphere_pz() -> Result<Brep, String> {
    sphere_flat(2, 1.0)
}
fn sphere_nz() -> Result<Brep, String> {
    sphere_flat(2, -1.0)
}

/// [`Base::CylRim`] with the 4 × 4 × 4 block at `(15 cos θ − 2, 15 sin θ − 2, 17)` taken
/// out: a notch through the top rim `quarters` quarter turns from the cylinder's seam (on
/// +x). The cosine and sine are written exactly, so the four notches are congruent.
fn notched(quarters: u8) -> Result<Brep, String> {
    let (c, s) = match quarters % 4 {
        0 => (1.0, 0.0),
        1 => (0.0, 1.0),
        2 => (-1.0, 0.0),
        _ => (0.0, -1.0),
    };
    let notch = block_at([15.0 * c - 2.0, 15.0 * s - 2.0, 17.0], [4.0, 4.0, 4.0])?;
    let b = combine(&cyl_direct()?, &notch, BooleanOp::Subtract)?;
    check_volume(&b, notched_cylinder(), "the notched cylinder")
}

fn notch_0() -> Result<Brep, String> {
    notched(0)
}
fn notch_90() -> Result<Brep, String> {
    notched(1)
}
fn notch_180() -> Result<Brep, String> {
    notched(2)
}
fn notch_270() -> Result<Brep, String> {
    notched(3)
}

/// `b` when its volume is `want` to `1e-12` relative.
fn check_volume(b: &Brep, want: f64, what: &str) -> Result<Brep, String> {
    let v = crate::suite::run::vol(b)?;
    if (v - want).abs() > 1e-12 * want {
        return Err(format!("{what} measures {v}, not {want}"));
    }
    Ok(b.clone())
}

fn default_opts() -> BlendOptions {
    BlendOptions::default()
}

// ---------------------------------------------------------------------------------------
// Truths (closed forms; plan 3.2 and 3.3)

fn box_round() -> f64 {
    24000.0 - straight_round(4.0, 40.0)
}
fn box_chamfer() -> f64 {
    24000.0 - straight_chamfer(4.0, 4.0, 40.0)
}
fn cyl_round() -> f64 {
    4500.0 * PI - ring_round(15.0, 3.0, true, 2.0 * PI)
}
fn cyl_chamfer() -> f64 {
    4500.0 * PI - ring_chamfer(15.0, 3.0, true, 2.0 * PI)
}
fn lblock_round() -> f64 {
    20000.0 + straight_round(4.0, 40.0)
}
fn lblock_chamfer() -> f64 {
    20000.0 + straight_chamfer(4.0, 4.0, 40.0)
}
fn bossfoot_round() -> f64 {
    36000.0 + 1500.0 * PI + ring_round(10.0, 3.0, false, 2.0 * PI)
}
fn bossfoot_chamfer() -> f64 {
    36000.0 + 1500.0 * PI + ring_chamfer(10.0, 3.0, false, 2.0 * PI)
}
/// Three rounds r 4 on 90 of edge, less the 12 the ball takes from their ends, less the ball.
fn corner3_round() -> f64 {
    24000.0 - spandrel(4.0) * (90.0 - 12.0) - ball_corner(4.0)
}
/// Three chamfers 4 on 90 of edge, the mitred corner's shared volume counted back.
fn corner3_chamfer() -> f64 {
    24000.0 - straight_chamfer(4.0, 4.0, 90.0) + chamfer_mitre3(4.0)
}
fn twoedges_round() -> f64 {
    24000.0 - 2.0 * straight_round(6.0, 40.0)
}
fn twoedges_chamfer() -> f64 {
    24000.0 - 2.0 * straight_chamfer(6.0, 6.0, 40.0)
}

/// The sphere r 15 less the cap of height 7 beyond the flat at 8: `4500π − π 7² (45 − 7)/3`.
fn cut_sphere() -> f64 {
    4500.0 * PI - PI * 49.0 * 38.0 / 3.0
}
/// The cut sphere less the plane-side ring `2π √161 · 2 · 2`: more than a round r 2 on the
/// rim can take (its section lies in the 2 × 2 square at the edge, inside the rim).
fn sphere_round_lo() -> f64 {
    cut_sphere() - 2.0 * PI * 161f64.sqrt() * 4.0
}

/// The notch's section: the rectangle `[13, 15] × [−2, 2]` inside the disc r 15,
/// `∫ (√(225 − y²) − 13) dy` over `[−2, 2]` = `2√221 + 225 asin(2/15) − 52`; 3 deep.
fn notched_cylinder() -> f64 {
    let section = 2.0 * 221f64.sqrt() + 225.0 * scx_num::fmath::asin(2.0 / 15.0) - 52.0;
    4500.0 * PI - 3.0 * section
}
/// The notched cylinder less a whole rim's round r 1 on radius 15 (the arc is shorter, and
/// its spandrel's centroid lies inside the rim).
fn notch_round_lo() -> f64 {
    notched_cylinder() - 2.0 * PI * 15.0 * spandrel(1.0)
}

// ---------------------------------------------------------------------------------------
// Picks and alterations

const BOX_PICK: [[f64; 3]; 1] = [[20.0, 0.0, 20.0]];
const LBLOCK_PICK: [[f64; 3]; 1] = [[20.0, 20.0, 10.0]];
const TWOEDGES_PICK: [[f64; 3]; 2] = [[20.0, 0.0, 20.0], [20.0, 30.0, 20.0]];
const CORNER3_PICK: [[f64; 3]; 3] = [[20.0, 0.0, 20.0], [0.0, 15.0, 20.0], [0.0, 0.0, 10.0]];
/// The rim at 10° (off the seam vertex on +x).
const CYL_PICK: [[f64; 3]; 1] = [[14.772116295183121, 2.6047226650039548, 20.0]];
/// The foot at 10°.
const BOSS_PICK: [[f64; 3]; 1] = [[39.84807753012208, 31.736481776669304, 10.0]];

// The picked edge, cut at 1/2, at 1/4 and 3/4, and at 0.01 of its 40 from x = 0, with a
// pick on every piece.
const BOX_HALF: [[f64; 3]; 2] = [[10.0, 0.0, 20.0], [30.0, 0.0, 20.0]];
const BOX_QUARTERS: [[f64; 3]; 3] = [[5.0, 0.0, 20.0], [20.0, 0.0, 20.0], [35.0, 0.0, 20.0]];
const BOX_NEAR_END: [[f64; 3]; 2] = [[0.2, 0.0, 20.0], [20.0, 0.0, 20.0]];
const LBLOCK_HALF: [[f64; 3]; 2] = [[10.0, 20.0, 10.0], [30.0, 20.0, 10.0]];
const LBLOCK_QUARTERS: [[f64; 3]; 3] = [[5.0, 20.0, 10.0], [20.0, 20.0, 10.0], [35.0, 20.0, 10.0]];
const LBLOCK_NEAR_END: [[f64; 3]; 2] = [[0.2, 20.0, 10.0], [20.0, 20.0, 10.0]];
const TWOEDGES_HALF: [[f64; 3]; 3] = [[10.0, 0.0, 20.0], [30.0, 0.0, 20.0], [20.0, 30.0, 20.0]];
const TWOEDGES_QUARTERS: [[f64; 3]; 4] = [
    [5.0, 0.0, 20.0],
    [20.0, 0.0, 20.0],
    [35.0, 0.0, 20.0],
    [20.0, 30.0, 20.0],
];
const TWOEDGES_NEAR_END: [[f64; 3]; 3] = [[0.2, 0.0, 20.0], [20.0, 0.0, 20.0], [20.0, 30.0, 20.0]];
const CORNER3_HALF: [[f64; 3]; 4] = [
    [10.0, 0.0, 20.0],
    [30.0, 0.0, 20.0],
    [0.0, 15.0, 20.0],
    [0.0, 0.0, 10.0],
];
const CORNER3_QUARTERS: [[f64; 3]; 5] = [
    [5.0, 0.0, 20.0],
    [20.0, 0.0, 20.0],
    [35.0, 0.0, 20.0],
    [0.0, 15.0, 20.0],
    [0.0, 0.0, 10.0],
];
const CORNER3_NEAR_END: [[f64; 3]; 4] = [
    [0.2, 0.0, 20.0],
    [20.0, 0.0, 20.0],
    [0.0, 15.0, 20.0],
    [0.0, 0.0, 10.0],
];

const fn cut_x(edge_at: [f64; 3], x: f64) -> Alter {
    Alter::Edge {
        edge_at,
        at: [x, edge_at[1], edge_at[2]],
    }
}

const FRONT_TOP: [f64; 3] = [20.0, 0.0, 20.0];
const FLOOR_EDGE: [f64; 3] = [20.0, 20.0, 10.0];
const CUT_FRONT_HALF: [Alter; 1] = [cut_x(FRONT_TOP, 20.0)];
const CUT_FRONT_QUARTERS: [Alter; 2] = [cut_x([30.0, 0.0, 20.0], 10.0), cut_x(FRONT_TOP, 30.0)];
const CUT_FRONT_NEAR_END: [Alter; 1] = [cut_x(FRONT_TOP, 0.4)];
const CUT_FLOOR_HALF: [Alter; 1] = [cut_x(FLOOR_EDGE, 20.0)];
const CUT_FLOOR_QUARTERS: [Alter; 2] = [cut_x([30.0, 20.0, 10.0], 10.0), cut_x(FLOOR_EDGE, 30.0)];
const CUT_FLOOR_NEAR_END: [Alter; 1] = [cut_x(FLOOR_EDGE, 0.4)];

// A closed rim cut at 90°, and at 90° and 200°; picks at 10°, 150° and 300°.
const CYL_RIM_PICKS: [[f64; 3]; 3] = [
    [14.772116295183121, 2.6047226650039548, 20.0],
    [-12.99038105676658, 7.499999999999999, 20.0],
    [7.500000000000002, -12.990381056766578, 20.0],
];
const BOSS_RIM_PICKS: [[f64; 3]; 3] = [
    [39.84807753012208, 31.736481776669304, 10.0],
    [21.33974596215561, 35.0, 10.0],
    [35.0, 21.339745962155614, 10.0],
];
const CYL_90: [f64; 3] = [0.0, 15.0, 20.0];
const CYL_200: [f64; 3] = [-14.095389311788626, -5.13030214988503, 20.0];
const BOSS_90: [f64; 3] = [30.0, 40.0, 10.0];
const BOSS_200: [f64; 3] = [20.603073792140915, 26.579798566743314, 10.0];
const CUT_CYL_90: [Alter; 1] = [Alter::Edge {
    edge_at: CYL_PICK[0],
    at: CYL_90,
}];
const CUT_CYL_90_200: [Alter; 2] = [
    Alter::Edge {
        edge_at: CYL_PICK[0],
        at: CYL_90,
    },
    Alter::Edge {
        edge_at: CYL_RIM_PICKS[1],
        at: CYL_200,
    },
];
const CUT_BOSS_90: [Alter; 1] = [Alter::Edge {
    edge_at: BOSS_PICK[0],
    at: BOSS_90,
}];
const CUT_BOSS_90_200: [Alter; 2] = [
    Alter::Edge {
        edge_at: BOSS_PICK[0],
        at: BOSS_90,
    },
    Alter::Edge {
        edge_at: BOSS_RIM_PICKS[1],
        at: BOSS_200,
    },
];

// An unpicked upright edge a rail ends on, cut at z 18 (inside the band) and z 10 (outside):
// the box's at x = 0; the corner's at x = 40 (its edge at x = 0 is picked).
const fn cut_z(x: f64, z: f64) -> [Alter; 1] {
    [Alter::Edge {
        edge_at: [x, 0.0, 5.0],
        at: [x, 0.0, z],
    }]
}
const CUT_SIDE0_18: [Alter; 1] = cut_z(0.0, 18.0);
const CUT_SIDE0_10: [Alter; 1] = cut_z(0.0, 10.0);
const CUT_SIDE40_18: [Alter; 1] = cut_z(40.0, 18.0);
const CUT_SIDE40_10: [Alter; 1] = cut_z(40.0, 10.0);

// Plan 3.2's `1strip` and `slant` transforms on the box's top and the L-block's floor.
const TOP: [f64; 3] = [20.0, 15.0, 20.0];
const FLOOR: [f64; 3] = [20.0, 5.0, 10.0];
const BOX_1STRIP: [Alter; 1] = [Alter::Plane {
    face_at: TOP,
    origin: [0.0, 2.0, 0.0],
    normal: [0.0, 1.0, 0.0],
}];
const BOX_SLANT: [Alter; 1] = [Alter::Plane {
    face_at: TOP,
    origin: [0.0, 2.0, 0.0],
    normal: [-0.1, 1.0, 0.0],
}];
const LBLOCK_1STRIP: [Alter; 1] = [Alter::Plane {
    face_at: FLOOR,
    origin: [0.0, 18.0, 0.0],
    normal: [0.0, 1.0, 0.0],
}];
const LBLOCK_SLANT: [Alter; 1] = [Alter::Plane {
    face_at: FLOOR,
    origin: [0.0, 18.0, 0.0],
    normal: [0.1, 1.0, 0.0],
}];

// The flat's rim through the point at 37° in the flat (√161 (cos 37°, sin 37°)).
const R37: f64 = 10.133548595791527;
const S37: f64 = 7.636176586272188;
const RIM_PX: [[f64; 3]; 1] = [[8.0, R37, S37]];
const RIM_NX: [[f64; 3]; 1] = [[-8.0, R37, S37]];
const RIM_PY: [[f64; 3]; 1] = [[S37, 8.0, R37]];
const RIM_NY: [[f64; 3]; 1] = [[S37, -8.0, R37]];
const RIM_PZ: [[f64; 3]; 1] = [[R37, S37, 8.0]];
const RIM_NZ: [[f64; 3]; 1] = [[R37, S37, -8.0]];

// The rim at θ + 150° for the notch at θ.
const RIM_150: [[f64; 3]; 1] = [[-12.99038105676658, 7.499999999999999, 20.0]];
const RIM_240: [[f64; 3]; 1] = [[-7.500000000000007, -12.990381056766577, 20.0]];
const RIM_330: [[f64; 3]; 1] = [[12.990381056766577, -7.500000000000007, 20.0]];
const RIM_60: [[f64; 3]; 1] = [[7.499999999999996, 12.990381056766582, 20.0]];

// ---------------------------------------------------------------------------------------
// The table

/// A row of one ask with the default options.
macro_rules! row {
    ($id:expr, $body:expr, $alters:expr, $picks:expr, $kind:expr, $size:expr, $expect:expr) => {
        CaseN {
            id: $id,
            body: $body,
            alters: $alters,
            asks: &[($picks, $kind, $size)],
            opts: default_opts,
            expect: $expect,
            full: true,
        }
    };
}

/// A row the same as the reference `of`.
macro_rules! same {
    ($id:expr, $body:expr, $alters:expr, $picks:expr, $kind:expr, $size:expr, $of:expr) => {
        row!(
            $id,
            $body,
            $alters,
            $picks,
            $kind,
            $size,
            Expect::Same { of: $of }
        )
    };
}

/// A reference: unchanged, its closed form and healed face count.
macro_rules! reference {
    ($id:expr, $body:expr, $picks:expr, $kind:expr, $size:expr, $mm3:expr, $faces:expr) => {
        row!(
            $id,
            $body,
            &[],
            $picks,
            $kind,
            $size,
            Expect::Volume {
                mm3: $mm3,
                faces: $faces
            }
        )
    };
}

/// The two references (round, chamfer) of a base, ids `<b>-none-round` and `-chamfer`.
macro_rules! references {
    ($b:literal, $body:expr, $picks:expr, $size:expr, $round:expr, $rf:expr, $chamfer:expr, $cf:expr) => {
        [
            reference!(
                concat!($b, "-none-round"),
                $body,
                $picks,
                Kind::Round,
                $size,
                $round,
                $rf
            ),
            reference!(
                concat!($b, "-none-chamfer"),
                $body,
                $picks,
                Kind::Chamfer,
                $size,
                $chamfer,
                $cf
            ),
        ]
    };
}

/// A round and a chamfer row, `<b>-<what>-round` and `-chamfer`, each the same as its kind's
/// reference.
macro_rules! both {
    ($b:literal, $what:expr, $body:expr, $alters:expr, $picks:expr, $size:expr) => {
        [
            same!(
                concat!($b, "-", $what, "-round"),
                $body,
                $alters,
                $picks,
                Kind::Round,
                $size,
                concat!($b, "-none-round")
            ),
            same!(
                concat!($b, "-", $what, "-chamfer"),
                $body,
                $alters,
                $picks,
                Kind::Chamfer,
                $size,
                concat!($b, "-none-chamfer")
            ),
        ]
    };
}

/// Fifteen seam turns (`1of16` to `15of16`) of the face through `$face`, round and chamfer.
macro_rules! seams {
    ($b:literal, $body:expr, $face:expr, $picks:expr, $size:expr; $($k:literal)*) => {
        [$(
            both!(
                $b,
                concat!("seam-", $k, "of16"),
                $body,
                &[Alter::Seam { face_at: $face, by: $k as f64 / 16.0 }],
                $picks,
                $size
            ),
        )*]
    };
}

const REFS_BOX: [CaseN; 2] = references!(
    "box",
    box_direct,
    &BOX_PICK,
    4.0,
    box_round,
    7,
    box_chamfer,
    7
);
const REFS_CYL: [CaseN; 2] = references!(
    "cyl",
    cyl_direct,
    &CYL_PICK,
    3.0,
    cyl_round,
    4,
    cyl_chamfer,
    4
);
const REFS_LBLOCK: [CaseN; 2] = references!(
    "lblock",
    lblock_direct,
    &LBLOCK_PICK,
    4.0,
    lblock_round,
    9,
    lblock_chamfer,
    9
);
const REFS_BOSS: [CaseN; 2] = references!(
    "bossfoot",
    bossfoot,
    &BOSS_PICK,
    3.0,
    bossfoot_round,
    9,
    bossfoot_chamfer,
    9
);
const REFS_CORNER3: [CaseN; 2] = references!(
    "corner3",
    box_direct,
    &CORNER3_PICK,
    4.0,
    corner3_round,
    10,
    corner3_chamfer,
    9
);
const REFS_TWOEDGES: [CaseN; 2] = references!(
    "twoedges",
    box_direct,
    &TWOEDGES_PICK,
    6.0,
    twoedges_round,
    8,
    twoedges_chamfer,
    8
);

// the picked edge cut
const PICKED_EDGE: [[CaseN; 2]; 12] = [
    both!(
        "box",
        "picked-edge-cut-half",
        box_direct,
        &CUT_FRONT_HALF,
        &BOX_HALF,
        4.0
    ),
    both!(
        "box",
        "picked-edge-cut-quarters",
        box_direct,
        &CUT_FRONT_QUARTERS,
        &BOX_QUARTERS,
        4.0
    ),
    both!(
        "box",
        "picked-edge-cut-near-end",
        box_direct,
        &CUT_FRONT_NEAR_END,
        &BOX_NEAR_END,
        4.0
    ),
    both!(
        "lblock",
        "picked-edge-cut-half",
        lblock_direct,
        &CUT_FLOOR_HALF,
        &LBLOCK_HALF,
        4.0
    ),
    both!(
        "lblock",
        "picked-edge-cut-quarters",
        lblock_direct,
        &CUT_FLOOR_QUARTERS,
        &LBLOCK_QUARTERS,
        4.0
    ),
    both!(
        "lblock",
        "picked-edge-cut-near-end",
        lblock_direct,
        &CUT_FLOOR_NEAR_END,
        &LBLOCK_NEAR_END,
        4.0
    ),
    both!(
        "twoedges",
        "picked-edge-cut-half",
        box_direct,
        &CUT_FRONT_HALF,
        &TWOEDGES_HALF,
        6.0
    ),
    both!(
        "twoedges",
        "picked-edge-cut-quarters",
        box_direct,
        &CUT_FRONT_QUARTERS,
        &TWOEDGES_QUARTERS,
        6.0
    ),
    both!(
        "twoedges",
        "picked-edge-cut-near-end",
        box_direct,
        &CUT_FRONT_NEAR_END,
        &TWOEDGES_NEAR_END,
        6.0
    ),
    both!(
        "corner3",
        "picked-edge-cut-half",
        box_direct,
        &CUT_FRONT_HALF,
        &CORNER3_HALF,
        4.0
    ),
    both!(
        "corner3",
        "picked-edge-cut-quarters",
        box_direct,
        &CUT_FRONT_QUARTERS,
        &CORNER3_QUARTERS,
        4.0
    ),
    both!(
        "corner3",
        "picked-edge-cut-near-end",
        box_direct,
        &CUT_FRONT_NEAR_END,
        &CORNER3_NEAR_END,
        4.0
    ),
];

// a closed rim cut
const RIM: [[CaseN; 2]; 4] = [
    both!(
        "cyl",
        "rim-cut-90",
        cyl_direct,
        &CUT_CYL_90,
        &CYL_RIM_PICKS,
        3.0
    ),
    both!(
        "cyl",
        "rim-cut-90-200",
        cyl_direct,
        &CUT_CYL_90_200,
        &CYL_RIM_PICKS,
        3.0
    ),
    both!(
        "bossfoot",
        "rim-cut-90",
        bossfoot,
        &CUT_BOSS_90,
        &BOSS_RIM_PICKS,
        3.0
    ),
    both!(
        "bossfoot",
        "rim-cut-90-200",
        bossfoot,
        &CUT_BOSS_90_200,
        &BOSS_RIM_PICKS,
        3.0
    ),
];

// an unpicked edge a rail ends on, cut inside and outside the band
const SIDE_EDGE: [[CaseN; 2]; 4] = [
    both!(
        "box",
        "side-edge-cut-z18",
        box_direct,
        &CUT_SIDE0_18,
        &BOX_PICK,
        4.0
    ),
    both!(
        "box",
        "side-edge-cut-z10",
        box_direct,
        &CUT_SIDE0_10,
        &BOX_PICK,
        4.0
    ),
    both!(
        "corner3",
        "side-edge-cut-z18",
        box_direct,
        &CUT_SIDE40_18,
        &CORNER3_PICK,
        4.0
    ),
    both!(
        "corner3",
        "side-edge-cut-z10",
        box_direct,
        &CUT_SIDE40_10,
        &CORNER3_PICK,
        4.0
    ),
];

// the same solid built by a union
const JOINED: [[CaseN; 2]; 5] = [
    both!("box", "joined", box_joined, &[], &BOX_PICK, 4.0),
    both!("cyl", "joined", cyl_joined, &[], &CYL_PICK, 3.0),
    both!("lblock", "joined", lblock_joined, &[], &LBLOCK_PICK, 4.0),
    both!("corner3", "joined", box_joined, &[], &CORNER3_PICK, 4.0),
    both!("twoedges", "joined", box_joined, &[], &TWOEDGES_PICK, 6.0),
];

// a union, then a face split in the band
const JOINED_SPLIT: [[CaseN; 2]; 4] = [
    both!(
        "box",
        "joined-1strip",
        box_joined,
        &BOX_1STRIP,
        &BOX_PICK,
        4.0
    ),
    both!(
        "box",
        "joined-slant",
        box_joined,
        &BOX_SLANT,
        &BOX_PICK,
        4.0
    ),
    both!(
        "lblock",
        "joined-1strip",
        lblock_joined,
        &LBLOCK_1STRIP,
        &LBLOCK_PICK,
        4.0
    ),
    both!(
        "lblock",
        "joined-slant",
        lblock_joined,
        &LBLOCK_SLANT,
        &LBLOCK_PICK,
        4.0
    ),
];

/// The placements: a sphere's flat facing each half axis, and a notch round the seam.
const PLACEMENTS: &[CaseN] = &[
    // a sphere's flat facing each half axis, its rim rounded r 2
    row!(
        "sphere-flat-+z",
        sphere_pz,
        &[],
        &RIM_PZ,
        Kind::Round,
        2.0,
        Expect::Bounds {
            lo: sphere_round_lo,
            hi: cut_sphere
        }
    ),
    same!(
        "sphere-flat--z",
        sphere_nz,
        &[],
        &RIM_NZ,
        Kind::Round,
        2.0,
        "sphere-flat-+z"
    ),
    same!(
        "sphere-flat-+x",
        sphere_px,
        &[],
        &RIM_PX,
        Kind::Round,
        2.0,
        "sphere-flat-+z"
    ),
    same!(
        "sphere-flat--x",
        sphere_nx,
        &[],
        &RIM_NX,
        Kind::Round,
        2.0,
        "sphere-flat-+z"
    ),
    same!(
        "sphere-flat-+y",
        sphere_py,
        &[],
        &RIM_PY,
        Kind::Round,
        2.0,
        "sphere-flat-+z"
    ),
    same!(
        "sphere-flat--y",
        sphere_ny,
        &[],
        &RIM_NY,
        Kind::Round,
        2.0,
        "sphere-flat-+z"
    ),
    // a notch at four places round the seam, the rim opposite rounded r 1
    row!(
        "rim-notch-0",
        notch_0,
        &[],
        &RIM_150,
        Kind::Round,
        1.0,
        Expect::Bounds {
            lo: notch_round_lo,
            hi: notched_cylinder
        }
    ),
    same!(
        "rim-notch-90",
        notch_90,
        &[],
        &RIM_240,
        Kind::Round,
        1.0,
        "rim-notch-0"
    ),
    same!(
        "rim-notch-180",
        notch_180,
        &[],
        &RIM_330,
        Kind::Round,
        1.0,
        "rim-notch-0"
    ),
    same!(
        "rim-notch-270",
        notch_270,
        &[],
        &RIM_60,
        Kind::Round,
        1.0,
        "rim-notch-0"
    ),
];

const CYL_WALL: [f64; 3] = [0.0, 15.0, 6.0];
/// The boss's wall at 135°.
const BOSS_WALL: [f64; 3] = [22.928932188134524, 37.071067811865476, 17.0];

const CYL_SEAMS: [[CaseN; 2]; 15] =
    seams!("cyl", cyl_direct, CYL_WALL, &CYL_PICK, 3.0; 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15);
const BOSS_SEAMS: [[CaseN; 2]; 15] =
    seams!("bossfoot", bossfoot, BOSS_WALL, &BOSS_PICK, 3.0; 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15);

/// Family E, every row.
pub(crate) fn cases() -> Vec<CaseN> {
    let pairs = [
        &REFS_BOX[..],
        &REFS_CYL,
        &REFS_LBLOCK,
        &REFS_BOSS,
        &REFS_CORNER3,
        &REFS_TWOEDGES,
    ];
    let mut t: Vec<CaseN> = pairs.into_iter().flatten().copied().collect();
    for g in [
        &PICKED_EDGE[..],
        &RIM,
        &SIDE_EDGE,
        &JOINED,
        &JOINED_SPLIT,
        &CYL_SEAMS,
        &BOSS_SEAMS,
    ] {
        t.extend(g.iter().flatten().copied());
    }
    t.extend_from_slice(PLACEMENTS);
    t
}

/// Cases that do not meet their expectation at the scx commit in the module doc.
const KNOWN: &[Known] = &[
    // first, so the corner's chamfer entry below does not cover it
    Known {
        case: "corner3-picked-edge-cut-near-end-*",
        cause: "defect: blend_corner_solve: the corner at the vertex does not close: a rail of                 the edge does not cross the corner (the cut 0.4 from the corner lies inside                 the corner's r 4)",
        row: "E/corner3-picked-edge-cut-near-end",
    },
    Known {
        case: "box-picked-edge-cut-*-chamfer",
        cause: "differs from unsplit: built, the volume as unsplit, but one more face once                 healed per extra piece: the chamfer face of each piece of the cut edge stays                 its own face (the pieces' planes are not one surface for `heal`); rounds merge",
        row: "E/picked-edge-cut",
    },
    Known {
        case: "lblock-picked-edge-cut-*-chamfer",
        cause: "differs from unsplit: built, the volume as unsplit, but one more face once                 healed per extra piece: the chamfer face of each piece of the cut edge stays                 its own face (the pieces' planes are not one surface for `heal`); rounds merge",
        row: "E/picked-edge-cut",
    },
    Known {
        case: "twoedges-picked-edge-cut-*-chamfer",
        cause: "differs from unsplit: built, the volume as unsplit, but one more face once                 healed per extra piece: the chamfer face of each piece of the cut edge stays                 its own face (the pieces' planes are not one surface for `heal`); rounds merge",
        row: "E/picked-edge-cut",
    },
    Known {
        case: "corner3-picked-edge-cut-*-chamfer",
        cause: "differs from unsplit: built, the volume as unsplit, but one more face once                 healed per extra piece: the chamfer face of each piece of the cut edge stays                 its own face (the pieces' planes are not one surface for `heal`); rounds merge",
        row: "E/picked-edge-cut",
    },
    Known {
        case: "cyl-rim-cut-*-chamfer",
        cause: "differs from unsplit: built, the volume as unsplit, 5 faces once healed                 against 4: the chamfer on the cut rim keeps a piece apart",
        row: "E/cyl-rim-cut",
    },
    Known {
        case: "box-side-edge-cut-z18-*",
        cause: "differs from unsplit: blend_too_large (BL42, BL43), fits 1.99998: the vertex                 cut into the end face's edge at z 18, inside the band, caps the size at its                 distance 2 from the picked edge; unsplit builds at 4",
        row: "E/side-edge-cut-z18",
    },
    Known {
        case: "corner3-side-edge-cut-z18-*",
        cause: "differs from unsplit: blend_too_large (BL42, BL43), fits 1.99998: the vertex                 cut into the end face's edge at z 18, inside the band, caps the size at its                 distance 2 from the picked edge; unsplit builds at 4",
        row: "E/side-edge-cut-z18",
    },
    Known {
        case: "box-joined-1strip-*",
        cause: "differs from unsplit: unsupported blend_unrolled (BL16): the face the round is                 off runs on smoothly across the edge; the top of the box built by a union, then                 split in the band, against the unsplit block that builds",
        row: "E/box-joined-split",
    },
    Known {
        case: "box-joined-slant-*",
        cause: "differs from unsplit: unsupported blend_unrolled (BL16): the face the round is                 off runs on smoothly across the edge; the top of the box built by a union, then                 split in the band, against the unsplit block that builds",
        row: "E/box-joined-split",
    },
    Known {
        case: "lblock-joined-1strip-*",
        cause: "differs from unsplit: unsupported blend_unrolled (BL16): the chain is concave;                 the floor of the L-block built by a union, split in the band",
        row: "E/lblock-joined-1strip",
    },
    Known {
        case: "lblock-joined-slant-*",
        cause: "differs from unsplit: unsupported geom_crossing: the end faces' shared edge                 does not cross the round along the edge at one point; the floor of the                 L-block built by a union, split slanted across the band",
        row: "E/lblock-joined-slant",
    },
    Known {
        case: "rim-notch-180",
        cause: "differs from unsplit: built, the volume as the notch at 0°, but 9 faces once                 healed against 8: with the notch opposite the seam the round keeps a piece                 apart",
        row: "E/rim-notch",
    },
];

// ---------------------------------------------------------------------------------------
// Tests: one per sub-family

/// The test that runs a row, by its id.
fn group(id: &str) -> &'static str {
    if id.contains("-none-") {
        "references"
    } else if id.contains("-picked-edge-cut-") {
        "picked edge"
    } else if id.contains("-rim-cut-") {
        "rim"
    } else if id.contains("-side-edge-cut-") {
        "side edge"
    } else if id.starts_with("cyl-seam-") {
        "cylinder seam"
    } else if id.starts_with("bossfoot-seam-") {
        "boss seam"
    } else if id.contains("-joined-1strip-") || id.contains("-joined-slant-") {
        "joined split"
    } else if id.contains("-joined") {
        "joined"
    } else if id.starts_with("sphere-flat-") {
        "sphere"
    } else if id.starts_with("rim-notch-") {
        "notch"
    } else {
        "none"
    }
}

fn run_group(table: &[CaseN], g: &str, name: &str) {
    let mut tally = Tally::new(KNOWN);
    table_n(table, |c| group(c.id) == g, &mut tally);
    let report = tally.report(name);
    println!("{report}");
    assert!(
        tally.by_class.values().sum::<usize>() > 0,
        "{g}: no rows run"
    );
    assert!(tally.clean(), "{report}");
}

#[test]
fn the_unchanged_references_meet_their_closed_forms() {
    run_group(&cases(), "references", "edges and seams, references");
}

#[test]
fn a_cut_in_the_picked_edge_changes_no_blend() {
    run_group(&cases(), "picked edge", "edges and seams, picked edge cut");
}

#[test]
fn a_cut_in_a_closed_rim_changes_no_blend() {
    run_group(&cases(), "rim", "edges and seams, rim cut");
}

#[test]
fn a_cut_in_a_side_edge_a_rail_ends_on_changes_no_blend() {
    run_group(&cases(), "side edge", "edges and seams, side edge cut");
}

#[test]
fn a_turned_seam_changes_no_blend_on_the_cylinder_rim() {
    run_group(&cases(), "cylinder seam", "edges and seams, cylinder seam");
}

#[test]
fn a_turned_seam_changes_no_blend_at_the_boss_foot() {
    run_group(&cases(), "boss seam", "edges and seams, boss seam");
}

#[test]
fn a_solid_built_by_a_union_blends_as_the_one_built_directly() {
    run_group(&cases(), "joined", "edges and seams, joined");
}

#[test]
fn a_union_then_a_split_support_changes_no_blend() {
    run_group(
        &cases(),
        "joined split",
        "edges and seams, joined then split",
    );
}

#[test]
fn a_flat_on_a_sphere_rounds_alike_facing_every_way() {
    run_group(&cases(), "sphere", "edges and seams, sphere flats");
}

#[test]
fn a_notch_on_a_rim_changes_no_blend_wherever_it_sits() {
    run_group(&cases(), "notch", "edges and seams, notch placements");
}

/// Every row is in one test (none falls through the groups), and every `KNOWN` entry covers
/// a row: each row runs in exactly one test, so an entry that covers no row id covers no
/// run (the family's [`Tally::unused`] over all its tallies).
#[test]
fn every_row_is_in_a_test_and_every_known_entry_covers_one() {
    let all = cases();
    let rows: Vec<&str> = all.iter().map(|c| c.id).collect();
    let stray: Vec<&&str> = rows.iter().filter(|id| group(id) == "none").collect();
    assert!(stray.is_empty(), "rows in no test: {stray:?}");
    let unused: Vec<&str> = KNOWN
        .iter()
        .filter(|k| !rows.iter().any(|id| k.covers(id)))
        .map(|k| k.case)
        .collect();
    assert!(
        unused.is_empty(),
        "known entries that cover no row: {unused:?}"
    );
    // 12 references, 24 picked-edge cuts, 8 rim cuts, 8 side-edge cuts, 60 seam turns,
    // 10 unions, 8 unions then splits, 6 sphere flats and 4 notches
    assert_eq!(rows.len(), 12 + 24 + 8 + 8 + 60 + 10 + 8 + 6 + 4);
}
