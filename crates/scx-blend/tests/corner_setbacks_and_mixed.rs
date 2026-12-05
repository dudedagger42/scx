// Written for solidcorex. Apache-2.0.
//! Family C, setbacks and mixed corners (plan 3.6, piece SX-08): unequal rounds at a corner,
//! met on a torus (the suitcase) or set back and filled; setbacks asked, and one asked under
//! the least; the four corner rows of the blend track's BT-62 (a setback corner with an arm
//! cut near and far from the vertex, a ball corner with a split line through its vertex, a
//! setback beside a curved face with a strip in its reach), each the same as its plain row;
//! and corners where a concave fillet meets convex rounds or chamfers, plain and with the top
//! face split.
//!
//! Recipes: synthetic, written for scx from the blend-track corner rows and the BT-62 rows of
//! the council's setback addendum (plan 3.6); no reporter file or measurement is in any case.
//! Every truth is a closed form derived here or in `suite::truth`, or closed-form bounds,
//! never a kernel's output. Where plan 3.6 states a truth this file departs from, the truth's
//! doc says why ([`setback_443_lo`], [`ell_top`]).
//!
//! Besides the table, the setback rows are held to two closed forms of their own: one fill at
//! the corner ([`one_fill`]), and the distances `scx_blend::setbacks` gives there, read off the
//! block's faces by hand ([`set_back_as_closed_forms`]: on a block each rail lies `r` into
//! each face, so an edge's least setback is the larger of its neighbours' radii and the
//! default `max(1.5 r, least + r/4)`, scx's own rule in `corner.rs`).
//!
//! `KNOWN` measured at scx `2b14edd0aa518ce52554b3fdd6845d3310245911` (the suite's base on
//! the fork's `blend-suite` branch).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, SetBack, plan, setbacks};
use scx_brep::{Brep, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_testkit::relations::{self, Known};

use crate::suite::alter::{Alter, apply};
use crate::suite::bodies::{Base, Build, base, block_at, prism_in};
use crate::suite::judge::{
    CaseN, Class, Expect, Invariant, Tally, Verdict, any_order, table_n, twice,
};
use crate::suite::run::{Kind, Outcome, asks, doc, mm, p3, run, try_edge_at, vol};
use crate::suite::truth::{
    ball_corner, integral, ring_round, spandrel, spandrel_centroid, suitcase,
};

/// `5 √3`, so `H5 / 10 = sin 60°`.
const H5: f64 = 8.660_254_037_844_386;

// ---- bodies -------------------------------------------------------------------------------

/// `body` if its volume is `want` to `1e-10` relative.
fn checked(body: Brep, want: f64, name: &str) -> Result<Brep, String> {
    let v = vol(&body)?;
    if (v - want).abs() > 1e-10 * want {
        return Err(format!("{name} measures {v}, not {want}"));
    }
    Ok(body)
}

/// The cube `[0, 10]³`.
fn cube10() -> Result<Brep, String> {
    checked(block_at([0.0; 3], [10.0; 3])?, 1000.0, "the cube")
}

/// [`Base::Corner3`]: the block `[0, 40] × [0, 30] × [0, 20]`, for its corner (0, 0, 20).
fn corner3() -> Result<Brep, String> {
    base(Base::Corner3, Build::Direct)
}

/// The D prism: the half disc of radius 15 on the chord from (−15, 0) to (15, 0), on the
/// side y > 0, 20 high.
fn d_prism() -> Result<Brep, String> {
    let pt = |x: f64, y: f64| Point2::new(x, y);
    let segs = vec![
        scx_testkit::bodies::made::Segment::line(pt(-15.0, 0.0), pt(15.0, 0.0)),
        scx_testkit::bodies::made::Segment::arc(
            pt(0.0, 0.0),
            pt(15.0, 0.0),
            pt(-15.0, 0.0),
            Sense::Forward,
        ),
    ];
    let doc = doc();
    let region = scx_testkit::bodies::made::Region::new(segs, vec![], doc.resolution())
        .map_err(|e| format!("{e:?}"))?;
    let body = scx_testkit::bodies::made::extrude(
        &region,
        &Frame::WORLD,
        scx_testkit::bodies::made::Span::new(Length::from_mm(0.0), Length::from_mm(20.0)),
        &doc,
    )
    .map_err(|e| format!("{e:?}"))?
    .body;
    checked(body, d_prism_v0(), "the D prism")
}

/// The half disc `225 π / 2`, 20 high.
fn d_prism_v0() -> f64 {
    2250.0 * PI
}

/// The L prism 4 high on (0,0) (10,0) (10,5) (5,5) (5,10) (0,10): its inside upright at
/// (5, 5) is concave, the top edges leaving (5, 5, 4) convex.
fn ell() -> Result<Brep, String> {
    let body = prism_in(
        &Frame::WORLD,
        &[
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 5.0],
            [5.0, 5.0],
            [5.0, 10.0],
            [0.0, 10.0],
        ],
        ELL_H,
    )?;
    checked(body, ELL_V0, "the L prism")
}

/// The L prism's height.
const ELL_H: f64 = 4.0;
/// Its volume: three squares `5 × 5`, 4 high.
const ELL_V0: f64 = 300.0;

// ---- options ------------------------------------------------------------------------------

fn plain() -> BlendOptions {
    BlendOptions::default()
}

/// The vertex of `body` at `q`.
fn vertex_at(body: &Brep, q: [f64; 3]) -> Option<VertexId> {
    body.vertices()
        .find(|v| (v.point() - p3(q)).length() < 1e-9)
        .map(scx_brep::Vertex::id)
}

/// A setback of `d` asked on each of the three edges at the block's corner (0, 0, 20), at
/// that corner. The ids are those of [`corner3`]'s body, which every build gives alike; a
/// body that does not build leaves the options plain (its rows are then not judged).
fn asked(d: f64) -> BlendOptions {
    let Ok(body) = corner3() else {
        return plain();
    };
    let Some(v) = vertex_at(&body, [0.0, 0.0, 20.0]) else {
        return plain();
    };
    let setbacks = C3_ALL
        .iter()
        .filter_map(|&q| try_edge_at(&body, q).ok())
        .map(|edge| SetBack {
            edge,
            vertex: Some(v),
            distance: mm(d),
        })
        .collect();
    BlendOptions {
        setbacks,
        ..plain()
    }
}

/// Setbacks of 6 on each arm, past every default.
fn asked_6() -> BlendOptions {
    asked(ASKED)
}

/// Setbacks of 0.5 on each arm, under every least.
fn asked_under() -> BlendOptions {
    asked(0.5)
}

/// The setback asked on each arm.
const ASKED: f64 = 6.0;

// ---- truths -------------------------------------------------------------------------------

/// The suitcase: rounds 1 on the cube's top edges at (10, 10, 10), 2 on the upright there
/// ([`suitcase`]).
fn suitcase_1_2() -> f64 {
    suitcase(10.0, 1.0, 2.0)
}

/// The suitcase as an explicit closed form, to guard [`suitcase`]'s quadrature: with
/// `c = a − r`, `m = big − r`, `k = 1 − π/4` and `∫₀^r h dt = π r²/4`, `∫₀^r h² dt = 2r³/3`,
/// the top `r` gives `c² r + 2c π r²/4 + 2r³/3` less `k (m² r + 2m π r²/4 + 2r³/3)`.
fn suitcase_closed(a: f64, r: f64, big: f64) -> f64 {
    let (c, m, k) = (a - r, big - r, 1.0 - PI / 4.0);
    let moments = |x: f64| x * x * r + x * PI * r * r / 2.0 + 2.0 * r * r * r / 3.0;
    (a - r) * (a * a - spandrel(big)) + moments(c) - k * moments(m)
}

/// The block's three edges at (0, 0, 20): x 40 long, y 30, z 20.
const C3_LENGTHS: [f64; 3] = [40.0, 30.0, 20.0];

/// The setback `s` of the corner, the largest of its edges'. Radii 4, 4, 3 on x, y, z: x's
/// neighbours are 4 and 3, so its least is 4 and its default `max(6, 5) = 6`; y's the same;
/// z's least 4, its default `max(4.5, 4.75) = 4.75`. Asked: 6 on each.
const SETBACK_S: f64 = 6.0;

/// The part of the rounds beyond `s` from the corner, which a setback leaves exact.
fn beyond(radii: [f64; 3], s: f64) -> f64 {
    (0..3)
        .map(|i| spandrel(radii[i]) * (C3_LENGTHS[i] - s))
        .sum()
}

/// Radii 4, 4, 3: the block less the rounds' exact parts beyond the setback `s`; whatever the
/// fill takes is more.
fn setback_443_hi() -> f64 {
    24000.0 - beyond([4.0, 4.0, 3.0], SETBACK_S)
}

/// [`setback_443_hi`] less the corner box `[0, s]² × [20 − s, 20]`: the setbacks' sections and
/// the springs between their rail ends lie in it, so the fill takes nothing outside it.
///
/// Plan 3.6 gives `24000 − Σ A(rᵢ) Lᵢ` here, each round taken straight to the vertex. That is
/// not a bound: the springs on each face pass inside the rails' crossing (on the top face the
/// spring from (6, 4) to (4, 6) runs through (4.5, 4.5), in no round's straight band), so the
/// fill may take points no straight round would. The box is the bound that holds.
fn setback_443_lo() -> f64 {
    setback_443_hi() - SETBACK_S * SETBACK_S * SETBACK_S
}

/// Rounds 4 on all three, set back 6 on each: as [`setback_443_hi`].
fn asked_6_hi() -> f64 {
    24000.0 - beyond([4.0; 3], ASKED)
}

/// As [`setback_443_lo`].
fn asked_6_lo() -> f64 {
    asked_6_hi() - ASKED * ASKED * ASKED
}

/// A refusal names no size here: the bounds of `Expect::Refused` that no size meets, so a
/// refusal with no size is `refused, no size` and a body `wrong`.
fn no_size() -> f64 {
    0.0
}

/// Three equal rounds 4 at the corner meet on a ball: each straight part `L − r`, and the
/// corner cube less the ball's octant ([`ball_corner`]); 23701.687229558 (DESIGN.md 3.1).
fn ball_4() -> f64 {
    24000.0 - spandrel(4.0) * (36.0 + 26.0 + 16.0) - ball_corner(4.0)
}

/// The corner allowance of the D prism, mm: a corner's fill and turn are taken to lie within
/// a box of this side at the corner (each setback of rounds 3 and 2 is a few mm).
const D_REACH: f64 = 8.0;

/// The D prism with the chord's and the arc's top edges rounded 3 and the upright at (15, 0)
/// rounded 2: its volume less each top round's exact part farther than [`D_REACH`] from both
/// chord ends (the chord's straight section along `30 − 2b`, the arc's ring section through
/// `π − 2b/15` radians, Pappus); the upright and the corners take more.
fn d_hi() -> f64 {
    let b = D_REACH;
    d_prism_v0()
        - spandrel(3.0) * (30.0 - 2.0 * b)
        - ring_round(15.0, 3.0, true, PI - 2.0 * b / 15.0)
}

/// The D prism's volume less a set holding every removed point: the chord's band
/// `y ≤ 3, z ≥ 17` (30 long), the arc's `12 ≤ ρ ≤ 15, z ≥ 17` (a half annulus 3 deep), the
/// upright round's section inside `[√165, 15] × [0, 30/13]` (the round's tangent points are
/// (√165, 0) on the chord's face and `15/13 (√165, 2)` on the cylinder; 20 high), and a cube
/// of side [`D_REACH`] at each chord end.
fn d_lo() -> f64 {
    let b = D_REACH;
    let chord = 3.0 * 3.0 * 30.0;
    let arc = 3.0 * PI / 2.0 * (225.0 - 144.0);
    let upright = (15.0 - 165f64.sqrt()) * (30.0 / 13.0) * 20.0;
    d_prism_v0() - chord - arc - upright - 2.0 * b * b * b
}

/// The concave fillet on the L's inside upright and one convex round on the top edge along
/// y = 5, both `r` (scx's row `BL11`, the 3 × 2 corner): the fillet adds its section along the
/// height `h`; the round takes its section off past `x = 5 + r`, `5 − r` long; the corner
/// plane `x + z = 5 + h` cuts from the round's wedge over `5 <= x <= 5 + r` the volume
/// `∫ (r − b) dA = r A − M` (`b` the depth below the top, `M = r³ (5/6 − π/4)` the section's
/// moment) and from the fillet above it `∫ (x − 5) dA = M`. Together `V₀ + A (h − 5)`.
fn ell_three_two() -> f64 {
    ELL_V0 + spandrel(1.0) * (ELL_H - 5.0)
}

/// The fillet on the inside upright and rounds on both top edges leaving (5, 5, 4), all 1:
/// the fillet adds `A h`; the convex round runs from one top edge round the fillet's tangent
/// arc on the top face to the other (scx's row `BL32`), taking `A` off each straight part,
/// `5 − r` long, and on the arc a quarter of a torus about the fillet's axis: the edge lies `r`
/// from the axis and the section's centroid `c(r)` farther out, so by Pappus
/// `(π/2)(r + c) A` ([`ring_round`] with the "+" of a concave foot).
///
/// Plan 3.6 gives `300 + 4 A − 2 A (5 − 1)` for these picks, citing `BL11`: that is the
/// one-edge corner's ends applied to both edges, without the quarter torus the arc between
/// them carries. [`ell_three_two`] is `BL11`'s own row.
fn ell_top() -> f64 {
    let r = 1.0;
    ELL_V0 + spandrel(r) * ELL_H - 2.0 * spandrel(r) * (5.0 - r) - ring_round(r, r, false, PI / 2.0)
}

/// The L's corner allowance, mm: whatever the mixed corner builds lies in
/// `K = [5 − b, 5 + b]² × [4 − b, 4]` (its setbacks are a few mm).
const ELL_REACH: f64 = 4.0;

/// The L's material in `K` (three of its four quarters) and the notch's (the fourth).
fn ell_k() -> (f64, f64) {
    let q = ELL_REACH * ELL_REACH * ELL_REACH;
    (3.0 * q, q)
}

/// The fillet 1 on the upright and rounds 1.5 on both top edges: outside `K` the fillet is
/// exact below `z = 4 − b` and each top round past `5 + b` from the corner. Inside `K` at most
/// the notch is filled (`hi`) or all the material taken (`lo`).
fn ell_mixed_round(hi: bool) -> f64 {
    let b = ELL_REACH;
    let (material, notch) = ell_k();
    let outside = ELL_V0 + spandrel(1.0) * (ELL_H - b).max(0.0) - 2.0 * spandrel(1.5) * (5.0 - b);
    if hi {
        outside + notch
    } else {
        outside - material
    }
}

fn ell_mixed_round_hi() -> f64 {
    ell_mixed_round(true)
}

fn ell_mixed_round_lo() -> f64 {
    ell_mixed_round(false)
}

/// As [`ell_mixed_round`] with chamfers 1: the concave one adds `1/2` per length, each convex
/// one takes `1/2`.
fn ell_mixed_chamfer(hi: bool) -> f64 {
    let b = ELL_REACH;
    let (material, notch) = ell_k();
    let outside = ELL_V0 + 0.5 * (ELL_H - b).max(0.0) - 2.0 * 0.5 * (5.0 - b);
    if hi {
        outside + notch
    } else {
        outside - material
    }
}

fn ell_mixed_chamfer_hi() -> f64 {
    ell_mixed_chamfer(true)
}

fn ell_mixed_chamfer_lo() -> f64 {
    ell_mixed_chamfer(false)
}

// ---- the table ----------------------------------------------------------------------------

/// A row.
const fn row(
    id: &'static str,
    body: fn() -> Result<Brep, String>,
    alters: &'static [Alter],
    asks: &'static [(&'static [[f64; 3]], Kind, f64)],
    opts: fn() -> BlendOptions,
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

/// The cube's top edges at (10, 10, 10).
const SUITCASE_TOPS: &[[f64; 3]] = &[[5.0, 10.0, 10.0], [10.0, 5.0, 10.0]];
/// The cube's upright there.
const SUITCASE_UP: &[[f64; 3]] = &[[10.0, 10.0, 5.0]];

/// The block's top edges at (0, 0, 20).
const C3_TOPS: &[[f64; 3]] = &[[20.0, 0.0, 20.0], [0.0, 15.0, 20.0]];
/// The block's upright there.
const C3_UP: &[[f64; 3]] = &[[0.0, 0.0, 10.0]];
/// All three.
const C3_ALL: &[[f64; 3]] = &[[20.0, 0.0, 20.0], [0.0, 15.0, 20.0], [0.0, 0.0, 10.0]];

/// Radii 4, 4, 3 at the block's corner.
const ASKS_443: &[(&[[f64; 3]], Kind, f64)] =
    &[(C3_TOPS, Kind::Round, 4.0), (C3_UP, Kind::Round, 3.0)];
/// Radius 4 on all three.
const ASKS_444: &[(&[[f64; 3]], Kind, f64)] = &[(C3_ALL, Kind::Round, 4.0)];

/// The D prism's chord top edge and arc top edge (through 45°).
const D_TOPS: &[[f64; 3]] = &[
    [0.0, 0.0, 20.0],
    [10.606_601_717_798_213, 10.606_601_717_798_213, 20.0],
];
/// Its upright at the chord's end (15, 0).
const D_UP: &[[f64; 3]] = &[[15.0, 0.0, 10.0]];
const ASKS_D: &[(&[[f64; 3]], Kind, f64)] = &[(D_TOPS, Kind::Round, 3.0), (D_UP, Kind::Round, 2.0)];

/// The L's inside upright.
const ELL_IN: &[[f64; 3]] = &[[5.0, 5.0, 2.0]];
/// The two top edges leaving (5, 5, 4).
const ELL_TOPS: &[[f64; 3]] = &[[7.5, 5.0, 4.0], [5.0, 7.5, 4.0]];
/// The one along y = 5.
const ELL_TOP1: &[[f64; 3]] = &[[7.5, 5.0, 4.0]];
const ASKS_ELL_TOP: &[(&[[f64; 3]], Kind, f64)] =
    &[(ELL_IN, Kind::Round, 1.0), (ELL_TOPS, Kind::Round, 1.0)];

/// The block's x edge cut at `x` from the vertex.
const fn c3_arm_cut(x: f64) -> [Alter; 1] {
    [Alter::Edge {
        edge_at: [20.0, 0.0, 20.0],
        at: [x, 0.0, 20.0],
    }]
}

/// BT-62's planar strip: the x arm cut 2 from the vertex, inside every setback.
const ARM_CUT_NEAR: [Alter; 1] = c3_arm_cut(2.0);
/// BT-62's far split: the x arm cut at 2/3 of its length.
const ARM_CUT_FAR: [Alter; 1] = c3_arm_cut(80.0 / 3.0);

/// The block's top split by a line through the corner's vertex at 30° to the x edge.
const C3_THROUGH_VERTEX: [Alter; 1] = [Alter::Plane {
    face_at: [20.0, 15.0, 20.0],
    origin: [0.0, 0.0, 20.0],
    normal: [-0.5, H5 / 10.0, 0.0],
}];

/// The D prism's top split by the plane x = 14: a strip 1 wide inside the arc near the
/// corner (15, 0, 20), from the chord (it cuts the chord's top edge at (14, 0, 20), inside
/// the chord round's setback) to the arc at y = √29: inside the spring's reach.
const D_STRIP: [Alter; 1] = [Alter::Plane {
    face_at: [0.0, 7.0, 20.0],
    origin: [14.0, 0.0, 20.0],
    normal: [1.0, 0.0, 0.0],
}];

/// The L's top split by the plane y = 4.5: a strip `0.5 ×` size from the top edge along
/// y = 5, through its band.
const ELL_STRIP_IN: [Alter; 1] = [Alter::Plane {
    face_at: [2.0, 2.0, 4.0],
    origin: [0.0, 4.5, 4.0],
    normal: [0.0, 1.0, 0.0],
}];

/// The L's top split by a line through (5, 5, 4) at 30° to the top edge along y = 5, across
/// both arms of the L.
const ELL_THROUGH_VERTEX: [Alter; 1] = [Alter::Plane {
    face_at: [2.0, 2.0, 4.0],
    origin: [5.0, 5.0, 4.0],
    normal: [0.5, H5 / 10.0, 0.0],
}];

/// Unequal rounds: the suitcase.
const SUITCASE: [CaseN; 1] = [row(
    "suitcase-r-r-2r",
    cube10,
    &[],
    &[
        (SUITCASE_TOPS, Kind::Round, 1.0),
        (SUITCASE_UP, Kind::Round, 2.0),
    ],
    plain,
    Expect::Volume {
        mm3: suitcase_1_2,
        faces: 10,
    },
)];

/// Unequal rounds set back, and BT-62's arm cuts.
const SETBACK: [CaseN; 3] = [
    row(
        "setback-4-4-3",
        corner3,
        &[],
        ASKS_443,
        plain,
        Expect::Bounds {
            lo: setback_443_lo,
            hi: setback_443_hi,
        },
    ),
    row(
        "corner-strip-setback-planar",
        corner3,
        &ARM_CUT_NEAR,
        ASKS_443,
        plain,
        Expect::Same {
            of: "setback-4-4-3",
        },
    ),
    row(
        "corner-far-split-setback",
        corner3,
        &ARM_CUT_FAR,
        ASKS_443,
        plain,
        Expect::Same {
            of: "setback-4-4-3",
        },
    ),
];

/// Setbacks asked.
const ASKED_ROWS: [CaseN; 1] = [row(
    "setback-asked-6",
    corner3,
    &[],
    ASKS_444,
    asked_6,
    Expect::Bounds {
        lo: asked_6_lo,
        hi: asked_6_hi,
    },
)];

/// A ball corner, and BT-62's split line through its vertex.
const BALL: [CaseN; 2] = [
    row(
        "corner-ball-plain",
        corner3,
        &[],
        ASKS_444,
        plain,
        Expect::Volume {
            mm3: ball_4,
            faces: 10,
        },
    ),
    row(
        "corner-split-through-vertex",
        corner3,
        &C3_THROUGH_VERTEX,
        ASKS_444,
        plain,
        Expect::Same {
            of: "corner-ball-plain",
        },
    ),
];

/// BT-62's curved setback: the plain D prism (an [`EITHER`] row) and its strip.
const CURVED: [CaseN; 2] = [
    row(
        "corner-setback-curved-plain",
        d_prism,
        &[],
        ASKS_D,
        plain,
        Expect::Bounds { lo: d_lo, hi: d_hi },
    ),
    row(
        "corner-strip-setback-curved",
        d_prism,
        &D_STRIP,
        ASKS_D,
        plain,
        Expect::Same {
            of: "corner-setback-curved-plain",
        },
    ),
];

/// The mixed corners with closed forms, and the top's splits.
const MIXED: [CaseN; 4] = [
    row(
        "mixed-ell-three-two",
        ell,
        &[],
        &[(ELL_IN, Kind::Round, 1.0), (ELL_TOP1, Kind::Round, 1.0)],
        plain,
        Expect::Volume {
            mm3: ell_three_two,
            faces: 11,
        },
    ),
    row(
        "mixed-ell-top",
        ell,
        &[],
        ASKS_ELL_TOP,
        plain,
        Expect::Volume {
            mm3: ell_top,
            faces: 12,
        },
    ),
    row(
        "mixed-ell-top-strip-in",
        ell,
        &ELL_STRIP_IN,
        ASKS_ELL_TOP,
        plain,
        Expect::Same {
            of: "mixed-ell-top",
        },
    ),
    row(
        "mixed-ell-top-through-vertex",
        ell,
        &ELL_THROUGH_VERTEX,
        ASKS_ELL_TOP,
        plain,
        Expect::Same {
            of: "mixed-ell-top",
        },
    ),
];

/// A row that may build within its bounds or be refused by one of `names`, of one of
/// `kinds`: either is right. Anything else is judged as its row.
struct Either {
    case: CaseN,
    names: &'static [&'static str],
    kinds: &'static [ErrorKind],
}

/// The rows plan 3.6 lets be refused by name, and the asked setback it wants refused.
const EITHER: [Either; 4] = [
    Either {
        case: row(
            "setback-asked-under",
            corner3,
            &[],
            ASKS_444,
            asked_under,
            Expect::Refused {
                at_least: no_size,
                at_most: no_size,
            },
        ),
        names: &["blend_setback_fill"],
        kinds: &[ErrorKind::Refused],
    },
    Either {
        case: CURVED[0],
        names: &["blend_corner", "blend_via_setback", "blend_setback_fill"],
        kinds: &[ErrorKind::Refused, ErrorKind::Unsupported],
    },
    Either {
        case: row(
            "mixed-ell-all-three",
            ell,
            &[],
            &[(ELL_IN, Kind::Round, 1.0), (ELL_TOPS, Kind::Round, 1.5)],
            plain,
            Expect::Bounds {
                lo: ell_mixed_round_lo,
                hi: ell_mixed_round_hi,
            },
        ),
        names: &[
            "blend_mixed_rounds",
            "blend_rails_cross",
            "blend_via_setback",
        ],
        kinds: &[ErrorKind::Refused, ErrorKind::Unsupported],
    },
    Either {
        case: row(
            "mixed-ell-chamfers",
            ell,
            &[],
            &[(ELL_IN, Kind::Chamfer, 1.0), (ELL_TOPS, Kind::Chamfer, 1.0)],
            plain,
            Expect::Bounds {
                lo: ell_mixed_chamfer_lo,
                hi: ell_mixed_chamfer_hi,
            },
        ),
        names: &[
            "blend_mixed_rounds",
            "blend_rails_cross",
            "blend_via_setback",
        ],
        kinds: &[ErrorKind::Refused, ErrorKind::Unsupported],
    },
];

/// The rows of the family that are tables: what the report (SX-27) and the sized-refusal
/// sweep (SX-05) read.
pub(crate) fn cases() -> Vec<CaseN> {
    SUITCASE
        .iter()
        .chain(&SETBACK)
        .chain(&ASKED_ROWS)
        .chain(&BALL)
        .chain(&CURVED[1..])
        .chain(&MIXED)
        .copied()
        .chain(EITHER.iter().map(|e| e.case))
        .collect()
}

/// Cases scx does not meet at the commit in the module doc.
const KNOWN: &[Known] = &[
    Known {
        case: "corner-strip-setback-planar",
        cause: "differs from unsplit: Refused blend_setback_fill (-): the setback corner at the vertex is not filled: setback fill: the corner's setbacks: the setback asked along the edge reaches past its room: at most 1.99 mm fits; the reference builds",
        row: "C/corner-strip-setback-planar",
    },
    Known {
        case: "corner-strip-setback-planar-one-fill",
        cause: "refused, buildable: Refused blend_setback_fill (-): the setback corner at the vertex is not filled: setback fill: the corner's setbacks: the setback asked along the edge reaches past its room: at most 1.99 mm fits",
        row: "C/corner-strip-setback-planar",
    },
    Known {
        case: "mixed-ell-top-strip-in",
        cause: "differs from unsplit: unsupported blend_unrolled (BL16): the strip's split line lies in the band, and scx takes the face the round is off as running on smoothly across it; the reference builds",
        row: "C/mixed-ell-top",
    },
    Known {
        case: "corner-strip-setback-curved",
        cause: "differs from unsplit: refused blend_via_setback, unaltered refused blend_setback_fill; BROKEN: orders refuse differently: {\"blend_setback_fill\", \"blend_via_setback\"}",
        row: "C/corner-strip-setback-curved",
    },
    Known {
        case: "mixed-ell-three-two",
        cause: "wrong: volume 299.7882940370804, truth 299.7853981633975: volume off by 9.660e-6 relative",
        row: "C/mixed-ell-three-two",
    },
];

// ---- the extra checks ---------------------------------------------------------------------

/// The class of a refusal where the truth is a body.
fn refused(out: &Outcome) -> Verdict {
    let class = match out {
        Outcome::Refused { kind, .. } => match kind {
            ErrorKind::Unsupported => Class::Unsupported,
            ErrorKind::Refused => Class::RefusedBuildable,
            ErrorKind::Exhausted => Class::Exhausted,
            _ => Class::Defect,
        },
        Outcome::SetUp(_) => Class::NotJudged,
        Outcome::Built { .. } => Class::Right,
    };
    Verdict::new(class, out.line())
}

/// A row's body after its alterations, with its asks.
fn prepared(c: &CaseN) -> Result<(Brep, Vec<BlendAsk>), String> {
    let b = apply(&(c.body)()?, c.alters)?;
    let mut a = Vec::new();
    for &(picks, kind, size) in c.asks {
        a.extend(asks(&b, picks, kind, size)?);
    }
    Ok((b, a))
}

/// A setback row fills its corner once: built with exactly one fill.
fn one_fill(c: &CaseN) -> Verdict {
    let (b, a) = match prepared(c) {
        Ok(x) => x,
        Err(e) => return Verdict::new(Class::NotJudged, e),
    };
    let out = run(&b, &a, &(c.opts)());
    match &out {
        Outcome::Built { fills: 1, .. } => Verdict::new(Class::Right, "one fill"),
        Outcome::Built { fills, volume, .. } => Verdict::new(
            Class::Wrong,
            format!("{fills} fills, truth 1 (volume {volume}): volume off by an unknown amount"),
        ),
        _ => refused(&out),
    }
}

/// The least, default and chosen setbacks of the x, y and z edges at the block's corner.
type Distances = [[f64; 3]; 3];

/// Radii 4, 4, 3, nothing asked.
const DISTANCES_443: Distances = [[4.0, 6.0, 6.0], [4.0, 6.0, 6.0], [4.0, 4.75, 4.75]];
/// Radius 4 on all three, 6 asked on each.
const DISTANCES_ASKED_6: Distances = [[4.0, 6.0, 6.0], [4.0, 6.0, 6.0], [4.0, 6.0, 6.0]];

/// Which axis the edge `e` of `body` runs along (0, 1, 2), by its ends.
fn axis_of(body: &Brep, e: scx_brep::EdgeId) -> Option<usize> {
    let [a, b] = body.edge(e)?.ends();
    let d = body.vertex(b)?.point() - body.vertex(a)?.point();
    let d = [d.x.abs(), d.y.abs(), d.z.abs()];
    (0..3).find(|&i| d[i] > 1e-9 && (0..3).all(|j| j == i || d[j] <= 1e-9))
}

/// `scx_blend::setbacks` at the block's corner (0, 0, 20) gives `want` on each axis to
/// `1e-9`.
fn set_back_as_closed_forms(c: &CaseN, want: &Distances) -> Verdict {
    let (b, a) = match prepared(c) {
        Ok(x) => x,
        Err(e) => return Verdict::new(Class::NotJudged, e),
    };
    let opts = (c.opts)();
    let planned = match plan(
        &b,
        &a,
        doc().resolution().approx(),
        &mut Budget::unlimited(),
        &Stop::new(),
    ) {
        Ok(p) => p,
        Err(e) => return Verdict::new(Class::Defect, format!("plan: {e:?}")),
    };
    let Some(v) = vertex_at(&b, [0.0, 0.0, 20.0]) else {
        return Verdict::new(Class::NotJudged, "no vertex at the corner");
    };
    let Some(corner) = planned
        .corners()
        .iter()
        .find(|k| k.vertex() == v && k.blended().len() == 3)
    else {
        return Verdict::new(Class::Defect, "no corner of three rounds at (0, 0, 20)");
    };
    let got = match setbacks(&b, &planned, &a, corner, &opts) {
        Ok(g) => g,
        Err(e) => {
            return Verdict::new(Class::Unsupported, format!("setbacks: {e:?}"));
        }
    };
    let mut seen = [false; 3];
    for s in &got {
        let Some(i) = axis_of(&b, s.edge) else {
            return Verdict::new(
                Class::Defect,
                format!("a setback on {:?}, off the axes", s.edge),
            );
        };
        seen[i] = true;
        let have = [s.least.mm(), s.default.mm(), s.chosen.mm()];
        if (0..3).any(|k| (have[k] - want[i][k]).abs() > 1e-9) {
            return Verdict::new(
                Class::Wrong,
                format!(
                    "axis {i}: least, default, chosen {have:?}, closed forms {:?}: volume off by 0",
                    want[i]
                ),
            );
        }
    }
    if seen != [true; 3] {
        return Verdict::new(
            Class::Wrong,
            format!("setbacks on {seen:?} of the axes: volume off by 0"),
        );
    }
    Verdict::new(Class::Right, "least, default and chosen as closed")
}

/// The extra checks of the setback rows: their ids, rows and distances.
fn setback_checks(tally: &mut Tally, rows: &[(&'static str, &CaseN, Option<&Distances>)]) {
    for &(id, c, want) in rows {
        tally.judge(&format!("{id}-one-fill"), one_fill(c));
        if let Some(w) = want {
            tally.judge(&format!("{id}-setbacks"), set_back_as_closed_forms(c, w));
        }
    }
}

/// Runs the [`EITHER`] row `e` into `tally`.
fn either(e: &Either, tally: &mut Tally) {
    let accepted = prepared(&e.case).ok().and_then(|(b, a)| {
        let opts = (e.case.opts)();
        match run(&b, &a, &opts) {
            Outcome::Refused { kind, name, .. }
                if e.kinds.contains(&kind) && e.names.contains(&name) =>
            {
                Some((b, a, opts, kind, name))
            }
            _ => None,
        }
    });
    let Some((b, a, opts, kind, name)) = accepted else {
        table_n(core::slice::from_ref(&e.case), |_| true, tally);
        return;
    };
    // I6 and I7 run on an accepted refusal as on any full row
    let mut v = Verdict::new(
        Class::Right,
        format!("refused by name ({name}, {kind:?}): accepted"),
    );
    let d = twice(&b, &a, &opts);
    tally.count(Invariant::Determinism, d.is_ok());
    let o = any_order(&b, &a, &opts);
    if !matches!(o, relations::Outcome::NotJudged(_)) {
        tally.count(Invariant::Order, !o.is_broken());
    }
    for err in [d.err(), o.is_broken().then(|| o.to_string())]
        .into_iter()
        .flatten()
    {
        v = Verdict::new(Class::Defect, err);
    }
    println!("  {}: {}", e.case.id, v.why);
    tally.judge(e.case.id, v);
}

fn either_by_id(id: &str, tally: &mut Tally) {
    let e = EITHER.iter().find(|e| e.case.id == id).unwrap();
    either(e, tally);
}

fn finish(tally: Tally, name: &str) -> Tally {
    let report = tally.report(name);
    println!("{report}");
    assert!(tally.clean(), "{report}");
    tally
}

// ---- the tests ----------------------------------------------------------------------------

fn suitcase_tally() -> Tally {
    let mut tally = Tally::new(KNOWN);
    table_n(&SUITCASE, |_| true, &mut tally);
    finish(tally, "corner setbacks, suitcase")
}

fn setback_tally() -> Tally {
    let mut tally = Tally::new(KNOWN);
    table_n(&SETBACK, |_| true, &mut tally);
    setback_checks(
        &mut tally,
        &[
            ("setback-4-4-3", &SETBACK[0], Some(&DISTANCES_443)),
            ("corner-strip-setback-planar", &SETBACK[1], None),
            (
                "corner-far-split-setback",
                &SETBACK[2],
                Some(&DISTANCES_443),
            ),
        ],
    );
    finish(tally, "corner setbacks, unequal radii and arm cuts")
}

fn asked_tally() -> Tally {
    let mut tally = Tally::new(KNOWN);
    table_n(&ASKED_ROWS, |_| true, &mut tally);
    setback_checks(
        &mut tally,
        &[("setback-asked-6", &ASKED_ROWS[0], Some(&DISTANCES_ASKED_6))],
    );
    either_by_id("setback-asked-under", &mut tally);
    finish(tally, "corner setbacks, asked")
}

fn ball_tally() -> Tally {
    let mut tally = Tally::new(KNOWN);
    table_n(&BALL, |_| true, &mut tally);
    finish(tally, "corner setbacks, ball split through its vertex")
}

fn curved_tally() -> Tally {
    let mut tally = Tally::new(KNOWN);
    either_by_id("corner-setback-curved-plain", &mut tally);
    table_n(
        &CURVED,
        |c| c.id == "corner-strip-setback-curved",
        &mut tally,
    );
    finish(tally, "corner setbacks, beside a curved face")
}

fn mixed_tally() -> Tally {
    let mut tally = Tally::new(KNOWN);
    table_n(&MIXED, |_| true, &mut tally);
    finish(tally, "mixed corners, closed forms")
}

fn mixed_either_tally() -> Tally {
    let mut tally = Tally::new(KNOWN);
    either_by_id("mixed-ell-all-three", &mut tally);
    either_by_id("mixed-ell-chamfers", &mut tally);
    finish(tally, "mixed corners, bounds or refused by name")
}

/// Every test's tally, as its test runs it (each prints its report and asserts it clean):
/// what the suite's report (`suite_report`) reads.
pub(crate) fn tallies() -> Vec<(&'static str, Tally)> {
    vec![
        ("corner setbacks, suitcase", suitcase_tally()),
        (
            "corner setbacks, unequal radii and arm cuts",
            setback_tally(),
        ),
        ("corner setbacks, asked", asked_tally()),
        (
            "corner setbacks, ball split through its vertex",
            ball_tally(),
        ),
        ("corner setbacks, beside a curved face", curved_tally()),
        ("mixed corners, closed forms", mixed_tally()),
        (
            "mixed corners, bounds or refused by name",
            mixed_either_tally(),
        ),
    ]
}

#[test]
fn two_rounds_and_a_round_twice_their_size_meet_on_a_suitcase_torus() {
    suitcase_tally();
}

#[test]
fn unequal_rounds_are_set_back_and_filled_however_an_arm_is_cut() {
    setback_tally();
}

#[test]
fn an_asked_setback_is_honoured_and_one_under_the_least_refused() {
    asked_tally();
}

#[test]
fn a_split_line_through_a_ball_corner_s_vertex_leaves_the_ball() {
    ball_tally();
}

#[test]
fn a_strip_in_a_spring_s_reach_beside_a_curved_face_changes_no_setback_corner() {
    curved_tally();
}

#[test]
fn a_concave_fillet_and_convex_rounds_meet_as_their_closed_forms_however_the_top_is_split() {
    mixed_tally();
}

#[test]
fn mixed_corners_of_unequal_rounds_or_chamfers_build_in_bounds_or_are_refused_by_name() {
    mixed_either_tally();
}

/// `a` and `b` agree to `1e-12` relative.
fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-12 * b.abs().max(1.0), "{a} against {b}");
}

#[test]
fn the_family_s_truths_agree_with_a_second_derivation() {
    // the suitcase by quadrature against its explicit closed form, at the row and others
    for (a, r, big) in [
        (10.0, 1.0, 2.0),
        (10.0, 1.0, 3.0),
        (10.0, 0.5, 2.5),
        (10.0, 2.0, 4.0),
    ] {
        close(suitcase(a, r, big), suitcase_closed(a, r, big));
    }
    // at equal radii the torus is the ball: the cube less three straight parts and the
    // corner (DESIGN.md 3.1's ball by another road)
    for r in [0.5, 1.0, 2.5] {
        close(
            suitcase(10.0, r, r),
            1000.0 - 3.0 * spandrel(r) * (10.0 - r) - ball_corner(r),
        );
    }
    // the ball row is the hand number of DESIGN.md 3.1
    assert!((ball_4() - 23_701.687_229_558).abs() < 1e-9);
    // the quarter torus of the mixed row by Pappus, against the integral of the radius from
    // the axis over the spandrel: the edge r from the axis, at depth b = r (1 − cos θ) the
    // spandrel spans w = r (1 − sin θ) outward, each point r + u from the axis
    let r = 1.0;
    let over = |f: fn(f64, f64) -> f64| {
        integral(
            |th| {
                let w = r * (1.0 - fmath::sin(th));
                f(r, w) * r * fmath::sin(th)
            },
            0.0,
            PI / 2.0,
        )
    };
    close(
        ring_round(r, r, false, PI / 2.0),
        PI / 2.0 * over(|r, w| r * w + w * w / 2.0),
    );
    close(spandrel(r), over(|_, w| w));
    close(spandrel_centroid(r) * spandrel(r), over(|_, w| w * w / 2.0));
    // every bounded row's bounds are ordered and below its body
    for (lo, hi, v0) in [
        (setback_443_lo(), setback_443_hi(), 24000.0),
        (asked_6_lo(), asked_6_hi(), 24000.0),
        (d_lo(), d_hi(), d_prism_v0()),
        (ell_mixed_round_lo(), ell_mixed_round_hi(), f64::INFINITY),
        (
            ell_mixed_chamfer_lo(),
            ell_mixed_chamfer_hi(),
            f64::INFINITY,
        ),
    ] {
        assert!(lo < hi && hi < v0, "{lo} {hi} {v0}");
    }
}

#[test]
fn every_row_is_in_one_test_and_every_known_entry_covers_a_case() {
    let ids: Vec<&str> = cases().iter().map(|c| c.id).collect();
    let mut seen = std::collections::BTreeSet::new();
    for id in &ids {
        assert!(seen.insert(*id), "{id} is in the table twice");
    }
    let mut used = std::collections::BTreeSet::new();
    for t in [
        suitcase_tally(),
        setback_tally(),
        asked_tally(),
        ball_tally(),
        curved_tally(),
        mixed_tally(),
        mixed_either_tally(),
    ] {
        used.extend(t.used);
    }
    let unused: Vec<&str> = KNOWN
        .iter()
        .enumerate()
        .filter(|(i, _)| !used.contains(i))
        .map(|(_, k)| k.case)
        .collect();
    assert!(
        unused.is_empty(),
        "known entries that cover no case: {unused:?}"
    );
}
