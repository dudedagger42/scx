// Written for solidcorex. Apache-2.0.
//! Family C, rounds (plan 3.6): where a round ends (End), where two run on into each other
//! (Join), where two turn at a corner (Turn) and where three meet on a ball (Ball), each
//! against a closed form, and each of the four main corners again with its supports split
//! near it: a strip in the band and one beyond it, a split line through the corner's vertex at
//! 30° to the picked edge, and a cut in a picked edge near the vertex and far from it. A split
//! changes the representation only, so every split row must give what its plain row gives
//! (`Expect::Same`), and a corner's class may not change when a split is added.
//!
//! Recipes: synthetic, written for scx from the blend-track corner rows (plan 3.6); the truths
//! are closed forms derived here and in `suite::truth`, never a kernel's output. Where plan
//! 3.6 states a truth this file departs from, the doc of the truth says why
//! ([`turn_hex_round`]).
//!
//! The capped Ends ([`a_round_on_part_of_an_edge_ends_on_a_cap_however_the_edge_was_cut`])
//! ask one piece of a smooth run on purpose, so they do not go through `suite::run::asks`
//! (which adds the smooth run) and are judged one by one with the suite's judges.
//!
//! `KNOWN` measured at scx `2b14edd0aa518ce52554b3fdd6845d3310245911` (the suite's base on
//! the fork's `blend-suite` branch).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, PI};
use std::fmt::Write as _;

use scx_blend::{BlendOptions, ChamferCorner, TurnChoice};
use scx_brep::Brep;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_surface::Surface;
use scx_testkit::bodies::made::{self, Region, Segment, Span};
use scx_testkit::relations::{self, Known};

use crate::suite::alter::{Alter, apply};
use crate::suite::bodies::{Base, Build, base, block_at, prism_in};
use crate::suite::judge::{
    CaseN, Class, Expect, Invariant, Tally, Verdict, against_truth, any_order, table_n, twice,
};
use crate::suite::run::{Kind, Outcome, ask_of, doc, run, try_edge_at, vol};
use crate::suite::truth::{
    ball_corner, chamfer_mitre3, convex_volume, integral, mitre_turn, ring_chamfer, ring_round,
    spandrel, spandrel_centroid, spandrel_moment, straight_chamfer, straight_round, wedge_spandrel,
};

/// `√3`.
const SQRT3: f64 = 1.732_050_807_568_877_2;

/// `5 √3`: the height of a regular hexagon of side 10 above its centre, and of the 60°
/// rhombus of side 10.
const H5: f64 = 8.660_254_037_844_386;

// ---- bodies -------------------------------------------------------------------------------

/// `body` if its volume is `want` to `1e-10` relative.
fn checked(body: Brep, want: f64, name: &str) -> Result<Brep, String> {
    let v = vol(&body)?;
    // the measure's own accuracy is 1e-12, so leave it room on the curved bodies
    if (v - want).abs() > 1e-10 * want {
        return Err(format!("{name} measures {v}, not {want}"));
    }
    Ok(body)
}

/// The prism `h` high on the region bounded by `segs` in the world x, y plane.
fn extrude(segs: Vec<Segment>, h: f64) -> Result<Brep, String> {
    let doc = doc();
    let region = Region::new(segs, vec![], doc.resolution()).map_err(|e| format!("{e:?}"))?;
    made::extrude(
        &region,
        &Frame::WORLD,
        Span::new(Length::from_mm(0.0), Length::from_mm(h)),
        &doc,
    )
    .map(|m| m.body)
    .map_err(|e| format!("{e:?}"))
}

fn pt(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// [`Base::Box`]: the block `[0, 40] × [0, 30] × [0, 20]`.
fn box_body() -> Result<Brep, String> {
    base(Base::Box, Build::Direct)
}

/// [`Base::Corner3`]: the same block, for its corner (0, 0, 20).
fn corner3_body() -> Result<Brep, String> {
    base(Base::Corner3, Build::Direct)
}

/// The line and arc prism, 4 high: the line (0,0)→(10,0), the quarter arc about (10,5) to
/// (15,5), the line back to (0,5) and down to (0,0). The arc runs on from the line tangentially.
fn line_and_arc() -> Result<Brep, String> {
    let segs = vec![
        Segment::line(pt(0.0, 0.0), pt(10.0, 0.0)),
        Segment::arc(pt(10.0, 5.0), pt(10.0, 0.0), pt(15.0, 5.0), Sense::Forward),
        Segment::line(pt(15.0, 5.0), pt(0.0, 5.0)),
        Segment::line(pt(0.0, 5.0), pt(0.0, 0.0)),
    ];
    checked(
        extrude(segs, 4.0)?,
        line_and_arc_v0(),
        "the line and arc prism",
    )
}

/// The rectangle `10 × 5` and the quarter disc of radius 5, 4 high.
fn line_and_arc_v0() -> f64 {
    4.0 * (50.0 + 25.0 * PI / 4.0)
}

/// The stadium 20 × 10, 6 high: two lines 10 long and two half circles of radius 5.
fn stadium() -> Result<Brep, String> {
    let segs = vec![
        Segment::line(pt(0.0, 0.0), pt(10.0, 0.0)),
        Segment::arc(pt(10.0, 5.0), pt(10.0, 0.0), pt(10.0, 10.0), Sense::Forward),
        Segment::line(pt(10.0, 10.0), pt(0.0, 10.0)),
        Segment::arc(pt(0.0, 5.0), pt(0.0, 10.0), pt(0.0, 0.0), Sense::Forward),
    ];
    checked(extrude(segs, 6.0)?, stadium_v0(), "the stadium")
}

/// The square `10 × 10` and the disc of radius 5, 6 high.
fn stadium_v0() -> f64 {
    6.0 * (100.0 + 25.0 * PI)
}

/// The prism 10 high on (0,0) (20,0) (20 − 10 cot β, 10) (0,10): its end face through (20, 0)
/// meets the front edge at the interior angle `β` in the top face.
fn wedge(beta: f64) -> Result<Brep, String> {
    let cot = 1.0 / fmath::tan(beta);
    let body = prism_in(
        &Frame::WORLD,
        &[
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0 - 10.0 * cot, 10.0],
            [0.0, 10.0],
        ],
        10.0,
    )?;
    checked(body, wedge_v0(beta), "the wedge prism")
}

/// The trapezium's area `200 − 50 cot β`, 10 high.
fn wedge_v0(beta: f64) -> f64 {
    10.0 * (200.0 - 50.0 / fmath::tan(beta))
}

fn wedge60() -> Result<Brep, String> {
    wedge(PI / 3.0)
}

fn wedge30() -> Result<Brep, String> {
    wedge(PI / 6.0)
}

/// The regular hexagon of side 10 about the origin, 8 high.
fn hexagon() -> Result<Brep, String> {
    let body = prism_in(
        &Frame::WORLD,
        &[
            [10.0, 0.0],
            [5.0, H5],
            [-5.0, H5],
            [-10.0, 0.0],
            [-5.0, -H5],
            [5.0, -H5],
        ],
        8.0,
    )?;
    checked(body, hexagon_v0(), "the hexagon prism")
}

/// Six equilateral triangles of side 10, `150 √3`, 8 high.
fn hexagon_v0() -> f64 {
    8.0 * 150.0 * SQRT3
}

/// The 60° rhombus of side 10, (0,0) (10,0) (15, 5√3) (5, 5√3), 10 high. Its corner
/// (10, 0, 10) has the top face, the front face y = 0 and the slanted side face, which meet
/// the front at 120°.
fn rhombus() -> Result<Brep, String> {
    let body = prism_in(
        &Frame::WORLD,
        &[[0.0, 0.0], [10.0, 0.0], [15.0, H5], [5.0, H5]],
        10.0,
    )?;
    checked(body, rhombus_v0(), "the rhombus prism")
}

/// Base 10, height `5 √3`, 10 high.
fn rhombus_v0() -> f64 {
    100.0 * H5
}

/// The block `60 × 40 × 25`.
fn big_block() -> Result<Brep, String> {
    checked(
        block_at([0.0; 3], [60.0, 40.0, 25.0])?,
        60000.0,
        "the block",
    )
}

/// The cube of side 10 with its front face split at x = 6: the prism on (0,0) (6,0) (10,0)
/// (10,10) (0,10), so the front top edge is two edges with a seam below their vertex.
fn split_front_cube() -> Result<Brep, String> {
    let body = prism_in(
        &Frame::WORLD,
        &[
            [0.0, 0.0],
            [6.0, 0.0],
            [10.0, 0.0],
            [10.0, 10.0],
            [0.0, 10.0],
        ],
        10.0,
    )?;
    checked(body, 1000.0, "the split-front cube")
}

/// The cube of side 10.
fn cube10() -> Result<Brep, String> {
    checked(block_at([0.0; 3], [10.0; 3])?, 1000.0, "the cube")
}

fn default_opts() -> BlendOptions {
    BlendOptions::default()
}

/// The mitre at a turn, asked for.
fn mitre() -> BlendOptions {
    BlendOptions {
        turn: TurnChoice::Mitre,
        ..BlendOptions::default()
    }
}

/// The mitred corner of three chamfers, asked for (Ball's chamfer twin).
fn mitre_corner() -> BlendOptions {
    BlendOptions {
        chamfer_corner: ChamferCorner::Mitre,
        ..BlendOptions::default()
    }
}

// ---- truths -------------------------------------------------------------------------------

/// End: the box's top front edge (40 long, square ends) rounded r 4.
fn end_box_round() -> f64 {
    24000.0 - straight_round(4.0, 40.0)
}

/// End: the same edge chamfered 4.
fn end_box_chamfer() -> f64 {
    24000.0 - straight_chamfer(4.0, 4.0, 40.0)
}

/// The cube less a round `r` on 6 of its front top edge, capped square at x = 6 (scx's End
/// at a smooth vertex: the round stops on the plane through the vertex square to the edge).
fn capped(r: f64) -> f64 {
    1000.0 - straight_round(r, 6.0)
}

fn capped_05() -> f64 {
    capped(0.5)
}

fn capped_2() -> f64 {
    capped(2.0)
}

fn capped_3() -> f64 {
    capped(3.0)
}

/// The line and arc prism less a round 1 on the straight top edge only, capped square at
/// x = 10 where the arc runs on.
fn end_line_into_arc() -> f64 {
    line_and_arc_v0() - straight_round(1.0, 10.0)
}

/// End on a slanted face: the wedge's front top edge (20 long) rounded r 2. Its far end lies
/// on a face at the interior angle `β`; at depth `b` into the top face the round is `b cot β`
/// short there, so it removes `cot β · ∫ b dA` less than a square end
/// ([`spandrel_moment`]); the near end is square.
fn end_wedge(beta: f64) -> f64 {
    wedge_v0(beta) - straight_round(2.0, 20.0) + spandrel_moment(2.0) / fmath::tan(beta)
}

fn end_wedge_60() -> f64 {
    end_wedge(PI / 3.0)
}

fn end_wedge_30() -> f64 {
    end_wedge(PI / 6.0)
}

/// Join: the straight top edge (10, square far end) and the quarter arc's top edge rounded r 1.
/// The arc's round is a torus piece: by Pappus the spandrel swept a quarter turn about the
/// arc's axis with its centroid `c(1)` inside the rim, `(π/2) (5 − c) A`. Its end at (15, 5)
/// lies on the plane y = 5, which holds the arc's axis: a square end.
fn join_round() -> f64 {
    line_and_arc_v0() - straight_round(1.0, 10.0) - ring_round(5.0, 1.0, true, FRAC_PI_2)
}

/// Join, chamfered 1: the triangle `d²/2` along the line, and swept as a cone piece over the
/// quarter turn with its centroid `d/3` inside the rim.
fn join_chamfer() -> f64 {
    line_and_arc_v0() - straight_chamfer(1.0, 1.0, 10.0) - ring_chamfer(5.0, 1.0, true, FRAC_PI_2)
}

/// Join, closed: the stadium's whole top rim rounded r 1.5: the two straight edges 20 long in
/// all, the two half circles a whole turn about centres 5 inside.
fn stadium_round() -> f64 {
    stadium_v0() - straight_round(1.5, 20.0) - ring_round(5.0, 1.5, true, 2.0 * PI)
}

/// The same chamfered 1.5.
fn stadium_chamfer() -> f64 {
    stadium_v0() - straight_chamfer(1.5, 1.5, 20.0) - ring_chamfer(5.0, 1.5, true, 2.0 * PI)
}

/// Turn: the box's top edges along x (40) and y (30) from the corner (0, 0, 20) rounded r 4
/// with a mitre: each round stops at the bisector plane, so together they remove
/// `A (40 + 30)` less what [`mitre_turn`] counts twice.
fn turn_round() -> f64 {
    24000.0 - straight_round(4.0, 70.0) + mitre_turn(4.0)
}

/// Turn, chamfered 4 with a mitre: the block cut by the two chamfer planes, which meet on the
/// bisector plane. A convex polyhedron: the block's planes and
/// `z − y <= 16`, `z − x <= 16`.
fn turn_chamfer() -> f64 {
    convex_volume(
        &[([0.0, -1.0, 1.0], 16.0), ([-1.0, 0.0, 1.0], 16.0)],
        [[0.0; 3], [40.0, 30.0, 20.0]],
    )
}

/// Turn, default options: whatever is built at the corner, each round is exact farther than
/// `r` from it, and nothing past the two full-length rounds is taken.
fn turn_auto_lo() -> f64 {
    24000.0 - straight_round(4.0, 70.0)
}

fn turn_auto_hi() -> f64 {
    24000.0 - straight_round(4.0, 62.0)
}

/// Turn at 120°: two adjacent top edges (10 each) of the hexagon prism rounded r 2 with a
/// mitre. With `M` the spandrel's moment ([`spandrel_moment`]) and an end on a face at the
/// interior angle `β` short by `cot β · M`: at the mitre each round ends on the bisector, at
/// 60° (`−cot 60° M` each); each free end lies on the next side face, at 120°
/// (`−cot 120° M = +cot 60° M` each). The four cancel: the rounds remove `20 A(2)`. (Plan
/// 3.6's `+ 2 · 8 (5/6 − π/4) cot 60°` counts the mitre ends and leaves out the free ends.)
fn turn_hex_round() -> f64 {
    let (m, cot60) = (spandrel_moment(2.0), 1.0 / SQRT3);
    let removed = straight_round(2.0, 20.0) - 2.0 * cot60 * m - 2.0 * (-cot60) * m;
    hexagon_v0() - removed
}

/// Ball: the three edges at the box corner (0, 0, 20), 40, 30 and 20 long, rounded r 4: each
/// round's straight part `L − r`, and the ball's octant corner ([`ball_corner`]).
fn ball_round() -> f64 {
    24000.0 - straight_round(4.0, 90.0 - 12.0) - ball_corner(4.0)
}

/// The same three edges chamfered 4 with the mitred corner: the three full-length chamfers
/// overlap by [`chamfer_mitre3`] over the corner.
fn ball_chamfer() -> f64 {
    24000.0 - straight_chamfer(4.0, 4.0, 90.0) + chamfer_mitre3(4.0)
}

/// Every edge of the `60 × 40 × 25` block rounded r 6: twelve rounds, each `2r` short of its
/// edge (500 long in all), and eight ball corners.
fn every_edge_round() -> f64 {
    60000.0 - spandrel(6.0) * (500.0 - 12.0 * 12.0) - 8.0 * ball_corner(6.0)
}

/// The radius of the rhombus corner's ball.
const BALL_R: f64 = 2.0;

/// Ball on the rhombus corner (10, 0, 10), r 2: a lower bound. The top edges (top face
/// against the front, and against the slanted side, both square) take at most `A` along
/// their whole 10, less `cot 60° M` at their far ends, where the rhombus's sides meet them
/// at 60°; the upright edge (front against slanted side, 120°) at most its wedge section
/// ([`wedge_spandrel`]) along its 10. The ball's centre lies `r` from the three planes: on
/// the top face's bisector of the 120° angle, `r / sin 60°` from the corner, and `r` down.
/// What the corner takes beyond the three rounds lies in the cell between the corner and the
/// three rib planes through the centre: a kite of legs `r cot 60°` and `r` on each side
/// (`r² cot 60°`), `r` deep.
fn ball_prism_lo() -> f64 {
    let (r, cot60) = (BALL_R, 1.0 / SQRT3);
    let (a, m) = (spandrel(r), spandrel_moment(r));
    let top = 2.0 * (a * 10.0 - cot60 * m);
    let upright = wedge_spandrel(r, 2.0 * PI / 3.0) * 10.0;
    rhombus_v0() - top - upright - r * r * r * cot60
}

/// An upper bound for the same: the rounds are exact from their free ends to their rib
/// planes through the ball's centre, which lie `r cot 60°` from the corner along each top
/// edge and `r` down the upright.
fn ball_prism_hi() -> f64 {
    let (r, cot60) = (BALL_R, 1.0 / SQRT3);
    let (a, m) = (spandrel(r), spandrel_moment(r));
    let top = 2.0 * (a * (10.0 - r * cot60) - cot60 * m);
    let upright = wedge_spandrel(r, 2.0 * PI / 3.0) * (10.0 - r);
    rhombus_v0() - top - upright
}

// ---- the table ----------------------------------------------------------------------------

/// The five split variants of a corner (plan 3.6), for one corner kind.
struct Splits {
    /// A plane split of one support `0.5 ×` size from a picked edge, through the band.
    strip_in: &'static [Alter],
    /// The same at `1.5 ×` size.
    strip_far: &'static [Alter],
    /// A split line of one support through the corner's vertex, at 30° to a picked edge.
    through_vertex: &'static [Alter],
    /// A picked edge cut `0.5 ×` size from the vertex.
    arm_cut_near: &'static [Alter],
    /// The same edge cut 2/3 of its length from the vertex.
    arm_cut_far: &'static [Alter],
}

/// The box's top face (z = 20) split by the plane y = `y`.
const fn box_strip(y: f64) -> Alter {
    Alter::Plane {
        face_at: [20.0, 15.0, 20.0],
        origin: [0.0, y, 20.0],
        normal: [0.0, 1.0, 0.0],
    }
}

/// The box corner (0, 0, 20), size 4: strips on the top face along the x edge, the split
/// line from the vertex at 30° to the x edge, cuts of the x edge at 2 and at 80/3.
const BOX_SPLITS: Splits = Splits {
    strip_in: &[box_strip(2.0)],
    strip_far: &[box_strip(6.0)],
    through_vertex: &[Alter::Plane {
        face_at: [20.0, 15.0, 20.0],
        origin: [0.0, 0.0, 20.0],
        normal: [-0.5, H5 / 10.0, 0.0],
    }],
    arm_cut_near: &[Alter::Edge {
        edge_at: [20.0, 0.0, 20.0],
        at: [2.0, 0.0, 20.0],
    }],
    arm_cut_far: &[Alter::Edge {
        edge_at: [20.0, 0.0, 20.0],
        at: [80.0 / 3.0, 0.0, 20.0],
    }],
};

/// The line and arc prism's top face (z = 4) split by the plane y = `y`.
const fn join_strip(y: f64) -> Alter {
    Alter::Plane {
        face_at: [5.0, 2.5, 4.0],
        origin: [0.0, y, 4.0],
        normal: [0.0, 1.0, 0.0],
    }
}

/// The join (10, 0, 4), size 1: strips on the top face along the line, the split line from
/// the join at 30° to the line (it leaves the top face through the arc), cuts of the line
/// at 9.5 and at 10 − 20/3.
const JOIN_SPLITS: Splits = Splits {
    strip_in: &[join_strip(0.5)],
    strip_far: &[join_strip(1.5)],
    through_vertex: &[Alter::Plane {
        face_at: [5.0, 2.5, 4.0],
        origin: [10.0, 0.0, 4.0],
        normal: [-0.5, H5 / 10.0, 0.0],
    }],
    arm_cut_near: &[Alter::Edge {
        edge_at: [5.0, 0.0, 4.0],
        at: [9.5, 0.0, 4.0],
    }],
    arm_cut_far: &[Alter::Edge {
        edge_at: [5.0, 0.0, 4.0],
        at: [10.0 - 20.0 / 3.0, 0.0, 4.0],
    }],
};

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

/// A corner's plain row, `<id>-<kind>`, and its five split rows,
/// `<id>-<split>-<kind>`, each the same as the plain row.
macro_rules! corner_rows {
    ($id:literal, $kind:literal, $body:expr, $asks:expr, $opts:expr, $expect:expr, $s:expr) => {
        [
            row(concat!($id, "-", $kind), $body, &[], $asks, $opts, $expect),
            row(
                concat!($id, "-strip-in-", $kind),
                $body,
                $s.strip_in,
                $asks,
                $opts,
                Expect::Same {
                    of: concat!($id, "-", $kind),
                },
            ),
            row(
                concat!($id, "-strip-far-", $kind),
                $body,
                $s.strip_far,
                $asks,
                $opts,
                Expect::Same {
                    of: concat!($id, "-", $kind),
                },
            ),
            row(
                concat!($id, "-through-vertex-", $kind),
                $body,
                $s.through_vertex,
                $asks,
                $opts,
                Expect::Same {
                    of: concat!($id, "-", $kind),
                },
            ),
            row(
                concat!($id, "-arm-cut-near-", $kind),
                $body,
                $s.arm_cut_near,
                $asks,
                $opts,
                Expect::Same {
                    of: concat!($id, "-", $kind),
                },
            ),
            row(
                concat!($id, "-arm-cut-far-", $kind),
                $body,
                $s.arm_cut_far,
                $asks,
                $opts,
                Expect::Same {
                    of: concat!($id, "-", $kind),
                },
            ),
        ]
    };
}

/// The box's top front edge.
const END_PICK: &[[f64; 3]] = &[[20.0, 0.0, 20.0]];
/// The box's top edges along x and y from (0, 0, 20).
const TURN_PICKS: &[[f64; 3]] = &[[20.0, 0.0, 20.0], [0.0, 15.0, 20.0]];
/// The three edges at the box corner (0, 0, 20).
const BALL_PICKS: &[[f64; 3]] = &[[20.0, 0.0, 20.0], [0.0, 15.0, 20.0], [0.0, 0.0, 10.0]];
/// The line's top edge and the middle of the arc's.
const JOIN_PICKS: &[[f64; 3]] = &[
    [5.0, 0.0, 4.0],
    [13.535_533_905_932_738, 1.464_466_094_067_262_7, 4.0],
];

const END_ROUND: [CaseN; 6] = corner_rows!(
    "end-box-edge",
    "round",
    box_body,
    &[(END_PICK, Kind::Round, 4.0)],
    default_opts,
    Expect::Volume {
        mm3: end_box_round,
        faces: 7
    },
    BOX_SPLITS
);

const END_CHAMFER: [CaseN; 6] = corner_rows!(
    "end-box-edge",
    "chamfer",
    box_body,
    &[(END_PICK, Kind::Chamfer, 4.0)],
    default_opts,
    Expect::Volume {
        mm3: end_box_chamfer,
        faces: 7
    },
    BOX_SPLITS
);

/// End on a slanted face: the wedge prisms' front top edge.
const END_WEDGE: [CaseN; 2] = [
    row(
        "end-wedge-60",
        wedge60,
        &[],
        &[(&[[10.0, 0.0, 10.0]], Kind::Round, 2.0)],
        default_opts,
        Expect::Volume {
            mm3: end_wedge_60,
            faces: 7,
        },
    ),
    row(
        "end-wedge-30",
        wedge30,
        &[],
        &[(&[[10.0, 0.0, 10.0]], Kind::Round, 2.0)],
        default_opts,
        Expect::Volume {
            mm3: end_wedge_30,
            faces: 7,
        },
    ),
];

const JOIN_ROUND: [CaseN; 6] = corner_rows!(
    "join-line-and-arc",
    "round",
    line_and_arc,
    &[(JOIN_PICKS, Kind::Round, 1.0)],
    default_opts,
    Expect::Volume {
        mm3: join_round,
        faces: 8
    },
    JOIN_SPLITS
);

const JOIN_CHAMFER: [CaseN; 6] = corner_rows!(
    "join-line-and-arc",
    "chamfer",
    line_and_arc,
    &[(JOIN_PICKS, Kind::Chamfer, 1.0)],
    default_opts,
    Expect::Volume {
        mm3: join_chamfer,
        faces: 8
    },
    JOIN_SPLITS
);

/// Join, closed: the stadium's whole top rim from one pick.
const JOIN_STADIUM: [CaseN; 2] = [
    row(
        "join-stadium-rim-round",
        stadium,
        &[],
        &[(&[[5.0, 0.0, 6.0]], Kind::Round, 1.5)],
        default_opts,
        Expect::Volume {
            mm3: stadium_round,
            faces: 10,
        },
    ),
    row(
        "join-stadium-rim-chamfer",
        stadium,
        &[],
        &[(&[[5.0, 0.0, 6.0]], Kind::Chamfer, 1.5)],
        default_opts,
        Expect::Volume {
            mm3: stadium_chamfer,
            faces: 10,
        },
    ),
];

const TURN_ROUND: [CaseN; 6] = corner_rows!(
    "turn-square-mitre",
    "round",
    box_body,
    &[(TURN_PICKS, Kind::Round, 4.0)],
    mitre,
    Expect::Volume {
        mm3: turn_round,
        faces: 8
    },
    BOX_SPLITS
);

const TURN_CHAMFER: [CaseN; 6] = corner_rows!(
    "turn-square-mitre",
    "chamfer",
    box_body,
    &[(TURN_PICKS, Kind::Chamfer, 4.0)],
    mitre,
    Expect::Volume {
        mm3: turn_chamfer,
        faces: 8
    },
    BOX_SPLITS
);

/// Turn with the default options, and the 120° mitre on the hexagon.
const TURN_OTHER: [CaseN; 2] = [
    row(
        "turn-square-auto",
        box_body,
        &[],
        &[(TURN_PICKS, Kind::Round, 4.0)],
        default_opts,
        Expect::Bounds {
            lo: turn_auto_lo,
            hi: turn_auto_hi,
        },
    ),
    row(
        "turn-hex-mitre",
        hexagon,
        &[],
        &[(&[[7.5, H5 / 2.0, 8.0], [0.0, H5, 8.0]], Kind::Round, 2.0)],
        mitre,
        Expect::Volume {
            mm3: turn_hex_round,
            faces: 10,
        },
    ),
];

const BALL_ROUND: [CaseN; 6] = corner_rows!(
    "ball-box-corner",
    "round",
    corner3_body,
    &[(BALL_PICKS, Kind::Round, 4.0)],
    default_opts,
    Expect::Volume {
        mm3: ball_round,
        faces: 10
    },
    BOX_SPLITS
);

const BALL_CHAMFER: [CaseN; 6] = corner_rows!(
    "ball-box-corner",
    "chamfer",
    corner3_body,
    &[(BALL_PICKS, Kind::Chamfer, 4.0)],
    mitre_corner,
    Expect::Volume {
        mm3: ball_chamfer,
        faces: 9
    },
    BOX_SPLITS
);

/// The middles of the twelve edges of the `60 × 40 × 25` block.
const EVERY_EDGE: &[[f64; 3]] = &[
    [30.0, 0.0, 0.0],
    [30.0, 40.0, 0.0],
    [30.0, 0.0, 25.0],
    [30.0, 40.0, 25.0],
    [0.0, 20.0, 0.0],
    [60.0, 20.0, 0.0],
    [0.0, 20.0, 25.0],
    [60.0, 20.0, 25.0],
    [0.0, 0.0, 12.5],
    [60.0, 0.0, 12.5],
    [0.0, 40.0, 12.5],
    [60.0, 40.0, 12.5],
];

/// Ball on every corner of a block, and on a corner that is not square.
const BALL_OTHER: [CaseN; 2] = [
    row(
        "ball-every-edge",
        big_block,
        &[],
        &[(EVERY_EDGE, Kind::Round, 6.0)],
        default_opts,
        Expect::Volume {
            mm3: every_edge_round,
            faces: 26,
        },
    ),
    row(
        "ball-prism-corner",
        rhombus,
        &[],
        &[(
            &[[5.0, 0.0, 10.0], [12.5, H5 / 2.0, 10.0], [10.0, 0.0, 5.0]],
            Kind::Round,
            BALL_R,
        )],
        default_opts,
        Expect::Bounds {
            lo: ball_prism_lo,
            hi: ball_prism_hi,
        },
    ),
];

/// The group labels, one test each.
const END: &str = "end";
const END_WEDGE_TEST: &str = "end-wedge";
const JOIN: &str = "join";
const TURN: &str = "turn";
const BALL: &str = "ball";
const TESTS: [&str; 5] = [END, END_WEDGE_TEST, JOIN, TURN, BALL];

/// Every row of the family's table, by the test that runs it.
const GROUPS: [(&str, &[CaseN]); 12] = [
    (END, &END_ROUND),
    (END, &END_CHAMFER),
    (END_WEDGE_TEST, &END_WEDGE),
    (JOIN, &JOIN_ROUND),
    (JOIN, &JOIN_CHAMFER),
    (JOIN, &JOIN_STADIUM),
    (TURN, &TURN_ROUND),
    (TURN, &TURN_CHAMFER),
    (TURN, &TURN_OTHER),
    (BALL, &BALL_ROUND),
    (BALL, &BALL_CHAMFER),
    (BALL, &BALL_OTHER),
];

/// The rows of the family that are tables (not the capped Ends): what the report (SX-27)
/// and the sized-refusal sweep (SX-05) read; this file's guard uses it today.
pub(crate) fn cases() -> Vec<CaseN> {
    GROUPS.iter().flat_map(|g| g.1.iter().copied()).collect()
}

/// A capped End: the one edge through `pick` asked alone (not its smooth run), round `r`.
struct Capped {
    id: &'static str,
    body: fn() -> Result<Brep, String>,
    alters: &'static [Alter],
    pick: [f64; 3],
    r: f64,
    /// The volume.
    mm3: fn() -> f64,
    /// The healed face count, where it is a property of the blend (not of how the body was
    /// built).
    faces: Option<usize>,
    /// Where the one plane cap square to x lies.
    cap_x: f64,
    /// An earlier row of the same point set, whose body this one's must equal in volume.
    same_as: Option<&'static str>,
}

/// The front top edge's piece before x = 6.
const PART: [f64; 3] = [3.0, 0.0, 10.0];

/// The capped Ends. The split-front cube's front is two coplanar faces by construction, and
/// whether a heal joins them is not a property of the blend, so those rows give no face
/// count; the cube with only its edge cut has the cube's six faces, the round and the cap.
const CAPPED: [Capped; 5] = [
    Capped {
        id: "end-part-of-edge-0.5",
        body: split_front_cube,
        alters: &[],
        pick: PART,
        r: 0.5,
        mm3: capped_05,
        faces: None,
        cap_x: 6.0,
        same_as: None,
    },
    Capped {
        id: "end-part-of-edge-2",
        body: split_front_cube,
        alters: &[],
        pick: PART,
        r: 2.0,
        mm3: capped_2,
        faces: None,
        cap_x: 6.0,
        same_as: None,
    },
    Capped {
        id: "end-part-of-edge-3",
        body: split_front_cube,
        alters: &[],
        pick: PART,
        r: 3.0,
        mm3: capped_3,
        faces: None,
        cap_x: 6.0,
        same_as: None,
    },
    Capped {
        id: "end-part-of-cut-edge",
        body: cube10,
        alters: &[Alter::Edge {
            edge_at: [5.0, 0.0, 10.0],
            at: [6.0, 0.0, 10.0],
        }],
        pick: PART,
        r: 2.0,
        mm3: capped_2,
        faces: Some(8),
        cap_x: 6.0,
        same_as: Some("end-part-of-edge-2"),
    },
    Capped {
        id: "end-line-into-arc",
        body: line_and_arc,
        alters: &[],
        pick: [5.0, 0.0, 4.0],
        r: 1.0,
        mm3: end_line_into_arc,
        faces: Some(8),
        cap_x: 10.0,
        same_as: None,
    },
];

/// Cases scx does not meet at the commit in the module doc.
const KNOWN: &[Known] = &[
    Known {
        case: "end-line-into-arc",
        cause: "wrong: volume 276.10897106495395, truth 276.3937979737193: volume off by -1.031e-3 relative",
        row: "C/end-line-into-arc",
    },
    Known {
        case: "end-box-edge-through-vertex-chamfer",
        cause: "differs from unsplit: unsupported blend_end_faces (BL14h): the chamfer ends on two end faces at the vertex (the end face and the split line's piece of the top); the reference builds",
        row: "C/end-box-edge",
    },
    Known {
        case: "end-box-edge-arm-cut-*-chamfer",
        cause: "differs from unsplit: 8 faces once healed against 7, the volume the same: the chamfer is made in two pieces, one per piece of the cut edge, that the heal does not merge",
        row: "C/end-box-edge",
    },
    Known {
        case: "join-line-and-arc-strip-in-round",
        cause: "defect: Defect blend_trim (-): the edge at the vertex cannot be trimmed back to a rail's end",
        row: "C/join-line-and-arc",
    },
    Known {
        case: "join-line-and-arc-strip-in-chamfer",
        cause: "differs from unsplit: unsupported blend_unrolled (BL16): the strip's split line lies in the band, and scx takes the face the blend is off as running on smoothly across it; the reference builds",
        row: "C/join-line-and-arc",
    },
    Known {
        case: "join-line-and-arc-strip-far-chamfer",
        cause: "differs from unsplit: 10 faces once healed against 8, the volume the same: the strip crosses the arc's band, and the blend faces there come in pieces the heal does not merge",
        row: "C/join-line-and-arc",
    },
    Known {
        case: "join-line-and-arc-through-vertex-*",
        cause: "differs from unsplit: unsupported blend_unrolled (BL16): the split line from the join runs through the band, and scx takes the face the blend is off as running on smoothly across it; the reference builds",
        row: "C/join-line-and-arc",
    },
    Known {
        case: "join-line-and-arc-arm-cut-*-chamfer",
        cause: "differs from unsplit: 9 faces once healed against 8, the volume the same: the chamfer is made in two pieces along the cut line edge that the heal does not merge",
        row: "C/join-line-and-arc",
    },
    Known {
        case: "turn-square-mitre-strip-in-round",
        cause: "defect: Defect blend_trim (-): the edge at the vertex cannot be trimmed back to a rail's end",
        row: "C/turn-square-mitre",
    },
    Known {
        case: "turn-square-mitre-strip-in-chamfer",
        cause: "differs from unsplit: unsupported blend_unrolled (BL16): the strip's split line lies in the band, and scx takes the face the blend is off as running on smoothly across it; the reference builds",
        row: "C/turn-square-mitre",
    },
    Known {
        case: "turn-square-mitre-strip-far-chamfer",
        cause: "differs from unsplit: 9 faces once healed against 8, the volume the same: the strip ends on the other picked edge, and its blend face comes in two pieces the heal does not merge",
        row: "C/turn-square-mitre",
    },
    Known {
        case: "turn-square-mitre-through-vertex-round",
        cause: "defect: blend_trim: the edge at the vertex cannot be trimmed back to a rail's end (a split line from the turn's vertex)",
        row: "C/turn-square-mitre",
    },
    Known {
        case: "turn-square-mitre-through-vertex-chamfer",
        cause: "differs from unsplit: unsupported blend_corner (BL9): with a split line at the vertex the turn of two chamfers is not built; the reference builds",
        row: "C/turn-square-mitre",
    },
    Known {
        case: "turn-square-mitre-arm-cut-near-*",
        cause: "defect: blend_corner_solve: the corner does not close, a rail of the edge does not cross the corner (the picked edge cut 2 from the vertex, inside the size 4)",
        row: "C/turn-square-mitre",
    },
    Known {
        case: "turn-square-mitre-arm-cut-far-chamfer",
        cause: "differs from unsplit: 9 faces once healed against 8, the volume the same: the chamfer is made in two pieces along the cut edge that the heal does not merge",
        row: "C/turn-square-mitre",
    },
    Known {
        case: "ball-box-corner-strip-in-*",
        cause: "differs from unsplit: unsupported blend_unrolled (BL16): the strip's split line lies in the band, and scx takes the face the blend is off as running on smoothly across it; the reference builds",
        row: "C/ball-box-corner",
    },
    Known {
        case: "ball-box-corner-strip-far-chamfer",
        cause: "differs from unsplit: one face more once healed than the reference (11 against 10 round, 10 against 9 chamfer), the volume the same: the strip ends on the y edge, whose blend face comes in two pieces the heal does not merge",
        row: "C/ball-box-corner",
    },
    Known {
        case: "ball-box-corner-through-vertex-chamfer",
        cause: "differs from unsplit: unsupported blend_corner (BL9): the meeting of three chamfers with a split line at the vertex is not built; the reference builds",
        row: "C/ball-box-corner",
    },
    Known {
        case: "ball-box-corner-arm-cut-near-chamfer",
        cause: "differs from unsplit: Refused blend_too_large (-), fits 1.9900000000000004: the size asked along the edge is too large; it builds up to 1.9900000000000004 mm (rows BL42, BL43); the reference builds",
        row: "C/ball-box-corner",
    },
    Known {
        case: "ball-box-corner-arm-cut-near-round",
        cause: "differs from unsplit: Refused blend_too_large (-), fits 1.99: the size asked along the edge is too large; it builds up to 1.99 mm (rows BL42, BL43); the reference builds",
        row: "C/ball-box-corner",
    },
    Known {
        case: "ball-box-corner-arm-cut-far-chamfer",
        cause: "differs from unsplit: 10 faces once healed against 9, the volume the same: the chamfer is made in two pieces along the cut edge that the heal does not merge",
        row: "C/ball-box-corner",
    },
];

// ---- the tests ----------------------------------------------------------------------------

/// The rows of the groups labelled `group`, run into one tally, reported.
fn run_groups(group: &str, name: &str) -> Tally {
    assert!(TESTS.contains(&group), "{group} is not a test's label");
    let mut tally = Tally::new(KNOWN);
    let rows: Vec<CaseN> = GROUPS
        .iter()
        .filter(|g| g.0 == group)
        .flat_map(|g| g.1.iter().copied())
        .collect();
    assert!(!rows.is_empty(), "no row is labelled {group}");
    table_n(&rows, |_| true, &mut tally);
    let report = tally.report(name);
    println!("{report}");
    assert!(tally.clean(), "{report}");
    tally
}

#[test]
fn a_round_ends_on_a_square_end_face_however_its_supports_are_split() {
    run_groups(END, "corner rounds, end on the box");
}

#[test]
fn a_round_ends_on_a_slanted_face_short_by_its_section_s_moment() {
    run_groups(END_WEDGE_TEST, "corner rounds, end on a slanted face");
}

#[test]
fn a_round_runs_on_from_a_line_into_an_arc_however_the_faces_are_split() {
    run_groups(JOIN, "corner rounds, join");
}

#[test]
fn two_rounds_turn_on_a_mitre_however_the_faces_are_split() {
    run_groups(TURN, "corner rounds, turn");
}

#[test]
fn three_equal_rounds_meet_on_a_ball_however_the_faces_are_split() {
    run_groups(BALL, "corner rounds, ball");
}

/// The plane faces of `b` square to x at `x`: the caps there.
fn caps_at(b: &Brep, x: f64) -> usize {
    b.faces()
        .filter(|f| match f.surface() {
            Surface::Plane(pl) => {
                let fr = pl.frame();
                Vec3::from(fr.z()).cross(Vec3::new(1.0, 0.0, 0.0)).length() < 1e-12
                    && (fr.origin().x - x).abs() < 1e-9
            }
            _ => false,
        })
        .count()
}

/// The verdict of a capped End's built body: its volume (and face count, where the row
/// gives one) against the truth, a body the heal refuses a defect, and exactly one plane cap
/// square to x at `cap_x`.
fn capped_verdict(c: &Capped, out: &Outcome) -> Verdict {
    let expect = match c.faces {
        Some(faces) => Expect::Volume { mm3: c.mm3, faces },
        None => Expect::Bounds {
            lo: c.mm3,
            hi: c.mm3,
        },
    };
    let v = against_truth(out, &expect);
    let Outcome::Built {
        body, healed_faces, ..
    } = out
    else {
        return v;
    };
    if !v.class.passes() {
        return v;
    }
    if healed_faces.is_none() {
        return Verdict::new(Class::Defect, "built, but the heal refuses the body");
    }
    let n = caps_at(body, c.cap_x);
    if n == 1 {
        v
    } else {
        Verdict::new(
            Class::Wrong,
            format!(
                "{n} plane caps square to x at x = {}, not one: volume off by 0",
                c.cap_x
            ),
        )
    }
}

/// Runs the capped Ends into one tally, each judged with the suite's judges (I1, I2 with the
/// cap, I6, I7, and I3 in volume against `same_as`).
fn run_capped() -> Tally {
    let mut tally = Tally::new(KNOWN);
    let mut done: Vec<(&str, Outcome)> = Vec::new();
    for c in &CAPPED {
        let prepared = (c.body)().and_then(|b| apply(&b, c.alters)).and_then(|b| {
            let a = ask_of(&b, vec![try_edge_at(&b, c.pick)?], Kind::Round, c.r)?;
            Ok((b, vec![a]))
        });
        let (b, a) = match prepared {
            Ok(x) => x,
            Err(e) => {
                tally.judge(c.id, Verdict::new(Class::NotJudged, e));
                continue;
            }
        };
        let opts = default_opts();
        let out = run(&b, &a, &opts);
        if let Outcome::Built { sound, .. } = &out {
            tally.count(Invariant::Contract, sound.is_ok());
        }
        let mut v = capped_verdict(c, &out);
        if out.body().is_some() {
            tally.count(Invariant::Truth, v.class.passes());
        }
        if let Some(of) = c.same_as
            && !CAPPED.iter().any(|r| r.id == of)
        {
            tally
                .faults
                .push(format!("{}: no capped row {of} to compare with", c.id));
        }
        let reference = c
            .same_as
            .and_then(|of| done.iter().find(|d| d.0 == of))
            .map(|d| &d.1);
        match (reference, &out) {
            (Some(Outcome::Built { volume: r, .. }), Outcome::Built { volume: x, .. }) => {
                // each may lie 1e-9 off the same truth
                let held = (r - x).abs() <= 2e-9 * r.abs();
                tally.count(Invariant::SplitSame, held);
                if !held && v.class.passes() {
                    v = Verdict::new(
                        Class::Differs,
                        format!("volume {x}, the same point set's {r}"),
                    );
                }
            }
            (
                Some(Outcome::Built { .. }),
                Outcome::Refused {
                    kind: ErrorKind::Refused | ErrorKind::Unsupported,
                    ..
                },
            ) => {
                tally.count(Invariant::SplitSame, false);
                v = Verdict::new(
                    Class::Differs,
                    format!("{}; the same point set builds", out.line()),
                );
            }
            _ => {}
        }
        let d = twice(&b, &a, &opts);
        tally.count(Invariant::Determinism, d.is_ok());
        let o = any_order(&b, &a, &opts);
        if !matches!(o, relations::Outcome::NotJudged(_)) {
            tally.count(Invariant::Order, !o.is_broken());
        }
        for e in [d.err(), o.is_broken().then(|| o.to_string())]
            .into_iter()
            .flatten()
        {
            if v.class.passes() {
                v = Verdict::new(Class::Defect, e);
            } else {
                let _ = write!(v.why, "; {e}");
            }
        }
        tally.judge(c.id, v);
        done.push((c.id, out));
    }
    tally
}

/// The table's rows judged into one tally, as the five group tests judge them, and the
/// capped Ends: what the suite's report (`suite_report`) reads.
pub(crate) fn tallies() -> Vec<(&'static str, Tally)> {
    let mut tally = Tally::new(KNOWN);
    table_n(&cases(), |_| true, &mut tally);
    vec![
        ("corner rounds", tally),
        ("corner rounds, capped ends", run_capped()),
    ]
}

#[test]
fn a_round_on_part_of_an_edge_ends_on_a_cap_however_the_edge_was_cut() {
    let tally = run_capped();
    let report = tally.report("corner rounds, capped ends");
    println!("{report}");
    assert!(tally.clean(), "{report}");
}

#[test]
fn the_corner_closed_forms_agree_with_a_second_derivation() {
    let close = |a: f64, b: f64| assert!((a - b).abs() <= 1e-12 * b.abs().max(1.0), "{a} != {b}");
    for r in [0.5, 1.0, 4.0] {
        // the moment two ways: the centroid times the area
        close(spandrel_moment(r), spandrel_centroid(r) * spandrel(r));
        // a right-angled wedge's section is the spandrel
        close(wedge_spandrel(r, FRAC_PI_2), spandrel(r));
        // the mitre's overlap is the two rounds' moments at the bisector (corner.rs's form)
        close(mitre_turn(r), 2.0 * spandrel_moment(r));
    }
    // the moment by quadrature: at y into one face the spandrel is r − √(r² − (r − y)²) deep;
    // with y = r (1 − cos t) the integrand is smooth
    let r = 2.0;
    let depth_moment = |f: &dyn Fn(f64) -> f64| {
        integral(
            |t| {
                let (y, dy) = (r * (1.0 - fmath::cos(t)), r * fmath::sin(t));
                f(y) * (r - r * fmath::sin(t)) * dy
            },
            0.0,
            FRAC_PI_2,
        )
    };
    close(depth_moment(&|y| y), spandrel_moment(r));
    // a 120° wedge's section: the kite by the shoelace of its corners (the edge, the two
    // tangent points r cot 60° along the faces at 0° and 120°, the centre r / sin 60° along the bisector),
    // less the sector of 60° swept at the centre, by quadrature of r²/2
    let (e, c) = (r / SQRT3, 2.0 * r / SQRT3);
    let kite = [
        [0.0, 0.0],
        [e, 0.0],
        [c * 0.5, c * SQRT3 / 2.0],
        [-e * 0.5, e * SQRT3 / 2.0],
    ];
    let shoelace: f64 = (0..4)
        .map(|i| {
            let (a, b) = (kite[i], kite[(i + 1) % 4]);
            a[0] * b[1] - b[0] * a[1]
        })
        .sum::<f64>()
        / 2.0;
    let sector = integral(|_| r * r / 2.0, 0.0, PI / 3.0);
    close(wedge_spandrel(r, 2.0 * PI / 3.0), shoelace.abs() - sector);
    // the hexagon's turn by the round's length at each depth, from the lines themselves: at
    // y into the top face the round along (10,0)→(5,5√3) runs from the next side's line
    // (through (5,−5√3) and (10,0)) to the bisector (through (5,5√3) and the centre)
    let p0 = [10.0, 0.0];
    let p1 = [5.0, H5];
    let along = [(p1[0] - p0[0]) / 10.0, (p1[1] - p0[1]) / 10.0];
    let inward = [-along[1], along[0]];
    let meet = |q: [f64; 2], d: [f64; 2], a: [f64; 2], b: [f64; 2]| {
        // the parameter s of q + s d on the line through a and b
        let n = [-(b[1] - a[1]), b[0] - a[0]];
        ((a[0] - q[0]) * n[0] + (a[1] - q[1]) * n[1]) / (d[0] * n[0] + d[1] * n[1])
    };
    let length = |y: f64| {
        let q = [p0[0] + y * inward[0], p0[1] + y * inward[1]];
        meet(q, along, p1, [0.0, 0.0]) - meet(q, along, [5.0, -H5], p0)
    };
    close(hexagon_v0() - 2.0 * depth_moment(&length), turn_hex_round());
    // the turn's chamfer by the convex clip against the prisms and their overlap: the two
    // prisms d²/2 · 70 less the mitred overlap, the pyramid d³/3
    close(
        turn_chamfer(),
        24000.0 - straight_chamfer(4.0, 4.0, 70.0) + 64.0 / 3.0,
    );
    // the bounds of the bounded rows are ordered, and the rhombus's take less than its block
    assert!(turn_auto_lo() < turn_auto_hi());
    assert!(ball_prism_lo() < ball_prism_hi() && ball_prism_hi() < rhombus_v0());
}

#[test]
fn every_row_is_in_a_test_and_every_known_entry_covers_a_case() {
    let ids: Vec<&str> = cases()
        .iter()
        .map(|c| c.id)
        .chain(CAPPED.iter().map(|c| c.id))
        .collect();
    let mut seen = std::collections::BTreeSet::new();
    for id in &ids {
        assert!(seen.insert(*id), "{id} is in the table twice");
    }
    for g in &GROUPS {
        assert!(TESTS.contains(&g.0), "group {} is in no test", g.0);
    }
    // every known entry covers a case that ran: the union of what each test's tally used
    let mut used = std::collections::BTreeSet::new();
    for t in TESTS.iter().map(|g| run_groups(g, g)).chain([run_capped()]) {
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
