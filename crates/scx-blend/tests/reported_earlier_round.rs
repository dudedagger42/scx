// Written for solidcorex. Apache-2.0.
//! Family I, group F2 (plan 3.9): a round that meets an earlier round. Each row is a stand-in,
//! the smallest synthetic body that shows the geometry a public SolidCraft issue's text
//! describes: a round whose band runs onto an earlier round beside it (the ball rolls over
//! onto the earlier round's cylinder), a tangent chain that runs over an earlier round's end
//! arc or rim, a round that ends in an earlier round on a ball, a concave fillet that rolls
//! onto an earlier convex round as an S-curve, a floor fillet larger than the pocket corners
//! rounded before it, and two rounds that meet a few degrees off tangent at a concave crease.
//! The earlier round is made by `blend` on the body before the row's own ask, as the
//! reports made it (one row builds it in the sketch instead, as the same solid).
//!
//! Recipes: synthetic stand-ins from the public text of the issues each row names (read with
//! `gh issue view`); no reporter file, name, part or attachment coordinate is in any of them.
//! Truths are closed forms derived here, from `suite::truth`, or closed-form bounds; never a
//! kernel's output. `PART_1` is piece SX-13 (#5067 #10846 #12979 #13757 #14073 #15487
//! #16936 #17221 #17991 #18653). `PART_2` is piece SX-14 (#19788 #19949 #20175 #20176
//! #20516 #24200 core#3321 core#3328 core#3433 core#3435): a round whose ends land on
//! earlier rounds of its own radius, a stem's foot past corners rounded before (one of them a
//! concave sliver, under and over its radius), a shaft's top loop at a flat, two rounds' rails
//! that miss, touch or overlap by less and more than scx's resolution, rounds over earlier
//! law rounds, an edge running into a mitred pair of rounds, a box joined flush on a loft,
//! and a drafted corner after a far corner's round (and with the part moved, within the same bounds).
//! Where no closed form fits a row, its bounds are closed forms with their reasons.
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

use scx_blend::{BlendOptions, TurnChoice};
use scx_boolean::BooleanOp;
use scx_brep::Brep;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{self, Region, Segment, Span};
use scx_testkit::relations::Known;

use crate::suite::bodies::{block_at, combine, prism_in};
use crate::suite::judge::{CaseN, Expect, Tally, table_n};
use crate::suite::run::{Kind, asks, doc, run, vol};
use crate::suite::truth::{
    ball_corner, integral, mitre_turn, ring_chamfer, ring_round, spandrel, spandrel_centroid,
    spandrel_moment, straight_chamfer, straight_round, wedge_spandrel,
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

// ---- plane regions ------------------------------------------------------------------------

/// A piece of a plane region's boundary, from the end of the piece before it.
#[derive(Clone, Copy)]
enum Piece {
    /// A straight line to this point.
    To([f64; 2]),
    /// An arc counter-clockwise about `centre` to `to`.
    Arc { centre: [f64; 2], to: [f64; 2] },
}

/// The area of the region whose boundary starts at `start` and runs through `pieces` back to
/// it, counter-clockwise. By Green, `½ ∮ (x dy − y dx)`: a line from `p` to `q` gives
/// `p × q`; an arc of radius `r` about `c` from the angle `a₀` to `a₁` (`x = cx + r cos a`)
/// gives `∫ (r cx cos a + r cy sin a + r²) da
/// = r cx (sin a₁ − sin a₀) − r cy (cos a₁ − cos a₀) + r² (a₁ − a₀)`.
fn region_area(start: [f64; 2], pieces: &[Piece]) -> f64 {
    let mut p = start;
    let mut twice = 0.0;
    for piece in pieces {
        match *piece {
            Piece::To(q) => {
                twice += p[0] * q[1] - q[0] * p[1];
                p = q;
            }
            Piece::Arc { centre: c, to: q } => {
                let r = fmath::hypot(p[0] - c[0], p[1] - c[1]);
                let a0 = fmath::atan2(p[1] - c[1], p[0] - c[0]);
                let mut a1 = fmath::atan2(q[1] - c[1], q[0] - c[0]);
                if a1 < a0 {
                    a1 += 2.0 * PI;
                }
                twice += r * c[0] * (fmath::sin(a1) - fmath::sin(a0))
                    - r * c[1] * (fmath::cos(a1) - fmath::cos(a0))
                    + r * r * (a1 - a0);
                p = q;
            }
        }
    }
    twice / 2.0
}

/// The polygon's area by the shoelace, its corners counter-clockwise.
fn shoelace(pts: &[[f64; 2]]) -> f64 {
    let n = pts.len();
    (0..n)
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % n]);
            a[0] * b[1] - b[0] * a[1]
        })
        .sum::<f64>()
        / 2.0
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

/// `body` with the earlier blend: `kind` at `size` on the picked edges and their smooth runs,
/// its volume checked against `want`.
fn earlier(
    body: &Brep,
    picks: &[[f64; 3]],
    kind: Kind,
    size: f64,
    want: f64,
    name: &str,
) -> Result<Brep, String> {
    let a = asks(body, picks, kind, size)?;
    let out = run(body, &a, &BlendOptions::default());
    let b = out
        .body()
        .cloned()
        .ok_or_else(|| format!("{name}: the earlier blend does not build: {}", out.line()))?;
    checked(b, want, name)
}

fn opts() -> BlendOptions {
    BlendOptions::default()
}

fn pt(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

// #5067: the plate 14 × 20 × 10, its upright edge at the origin rounded 10 before.

/// The plate's plan area once the corner at the origin is rounded 10: `14 · 20 − A(10)`.
fn plate5067_area() -> f64 {
    14.0 * 20.0 - spandrel(10.0)
}

fn plate5067_v0() -> f64 {
    10.0 * plate5067_area()
}

/// #5067's plate, the earlier round made by `blend`.
fn plate5067() -> Result<Brep, String> {
    let b = block_at([0.0; 3], [14.0, 20.0, 10.0])?;
    earlier(
        &b,
        &[[0.0, 0.0, 5.0]],
        Kind::Round,
        10.0,
        plate5067_v0(),
        "#5067's plate",
    )
}

/// #5067's plate with the corner arc drawn in its plan and extruded: the same solid.
fn plate5067_sketched() -> Result<Brep, String> {
    let segs = vec![
        Segment::line(pt(10.0, 0.0), pt(14.0, 0.0)),
        Segment::line(pt(14.0, 0.0), pt(14.0, 20.0)),
        Segment::line(pt(14.0, 20.0), pt(0.0, 20.0)),
        Segment::line(pt(0.0, 20.0), pt(0.0, 10.0)),
        Segment::arc(pt(10.0, 10.0), pt(0.0, 10.0), pt(10.0, 0.0), Sense::Forward),
    ];
    let doc = doc();
    let region = Region::new(segs, vec![], doc.resolution()).map_err(|e| format!("{e:?}"))?;
    let b = made::extrude(
        &region,
        &Frame::WORLD,
        Span::new(Length::from_mm(0.0), Length::from_mm(10.0)),
        &doc,
    )
    .map(|m| m.body)
    .map_err(|e| format!("{e:?}"))?;
    checked(b, plate5067_v0(), "#5067's sketched plate")
}

/// #10846's block 30 × 20 × 10, its front top edge rounded 2 before.
fn block10846() -> Result<Brep, String> {
    let b = block_at([0.0; 3], [30.0, 20.0, 10.0])?;
    earlier(
        &b,
        &[[15.0, 0.0, 10.0]],
        Kind::Round,
        2.0,
        6000.0 - straight_round(2.0, 30.0),
        "#10846's block",
    )
}

/// #12979's block 90 × 19 × 12, its two side top edges rounded 5 before.
fn block12979() -> Result<Brep, String> {
    let b = block_at([0.0; 3], [90.0, 19.0, 12.0])?;
    earlier(
        &b,
        &[[0.0, 9.5, 12.0], [90.0, 9.5, 12.0]],
        Kind::Round,
        5.0,
        20520.0 - straight_round(5.0, 2.0 * 19.0),
        "#12979's block",
    )
}

/// #13757's stepped wall: the wall `[0, 4] × [0, 40] × [10, 52]` on the base
/// `[0, 7] × [0, 40] × [0, 10]`, 3 proud of the wall as a ledge, joined.
fn wall13757() -> Result<Brep, String> {
    let b = combine(
        &block_at([0.0, 0.0, 10.0], [4.0, 40.0, 42.0])?,
        &block_at([0.0; 3], [7.0, 40.0, 10.0])?,
        BooleanOp::Union,
    )?;
    checked(b, wall13757_v0(), "#13757's stepped wall")
}

fn wall13757_v0() -> f64 {
    4.0 * 40.0 * 42.0 + 7.0 * 40.0 * 10.0
}

/// #14073's plate 100 × 70 × 10: its four upright edges rounded 5, then its bottom loop
/// chamfered 3, as the report made it.
fn plate14073() -> Result<Brep, String> {
    let b = block_at([0.0; 3], [100.0, 70.0, 10.0])?;
    let rounded = earlier(
        &b,
        &[
            [0.0, 0.0, 5.0],
            [100.0, 0.0, 5.0],
            [100.0, 70.0, 5.0],
            [0.0, 70.0, 5.0],
        ],
        Kind::Round,
        5.0,
        70000.0 - 4.0 * straight_round(5.0, 10.0),
        "#14073's rounded plate",
    )?;
    earlier(
        &rounded,
        &[[50.0, 0.0, 0.0]],
        Kind::Chamfer,
        3.0,
        plate14073_v0(),
        "#14073's chamfered plate",
    )
}

/// The rounded plate less the chamfer 3 round its bottom loop: 300 of straight edges, each
/// `3²/2` in section, and four quarter rims of radius 5 (`truth::ring_chamfer`).
fn plate14073_v0() -> f64 {
    70000.0
        - 4.0 * straight_round(5.0, 10.0)
        - straight_chamfer(3.0, 3.0, 300.0)
        - 4.0 * ring_chamfer(5.0, 3.0, true, FRAC_PI_2)
}

/// #15487's plate 50 × 50 × 10 with the pocket `[5, 45]² × [2, 10]` cut, its four upright
/// corners rounded 2 before.
fn plate15487() -> Result<Brep, String> {
    let b = combine(
        &block_at([0.0; 3], [50.0, 50.0, 10.0])?,
        &block_at([5.0, 5.0, 2.0], [40.0, 40.0, 9.0])?,
        BooleanOp::Subtract,
    )?;
    let b = checked(b, 25000.0 - 40.0 * 40.0 * 8.0, "#15487's pocketed plate")?;
    earlier(
        &b,
        &[
            [5.0, 5.0, 6.0],
            [45.0, 5.0, 6.0],
            [45.0, 45.0, 6.0],
            [5.0, 45.0, 6.0],
        ],
        Kind::Round,
        2.0,
        plate15487_v0(),
        "#15487's plate",
    )
}

/// The pocket's corners are concave: each round adds `A(2)` along its 8 high corner.
fn plate15487_v0() -> f64 {
    25000.0 - 40.0 * 40.0 * 8.0 + 4.0 * straight_round(2.0, 8.0)
}

/// #16936's groove: its near wall runs from `y = 12` at `x = 0` to `y = 5.5` at `x = 40`,
/// its far wall 4 beyond in `y`, 3 deep, open at both ends.
const GROOVE_Y0: f64 = 12.0;
const GROOVE_SLOPE: f64 = 6.5 / 40.0;

/// #16936's block 40 × 30 × 10, its front top edge rounded 5 before, and a slanted groove
/// cut into its top whose near edge closes on that round to 0.5 at the far end.
fn block16936() -> Result<Brep, String> {
    let b = block_at([0.0; 3], [40.0, 30.0, 10.0])?;
    let b = earlier(
        &b,
        &[[20.0, 0.0, 10.0]],
        Kind::Round,
        5.0,
        12000.0 - straight_round(5.0, 40.0),
        "#16936's rounded block",
    )?;
    let near = |x: f64| GROOVE_Y0 - GROOVE_SLOPE * x;
    let f = Frame::new(
        Point3::new(0.0, 0.0, 7.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .ok_or("frame")?;
    let groove = prism_in(
        &f,
        &[
            [-1.0, near(-1.0)],
            [41.0, near(41.0)],
            [41.0, near(41.0) + 4.0],
            [-1.0, near(-1.0) + 4.0],
        ],
        4.0,
    )?;
    let b = combine(&b, &groove, BooleanOp::Subtract)?;
    checked(b, block16936_v0(), "#16936's grooved block")
}

/// The block less its round and the groove: the groove is 4 wide in `y` at every `x` and 3
/// deep, so `4 · 3 · 40`.
fn block16936_v0() -> f64 {
    12000.0 - straight_round(5.0, 40.0) - 4.0 * 3.0 * 40.0
}

/// The groove's near top edge's length.
fn groove_edge() -> f64 {
    fmath::hypot(40.0, 6.5)
}

/// #17221's block 40 × 30 × 10, its front right upright edge rounded 3 before.
fn block17221() -> Result<Brep, String> {
    let b = block_at([0.0; 3], [40.0, 30.0, 10.0])?;
    earlier(
        &b,
        &[[40.0, 0.0, 5.0]],
        Kind::Round,
        3.0,
        block17221_v0(),
        "#17221's block",
    )
}

fn block17221_v0() -> f64 {
    12000.0 - straight_round(3.0, 10.0)
}

/// #17991's head and neck: the head `[0, 40] × [0, 40] × [0, 30]` and the neck
/// `[10, 30] × [−30, 0] × [10, 30]` on its front face, tops flush, joined; then the head's
/// bottom front edge rounded 8, so 2 of the head's front face is left below the neck.
fn head17991() -> Result<Brep, String> {
    let b = combine(
        &block_at([0.0; 3], [40.0, 40.0, 30.0])?,
        &block_at([10.0, -30.0, 10.0], [20.0, 30.0, 20.0])?,
        BooleanOp::Union,
    )?;
    let b = checked(b, 48000.0 + 12000.0, "#17991's head and neck")?;
    earlier(
        &b,
        &[[5.0, 0.0, 0.0]],
        Kind::Round,
        8.0,
        head17991_v0(),
        "#17991's head",
    )
}

fn head17991_v0() -> f64 {
    60000.0 - straight_round(8.0, 40.0)
}

/// #18653's turn: the edge from (−30, 0) to the crease at the origin, then on 30 at 7° to
/// the right of straight on, so the plan's corner there is 187° inside.
const TURN: f64 = 7.0 * PI / 180.0;

/// The plan of #18653's prism, counter-clockwise: the two edges, each with a square end
/// face, and the back.
fn crease_plan() -> [[f64; 2]; 5] {
    let (c, s) = (fmath::cos(TURN), fmath::sin(TURN));
    let b = [30.0 * c, -30.0 * s];
    [
        [-30.0, 0.0],
        [0.0, 0.0],
        b,
        [b[0] + 30.0 * s, b[1] + 30.0 * c],
        [-30.0, 30.0],
    ]
}

/// #18653's prism, 10 high.
fn crease18653() -> Result<Brep, String> {
    let b = prism_in(&Frame::WORLD, &crease_plan(), 10.0)?;
    checked(b, crease18653_v0(), "#18653's prism")
}

fn crease18653_v0() -> f64 {
    10.0 * shoelace(&crease_plan())
}

// ---- truths -------------------------------------------------------------------------------

/// #5067: the earlier round's circle (centre (10, 10), radius 10) and the rolling ball of
/// radius 6 on the plate's right face `x = 14`: the ball's centre is `(8, y)` with
/// `|(8, y) − (10, 10)| = 10 − 6` (the ball inside the earlier round's circle, touching it),
/// so `y = 10 − √12`. Returns the ball's centre and the point where it touches the earlier
/// round, `(10, 10) + 10 · ((8, y) − (10, 10)) / 4`.
fn rollover5067() -> ([f64; 2], [f64; 2]) {
    let c = [8.0, 10.0 - 12f64.sqrt()];
    let p = [10.0 + 2.5 * (c[0] - 10.0), 10.0 + 2.5 * (c[1] - 10.0)];
    (c, p)
}

/// #5067's plate once the round 6 on the right front edge has rolled over onto the earlier
/// round: the plan runs from the ball's touch on the right face up, round the back, down the
/// left face, along the earlier round to where the ball touches it (240° about its centre),
/// then along the ball (from 240° to 360° about its own centre) back up to the right face.
/// The front face is gone: the ball's lowest point is `10 − √12 − 6 > 0` above it.
fn rolled5067() -> f64 {
    let (c, p) = rollover5067();
    let q = [14.0, c[1]];
    10.0 * region_area(
        q,
        &[
            Piece::To([14.0, 20.0]),
            Piece::To([0.0, 20.0]),
            Piece::To([0.0, 10.0]),
            Piece::Arc {
                centre: [10.0, 10.0],
                to: p,
            },
            Piece::Arc { centre: c, to: q },
        ],
    )
}

/// #5067's control: a round 3 fits the 4 of front face left beside the earlier round.
fn control5067() -> f64 {
    plate5067_v0() - straight_round(3.0, 10.0)
}

/// #10846: the chain over the earlier round's end arc closes the corner (30, 0, 10) on a ball:
/// three equal rounds 2 on edges 30, 20 and 10 long (`truth::ball_corner`).
fn ball10846() -> f64 {
    6000.0 - straight_round(2.0, (30.0 - 2.0) + (20.0 - 2.0) + (10.0 - 2.0)) - ball_corner(2.0)
}

/// #12979: five edges rounded 5, the front top edge (90), the two front uprights (12) and the
/// two side top edges (19), with a ball at each front corner.
fn balls12979() -> f64 {
    20520.0
        - straight_round(5.0, (90.0 - 10.0) + 2.0 * (12.0 - 5.0) + 2.0 * (19.0 - 5.0))
        - 2.0 * ball_corner(5.0)
}

/// #13757: the wall's edge (42 high) alone at 3.5.
fn wall13757_r35() -> f64 {
    wall13757_v0() - straight_round(3.5, 42.0)
}

/// #13757: the wall's edge (42) and the ledge's (10) at 2.5. The two rounds never meet: the
/// wall's ends on the plane `z = 10` at `x` 1.5 to 4, the ledge's on the ledge top at `x` 4.5
/// to 7.
fn wall13757_both_r25() -> f64 {
    wall13757_v0() - straight_round(2.5, 42.0 + 10.0)
}

/// The wall is 4 thick: its round's band on the back face reaches the wall's far edge at 4.
fn four() -> f64 {
    4.0
}

fn just_under_four() -> f64 {
    4.0 - 4e-3
}

/// The ledge stands 3 proud of the wall: past 3 its round's end on the ledge top runs into
/// the wall.
fn three() -> f64 {
    3.0
}

fn just_under_three() -> f64 {
    3.0 - 3e-3
}

/// #14073: the round 1 on the loop between the chamfer (45°) and the sides, an edge of
/// interior angle 135° whose section is `truth::wedge_spandrel(1, 3π/4)` all along: 300 of
/// straight edges and four quarter rims of radius 5, on which the section's centroid lies
/// between 4 and 5 from the corner's axis (in fact past 4.7) (its tangent points are `cot 67.5° < 1` from the
/// edge), so by Pappus each rim takes between `π/2 · 4` and `π/2 · 5` times the section.
fn loop14073_lo() -> f64 {
    plate14073_v0() - wedge_spandrel(1.0, 0.75 * PI) * (300.0 + 2.0 * PI * 5.0)
}

fn loop14073_hi() -> f64 {
    plate14073_v0() - wedge_spandrel(1.0, 0.75 * PI) * (300.0 + 2.0 * PI * 4.0)
}

/// #15487's control: the floor fillet 1.5 fits inside the corners' radius 2. It adds `A(1.5)`
/// along the four walls' straight 36 each, and at each corner a quarter ring whose section's
/// centroid lies `c(1.5)` inside the corner's radius 2 (the fillet stands on the floor inside
/// the concave corner, as a round on a convex rim): `truth::ring_round(2, 1.5, convex)`.
fn floor15487_control() -> f64 {
    plate15487_v0() + straight_round(1.5, 4.0 * 36.0) + 4.0 * ring_round(2.0, 1.5, true, FRAC_PI_2)
}

/// #15487: the floor fillet 3 is larger than the corners' radius 2. The ball touching a wall
/// and the floor rolls along each wall's straight 34 (`x` 8 to 42) with its whole section
/// before it meets the next wall, so the fillet adds at least `A(3) · 4 · 34`; it adds no
/// more than the four prisms `3 × 3 × 40` along the walls.
fn floor15487_lo() -> f64 {
    plate15487_v0() + straight_round(3.0, 4.0 * 34.0)
}

fn floor15487_hi() -> f64 {
    plate15487_v0() + 4.0 * 9.0 * 40.0
}

/// #16936's control: the groove's near edge rounded 0.4, which its 0.49 of top face beside
/// the earlier round holds all along. The edge runs between the parallel end faces, so the
/// round is its section times the edge's length, whatever the ends' slant.
fn groove16936_control() -> f64 {
    block16936_v0() - straight_round(0.4, groove_edge())
}

/// #16936: the round 1, which needs more of the top face than the earlier round leaves near
/// the far end. The two must meet; the round takes material only near the groove's wall
/// (about 1.1 from it where the ball rolls onto the earlier round) and within 1 of the top, so
/// at most a `2 × 1` prism along the edge.
fn groove16936_lo() -> f64 {
    block16936_v0() - 2.0 * groove_edge()
}

fn groove16936_hi() -> f64 {
    block16936_v0()
}

/// #17221: the chain over the earlier round's top arc: rounds 2 along the front top edge (37
/// of it is left) and the right top edge (27), and over the arc a quarter ring on the convex
/// rim of radius 3 (`truth::ring_round`).
fn chain17221() -> f64 {
    block17221_v0() - straight_round(2.0, 37.0 + 27.0) - ring_round(3.0, 2.0, true, FRAC_PI_2)
}

/// #17991, in the plane `(y, z)` across the junction: the earlier round's circle (centre
/// (8, 8), radius 8) and the fillet's ball of radius 8 under the neck's underside `z = 10`:
/// its centre is at `z = 2` and `16` from the earlier round's centre (outside it, touching),
/// so at `y = 8 − √220`. Returns the ball's centre and where it touches the earlier round.
fn sfillet17991() -> ([f64; 2], [f64; 2]) {
    let c = [8.0 - 220f64.sqrt(), 2.0];
    let p = [8.0 + 0.5 * (c[0] - 8.0), 8.0 + 0.5 * (c[1] - 8.0)];
    (c, p)
}

/// #17991: the junction fillet 8 rolls onto the earlier round as an S-curve. It fills the
/// section from where the ball touches the underside, along it to the head's front face, down
/// the 2 left of it, along the earlier round to the ball's touch (from 180° about its centre)
/// and back along the ball (from its touch to 90° about the ball's centre), across the neck's
/// 20.
fn sfillet17991_volume() -> f64 {
    let (c, p) = sfillet17991();
    let added = region_area(
        [c[0], 10.0],
        &[
            Piece::To([0.0, 10.0]),
            Piece::To([0.0, 8.0]),
            Piece::Arc {
                centre: [8.0, 8.0],
                to: p,
            },
            Piece::Arc {
                centre: c,
                to: [c[0], 10.0],
            },
        ],
    );
    head17991_v0() + 20.0 * added.abs()
}

/// #18653: two rounds `r` on the top edges meeting at the crease, 7° off tangent. The plan's
/// corner there is reflex, so the balls rolling along the two edges do not meet: each round
/// ends square at the crease, and between those ends (the 7° between the two edges' normals)
/// the ball pivots about the upright crease line, its centre `r` from it. That piece is the
/// spandrel turned 7° about a line along one of its faces: by Pappus `7° · c(r) A(r)`
/// (`truth::spandrel_moment`). So `A(r) · (30 + 30) + (7π/180) · M(r)`; a mitre would take
/// `2 tan 3.5° · M(r)`.
fn crease18653_round(r: f64) -> f64 {
    crease18653_v0() - straight_round(r, 60.0) - TURN * spandrel_moment(r)
}

fn crease18653_r2() -> f64 {
    crease18653_round(2.0)
}

fn crease18653_r05() -> f64 {
    crease18653_round(0.5)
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

const fn volume(mm3: fn() -> f64, faces: usize) -> Expect {
    Expect::Volume { mm3, faces }
}

const fn bounds(lo: fn() -> f64, hi: fn() -> f64) -> Expect {
    Expect::Bounds { lo, hi }
}

const fn refused(at_least: fn() -> f64, at_most: fn() -> f64) -> Expect {
    Expect::Refused { at_least, at_most }
}

const PLATE5067_EDGE: &[[f64; 3]] = &[[14.0, 0.0, 5.0]];
const WALL13757_EDGE: &[[f64; 3]] = &[[4.0, 40.0, 30.0]];
const BOTH13757_EDGES: &[[f64; 3]] = &[[4.0, 40.0, 30.0], [7.0, 40.0, 5.0]];
const GROOVE16936_EDGE: &[[f64; 3]] = &[[20.0, 12.0 - 20.0 * 6.5 / 40.0, 10.0]];

/// #18653's two top edges, picked at their middles (7° apart, so not one smooth run).
const CREASE18653_EDGES: &[[f64; 3]] = &[
    [-15.0, 0.0, 10.0],
    [
        15.0 * 0.992_546_151_641_322,
        -15.0 * 0.121_869_343_405_147_48,
        10.0,
    ],
];

/// SX-13: group F2, part 1.
pub(crate) const PART_1: &[Standin] = &[
    Standin {
        issue: "#5067",
        group: "F2",
        what: "a round 6 beside a neighbouring corner rounded 10 before, on a face 14 wide: the two overlap, so the new round rolls over onto the earlier one",
        case: row(
            "5067-round-overlaps-an-earlier-corner-round",
            plate5067,
            &[(PLATE5067_EDGE, Kind::Round, 6.0)],
            volume(rolled5067, 7),
        ),
    },
    Standin {
        issue: "#5067",
        group: "F2",
        what: "the same with the earlier round drawn in the plan and extruded",
        case: row(
            "5067-round-overlaps-a-sketched-corner-arc",
            plate5067_sketched,
            &[(PLATE5067_EDGE, Kind::Round, 6.0)],
            volume(rolled5067, 7),
        ),
    },
    Standin {
        issue: "#5067",
        group: "F2",
        what: "control: a round 3 that fits beside the earlier round",
        case: row(
            "5067-control-round-fits-beside-the-earlier-round",
            plate5067,
            &[(PLATE5067_EDGE, Kind::Round, 3.0)],
            volume(control5067, 8),
        ),
    },
    Standin {
        issue: "#10846",
        group: "F2",
        what: "a tangent chain over an earlier round's curved end arc, at the earlier round's radius: the piece over the arc is a ball centred on the earlier round's axis",
        case: row(
            "10846-chain-over-an-earlier-round-s-end-arc",
            block10846,
            &[(&[[30.0, 10.0, 10.0]], Kind::Round, 2.0)],
            volume(ball10846, 10),
        ),
    },
    Standin {
        issue: "#12979",
        group: "F2",
        what: "a round on a corner's three edges, ending in the two earlier rounds of the side top edges: a ball at each front corner",
        case: row(
            "12979-corner-round-ends-in-earlier-rounds",
            block12979,
            &[(
                &[[45.0, 0.0, 12.0], [0.0, 0.0, 3.0], [90.0, 0.0, 3.0]],
                Kind::Round,
                5.0,
            )],
            volume(balls12979, 13),
        ),
    },
    Standin {
        issue: "#13757",
        group: "F2",
        what: "the wall's edge alone at 3.5 on a stepped wall",
        case: row(
            "13757-wall-edge-r3.5",
            wall13757,
            &[(WALL13757_EDGE, Kind::Round, 3.5)],
            volume(wall13757_r35, 9),
        ),
    },
    Standin {
        issue: "#13757",
        group: "F2",
        what: "the wall's edge alone at 5, wider than the 4 mm wall: refused, naming 4",
        case: row(
            "13757-wall-edge-r5-wider-than-the-wall",
            wall13757,
            &[(WALL13757_EDGE, Kind::Round, 5.0)],
            refused(just_under_four, four),
        ),
    },
    Standin {
        issue: "#13757",
        group: "F2",
        what: "the wall's and the ledge's edges at 2.5: two rounds that each fit and never touch",
        case: row(
            "13757-wall-and-ledge-edges-r2.5",
            wall13757,
            &[(BOTH13757_EDGES, Kind::Round, 2.5)],
            volume(wall13757_both_r25, 10),
        ),
    },
    Standin {
        issue: "#13757",
        group: "F2",
        what: "the wall's and the ledge's edges at 5: refused, naming the ledge's 3",
        case: row(
            "13757-wall-and-ledge-edges-r5",
            wall13757,
            &[(BOTH13757_EDGES, Kind::Round, 5.0)],
            refused(just_under_three, three),
        ),
    },
    Standin {
        issue: "#14073",
        group: "F2",
        what: "a round 1 on the whole tangent loop between a bottom chamfer 3 and the sides of a plate whose corners were rounded 5 before",
        case: row(
            "14073-round-on-a-chamfer-loop-over-corner-rounds",
            plate14073,
            &[(&[[50.0, 0.0, 3.0]], Kind::Round, 1.0)],
            bounds(loop14073_lo, loop14073_hi),
        ),
    },
    Standin {
        issue: "#15487",
        group: "F2",
        what: "a pocket's floor loop filleted 3 after its corners were rounded 2",
        case: row(
            "15487-floor-round-larger-than-the-pocket-corners",
            plate15487,
            &[(&[[25.0, 5.0, 2.0]], Kind::Round, 3.0)],
            bounds(floor15487_lo, floor15487_hi),
        ),
    },
    Standin {
        issue: "#15487",
        group: "F2",
        what: "control: the floor loop filleted 1.5, inside the corners' radius",
        case: row(
            "15487-control-floor-round-inside-the-corner-radius",
            plate15487,
            &[(&[[25.0, 5.0, 2.0]], Kind::Round, 1.5)],
            volume(floor15487_control, 23),
        ),
    },
    Standin {
        issue: "#16936",
        group: "F2",
        what: "a groove's edge rounded 1 where the groove closes on an earlier round 5 to 0.5: the two rounds must meet and trim each other",
        case: row(
            "16936-groove-round-runs-into-an-earlier-round",
            block16936,
            &[(GROOVE16936_EDGE, Kind::Round, 1.0)],
            bounds(groove16936_lo, groove16936_hi),
        ),
    },
    Standin {
        issue: "#16936",
        group: "F2",
        what: "control: the groove's edge rounded 0.4, which fits beside the earlier round",
        case: row(
            "16936-control-groove-round-fits-beside-the-earlier-round",
            block16936,
            &[(GROOVE16936_EDGE, Kind::Round, 0.4)],
            volume(groove16936_control, 12),
        ),
    },
    Standin {
        issue: "#17221",
        group: "F2",
        what: "a round 2 whose tangent chain runs over the top arc of an earlier upright round 3",
        case: row(
            "17221-chain-runs-over-an-earlier-round",
            block17221,
            &[(&[[20.0, 0.0, 10.0]], Kind::Round, 2.0)],
            volume(chain17221, 10),
        ),
    },
    Standin {
        issue: "#17991",
        group: "F2",
        what: "a neck's junction fillet 8 above an earlier round 8 that leaves 2 of the face: the fillet rolls onto the earlier round as an S-curve",
        case: row(
            "17991-junction-fillet-rolls-onto-an-earlier-round",
            head17991,
            &[(&[[20.0, 0.0, 10.0]], Kind::Round, 8.0)],
            volume(sfillet17991_volume, 13),
        ),
    },
    Standin {
        issue: "#18653",
        group: "F2",
        what: "two rounds 2 on top edges meeting 7° off tangent at a concave crease",
        case: row(
            "18653-rounds-meet-off-tangent-at-a-concave-crease-r2",
            crease18653,
            &[(CREASE18653_EDGES, Kind::Round, 2.0)],
            volume(crease18653_r2, 10),
        ),
    },
    Standin {
        issue: "#18653",
        group: "F2",
        what: "the same at 0.5",
        case: row(
            "18653-rounds-meet-off-tangent-at-a-concave-crease-r0.5",
            crease18653,
            &[(CREASE18653_EDGES, Kind::Round, 0.5)],
            volume(crease18653_r05, 10),
        ),
    },
];

// ---- part 2: bodies ---------------------------------------------------------------------

/// `body` after `kind` at `size` on the picked edges and their smooth runs, under `opts`,
/// with no check of its volume (the caller checks it).
fn blended(
    body: &Brep,
    picks: &[[f64; 3]],
    kind: Kind,
    size: f64,
    opts: &BlendOptions,
    name: &str,
) -> Result<Brep, String> {
    let a = asks(body, picks, kind, size)?;
    let out = run(body, &a, opts);
    out.body()
        .cloned()
        .ok_or_else(|| format!("{name}: the earlier blend does not build: {}", out.line()))
}

/// `body` if its volume lies in `[lo, hi]`: an earlier blend with no closed form of its own.
fn bounded(body: Brep, lo: f64, hi: f64, name: &str) -> Result<Brep, String> {
    let v = vol(&body)?;
    if v < lo || v > hi {
        return Err(format!("{name} measures {v}, outside [{lo}, {hi}]"));
    }
    Ok(body)
}

fn mitred() -> BlendOptions {
    BlendOptions {
        turn: TurnChoice::Mitre,
        ..BlendOptions::default()
    }
}

/// The frame at `at` whose x axis is the world's turned `turn` radians about Z.
fn turned_frame(at: [f64; 3], turn: f64) -> Result<Frame, String> {
    Frame::new(
        Point3::new(at[0], at[1], at[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0),
    )
    .ok_or_else(|| "frame".into())
}

/// The upright cylinder of radius `r`, `h` high, its base centred at `at`, its seam ruling
/// `turn` radians about Z from the world's X.
fn cylinder_seam_at(at: [f64; 3], r: f64, h: f64, turn: f64) -> Result<Brep, String> {
    made::cylinder(
        &turned_frame(at, turn)?,
        Length::from_mm(r),
        Length::from_mm(h),
        &doc(),
    )
    .map(|m| m.body)
    .map_err(|e| format!("{e:?}"))
}

// #19788: the block 40 × 30 × 20, its two front upright edges rounded 2 before; then the
// front top edge at the same radius, its ends on the earlier rounds.

fn block19788_plain() -> Result<Brep, String> {
    checked(
        block_at([0.0; 3], [40.0, 30.0, 20.0])?,
        24000.0,
        "#19788's block",
    )
}

fn block19788_v0() -> f64 {
    24000.0 - straight_round(2.0, 40.0)
}

fn block19788() -> Result<Brep, String> {
    earlier(
        &block19788_plain()?,
        BLOCK19788_UPRIGHTS,
        Kind::Round,
        2.0,
        block19788_v0(),
        "#19788's rounded block",
    )
}

// #19949, #20175, #20176: a stem 30 high on a plate 60 × 60 × 10, its upright edges rounded
// 2 before, then the stem's foot rounded all round. The kinked stem's front wall is dented
// 0.8 at its middle, so its outline turns 2 atan 0.08 = 9.15° inward there: the round 2 of
// that upright edge is a concave sliver 2 · 2 tan 4.57° = 0.32 wide, as the issues describe.

/// The earlier rounds of the stem's upright edges.
const STEM_R: f64 = 2.0;

/// The dent of the kinked stem's front wall at its middle.
const DENT: f64 = 0.8;

/// The stem's plan, counter-clockwise, on the plate's middle; the front wall dented `dent`
/// at its middle (none when `dent` is 0).
fn stem_plan(dent: f64) -> Vec<[f64; 2]> {
    let mut p = vec![[20.0, 20.0]];
    if dent > 0.0 {
        p.push([30.0, 20.0 + dent]);
    }
    p.extend([[40.0, 20.0], [40.0, 40.0], [20.0, 40.0]]);
    p
}

/// The turn of the plan's boundary at each corner, counter-clockwise positive: positive at a
/// convex corner, negative at the dent.
fn plan_turns(p: &[[f64; 2]]) -> Vec<f64> {
    let n = p.len();
    (0..n)
        .map(|i| {
            let (a, b, c) = (p[(i + n - 1) % n], p[i], p[(i + 1) % n]);
            let (u, v) = ([b[0] - a[0], b[1] - a[1]], [c[0] - b[0], c[1] - b[1]]);
            fmath::atan2(u[0] * v[1] - u[1] * v[0], u[0] * v[0] + u[1] * v[1])
        })
        .collect()
}

fn perimeter(p: &[[f64; 2]]) -> f64 {
    let n = p.len();
    (0..n)
        .map(|i| {
            let (a, b) = (p[i], p[(i + 1) % n]);
            fmath::hypot(b[0] - a[0], b[1] - a[1])
        })
        .sum()
}

/// The area a round `R` takes from a plan corner that turns `turn` (gives, where `turn` is
/// negative): the kite from the corner to the two tangent points, `R² tan(turn/2)`, less the
/// sector `R² turn / 2`. Odd in `turn`, so one formula serves both.
fn corner_cut(turn: f64) -> f64 {
    STEM_R * STEM_R * (fmath::tan(turn / 2.0) - turn / 2.0)
}

/// How far a corner's round starts from the corner along each side: `R tan(|turn|/2)`.
fn setback(turn: f64) -> f64 {
    STEM_R * fmath::tan(turn.abs() / 2.0)
}

/// The stem's plan area once its corners are rounded.
fn stem_area(dent: f64) -> f64 {
    let p = stem_plan(dent);
    shoelace(&p) - plan_turns(&p).into_iter().map(corner_cut).sum::<f64>()
}

/// The plate and the stem with its upright edges rounded: prismatic, so the plan area times
/// 30.
fn stem_v0(dent: f64) -> f64 {
    36000.0 + 30.0 * stem_area(dent)
}

/// The straight run of the stem's foot: the perimeter less each corner's two setbacks.
fn stem_straight(dent: f64) -> f64 {
    let p = stem_plan(dent);
    perimeter(&p) - 2.0 * plan_turns(&p).into_iter().map(setback).sum::<f64>()
}

/// What a foot round `r` adds when the ball rolls the whole loop: the spandrel along the
/// straight run, and at each corner a quarter ring about the earlier round's axis
/// (`truth::ring_round`): outside a convex corner (as at a boss's foot), inside the dent's
/// concave round (as on a pocket's floor), which the ball can roll only while `r < R`.
fn stem_foot(dent: f64, r: f64) -> f64 {
    let p = stem_plan(dent);
    assert!(
        dent == 0.0 || r < STEM_R,
        "the ball rolls inside the dent's round only under {STEM_R}"
    );
    straight_round(r, stem_straight(dent))
        + plan_turns(&p)
            .into_iter()
            .map(|t| ring_round(STEM_R, r, t < 0.0, t.abs()))
            .sum::<f64>()
}

/// The foot round `r >= R` that bridges the dent's concave round, as #20175 asks: the walls'
/// two rounds run on to the dent and meet there in a crease. In the plan, the dent's walls
/// meet at the turn `θ` (negative); each wall's round, cut square at the dent, covers the
/// air on its side of the normal through the dent, and the two overlap in the wedge `θ`
/// wide between the two normals. At the height `h` each round covers the strip `w(h)` wide
/// beside its wall (`w = r − √(r² − (r − h)²)`), so the wedge holds
/// `w² tan(θ/2)` of both (two right triangles of legs `w`, `w tan(θ/2)`), and
/// `∫₀^r w² dh = r³ (5/3 − π/2)` (`truth::mitre_turn`). The dent's sliver round (area
/// `|corner_cut(θ)|` in the plan) is in the stem already and lies under both rounds near
/// the plate. So the crease adds
/// `S − tan(θ/2) r³ (5/3 − π/2) − a` with `S` the walls' rounds to the dent and the convex
/// corners' rings, and `0 <= a <= |corner_cut(θ)| r`. A smooth patch in place of the crease
/// may fill the crease's valley: the bounds are `S` above, and below the crease less the
/// overlap once more. Returns (least, most) added.
fn stem_bridge(dent: f64, r: f64) -> (f64, f64) {
    let p = stem_plan(dent);
    assert!(
        dent > 0.0 && r >= STEM_R,
        "the walls' rounds bridge the dent's round only at {STEM_R} or more"
    );
    let turns = plan_turns(&p);
    let kink = turns.iter().copied().fold(0.0, f64::min);
    let s = straight_round(r, stem_straight(dent) + 2.0 * setback(kink))
        + turns
            .iter()
            .filter(|&&t| t > 0.0)
            .map(|&t| ring_round(STEM_R, r, false, t))
            .sum::<f64>();
    let overlap = fmath::tan(kink.abs() / 2.0) * mitre_turn(r);
    let sliver = corner_cut(kink).abs() * r;
    (s - 2.0 * overlap - sliver, s)
}

/// The plate and the stem, the stem's upright edges rounded `R` by `blend`.
fn stem(dent: f64) -> Result<Brep, String> {
    let plan = stem_plan(dent);
    let picks: Vec<[f64; 3]> = plan.iter().map(|q| [q[0], q[1], 25.0]).collect();
    earlier(
        &stem_sharp(dent)?,
        &picks,
        Kind::Round,
        STEM_R,
        stem_v0(dent),
        "the stem with rounded corners",
    )
}

/// The plate and the stem, its upright edges sharp.
fn stem_sharp(dent: f64) -> Result<Brep, String> {
    let plan = stem_plan(dent);
    let f = turned_frame([0.0, 0.0, 10.0], 0.0)?;
    let b = combine(
        &block_at([0.0; 3], [60.0, 60.0, 10.0])?,
        &prism_in(&f, &plan, 30.0)?,
        BooleanOp::Union,
    )?;
    checked(b, 36000.0 + 30.0 * shoelace(&plan), "the plate and stem")
}

fn stem_plain_sharp() -> Result<Brep, String> {
    stem_sharp(0.0)
}

fn stem_kinked_sharp() -> Result<Brep, String> {
    stem_sharp(DENT)
}

fn stem_plain_v0() -> f64 {
    stem_v0(0.0)
}

fn stem_kinked_v0() -> f64 {
    stem_v0(DENT)
}

/// The stems' upright edges at mid-height, as `stem` picks them.
const STEM_PLAIN_UPRIGHTS: &[[f64; 3]] = &[
    [20.0, 20.0, 25.0],
    [40.0, 20.0, 25.0],
    [40.0, 40.0, 25.0],
    [20.0, 40.0, 25.0],
];
const STEM_KINKED_UPRIGHTS: &[[f64; 3]] = &[
    [20.0, 20.0, 25.0],
    [30.0, 20.8, 25.0],
    [40.0, 20.0, 25.0],
    [40.0, 40.0, 25.0],
    [20.0, 40.0, 25.0],
];

fn stem_plain() -> Result<Brep, String> {
    stem(0.0)
}

fn stem_kinked() -> Result<Brep, String> {
    stem(DENT)
}

// #20516: a shaft r 10, 20 high, with a flat cut at y = 6; its top loop rounded.

/// The flat's half chord: the flat meets the rim at `(±8, 6)`.
const FLAT_ANGLE: f64 = 0.643_501_108_793_284_4; // atan2(6, 8)

/// The shaft's plan: the disc less the segment beyond `y = 6`, `R² acos(0.6) − 6 · 8`, with
/// `acos(0.6) = π/2 − atan2(6, 8)`.
fn shaft20516_v0() -> f64 {
    20.0 * (100.0 * PI - (100.0 * (FRAC_PI_2 - FLAT_ANGLE) - 48.0))
}

/// The shaft, its wall's seam ruling `seam` radians about Z from the world's X.
fn shaft20516(seam: f64) -> Result<Brep, String> {
    let b = combine(
        &cylinder_seam_at([0.0; 3], 10.0, 20.0, seam)?,
        &block_at([-11.0, 6.0, -1.0], [22.0, 10.0, 22.0])?,
        BooleanOp::Subtract,
    )?;
    checked(b, shaft20516_v0(), "#20516's shaft")
}

fn shaft20516_seam_x() -> Result<Brep, String> {
    shaft20516(0.0)
}

/// The seam 36°, 0.15 from the flat's end at 36.87° (the issue's guess at the cause).
fn shaft20516_seam_by_the_flat() -> Result<Brep, String> {
    shaft20516(36.0 * PI / 180.0)
}

/// The rim's arc: all but the `π − 2 atan2(6, 8)` the flat took.
fn rim20516() -> f64 {
    PI + 2.0 * FLAT_ANGLE
}

/// The top loop rounded `r`: the flat's edge (16) and the rim's arc meet at two corners that
/// turn 53.13° with their upright edge left sharp, so no closed form. Above: each round is
/// exact farther than `2r` from a corner (a mitre or a swept turn lies within
/// `r tan 26.6° = r/2` of it), the flat's edge as `truth::straight_round` and the arc as the
/// convex ring. Below: neither takes more than the square `r × r` along its edge (the arc's
/// square ring `turn · r² (10 − r/2)`).
fn shaft20516_lo(r: f64) -> f64 {
    shaft20516_v0() - r * r * 16.0 - rim20516() * r * r * (10.0 - r / 2.0)
}

fn shaft20516_hi(r: f64) -> f64 {
    shaft20516_v0()
        - straight_round(r, 16.0 - 4.0 * r)
        - ring_round(10.0, r, true, rim20516() - 4.0 * r / 10.0)
}

// #24200: a plate 90 × 90 × 8 with a pocket 40 × 24 × 5 (corners rounded 3) and a boss r 5,
// 3 high, on its floor, `gap` from the pocket's left wall; the floor loop and the boss's
// foot rounded 1 in one ask, so the two bands on the floor come within `gap − 2` of each
// other.

/// The pocket's corners.
const POCKET_R: f64 = 3.0;

/// The pocket's plan, its left wall `gap` from the boss.
fn pocket_region(gap: f64) -> Result<Region, String> {
    let (x0, x1, y0, y1, r) = (40.0 - gap, 80.0 - gap, 33.0, 57.0, POCKET_R);
    let arc = |c: [f64; 2], a: [f64; 2], b: [f64; 2]| {
        Segment::arc(
            pt(c[0], c[1]),
            pt(a[0], a[1]),
            pt(b[0], b[1]),
            Sense::Forward,
        )
    };
    let segs = vec![
        Segment::line(pt(x0 + r, y0), pt(x1 - r, y0)),
        arc([x1 - r, y0 + r], [x1 - r, y0], [x1, y0 + r]),
        Segment::line(pt(x1, y0 + r), pt(x1, y1 - r)),
        arc([x1 - r, y1 - r], [x1, y1 - r], [x1 - r, y1]),
        Segment::line(pt(x1 - r, y1), pt(x0 + r, y1)),
        arc([x0 + r, y1 - r], [x0 + r, y1], [x0, y1 - r]),
        Segment::line(pt(x0, y1 - r), pt(x0, y0 + r)),
        arc([x0 + r, y0 + r], [x0, y0 + r], [x0 + r, y0]),
    ];
    Region::new(segs, vec![], doc().resolution()).map_err(|e| format!("{e:?}"))
}

/// The plate less the pocket (`40 · 24` less its four corners' spandrels, 5 deep) with the
/// boss on its floor.
fn pocket24200_v0() -> f64 {
    90.0 * 90.0 * 8.0 - 5.0 * (40.0 * 24.0 - 4.0 * spandrel(POCKET_R)) + 25.0 * PI * 3.0
}

/// The plate, pocket and boss, the boss's seam ruling `seam` radians from the world's X.
fn pocket24200(gap: f64, seam: f64) -> Result<Brep, String> {
    let doc = doc();
    let tool = made::extrude(
        &pocket_region(gap)?,
        &turned_frame([0.0, 0.0, 3.0], 0.0)?,
        Span::new(Length::from_mm(0.0), Length::from_mm(6.0)),
        &doc,
    )
    .map(|m| m.body)
    .map_err(|e| format!("{e:?}"))?;
    let b = combine(
        &block_at([0.0; 3], [90.0, 90.0, 8.0])?,
        &tool,
        BooleanOp::Subtract,
    )?;
    let b = combine(
        &b,
        &cylinder_seam_at([45.0, 45.0, 3.0], 5.0, 3.0, seam)?,
        BooleanOp::Union,
    )?;
    checked(b, pocket24200_v0(), "#24200's pocketed plate")
}

fn pocket24200_miss_1e4() -> Result<Brep, String> {
    pocket24200(2.0 + 1e-4, 0.0)
}

fn pocket24200_miss_5e5() -> Result<Brep, String> {
    pocket24200(2.0 + 5e-5, 0.0)
}

fn pocket24200_touch() -> Result<Brep, String> {
    pocket24200(2.0, 0.0)
}

/// The boss's seam 0.003 rad from the touch, 0.018 along the boss's rail (radius 6).
fn pocket24200_touch_by_the_seam() -> Result<Brep, String> {
    pocket24200(2.0, PI - 0.003)
}

fn pocket24200_overlap_3e6() -> Result<Brep, String> {
    pocket24200(2.0 - 3e-6, 0.0)
}

fn pocket24200_overlap_3e5() -> Result<Brep, String> {
    pocket24200(2.0 - 3e-5, 0.0)
}

fn pocket24200_overlap_1e4() -> Result<Brep, String> {
    pocket24200(2.0 - 1e-4, 0.0)
}

// core#3321: the block 40 × 30 × 20, its left front upright edge rounded before by a linear
// law from 3 at the foot to 2 at the top (a face with no analytic surface); the other front
// upright by the same law gives `block3321_v0`.

/// A law round from 3 to 2 up a square edge 20 long: its section at each height is the
/// spandrel of the radius there (a cross-section law), so
/// `(1 − π/4) ∫₀²⁰ (3 − z/20)² dz = (1 − π/4) · 20 · (27 − 8)/3`.
fn law3321() -> f64 {
    (1.0 - PI / 4.0) * 20.0 * 19.0 / 3.0
}

fn block3321_v0() -> f64 {
    24000.0 - 2.0 * law3321()
}

/// The law from 3 at the foot (the run's least vertex) to 2 at the top.
const LAW3321: Kind = Kind::Law {
    from: 1.0,
    to: 2.0 / 3.0,
};

fn block3321_plain() -> Result<Brep, String> {
    checked(
        block_at([0.0; 3], [40.0, 30.0, 20.0])?,
        24000.0,
        "core#3321's block",
    )
}

/// The block with its left front upright edge rounded by the law.
fn block3321() -> Result<Brep, String> {
    earlier(
        &block3321_plain()?,
        &[[0.0, 0.0, 10.0]],
        LAW3321,
        3.0,
        block3321_one(),
        "core#3321's block",
    )
}

fn block3321_one() -> f64 {
    24000.0 - law3321()
}

// core#3328: a cube 20 with two top edges meeting at a corner rounded 5 before, mitred
// there; then the upright edge below that corner, which runs on into the mitre's crease.

/// Two rounds 5 at a square turn, mitred: `truth::mitre_turn` adds back what the two
/// straight rounds would take twice.
fn cube3328_v0() -> f64 {
    8000.0 - straight_round(5.0, 40.0) + mitre_turn(5.0)
}

fn cube3328_plain() -> Result<Brep, String> {
    checked(block_at([0.0; 3], [20.0; 3])?, 8000.0, "core#3328's cube")
}

/// The cube's two top edges at the corner over (0, 0).
const CUBE3328_TOP: &[[f64; 3]] = &[[10.0, 0.0, 20.0], [0.0, 10.0, 20.0]];

fn cube3328() -> Result<Brep, String> {
    let b = cube3328_plain()?;
    let b = blended(
        &b,
        CUBE3328_TOP,
        Kind::Round,
        5.0,
        &mitred(),
        "core#3328's cube",
    )?;
    checked(b, cube3328_v0(), "core#3328's cube")
}

// core#3433: a loft from the rectangle 70 × 50 at z = 0 to 140 × 70 at z = 100, a box
// 140 × 70 × 50 joined flush on its top, the box's four upright edges rounded.

/// The loft is `|x| <= 35 + 0.35 z`, `|y| <= 25 + 0.1 z`: its four sides are planes, so it
/// is the meet of two prisms. Its volume is `∫₀¹⁰⁰ (70 + 0.7 z)(50 + 0.2 z) dz
/// = 350000 + 49 · 5000 + 0.14 · 10⁶/3`.
fn loft3433_volume() -> f64 {
    350_000.0 + 245_000.0 + 0.14e6 / 3.0
}

fn loft3433() -> Result<Brep, String> {
    let fa = Frame::new(
        Point3::new(0.0, 50.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .ok_or("frame")?;
    let fb = Frame::new(
        Point3::new(-80.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .ok_or("frame")?;
    let a = prism_in(
        &fa,
        &[[-35.0, 0.0], [35.0, 0.0], [70.0, 100.0], [-70.0, 100.0]],
        100.0,
    )?;
    let b = prism_in(
        &fb,
        &[[-25.0, 0.0], [25.0, 0.0], [35.0, 100.0], [-35.0, 100.0]],
        160.0,
    )?;
    let loft = combine(&a, &b, BooleanOp::Intersect)?;
    let loft = checked(loft, loft3433_volume(), "core#3433's loft")?;
    let body = combine(
        &loft,
        &block_at([-70.0, -35.0, 100.0], [140.0, 70.0, 50.0])?,
        BooleanOp::Union,
    )?;
    checked(
        body,
        loft3433_volume() + 490_000.0,
        "core#3433's loft and box",
    )
}

/// The loft's section at height `z` outside the box's corner rounded `r` (in the box's
/// corner cell): with `u`, `v` from the round's axis, the rectangle `[0, c] × [0, h]`
/// (`c = a − 70 + r`, `h = b − 35 + r`, the loft's half widths `a`, `b`) less the disc of
/// radius `r`. Where `c² + h² > r²` it is
/// `h (c − u₀) − ∫_{u₀}^{c} √(r² − u²) du`, `u₀ = √(r² − h²)`, with
/// `∫ √(r² − u²) du = (u √(r² − u²) + r² asin(u/r))/2`; else none.
fn loft_outside(z: f64, r: f64) -> f64 {
    let c = 35.0 + 0.35 * z - 70.0 + r;
    let h = 25.0 + 0.1 * z - 35.0 + r;
    if c <= 0.0 || h <= 0.0 || c * c + h * h <= r * r {
        return 0.0;
    }
    let u0 = (r * r - h * h).max(0.0).sqrt();
    let g = |u: f64| {
        let u = u.min(r);
        0.5 * (u * (r * r - u * u).max(0.0).sqrt() + r * r * fmath::asin(u / r))
    };
    h * (c - u0) - (g(c) - g(u0))
}

/// The height from which [`loft_outside`] is not zero: where `c² + h² = r²` with `c`, `h`
/// positive, both growing with `z`; by bisection on that closed form.
fn loft_outside_from(r: f64) -> f64 {
    let past = |z: f64| {
        let c = 0.35 * z - 35.0 + r;
        let h = 0.1 * z - 10.0 + r;
        c > 0.0 && h > 0.0 && c * c + h * h > r * r
    };
    let (mut lo, mut hi) = (0.0, 100.0);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if past(mid) {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    lo
}

/// `∫ loft_outside dz` over the loft: from where it starts to the top, by `truth::integral`
/// in `t` with `z = z₀ + (100 − z₀)(2t − t²)`, which makes the integrand smooth at the top,
/// where `h` and `c` reach `r` and `√(r² − h²)` has no derivative.
fn loft_outside_volume(r: f64) -> f64 {
    let z0 = loft_outside_from(r);
    let span = 100.0 - z0;
    integral(
        |t| loft_outside(z0 + span * (2.0 * t - t * t), r) * span * 2.0 * (1.0 - t),
        0.0,
        1.0,
    )
}

/// `n` of the box's upright edges rounded `r`. Above: the box loses exactly its `n`
/// spandrels over its 50 (each round runs the edge's whole length between the top and the
/// loft, which stays narrower than the box below it) and the loft loses nothing, which is
/// what the fillet-then-join order of the issue builds. Below: the round may also take the
/// loft's material outside the round's cylinder carried down (the round ending on the loft's
/// sides), [`loft_outside_volume`] at each corner; no round takes any inside it.
fn loft3433_hi(n: f64, r: f64) -> f64 {
    loft3433_volume() + 490_000.0 - n * straight_round(r, 50.0)
}

fn loft3433_lo(n: f64, r: f64) -> f64 {
    loft3433_hi(n, r) - n * loft_outside_volume(r)
}

// core#3435: a box 300 × 150 × 60 at (100, 100, 0) whose two side faces at the corner
// (100, 100) are drafted 8° about their top edges (the foot wider), its top loop rounded
// 8.5 with mitred corners, perhaps the far corner's upright edge (with the mitre's crease it
// runs on into) rounded 8.5; then the drafted corner's edge and crease rounded 8.5.

const DRAFT: f64 = 8.0 * PI / 180.0;

/// The rounds of core#3435.
const R3435: f64 = 8.5;

/// How far a drafted face stands out at the foot: `60 tan 8°`.
fn draft_out() -> f64 {
    60.0 * fmath::tan(DRAFT)
}

/// The drafted box: `∫₀⁶⁰ (300 + d)(150 + d) dz`, `d = (60 − z) tan 8°`, so
/// `2700000 + 450 · 1800 tan 8° + 72000 tan² 8°`.
fn drafted3435_volume() -> f64 {
    let t = fmath::tan(DRAFT);
    2_700_000.0 + 450.0 * 1800.0 * t + 72_000.0 * t * t
}

/// The top loop's four edges: the drafted front (300) and left (150), the square back (300)
/// and right (150). The drafted edges' interior angle is 98°.
const TOP3435: [[f64; 3]; 4] = [
    [250.0, 100.0, 60.0],
    [100.0, 175.0, 60.0],
    [250.0, 250.0, 60.0],
    [400.0, 175.0, 60.0],
];

/// The top loop rounded: away from the corners (`2r` from each) every round is exact, the
/// drafted ones `truth::wedge_spandrel` at 98°; nowhere does one take more than the square
/// `r × r` along its edge (every interior angle is at least 90°).
fn top3435_lo() -> f64 {
    drafted3435_volume() - R3435 * R3435 * 900.0
}

fn top3435_hi() -> f64 {
    let r = R3435;
    drafted3435_volume()
        - wedge_spandrel(r, FRAC_PI_2 + DRAFT) * (300.0 + 150.0 - 8.0 * r)
        - straight_round(r, 300.0 + 150.0 - 8.0 * r)
}

/// What a corner's round takes at most: the square `r × r` along its edge and along the
/// mitre's crease (no longer than `π r`), doubled for the ends; the dihedral angles along
/// both are at least 90°.
fn corner3435(edge: f64) -> f64 {
    2.0 * R3435 * R3435 * (edge + PI * R3435)
}

fn far3435() -> f64 {
    corner3435(60.0)
}

fn drafted_corner3435() -> f64 {
    let d = draft_out();
    corner3435((2.0 * d * d + 3600.0).sqrt())
}

/// How far core#3435's body is built before the row's own ask.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Stage3435 {
    /// The drafted box.
    Box,
    /// Its top loop rounded.
    Top,
    /// Then its far corner.
    Far,
}

/// The drafted box moved by `off`, built to `stage`.
fn drafted3435(off: [f64; 3], stage: Stage3435) -> Result<Brep, String> {
    let d = draft_out();
    let fa = Frame::new(
        Point3::new(off[0], 260.0 + off[1], off[2]),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .ok_or("frame")?;
    let fb = Frame::new(
        Point3::new(90.0 + off[0], off[1], off[2]),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .ok_or("frame")?;
    let a = prism_in(
        &fa,
        &[[100.0 - d, 0.0], [400.0, 0.0], [400.0, 60.0], [100.0, 60.0]],
        170.0,
    )?;
    let b = prism_in(
        &fb,
        &[[100.0 - d, 0.0], [250.0, 0.0], [250.0, 60.0], [100.0, 60.0]],
        320.0,
    )?;
    let b = combine(&a, &b, BooleanOp::Intersect)?;
    let b = checked(b, drafted3435_volume(), "core#3435's drafted box")?;
    if stage == Stage3435::Box {
        return Ok(b);
    }
    let mv = |q: [f64; 3]| [q[0] + off[0], q[1] + off[1], q[2] + off[2]];
    let top: Vec<[f64; 3]> = TOP3435.iter().map(|&q| mv(q)).collect();
    let b = blended(
        &b,
        &top,
        Kind::Round,
        R3435,
        &mitred(),
        "core#3435's top loop",
    )?;
    let b = bounded(b, top3435_lo(), top3435_hi(), "core#3435's top loop")?;
    if stage == Stage3435::Top {
        return Ok(b);
    }
    let b = blended(
        &b,
        &[mv([400.0, 250.0, 25.0])],
        Kind::Round,
        R3435,
        &opts(),
        "core#3435's far corner",
    )?;
    bounded(
        b,
        top3435_lo() - far3435(),
        top3435_hi(),
        "core#3435's far corner",
    )
}

fn drafted3435_box() -> Result<Brep, String> {
    drafted3435([0.0; 3], Stage3435::Box)
}

fn drafted3435_top() -> Result<Brep, String> {
    drafted3435([0.0; 3], Stage3435::Top)
}

fn drafted3435_far() -> Result<Brep, String> {
    drafted3435([0.0; 3], Stage3435::Far)
}

/// The top loop moved by (400, 400, 0), where the issue says the corner round builds.
fn drafted3435_top_moved() -> Result<Brep, String> {
    drafted3435([400.0, 400.0, 0.0], Stage3435::Top)
}

// ---- part 2: truths -----------------------------------------------------------------------

/// #19788: the front top edge's chain runs over the earlier rounds' top arcs onto the side
/// top edges; at the earlier rounds' own radius each arc's piece is a ball on the earlier
/// round's axis, so each front corner closes on a ball (`truth::ball_corner`): rounds 2 on the
/// front top edge (40), the two uprights (20) and the two side top edges (30).
fn balls19788() -> f64 {
    24000.0
        - straight_round(2.0, (40.0 - 4.0) + 2.0 * (20.0 - 2.0) + 2.0 * (30.0 - 2.0))
        - 2.0 * ball_corner(2.0)
}

/// #19788 at 0.5 over the earlier rounds 2: the chain's straight 36 and 2 × 28, and a quarter
/// ring on each convex rim of radius 2.
fn chain19788_r05() -> f64 {
    24000.0
        - straight_round(2.0, 40.0)
        - straight_round(0.5, 36.0 + 2.0 * 28.0)
        - 2.0 * ring_round(2.0, 0.5, true, FRAC_PI_2)
}

fn stem_plain_r8() -> f64 {
    stem_v0(0.0) + stem_foot(0.0, 8.0)
}

fn stem_plain_r5() -> f64 {
    stem_v0(0.0) + stem_foot(0.0, 5.0)
}

fn stem_kinked_r8_lo() -> f64 {
    stem_v0(DENT) + stem_bridge(DENT, 8.0).0
}

fn stem_kinked_r8_hi() -> f64 {
    stem_v0(DENT) + stem_bridge(DENT, 8.0).1
}

fn stem_kinked_r5_lo() -> f64 {
    stem_v0(DENT) + stem_bridge(DENT, 5.0).0
}

fn stem_kinked_r5_hi() -> f64 {
    stem_v0(DENT) + stem_bridge(DENT, 5.0).1
}

fn stem_kinked_r19() -> f64 {
    stem_v0(DENT) + stem_foot(DENT, 1.9)
}

fn stem_kinked_r199() -> f64 {
    stem_v0(DENT) + stem_foot(DENT, 1.99)
}

fn stem_kinked_r15() -> f64 {
    stem_v0(DENT) + stem_foot(DENT, 1.5)
}

fn shaft20516_r2_lo() -> f64 {
    shaft20516_lo(2.0)
}

fn shaft20516_r2_hi() -> f64 {
    shaft20516_hi(2.0)
}

fn shaft20516_r1_lo() -> f64 {
    shaft20516_lo(1.0)
}

fn shaft20516_r1_hi() -> f64 {
    shaft20516_hi(1.0)
}

fn shaft20516_r05_lo() -> f64 {
    shaft20516_lo(0.5)
}

fn shaft20516_r05_hi() -> f64 {
    shaft20516_hi(0.5)
}

/// #24200: the floor loop's round 1 (straight `2 · 34 + 2 · 18` and four quarter rings inside
/// the pocket's corners of radius 3) and the boss's foot ring. Both rounds add material, so
/// where their bands overlap a little their union is a valid solid with a crease where they
/// meet; the issue accepts that built as this closed form while the overlap is under its
/// kernel's tolerance (4e-5: the rows at 3e-6 and 3e-5). The share they count twice is a
/// sliver `δ` wide, about `2√(12 δ)` long and `δ²/2` high, under `1e-12` mm³, far under
/// the truth's tolerance.
fn pocket24200_rounded() -> f64 {
    pocket24200_v0()
        + straight_round(1.0, 2.0 * 34.0 + 2.0 * 18.0)
        + 4.0 * ring_round(POCKET_R, 1.0, true, FRAC_PI_2)
        + ring_round(5.0, 1.0, false, 2.0 * PI)
}

/// #24200 at an overlap of 1e-4, which the issue says is refused "as they should be": the
/// floor loop's ball would cut into the boss, so the size that fits is the one whose two
/// bands just touch, `gap/2` (both rounds are one ask, so they scale together).
fn fit_1e4() -> f64 {
    (2.0 - 1e-4) / 2.0
}

fn fit_1e4_least() -> f64 {
    fit_1e4() * (1.0 - 2e-3)
}

/// core#3321's chain's straight run: the front top edge from the law round's top (radius 2)
/// to the right end, 38, and the left top edge, 28.
const CHAIN3321: f64 = 38.0 + 28.0;

/// core#3321: the round 1 on the front top edge's chain over the earlier law round's top arc
/// (radius 2, where the law ends). Above: the straight run is exact spandrels; the arc takes
/// some more. Below: the law round's face leans 1/20 off upright, so the angle along the arc
/// is a few degrees under 90°; give every part twice the square `r × r`, the arc `π` long at
/// the rim (a quarter circle of radius 2).
fn chain3321_lo(r: f64) -> f64 {
    block3321_one() - 2.0 * r * r * (CHAIN3321 + PI)
}

fn chain3321_r1_lo() -> f64 {
    chain3321_lo(1.0)
}

fn chain3321_r1_hi() -> f64 {
    block3321_one() - straight_round(1.0, CHAIN3321)
}

/// core#3321's law round from 2 to 1 on the chain: at least 1 everywhere, at most 2.
fn chain3321_law_lo() -> f64 {
    chain3321_lo(2.0)
}

/// The mitre's crease from (0, 0, 15) to (5, 5, 20): a quarter of an ellipse of half axes
/// `5√2` and 5, so no longer than their sum.
fn crease3328() -> f64 {
    5.0 * 2f64.sqrt() + 5.0
}

/// core#3328, the chamfer 4 on the upright edge: below `z = 15`, where the earlier rounds
/// start, it takes the triangle `4²/2` exactly; above, on the crease, no more than the square
/// `4 × 4` (the dihedral angle there opens from 90° to 180°).
fn chamfer3328_lo() -> f64 {
    cube3328_v0() - 16.0 * (20.0 + crease3328())
}

fn chamfer3328_hi() -> f64 {
    cube3328_v0() - straight_chamfer(4.0, 4.0, 15.0)
}

/// core#3328, the round 2 on the same: the spandrel below `z = 15`, the square above.
fn round3328_lo() -> f64 {
    cube3328_v0() - 4.0 * (20.0 + crease3328())
}

fn round3328_hi() -> f64 {
    cube3328_v0() - straight_round(2.0, 15.0)
}

fn loft3433_r35_lo() -> f64 {
    loft3433_lo(4.0, 35.0)
}

fn loft3433_r35_hi() -> f64 {
    loft3433_hi(4.0, 35.0)
}

fn loft3433_r25_lo() -> f64 {
    loft3433_lo(4.0, 25.0)
}

fn loft3433_r25_hi() -> f64 {
    loft3433_hi(4.0, 25.0)
}

fn loft3433_one_lo() -> f64 {
    loft3433_lo(1.0, 35.0)
}

fn loft3433_one_hi() -> f64 {
    loft3433_hi(1.0, 35.0)
}

fn loft3433_r3_lo() -> f64 {
    loft3433_lo(4.0, 3.0)
}

fn loft3433_r3_hi() -> f64 {
    loft3433_hi(4.0, 3.0)
}

/// core#3435's drafted corner round after the top loop alone, and after the far corner too.
fn drafted3435_lo() -> f64 {
    top3435_lo() - drafted_corner3435()
}

fn drafted3435_far_lo() -> f64 {
    top3435_lo() - far3435() - drafted_corner3435()
}

fn far3435_lo() -> f64 {
    top3435_lo() - far3435()
}

fn drafted3435_hi() -> f64 {
    top3435_hi()
}

// ---- part 2: the table --------------------------------------------------------------------

const BLOCK19788_UPRIGHTS: &[[f64; 3]] = &[[0.0, 0.0, 10.0], [40.0, 0.0, 10.0]];
const BLOCK19788_FRONT: &[[f64; 3]] = &[[20.0, 0.0, 20.0]];
const BLOCK19788_FIVE: &[[f64; 3]] = &[
    [20.0, 0.0, 20.0],
    [0.0, 0.0, 10.0],
    [40.0, 0.0, 10.0],
    [0.0, 15.0, 20.0],
    [40.0, 15.0, 20.0],
];

/// The stem's back wall at its foot: its chain is the whole foot loop.
const STEM_FOOT: &[[f64; 3]] = &[[30.0, 40.0, 10.0]];

/// The flat's top edge and the rim's arc.
const SHAFT_TOP: &[[f64; 3]] = &[[0.0, 6.0, 20.0], [0.0, -10.0, 20.0]];

/// The pocket's front wall at the floor (its chain is the floor loop) and the boss's foot.
const POCKET_FLOOR_AND_BOSS: &[[f64; 3]] = &[[60.0, 33.0, 3.0], [45.0, 50.0, 3.0]];

const BLOCK3321_FRONT: &[[f64; 3]] = &[[20.0, 0.0, 20.0]];

/// The cube's upright edge under the mitred corner.
const CUBE3328_UPRIGHT: &[[f64; 3]] = &[[0.0, 0.0, 7.0]];

const BOX3433_UPRIGHTS: &[[f64; 3]] = &[
    [70.0, 35.0, 125.0],
    [70.0, -35.0, 125.0],
    [-70.0, 35.0, 125.0],
    [-70.0, -35.0, 125.0],
];
const BOX3433_ONE: &[[f64; 3]] = &[[70.0, 35.0, 125.0]];

/// The drafted corner's edge at `z = 25`: `100 − 35 tan 8°` in x and y.
const DRAFTED3435_EDGE: &[[f64; 3]] = &[[95.081_070_785_416_3, 95.081_070_785_416_3, 25.0]];
const DRAFTED3435_EDGE_MOVED: &[[f64; 3]] = &[[495.081_070_785_416_3, 495.081_070_785_416_3, 25.0]];

/// SX-14: group F2, part 2.
pub(crate) const PART_2: &[Standin] = &[
    Standin {
        issue: "#19788",
        group: "F2",
        what: "an edge rounded 2 whose ends land on earlier rounds 2 of the uprights beside it: its chain closes each corner on a ball. A planar reduction: the report's floor face narrowing to a point at a sphere's earlier round needs geometry the public text does not give",
        case: row(
            "19788-round-ends-on-earlier-rounds-of-the-same-radius",
            block19788,
            &[(BLOCK19788_FRONT, Kind::Round, 2.0)],
            volume(balls19788, 13),
        ),
    },
    Standin {
        issue: "#19788",
        group: "F2",
        what: "control: the same five edges rounded 2 in one ask on the plain block, the order the report says builds",
        case: row(
            "19788-control-the-five-edges-at-once",
            block19788_plain,
            &[(BLOCK19788_FIVE, Kind::Round, 2.0)],
            volume(balls19788, 13),
        ),
    },
    Standin {
        issue: "#19788",
        group: "F2",
        what: "the same edge at 0.5 over the earlier rounds 2, the smaller size the triage tried",
        case: row(
            "19788-round-0.5-over-earlier-rounds-2",
            block19788,
            &[(BLOCK19788_FRONT, Kind::Round, 0.5)],
            volume(chain19788_r05, 13),
        ),
    },
    Standin {
        issue: "#19788",
        group: "F2",
        what: "set-up check: the two uprights rounded 2 alone, the earlier rounds of the rows above",
        case: row(
            "19788-earlier-upright-rounds",
            block19788_plain,
            &[(BLOCK19788_UPRIGHTS, Kind::Round, 2.0)],
            volume(block19788_v0, 8),
        ),
    },
    Standin {
        issue: "#19949",
        group: "F2",
        what: "set-up check: the stem's four upright edges rounded 2, the earlier rounds of the rows below",
        case: row(
            "19949-earlier-stem-corner-rounds",
            stem_plain_sharp,
            &[(STEM_PLAIN_UPRIGHTS, Kind::Round, STEM_R)],
            volume(stem_plain_v0, 15),
        ),
    },
    Standin {
        issue: "#19949",
        group: "F2",
        what: "set-up check: the kinked stem's five upright edges rounded 2, one of them concave",
        case: row(
            "19949-earlier-kinked-stem-corner-rounds",
            stem_kinked_sharp,
            &[(STEM_KINKED_UPRIGHTS, Kind::Round, STEM_R)],
            volume(stem_kinked_v0, 17),
        ),
    },
    Standin {
        issue: "#19949",
        group: "F2",
        what: "a stem's foot rounded 8 all round, past its corners rounded 2 before",
        case: row(
            "19949-stem-foot-r8-past-rounded-corners",
            stem_plain,
            &[(STEM_FOOT, Kind::Round, 8.0)],
            volume(stem_plain_r8, 23),
        ),
    },
    Standin {
        issue: "#19949",
        group: "F2",
        what: "the same at 5",
        case: row(
            "19949-stem-foot-r5-past-rounded-corners",
            stem_plain,
            &[(STEM_FOOT, Kind::Round, 5.0)],
            volume(stem_plain_r5, 23),
        ),
    },
    Standin {
        issue: "#19949",
        group: "F2",
        what: "the foot rounded 8 on a stem whose outline kinks 9° inward, so one corner's round 2 is a concave sliver",
        case: row(
            "19949-kinked-stem-foot-r8",
            stem_kinked,
            &[(STEM_FOOT, Kind::Round, 8.0)],
            bounds(stem_kinked_r8_lo, stem_kinked_r8_hi),
        ),
    },
    Standin {
        issue: "#20175",
        group: "F2",
        what: "the kinked stem's foot rounded 5, larger than the sliver's concave round 2: the walls' rounds bridge it and meet in a crease",
        case: row(
            "20175-kinked-stem-foot-r5-bridges-the-concave-sliver",
            stem_kinked,
            &[(STEM_FOOT, Kind::Round, 5.0)],
            bounds(stem_kinked_r5_lo, stem_kinked_r5_hi),
        ),
    },
    Standin {
        issue: "#20176",
        group: "F2",
        what: "the kinked stem's foot rounded 1.9, just under the sliver's concave round 2, which the ball still rolls inside",
        case: row(
            "20176-kinked-stem-foot-r1.9",
            stem_kinked,
            &[(STEM_FOOT, Kind::Round, 1.9)],
            volume(stem_kinked_r19, 27),
        ),
    },
    Standin {
        issue: "#20176",
        group: "F2",
        what: "the same at 1.99",
        case: row(
            "20176-kinked-stem-foot-r1.99",
            stem_kinked,
            &[(STEM_FOOT, Kind::Round, 1.99)],
            volume(stem_kinked_r199, 27),
        ),
    },
    Standin {
        issue: "#20176",
        group: "F2",
        what: "control: the same at 1.5, a size the report says builds",
        case: row(
            "20176-control-kinked-stem-foot-r1.5",
            stem_kinked,
            &[(STEM_FOOT, Kind::Round, 1.5)],
            volume(stem_kinked_r15, 27),
        ),
    },
    Standin {
        issue: "#20516",
        group: "F2",
        what: "the top loop of a shaft r 10 with a flat at y = 6 rounded 2: the flat's edge and the rim's arc meet at two corners",
        case: row(
            "20516-flat-shaft-top-r2",
            shaft20516_seam_x,
            &[(SHAFT_TOP, Kind::Round, 2.0)],
            bounds(shaft20516_r2_lo, shaft20516_r2_hi),
        ),
    },
    Standin {
        issue: "#20516",
        group: "F2",
        what: "the same with the wall's seam 0.15 from the flat's end, the issue's guess at the cause",
        case: row(
            "20516-flat-shaft-top-r2-seam-by-the-flat",
            shaft20516_seam_by_the_flat,
            &[(SHAFT_TOP, Kind::Round, 2.0)],
            bounds(shaft20516_r2_lo, shaft20516_r2_hi),
        ),
    },
    Standin {
        issue: "#20516",
        group: "F2",
        what: "the same at 1",
        case: row(
            "20516-flat-shaft-top-r1",
            shaft20516_seam_x,
            &[(SHAFT_TOP, Kind::Round, 1.0)],
            bounds(shaft20516_r1_lo, shaft20516_r1_hi),
        ),
    },
    Standin {
        issue: "#20516",
        group: "F2",
        what: "control: the same at 0.5, which the report says builds",
        case: row(
            "20516-control-flat-shaft-top-r0.5",
            shaft20516_seam_x,
            &[(SHAFT_TOP, Kind::Round, 0.5)],
            bounds(shaft20516_r05_lo, shaft20516_r05_hi),
        ),
    },
    Standin {
        issue: "#24200",
        group: "F2",
        what: "a pocket's floor loop and a boss's foot rounded 1, the two rails 1e-4 apart",
        case: row(
            "24200-rails-miss-by-1e-4",
            pocket24200_miss_1e4,
            &[(POCKET_FLOOR_AND_BOSS, Kind::Round, 1.0)],
            volume(pocket24200_rounded, 26),
        ),
    },
    Standin {
        issue: "#24200",
        group: "F2",
        what: "the same, the rails 5e-5 apart",
        case: row(
            "24200-rails-miss-by-5e-5",
            pocket24200_miss_5e5,
            &[(POCKET_FLOOR_AND_BOSS, Kind::Round, 1.0)],
            volume(pocket24200_rounded, 26),
        ),
    },
    Standin {
        issue: "#24200",
        group: "F2",
        what: "the same, the rails touching at a point",
        case: row(
            "24200-rails-touch",
            pocket24200_touch,
            &[(POCKET_FLOOR_AND_BOSS, Kind::Round, 1.0)],
            volume(pocket24200_rounded, 26),
        ),
    },
    Standin {
        issue: "#24200",
        group: "F2",
        what: "the same, the touch 0.018 along the boss's rail from its seam",
        case: row(
            "24200-rails-touch-by-the-seam",
            pocket24200_touch_by_the_seam,
            &[(POCKET_FLOOR_AND_BOSS, Kind::Round, 1.0)],
            volume(pocket24200_rounded, 26),
        ),
    },
    Standin {
        issue: "#24200",
        group: "F2",
        what: "the same, the bands overlapping by 3e-6, under scx's resolution",
        case: row(
            "24200-bands-overlap-by-3e-6",
            pocket24200_overlap_3e6,
            &[(POCKET_FLOOR_AND_BOSS, Kind::Round, 1.0)],
            volume(pocket24200_rounded, 26),
        ),
    },
    Standin {
        issue: "#24200",
        group: "F2",
        what: "the same, the bands overlapping by 3e-5: the two concave rounds' union, a crease where they meet",
        case: row(
            "24200-bands-overlap-by-3e-5",
            pocket24200_overlap_3e5,
            &[(POCKET_FLOOR_AND_BOSS, Kind::Round, 1.0)],
            volume(pocket24200_rounded, 26),
        ),
    },
    Standin {
        issue: "#24200",
        group: "F2",
        what: "the same, the bands overlapping by 1e-4, where the issue says the refusal naming a size that fits is right",
        case: row(
            "24200-bands-overlap-by-1e-4",
            pocket24200_overlap_1e4,
            &[(POCKET_FLOOR_AND_BOSS, Kind::Round, 1.0)],
            refused(fit_1e4_least, fit_1e4),
        ),
    },
    Standin {
        issue: "core#3321",
        group: "F2",
        what: "set-up check: the left front upright rounded by the law from 3 to 2, the earlier round of the rows below",
        case: row(
            "core3321-earlier-law-round",
            block3321_plain,
            &[(&[[0.0, 0.0, 10.0]], LAW3321, 3.0)],
            volume(block3321_one, 7),
        ),
    },
    Standin {
        issue: "core#3321",
        group: "F2",
        what: "a law round from 3 to 2 on an upright edge of a block whose other front upright was rounded by the same law before (a face with no analytic surface)",
        case: row(
            "core3321-law-round-beside-an-earlier-law-round",
            block3321,
            &[(&[[40.0, 0.0, 10.0]], LAW3321, 3.0)],
            volume(block3321_v0, 8),
        ),
    },
    Standin {
        issue: "core#3321",
        group: "F2",
        what: "a round 1 whose chain runs over the top arc of an earlier law round",
        case: row(
            "core3321-round-over-an-earlier-law-round",
            block3321,
            &[(BLOCK3321_FRONT, Kind::Round, 1.0)],
            bounds(chain3321_r1_lo, chain3321_r1_hi),
        ),
    },
    Standin {
        issue: "core#3321",
        group: "F2",
        what: "the same chain with a law round from 2 to 1, as the report asked",
        case: row(
            "core3321-law-round-over-an-earlier-law-round",
            block3321,
            &[(BLOCK3321_FRONT, Kind::Law { from: 1.0, to: 0.5 }, 2.0)],
            bounds(chain3321_law_lo, chain3321_r1_hi),
        ),
    },
    Standin {
        issue: "core#3328",
        group: "F2",
        what: "set-up check: the two top edges rounded 5 and mitred, the earlier rounds of the rows below",
        case: CaseN {
            id: "core3328-earlier-mitred-rounds",
            body: cube3328_plain,
            alters: &[],
            asks: &[(CUBE3328_TOP, Kind::Round, 5.0)],
            opts: mitred,
            expect: volume(cube3328_v0, 8),
            full: true,
        },
    },
    Standin {
        issue: "core#3328",
        group: "F2",
        what: "a chamfer 4 on a cube's upright edge under two earlier rounds 5 meeting at its top corner: the stand-in a later comment on the issue names for its first ask (the mitre is the suite's choice)",
        case: row(
            "core3328-chamfer-under-two-earlier-rounds",
            cube3328,
            &[(CUBE3328_UPRIGHT, Kind::Chamfer, 4.0)],
            bounds(chamfer3328_lo, chamfer3328_hi),
        ),
    },
    Standin {
        issue: "core#3328",
        group: "F2",
        what: "a round 2 on the same edge, running into the earlier rounds: the issue's second ask, a round meeting an earlier round (the body is the suite's choice)",
        case: row(
            "core3328-round-2-into-two-earlier-rounds",
            cube3328,
            &[(CUBE3328_UPRIGHT, Kind::Round, 2.0)],
            bounds(round3328_lo, round3328_hi),
        ),
    },
    Standin {
        issue: "core#3433",
        group: "F2",
        what: "a box joined flush on a loft's top, its four upright edges rounded 35, a full round of each 70 end, the rounds ending on the loft",
        case: row(
            "core3433-full-round-on-a-box-flush-on-a-loft",
            loft3433,
            &[(BOX3433_UPRIGHTS, Kind::Round, 35.0)],
            bounds(loft3433_r35_lo, loft3433_r35_hi),
        ),
    },
    Standin {
        issue: "core#3433",
        group: "F2",
        what: "the same at 25",
        case: row(
            "core3433-round-25-on-a-box-flush-on-a-loft",
            loft3433,
            &[(BOX3433_UPRIGHTS, Kind::Round, 25.0)],
            bounds(loft3433_r25_lo, loft3433_r25_hi),
        ),
    },
    Standin {
        issue: "core#3433",
        group: "F2",
        what: "one of the four edges alone at 35",
        case: row(
            "core3433-one-edge-round-35-on-a-box-flush-on-a-loft",
            loft3433,
            &[(BOX3433_ONE, Kind::Round, 35.0)],
            bounds(loft3433_one_lo, loft3433_one_hi),
        ),
    },
    Standin {
        issue: "core#3433",
        group: "F2",
        what: "control: the four edges at 3, which the report says builds",
        case: row(
            "core3433-control-round-3-on-a-box-flush-on-a-loft",
            loft3433,
            &[(BOX3433_UPRIGHTS, Kind::Round, 3.0)],
            bounds(loft3433_r3_lo, loft3433_r3_hi),
        ),
    },
    Standin {
        issue: "core#3435",
        group: "F2",
        what: "set-up check: the drafted box's top loop rounded 8.5 with mitred corners, the earlier rounds of the rows below",
        case: CaseN {
            id: "core3435-earlier-top-loop",
            body: drafted3435_box,
            alters: &[],
            asks: &[(&TOP3435, Kind::Round, R3435)],
            opts: mitred,
            expect: bounds(top3435_lo, top3435_hi),
            full: true,
        },
    },
    Standin {
        issue: "core#3435",
        group: "F2",
        what: "a drafted corner's edge and the crease of the top rounds' mitre above it rounded 8.5",
        case: row(
            "core3435-drafted-corner-round",
            drafted3435_top,
            &[(DRAFTED3435_EDGE, Kind::Round, R3435)],
            bounds(drafted3435_lo, drafted3435_hi),
        ),
    },
    Standin {
        issue: "core#3435",
        group: "F2",
        what: "the same after the far, square corner was rounded the same way",
        case: row(
            "core3435-drafted-corner-round-after-a-far-corner-round",
            drafted3435_far,
            &[(DRAFTED3435_EDGE, Kind::Round, R3435)],
            bounds(drafted3435_far_lo, drafted3435_hi),
        ),
    },
    Standin {
        issue: "core#3435",
        group: "F2",
        what: "the far, square corner's edge and its mitre's crease rounded 8.5 after the top loop",
        case: row(
            "core3435-far-corner-round",
            drafted3435_top,
            &[(&[[400.0, 250.0, 25.0]], Kind::Round, R3435)],
            bounds(far3435_lo, drafted3435_hi),
        ),
    },
    Standin {
        issue: "core#3435",
        group: "F2",
        what: "the drafted corner's round on the part moved by (400, 400, 0), where the issue says it builds: the same bounds",
        case: row(
            "core3435-drafted-corner-round-moved",
            drafted3435_top_moved,
            &[(DRAFTED3435_EDGE_MOVED, Kind::Round, R3435)],
            bounds(drafted3435_lo, drafted3435_hi),
        ),
    },
];

/// Every case of the file's tables (SX-05's sweep and SX-27's report read it).
pub(crate) fn cases() -> Vec<CaseN> {
    PART_1.iter().chain(PART_2).map(|s| s.case).collect()
}

/// Cases scx does not meet at the commit in the module doc.
const KNOWN: &[Known] = &[
    Known {
        case: "13757-wall-edge-r5-wider-than-the-wall",
        cause: "wrong: built where no round 5 fits the 4 mm wall (volume off by 1: no body). The body is valid and has the truth's 9 faces: the round's cylinder touches the back face's plane at x = -1, off the face, and meets the wall's far face in a crease; its volume, 9296.0766, is the spandrel of 5 clipped at that face, not a refusal naming 4",
        row: "I/13757-wall-edge-r5-wider-than-the-wall",
    },
    Known {
        case: "13757-wall-and-ledge-edges-r5",
        cause: "unsupported: blend_unrolled (BL16): the overflow is not built: chain 1 changes the same faces; the truth is a refusal naming the ledge's 3",
        row: "I/13757-wall-and-ledge-edges-r5",
    },
    Known {
        case: "15487-control-floor-round-inside-the-corner-radius",
        cause: "defect: the blend builds with the truth's 23 faces, healed and sound, but scx_mass::volume refuses it: Defect(StepControl) at a corner's blend face (the quarter ring of tube-centre radius 0.5)",
        row: "I/15487-control-floor-round-inside-the-corner-radius",
    },
    Known {
        case: "17221-chain-runs-over-an-earlier-round",
        cause: "defect: the blend builds with the truth's 10 faces, healed and sound, but scx_mass::volume refuses it: Defect(StepControl) at the blend face over the earlier round's top arc (the quarter ring of tube-centre radius 1)",
        row: "I/17221-chain-runs-over-an-earlier-round",
    },
    Known {
        case: "17991-junction-fillet-rolls-onto-an-earlier-round",
        cause: "unsupported: blend_unrolled (BL16): the overflow is not built: the chain is concave; the truth is the fillet rolled onto the earlier round as an S-curve",
        row: "I/17991-junction-fillet-rolls-onto-an-earlier-round",
    },
    Known {
        case: "20176-kinked-stem-foot-r1.9",
        cause: "defect: the foot round 1.9 builds with the checker's pass, but scx_mass::volume refuses it: Defect(StepControl) at a blend face; 1.5 and 1.99 measure to the closed form",
        row: "I/20176-kinked-stem-foot-r1.9",
    },
    Known {
        case: "24200-bands-overlap-by-1e-4",
        cause: "wrong: built where the issue says the size is refused (volume off by 1: no body); scx builds the two rounds' union, the body the 3e-6 and 3e-5 rows accept, not a refusal naming 0.99995",
        row: "I/24200-bands-overlap-by-1e-4",
    },
    Known {
        case: "core3321-law-round-beside-an-earlier-law-round",
        cause: "unsupported: plan_trace: a chain of ask 0: the face or its boundary is procedural (the earlier law round's face): no enclosure certifies a crossing with it",
        row: "I/core3321-law-round-beside-an-earlier-law-round",
    },
    Known {
        case: "core3321-round-over-an-earlier-law-round",
        cause: "unsupported: plan_trace: a chain of ask 0: along the edge: the station at t = 0.5 is not proved (no Newton root), on the earlier law round's top arc",
        row: "I/core3321-round-over-an-earlier-law-round",
    },
    Known {
        case: "core3321-law-round-over-an-earlier-law-round",
        cause: "unsupported: plan_trace: a chain of ask 0: along the edge: the station at t = 0.5 is not proved (no Newton root), on the earlier law round's top arc",
        row: "I/core3321-law-round-over-an-earlier-law-round",
    },
    Known {
        case: "core3328-chamfer-under-two-earlier-rounds",
        cause: "unsupported: plan_trace: a chain of ask 0: along the edge: the station at t = π/4 is not proved (residual 2.69), on the mitre's crease",
        row: "I/core3328-chamfer-under-two-earlier-rounds",
    },
    Known {
        case: "core3328-round-2-into-two-earlier-rounds",
        cause: "defect: the round builds with the checker's pass, but scx_mass::volume refuses it: Defect(StepControl) at a blend face",
        row: "I/core3328-round-2-into-two-earlier-rounds",
    },
    Known {
        case: "core3435-drafted-corner-round",
        cause: "unsupported: plan_trace: a chain of ask 0: along the edge: the station at t = 0.855 is not proved (no Newton root), on the top rounds' mitre crease",
        row: "I/core3435-drafted-corner-round",
    },
    Known {
        case: "core3435-drafted-corner-round-moved",
        cause: "unsupported: plan_trace: a chain of ask 0: along the edge: the station at t = 0.855 is not proved (no Newton root), as unmoved",
        row: "I/core3435-drafted-corner-round-moved",
    },
    Known {
        case: "core3435-far-corner-round",
        cause: "unsupported: plan_trace: a chain of ask 0: along the edge: the station at t = π/4 is not proved (no Newton root), on the top rounds' mitre crease. So core3435-drafted-corner-round-after-a-far-corner-round is not judged: its set-up is this blend",
        row: "I/core3435-far-corner-round",
    },
];

// ---- the tests ----------------------------------------------------------------------------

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
const PART_1_SPLIT: u32 = 15487;

fn number(s: &Standin) -> u32 {
    s.issue.trim_start_matches('#').parse().unwrap()
}

#[test]
fn earlier_round_reports_part_1_up_to_14073() {
    let rows: Vec<&Standin> = PART_1.iter().filter(|s| number(s) < PART_1_SPLIT).collect();
    run_part(
        &rows,
        "reported: a round meets an earlier round, part 1, #5067 to #14073",
    );
}

#[test]
fn earlier_round_reports_part_1_from_15487() {
    let rows: Vec<&Standin> = PART_1
        .iter()
        .filter(|s| number(s) >= PART_1_SPLIT)
        .collect();
    run_part(
        &rows,
        "reported: a round meets an earlier round, part 1, #15487 to #18653",
    );
}

#[test]
fn the_earlier_round_closed_forms_agree_with_a_second_derivation() {
    let close = |a: f64, b: f64, what: &str| {
        assert!(
            (a - b).abs() <= 1e-11 * b.abs().max(1.0),
            "{what}: {a} != {b}"
        );
    };
    // #5067: the rolled-over plan by the height of what the ball takes at each x, from where
    // it touches the earlier round to the right face
    let (c, p) = rollover5067();
    let ball = |x: f64| c[1] - (36.0 - (x - c[0]) * (x - c[0])).sqrt();
    let old = |x: f64| 10.0 - (100.0 - (x - 10.0) * (x - 10.0)).sqrt();
    // over the front face, x = 8 + 6 sin t keeps the integrand smooth up to the right face
    let over_front = integral(
        |t| (c[1] - 6.0 * fmath::cos(t)) * 6.0 * fmath::cos(t),
        fmath::asin(2.0 / 6.0),
        FRAC_PI_2,
    );
    let taken = integral(|x| ball(x) - old(x), p[0], 10.0) + over_front;
    close(rolled5067(), plate5067_v0() - 10.0 * taken, "#5067");
    // the touch is on the earlier round (between 180° and 270° about its centre) and the
    // ball's lowest point is above the front face
    assert!(p[0] > 0.0 && p[0] < 10.0 && p[1] > 0.0 && p[1] < 10.0);
    assert!(c[1] - 6.0 > 0.0);
    // #17991: the S-curve's section by its width at each height, from the ball to the head's
    // front (above z = 8) or to the earlier round (below)
    let (c, p) = sfillet17991();
    let left = |z: f64| c[0] + (64.0 - (z - c[1]) * (z - c[1])).sqrt();
    let right = |z: f64| {
        if z >= 8.0 {
            0.0
        } else {
            8.0 - (64.0 - (z - 8.0) * (z - 8.0)).sqrt()
        }
    };
    // beside the head's front, z = 2 + 8 sin t keeps the integrand smooth up to the underside
    let beside_front = integral(
        |t| -(c[0] + 8.0 * fmath::cos(t)) * 8.0 * fmath::cos(t),
        fmath::asin(6.0 / 8.0),
        FRAC_PI_2,
    );
    let added = integral(|z| right(z) - left(z), p[1], 8.0) + beside_front;
    close(
        sfillet17991_volume(),
        head17991_v0() + 20.0 * added,
        "#17991",
    );
    // the touch is on the earlier round's arc, and the ball stays clear of the head's front
    assert!(p[0] > 0.0 && p[0] < 8.0 && p[1] > 0.0 && p[1] < 8.0);
    assert!(left(8.0) < 0.0);
    // the plane regions: a square and a quarter disc by `region_area`
    close(
        region_area(
            [0.0, 0.0],
            &[
                Piece::To([2.0, 0.0]),
                Piece::To([2.0, 2.0]),
                Piece::To([0.0, 2.0]),
            ],
        ),
        4.0,
        "square",
    );
    close(
        region_area(
            [0.0, 0.0],
            &[
                Piece::To([3.0, 0.0]),
                Piece::Arc {
                    centre: [0.0, 0.0],
                    to: [0.0, 3.0],
                },
            ],
        ),
        9.0 * PI / 4.0,
        "quarter disc",
    );
    // #18653: the pivot about the crease by quadrature of the turned spandrel: at distance s
    // from the crease line the spandrel is r − √(r² − (r − s)²) deep, over the 7°
    let r = 2.0;
    // (with s = r (1 − cos t), so the depth is r − r sin t and ds = r sin t dt)
    let pivot = TURN
        * integral(
            |t| {
                let s = r * (1.0 - fmath::cos(t));
                s * (r - r * fmath::sin(t)) * r * fmath::sin(t)
            },
            0.0,
            FRAC_PI_2,
        );
    close(
        crease18653_r2(),
        crease18653_v0() - straight_round(r, 60.0) - pivot,
        "#18653",
    );
    close(
        spandrel_moment(r),
        spandrel_centroid(r) * spandrel(r),
        "moment",
    );
    // the crease's plan: the two edges 30 long, their end faces square to them
    let q = crease_plan();
    let len = |a: [f64; 2], b: [f64; 2]| fmath::hypot(b[0] - a[0], b[1] - a[1]);
    close(len(q[0], q[1]), 30.0, "first edge");
    close(len(q[1], q[2]), 30.0, "second edge");
    let d = |a: [f64; 2], b: [f64; 2]| [b[0] - a[0], b[1] - a[1]];
    let dot = |a: [f64; 2], b: [f64; 2]| a[0] * b[0] + a[1] * b[1];
    close(dot(d(q[1], q[2]), d(q[2], q[3])), 0.0, "square far end");
    close(dot(d(q[4], q[0]), d(q[0], q[1])), 0.0, "square near end");
    // the second edge's pick is its middle
    close(CREASE18653_EDGES[1][0], q[2][0] / 2.0, "pick x");
    close(CREASE18653_EDGES[1][1], q[2][1] / 2.0, "pick y");
    // every bounded row's bounds are ordered
    for s in PART_1 {
        if let Expect::Bounds { lo, hi } = s.case.expect {
            assert!(lo() < hi(), "{}: bounds out of order", s.case.id);
        }
    }
}

/// Part 2 runs in three tests, by issue, so none runs long (docs/02 §8.2).
fn part_2(pick: impl Fn(&Standin) -> bool) -> Vec<&'static Standin> {
    PART_2.iter().filter(|s| pick(s)).collect()
}

fn in_part_2_up_to_20176(s: &Standin) -> bool {
    ["#19788", "#19949", "#20175", "#20176"].contains(&s.issue)
}

fn in_part_2_from_20516(s: &Standin) -> bool {
    ["#20516", "#24200"].contains(&s.issue)
}

fn in_part_2_core(s: &Standin) -> bool {
    s.issue.starts_with("core#")
}

#[test]
fn earlier_round_reports_part_2_up_to_20176() {
    run_part(
        &part_2(in_part_2_up_to_20176),
        "reported: a round meets an earlier round, part 2, #19788 to #20176",
    );
}

#[test]
fn earlier_round_reports_part_2_from_20516_to_24200() {
    run_part(
        &part_2(in_part_2_from_20516),
        "reported: a round meets an earlier round, part 2, #20516 and #24200",
    );
}

#[test]
fn earlier_round_reports_part_2_core() {
    run_part(
        &part_2(in_part_2_core),
        "reported: a round meets an earlier round, part 2, core#3321 to core#3435",
    );
}

/// `½ ∮ (x dy − y dx)` along the arc about `c` of radius `r` from the angle `t0` through
/// the signed sweep `turn`.
fn green_arc_by(c: [f64; 2], r: f64, t0: f64, turn: f64) -> f64 {
    let t1 = t0 + turn;
    0.5 * (r * r * turn + c[0] * r * (fmath::sin(t1) - fmath::sin(t0))
        - c[1] * r * (fmath::cos(t1) - fmath::cos(t0)))
}

/// The rounded plan's area by Green's theorem on its lines and arcs: at each corner the
/// tangent points `R tan(|turn|/2)` back and on along the sides, the arc about the centre
/// `R` to the left of both (to the right at the dent), swept through the corner's turn.
fn stem_area_by_green(dent: f64) -> f64 {
    let p = stem_plan(dent);
    let n = p.len();
    let turns = plan_turns(&p);
    let unit = |a: [f64; 2], b: [f64; 2]| {
        let l = fmath::hypot(b[0] - a[0], b[1] - a[1]);
        [(b[0] - a[0]) / l, (b[1] - a[1]) / l]
    };
    let mut ends = Vec::new();
    let mut twice = 0.0;
    for i in 0..n {
        let (a, b, c) = (p[(i + n - 1) % n], p[i], p[(i + 1) % n]);
        let (u, v) = (unit(a, b), unit(b, c));
        let t = setback(turns[i]);
        let t_in = [b[0] - t * u[0], b[1] - t * u[1]];
        let t_out = [b[0] + t * v[0], b[1] + t * v[1]];
        let side = if turns[i] > 0.0 { 1.0 } else { -1.0 };
        let centre = [
            t_in[0] - side * STEM_R * u[1],
            t_in[1] + side * STEM_R * u[0],
        ];
        let t0 = fmath::atan2(t_in[1] - centre[1], t_in[0] - centre[0]);
        twice += 2.0 * green_arc_by(centre, STEM_R, t0, turns[i]);
        ends.push((t_in, t_out));
    }
    for i in 0..n {
        let (q, r) = (ends[i].1, ends[(i + 1) % n].0);
        twice += q[0] * r[1] - r[0] * q[1];
    }
    twice / 2.0
}

#[test]
fn the_part_2_closed_forms_agree_with_a_second_derivation() {
    let close = |a: f64, b: f64, tol: f64, what: &str| {
        assert!(
            (a - b).abs() <= tol * b.abs().max(1.0),
            "{what}: {a} != {b}"
        );
    };
    // the stems' rounded plans, by Green's theorem on their lines and arcs
    for dent in [0.0, DENT] {
        close(
            stem_area(dent),
            stem_area_by_green(dent),
            1e-12,
            "stem area",
        );
    }
    // the plain stem's corners are square; the dent turns 2 atan 0.08 and the sliver is
    // 2 R tan(atan 0.08) = 0.32 wide
    let turns = plan_turns(&stem_plan(DENT));
    close(
        turns.iter().sum::<f64>(),
        2.0 * PI,
        1e-12,
        "the turns close the loop",
    );
    let kink = turns.iter().copied().fold(0.0, f64::min);
    close(
        kink,
        -2.0 * fmath::atan2(DENT, 10.0),
        1e-12,
        "the dent's turn",
    );
    close(2.0 * setback(kink), 0.32, 1e-12, "the sliver's width");
    close(
        corner_cut(FRAC_PI_2),
        spandrel(STEM_R),
        1e-12,
        "square corner",
    );
    // the crease's overlap: ∫₀^r w(h)² dh against r³ (5/3 − π/2), with h = r − r cos t
    let r = 5.0;
    let w2 = integral(
        |t| {
            let w = r - r * fmath::sin(t);
            w * w * r * fmath::sin(t)
        },
        0.0,
        FRAC_PI_2,
    );
    close(w2, mitre_turn(r), 1e-11, "the crease's overlap");
    // the uprights' picks are the plans' corners
    for (dent, picks) in [(0.0, STEM_PLAIN_UPRIGHTS), (DENT, STEM_KINKED_UPRIGHTS)] {
        let plan = stem_plan(dent);
        assert_eq!(plan.len(), picks.len());
        for (q, p) in plan.iter().zip(picks) {
            close(p[0], q[0], 1e-15, "pick x");
            close(p[1], q[1], 1e-15, "pick y");
        }
    }
    // the bridge's bounds are ordered
    for r in [5.0, 8.0] {
        let (lo, hi) = stem_bridge(DENT, r);
        assert!(lo < hi, "bridge at {r}");
    }
    // the shaft's plan by its chords' widths, y = 10 sin t
    close(
        FLAT_ANGLE,
        fmath::atan2(6.0, 8.0),
        1e-15,
        "the flat's angle",
    );
    let shaft = 20.0
        * integral(
            |t| 2.0 * 10.0 * fmath::cos(t) * 10.0 * fmath::cos(t),
            -FRAC_PI_2,
            fmath::asin(0.6),
        );
    close(shaft20516_v0(), shaft, 1e-12, "the shaft");
    // the loft by its sections; its corner pieces outside the rounds by plain panels over a
    // split at the onset (the top's square-root end settles to fewer digits)
    close(
        loft3433_volume(),
        integral(|z| (70.0 + 0.7 * z) * (50.0 + 0.2 * z), 0.0, 100.0),
        1e-13,
        "the loft",
    );
    for r in [3.0, 25.0, 35.0] {
        let z0 = loft_outside_from(r);
        assert!(
            loft_outside(z0 - 1e-9, r) == 0.0 && z0 < 100.0,
            "onset at {r}"
        );
        // at the top the piece is the box's own corner piece, the spandrel
        close(
            loft_outside(100.0, r),
            spandrel(r),
            1e-12,
            "the top's piece",
        );
        // the other way to smooth the top's end: z = 100 − (100 − z₀) s²
        let span = 100.0 - z0;
        let other = integral(
            |s| loft_outside(100.0 - span * s * s, r) * span * 2.0 * s,
            0.0,
            1.0,
        );
        close(loft_outside_volume(r), other, 1e-10, "the loft outside");
    }
    // the drafted box by its sections
    let t = fmath::tan(DRAFT);
    close(
        drafted3435_volume(),
        integral(
            |z| (300.0 + (60.0 - z) * t) * (150.0 + (60.0 - z) * t),
            0.0,
            60.0,
        ),
        1e-13,
        "the drafted box",
    );
    close(
        DRAFTED3435_EDGE[0][0],
        100.0 - 35.0 * t,
        1e-13,
        "the drafted edge's pick",
    );
    close(
        DRAFTED3435_EDGE_MOVED[0][0],
        500.0 - 35.0 * t,
        1e-13,
        "the moved pick",
    );
    // core#3321's law, its section's integral
    close(
        law3321(),
        integral(|z| spandrel(3.0 - z / 20.0), 0.0, 20.0),
        1e-13,
        "the law",
    );
    // every bounded row's bounds are ordered
    for s in PART_2 {
        if let Expect::Bounds { lo, hi } = s.case.expect {
            assert!(lo() < hi(), "{}: bounds out of order", s.case.id);
        }
    }
}

#[test]
fn every_row_names_its_issue_and_every_known_entry_covers_a_case() {
    let mut seen = std::collections::BTreeSet::new();
    assert_eq!(cases().len(), PART_1.len() + PART_2.len());
    for s in PART_1.iter().chain(PART_2) {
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
        assert_eq!(s.group, "F2", "{}", s.case.id);
        assert!(!s.what.is_empty(), "{}", s.case.id);
    }
    // every part 2 row is in one of its three tests, once
    for s in PART_2 {
        let tests = [
            in_part_2_up_to_20176(s),
            in_part_2_from_20516(s),
            in_part_2_core(s),
        ];
        assert_eq!(
            tests.iter().filter(|&&t| t).count(),
            1,
            "{}: not in exactly one test",
            s.case.id
        );
    }
    let unused: Vec<&str> = KNOWN
        .iter()
        .filter(|k| !PART_1.iter().chain(PART_2).any(|s| k.covers(s.case.id)))
        .map(|k| k.case)
        .collect();
    assert!(
        unused.is_empty(),
        "known entries that cover no case: {unused:?}"
    );
}
