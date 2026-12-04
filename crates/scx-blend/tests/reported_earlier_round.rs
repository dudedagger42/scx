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
//! #16936 #17221 #17991 #18653).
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

use scx_blend::BlendOptions;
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
    ball_corner, integral, ring_chamfer, ring_round, spandrel, spandrel_centroid, spandrel_moment,
    straight_chamfer, straight_round, wedge_spandrel,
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

/// Every case of the file's tables (SX-05's sweep and SX-27's report read it).
pub(crate) fn cases() -> Vec<CaseN> {
    PART_1.iter().map(|s| s.case).collect()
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

#[test]
fn every_part_1_row_names_its_issue_and_every_known_entry_covers_a_case() {
    let mut seen = std::collections::BTreeSet::new();
    assert_eq!(cases().len(), PART_1.len());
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
        assert_eq!(s.group, "F2", "{}", s.case.id);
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
