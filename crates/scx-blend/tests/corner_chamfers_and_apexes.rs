// Written for solidcorex. Apache-2.0.
//! The blend suite's family C, chamfer corners and apexes (plan 3.6, piece SX-07): three
//! chamfers at a box corner, mitred and faceted, of equal, unequal and two distances; two
//! chamfers at a square turn; a chamfer on a cone's rim; four and six rounds or chamfers at a
//! pyramid's apex; and two rows plan 3.6 lets build or be refused by name (a hip roof's hips
//! and ridge, three of a pyramid's four slant edges). The chamfer corners, the apex
//! chamfers and the apex rounds also run with a split near the corner (`-strip-in`,
//! `-through-vertex`, `-arm-cut-near`), each judged the same as its unsplit row (I3).
//!
//! Recipes are synthetic, written for scx from the blend-track split suite's corner rows; no
//! reporter file or measurement is in any case. Every truth is a closed form or a convex
//! polytope's volume from the body's planes and the chamfers' planes ([`convex_volume`]),
//! never a kernel's output:
//!
//! - an equal chamfer `d` on a straight edge between two plane faces is the plane through its
//!   two rails, each `d` into its face square to the edge (scx's `chamfer_apex.rs` and
//!   `cone_chamfer.rs` measure a chamfer so), and `Chamfer::Distances` puts the first
//!   distance on its `along` face; a mitred corner of chamfers on a convex polyhedron
//!   ([`ChamferCorner::Mitre`]: "each chamfer's plane runs on until it meets the others") is
//!   the polytope of the body's planes and the chamfers' ([`chamfer_plane`]);
//! - a chamfer on a cone's rim is its section's triangle turned about the axis (Pappus);
//! - a round `r` on a straight edge of interior dihedral angle `θ` takes the section
//!   `A_θ(r) = r² (cot(θ/2) − (π − θ)/2)` (the kite of the two tangent lines `t = r cot(θ/2)`
//!   long, less the arc's sector of angle `π − θ`; `θ = π/2` gives the spandrel). Its rounds'
//!   [`RoundBounds`] are closed-form bounds: the straight sections where nothing else reaches,
//!   and every removed point inside the sector of radius `t` about some edge or near a vertex.
//!
//! **Measured at** scx `2b14edd0aa518ce52554b3fdd6845d3310245911` (main, 2026-12-05):
//! `KNOWN` is what failed there.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendOptions, ChamferCorner};
use scx_brep::Brep;
use scx_brep::op::Scratch;
use scx_mass::{MassSpec, RelAccuracy, face_area, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::Point3;
use scx_testkit::relations::{self, Known};

use crate::suite::alter::Alter;
use crate::suite::bodies::{Base, Build, base};
use crate::suite::judge::{
    CaseN, Class, Expect, Invariant, Tally, Verdict, any_order, table_n, twice,
};
use crate::suite::run::{BUDGET, Kind, Outcome, asks, blend_raw, mm, run, vol, with_cx};
use crate::suite::truth::{chamfer_facet3, chamfer_mitre3, convex_volume, straight_chamfer};

type V3 = [f64; 3];

fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn scale(a: V3, k: f64) -> V3 {
    [a[0] * k, a[1] * k, a[2] * k]
}

fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: V3, b: V3) -> V3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn unit(a: V3) -> V3 {
    scale(a, 1.0 / dot(a, a).sqrt())
}

/// The plane of a chamfer on the straight edge through `q` between the faces of outward unit
/// normals `na` and `nb`: through the rail `da` into face A and the rail `db` into face B,
/// each square to the edge. In face A the direction square to the edge and away from face B
/// is `−nb` less its part along `na`. Returns `(n, c)`, the kept side `n · x <= c`.
fn chamfer_plane(na: V3, nb: V3, q: V3, da: f64, db: f64) -> (V3, f64) {
    let into = |n: V3, m: V3| unit(add(scale(m, -1.0), scale(n, dot(n, m))));
    let pa = add(q, scale(into(na, nb), da));
    let pb = add(q, scale(into(nb, na), db));
    let mut n = cross(cross(na, nb), sub(pb, pa));
    if dot(n, add(na, nb)) < 0.0 {
        n = scale(n, -1.0);
    }
    (n, dot(n, pa))
}

// ---- the box corner (`Base::Corner3`): the block [0, 40] × [0, 30] × [0, 20], corner (0, 0, 20)

const TOP_N: V3 = [0.0, 0.0, 1.0];
const FRONT_N: V3 = [0.0, -1.0, 0.0];
const LEFT_N: V3 = [-1.0, 0.0, 0.0];
const CORNER: V3 = [0.0, 0.0, 20.0];

/// The block as half-spaces.
const BLOCK: [(V3, f64); 6] = [
    ([-1.0, 0.0, 0.0], 0.0),
    ([1.0, 0.0, 0.0], 40.0),
    ([0.0, -1.0, 0.0], 0.0),
    ([0.0, 1.0, 0.0], 30.0),
    ([0.0, 0.0, -1.0], 0.0),
    ([0.0, 0.0, 1.0], 20.0),
];
const BLOCK_BOUND: [V3; 2] = [[-1.0, -1.0, -1.0], [41.0, 31.0, 21.0]];

/// A point on the top's edge along x, on the top's edge along y and on the upright.
const ALONG_X: V3 = [20.0, 0.0, 20.0];
const ALONG_Y: V3 = [0.0, 15.0, 20.0];
const UPRIGHT: V3 = [0.0, 0.0, 10.0];
const TOP_AT: V3 = [20.0, 15.0, 20.0];

/// The block's planes with `extra`, clipped.
fn block_less(extra: &[(V3, f64)]) -> f64 {
    let mut planes = BLOCK.to_vec();
    planes.extend_from_slice(extra);
    convex_volume(&planes, BLOCK_BOUND)
}

fn corner3() -> Result<Brep, String> {
    base(Base::Corner3, Build::Direct)
}

fn plain() -> BlendOptions {
    BlendOptions::default()
}

fn facet() -> BlendOptions {
    BlendOptions {
        chamfer_corner: ChamferCorner::Facet,
        ..BlendOptions::default()
    }
}

/// Three chamfers `4`, mitred: each runs its edge's whole length (40, 30, 20) and the three
/// prisms' overlap over the corner, `3d³/4`, is given back ([`chamfer_mitre3`]).
fn chamfer3_mitre() -> f64 {
    24000.0 - straight_chamfer(4.0, 4.0, 90.0) + chamfer_mitre3(4.0)
}

/// As [`chamfer3_mitre`] with the facet through the rails' crossings, `d³/12` more taken.
fn chamfer3_facet() -> f64 {
    24000.0 - straight_chamfer(4.0, 4.0, 90.0) + chamfer_facet3(4.0)
}

/// Chamfers 1 on the top's x edge, 2 on its y edge and 2.5 on the upright, mitred: the
/// polytope of the block's planes and the three chamfers'. (2.5 < 1 + 2, so the upright's
/// chamfer closes against the other two: scx's `too_large.rs` refuses 3 past 1 + 2.)
fn chamfer3_unequal() -> f64 {
    block_less(&[
        chamfer_plane(TOP_N, FRONT_N, CORNER, 1.0, 1.0),
        chamfer_plane(TOP_N, LEFT_N, CORNER, 2.0, 2.0),
        chamfer_plane(LEFT_N, FRONT_N, CORNER, 2.5, 2.5),
    ])
}

/// Two distances on the top's two edges, 4 along the top and 2.5 down the side, and an equal
/// 3 on the upright, mitred.
fn chamfer3_two_distance() -> f64 {
    block_less(&[
        chamfer_plane(TOP_N, FRONT_N, CORNER, 4.0, 2.5),
        chamfer_plane(TOP_N, LEFT_N, CORNER, 4.0, 2.5),
        chamfer_plane(LEFT_N, FRONT_N, CORNER, 3.0, 3.0),
    ])
}

/// Two chamfers 4 at the square turn on the top, the upright left sharp: their planes meet on
/// the line from (0, 0, 16) to (4, 4, 20) (scx's `chamfer_corner.rs` mitre of a turn).
fn chamfer_turn() -> f64 {
    block_less(&[
        chamfer_plane(TOP_N, FRONT_N, CORNER, 4.0, 4.0),
        chamfer_plane(TOP_N, LEFT_N, CORNER, 4.0, 4.0),
    ])
}

// ---- the cone

/// The frustum about z from radius 15 at z = 0 to 10 at z = 12.
fn cone() -> Result<Brep, String> {
    let body = with_cx(|cx| scx_make::cone(&Frame::WORLD, [mm(15.0), mm(10.0)], mm(12.0), cx))
        .map_err(|e| format!("cone: {e:?}"))?
        .body;
    checked(body, 1900.0 * PI)
}

/// An equal chamfer `d = 2` on the frustum's top rim. In the half-plane `(ρ, z)` the rim is
/// the corner (10, 12); the top runs from it along `u1 = (−1, 0)` and the wall along
/// `u2 = (5, −12)/13`. The chamfer cuts the triangle `corner, corner + d u1, corner + d u2`
/// of area `d² |u1 × u2| / 2 = 6 d²/13`, its centroid at `ρ = 10 + d (−1 + 5/13)/3 =
/// 10 − 8d/39`; turned a whole turn (Pappus), `2π (10 − 8d/39) 6d²/13` is taken from the
/// frustum's `π h (R² + R r + r²)/3 = 1900π`. (Plan 3.6 asks only bounds here; the section
/// is exact, as scx's `cone_chamfer.rs` has it, so the row holds the closed form.)
fn cone_chamfer() -> f64 {
    let d = 2.0;
    1900.0 * PI - 2.0 * PI * (10.0 - 8.0 * d / 39.0) * (6.0 * d * d / 13.0)
}

// ---- the pyramids and the hip roof

/// `body`, its volume checked against `want` to `1e-12` relative.
fn checked(body: Brep, want: f64) -> Result<Brep, String> {
    let v = vol(&body)?;
    if (v - want).abs() > 1e-12 * want {
        return Err(format!("the body measures {v}, not {want}"));
    }
    Ok(body)
}

/// The polyhedron of `corners` and `rings` (counter-clockwise from outside), checked against
/// `want`.
fn poly(corners: &[V3], rings: &[Vec<usize>], want: f64) -> Result<Brep, String> {
    let pts: Vec<Point3> = corners
        .iter()
        .map(|q| Point3::new(q[0], q[1], q[2]))
        .collect();
    let body = with_cx(|cx| scx_make::polyhedron(&pts, rings, cx))
        .map_err(|e| format!("polyhedron: {e:?}"))?
        .body;
    checked(body, want)
}

/// A right pyramid on a regular polygon about z: its base corners counter-clockwise from
/// above, its apex over the origin.
struct Pyramid {
    corners: Vec<[f64; 2]>,
    h: f64,
}

impl Pyramid {
    /// The square pyramid, base 40 (corners (±20, ±20)), height 30.
    fn square() -> Self {
        Self {
            corners: vec![[20.0, 20.0], [-20.0, 20.0], [-20.0, -20.0], [20.0, -20.0]],
            h: 30.0,
        }
    }

    /// The hexagonal pyramid, side 15 (a corner at (15, 0)), height 25.
    fn hex() -> Self {
        let s = 7.5 * 3f64.sqrt();
        Self {
            corners: vec![
                [15.0, 0.0],
                [7.5, s],
                [-7.5, s],
                [-15.0, 0.0],
                [-7.5, -s],
                [7.5, -s],
            ],
            h: 25.0,
        }
    }

    fn n(&self) -> usize {
        self.corners.len()
    }

    fn corner(&self, k: usize) -> V3 {
        let c = self.corners[k % self.n()];
        [c[0], c[1], 0.0]
    }

    fn apex(&self) -> V3 {
        [0.0, 0.0, self.h]
    }

    /// The base's area by the shoelace sum, and the pyramid's volume, a third of it times
    /// the height.
    fn volume(&self) -> f64 {
        let area: f64 = (0..self.n())
            .map(|k| {
                let (a, b) = (self.corner(k), self.corner(k + 1));
                a[0] * b[1] - b[0] * a[1]
            })
            .sum::<f64>()
            / 2.0;
        area * self.h / 3.0
    }

    /// The side `k`'s outward unit normal and offset: the face of corners `k`, `k + 1` and
    /// the apex.
    fn side(&self, k: usize) -> (V3, f64) {
        let (a, b) = (self.corner(k), self.corner(k + 1));
        let n = unit(cross(sub(b, a), sub(self.apex(), a)));
        (n, dot(n, a))
    }

    /// Its planes: the base and the sides.
    fn planes(&self) -> Vec<(V3, f64)> {
        let mut out = vec![([0.0, 0.0, -1.0], 0.0)];
        out.extend((0..self.n()).map(|k| self.side(k)));
        out
    }

    /// The box about it.
    fn bound(&self) -> [V3; 2] {
        let w = self
            .corners
            .iter()
            .fold(0f64, |m, c| m.max(c[0].abs()).max(c[1].abs()))
            + 1.0;
        [[-w, -w, -1.0], [w, w, self.h + 1.0]]
    }

    fn body(&self) -> Result<Brep, String> {
        let n = self.n();
        let mut corners: Vec<V3> = (0..n).map(|k| self.corner(k)).collect();
        corners.push(self.apex());
        let mut rings: Vec<Vec<usize>> = vec![(0..n).rev().collect()];
        rings.extend((0..n).map(|k| vec![k, (k + 1) % n, n]));
        poly(&corners, &rings, self.volume())
    }

    /// The slant edge `k` (from corner `k` to the apex) as a rounded arm: between sides
    /// `k − 1` and `k`; its base end's allowance `t / sin ε + t` (`ε` its elevation: a
    /// section `s` up the edge stays clear of the base once `s sin ε >= t`), its apex end's
    /// `reach + t`.
    fn arm(&self, k: usize, r: f64, reach: f64) -> Arm {
        let (na, _) = self.side(k + self.n() - 1);
        let (nb, _) = self.side(k);
        let e = sub(self.apex(), self.corner(k));
        let len = dot(e, e).sqrt();
        let arm = Arm::new(len, PI - fmath::acos(dot(na, nb)), r);
        let t = arm.t;
        arm.ends([t * len / self.h + t, reach + t])
    }

    /// How far from the apex its vertex blend of rounds `r` reaches: the apex to the ball
    /// `r` from every side (on the axis, `(c_k − r)/n_z` high for each side `n · x <= c`),
    /// and the ball's radius.
    fn apex_reach(&self, r: f64) -> f64 {
        let (n, c) = self.side(0);
        self.h - (c - r) / n[2] + r
    }

    /// Bounds of rounds `r` on the slant edges `edges`, the apex blend reaching `factor`
    /// times [`Pyramid::apex_reach`]. The part of the pyramid within `ρ` of the apex lies in
    /// the top pyramid of height `ρ`, `V (ρ/h)³`.
    fn round_bounds(&self, r: f64, edges: &[usize], factor: f64) -> (f64, f64) {
        let reach = factor * self.apex_reach(r);
        let arms: Vec<Arm> = edges.iter().map(|&k| self.arm(k, r, reach)).collect();
        let v = self.volume();
        RoundBounds {
            v0: v,
            arms,
            vertices: v * fmath::powi((reach / self.h).min(1.0), 3),
        }
        .get()
    }

    /// Equal chamfers `d` on every slant edge, mitred: the polytope of the pyramid's planes
    /// and one chamfer plane per slant edge.
    fn chamfered(&self, d: f64) -> f64 {
        let mut planes = self.planes();
        for k in 0..self.n() {
            let (na, _) = self.side(k + self.n() - 1);
            let (nb, _) = self.side(k);
            planes.push(chamfer_plane(na, nb, self.apex(), d, d));
        }
        convex_volume(&planes, self.bound())
    }
}

/// One rounded straight edge for [`RoundBounds`].
struct Arm {
    /// Its length.
    len: f64,
    /// Its interior dihedral angle.
    theta: f64,
    /// The tangent lines' length, `r cot(θ/2)`: every point of the round's section lies
    /// within it of the edge.
    t: f64,
    /// The round's section, `A_θ(r) = r² (cot(θ/2) − (π − θ)/2)`.
    section: f64,
    /// How far from each end the round may differ from its straight section.
    ends: [f64; 2],
}

impl Arm {
    fn new(len: f64, theta: f64, r: f64) -> Self {
        let cot = 1.0 / fmath::tan(theta / 2.0);
        Self {
            len,
            theta,
            t: r * cot,
            section: r * r * (cot - (PI - theta) / 2.0),
            ends: [0.0; 2],
        }
    }

    fn ends(mut self, ends: [f64; 2]) -> Self {
        self.ends = ends;
        self
    }
}

/// Bounds of rounds on straight edges of a convex polyhedron of volume `v0`:
///
/// - **hi**: each round takes at least its straight section along the part of its edge
///   farther than its end allowances from the ends, `v0 − Σ A_θ (L − m₀ − m₁)`;
/// - **lo**: every point a round takes lies within its tangent length `t` of its edge (inside
///   the faces' wedge, the sector `θ t²/2`) along the edge stretched by the allowances, or
///   within a vertex blend's reach (`vertices`, the volume allowed for them):
///   `v0 − Σ θ t²/2 (L + m₀ + m₁) − vertices`.
struct RoundBounds {
    v0: f64,
    arms: Vec<Arm>,
    vertices: f64,
}

impl RoundBounds {
    fn get(&self) -> (f64, f64) {
        let lo = self.v0
            - self
                .arms
                .iter()
                .map(|a| a.theta * a.t * a.t / 2.0 * (a.len + a.ends[0] + a.ends[1]))
                .sum::<f64>()
            - self.vertices;
        let hi = self.v0
            - self
                .arms
                .iter()
                .map(|a| a.section * (a.len - a.ends[0] - a.ends[1]).max(0.0))
                .sum::<f64>();
        (lo, hi)
    }
}

fn square_pyramid() -> Result<Brep, String> {
    Pyramid::square().body()
}

fn hex_pyramid() -> Result<Brep, String> {
    Pyramid::hex().body()
}

fn square_round_lo() -> f64 {
    Pyramid::square().round_bounds(3.0, &[0, 1, 2, 3], 1.0).0
}

fn square_round_hi() -> f64 {
    Pyramid::square().round_bounds(3.0, &[0, 1, 2, 3], 1.0).1
}

/// Three of the four: the apex corner is no ball, so its blend (a setback and fill, or a
/// crowded corner) is allowed twice the one ball's reach. The factor is an allowance, not a
/// derived bound: a body below `lo` is reported for a look, and a right body there would
/// call for a wider allowance, never for a `KNOWN` line.
fn three_of_four_lo() -> f64 {
    Pyramid::square().round_bounds(3.0, &[0, 1, 2], 2.0).0
}

fn three_of_four_hi() -> f64 {
    Pyramid::square().round_bounds(3.0, &[0, 1, 2], 2.0).1
}

fn hex_round_lo() -> f64 {
    Pyramid::hex().round_bounds(2.0, &[0, 1, 2, 3, 4, 5], 1.0).0
}

fn hex_round_hi() -> f64 {
    Pyramid::hex().round_bounds(2.0, &[0, 1, 2, 3, 4, 5], 1.0).1
}

fn square_chamfer() -> f64 {
    Pyramid::square().chamfered(3.0)
}

fn hex_chamfer() -> f64 {
    Pyramid::hex().chamfered(2.0)
}

/// The hip roof: base 40 × 24 on z = 0, its ridge from (12, 12, 12) to (28, 12, 12), every
/// roof plane at 45°. Its volume, the middle prism `144 · 16` and the two ends, each
/// `∫₀¹² (24x − x²) dx = 1152` (at `x` from an end the section is `z <= min(x, y, 24 − y)`),
/// is 4608.
fn hip_roof() -> Result<Brep, String> {
    let corners = [
        [0.0, 0.0, 0.0],
        [40.0, 0.0, 0.0],
        [40.0, 24.0, 0.0],
        [0.0, 24.0, 0.0],
        [12.0, 12.0, 12.0],
        [28.0, 12.0, 12.0],
    ];
    let rings = vec![
        vec![0, 3, 2, 1],
        vec![0, 1, 5, 4],
        vec![2, 3, 4, 5],
        vec![3, 0, 4],
        vec![1, 2, 5],
    ];
    poly(&corners, &rings, 4608.0)
}

/// Rounds `r = 2` on the hip roof's four hips and its ridge. A hip is `12√3` long between
/// roof planes at 120° (normals `(0, −1, 1)/√2` and `(−1, 0, 1)/√2`), its elevation
/// `asin(1/√3)`; the ridge is 16 long at 90°. The ball `r` from the three planes at a ridge
/// end lies `r√2` below it (from `y − z = 24 − y − z = x − z = r√2` at the end x = 12), so a
/// ridge end's blend reaches `ρ = r (√2 + 1)`; each is allowed the ball `4πρ³/3`.
fn hip_bounds() -> (f64, f64) {
    let r = 2.0;
    let reach = r * (2f64.sqrt() + 1.0);
    let hip = |_| {
        let a = Arm::new(12.0 * 3f64.sqrt(), 2.0 * PI / 3.0, r);
        let t = a.t;
        a.ends([t * 3f64.sqrt() + t, reach + t])
    };
    let mut arms: Vec<Arm> = (0..4).map(hip).collect();
    let ridge = Arm::new(16.0, PI / 2.0, r);
    let t = ridge.t;
    arms.push(ridge.ends([reach + t; 2]));
    RoundBounds {
        v0: 4608.0,
        arms,
        vertices: 2.0 * 4.0 * PI * reach * reach * reach / 3.0,
    }
    .get()
}

fn hip_lo() -> f64 {
    hip_bounds().0
}

fn hip_hi() -> f64 {
    hip_bounds().1
}

// ---- the rows

/// A point on each slant edge of the square pyramid (its middle), corner 0 = (20, 20) first.
const SQUARE_SLANTS: [V3; 4] = [
    [10.0, 10.0, 15.0],
    [-10.0, 10.0, 15.0],
    [-10.0, -10.0, 15.0],
    [10.0, -10.0, 15.0],
];

/// The middle of each slant edge of the hexagonal pyramid (`3.75 √3 = 6.495...`).
const HEX_SLANTS: [V3; 6] = [
    [7.5, 0.0, 12.5],
    [3.75, 6.495190528383289, 12.5],
    [-3.75, 6.495190528383289, 12.5],
    [-7.5, 0.0, 12.5],
    [-3.75, -6.495190528383289, 12.5],
    [3.75, -6.495190528383289, 12.5],
];

/// The hip roof's four hips and its ridge.
const HIP_EDGES: [V3; 5] = [
    [6.0, 6.0, 6.0],
    [6.0, 18.0, 6.0],
    [34.0, 6.0, 6.0],
    [34.0, 18.0, 6.0],
    [20.0, 12.0, 12.0],
];

/// The corner's splits of the box's top (size 4): a strip `0.5 × 4` from the x edge, across
/// both bands; a line from the corner at 30° to the x edge; the x edge cut `0.5 × 4` from the
/// corner.
const BOX_STRIP_IN: [Alter; 1] = [Alter::Plane {
    face_at: TOP_AT,
    origin: [0.0, 2.0, 0.0],
    normal: [0.0, 1.0, 0.0],
}];
const BOX_THROUGH_VERTEX: [Alter; 1] = [Alter::Plane {
    face_at: TOP_AT,
    origin: CORNER,
    normal: [-0.5, 0.8660254037844386, 0.0],
}];
const BOX_ARM_CUT_NEAR: [Alter; 1] = [Alter::Edge {
    edge_at: ALONG_X,
    at: [2.0, 0.0, 20.0],
}];

/// A point inside the square pyramid's side `3x + 2z = 60`, one of the two faces of the slant
/// edge through (10, 10, 15).
const SIDE_AT: V3 = [18.0, -10.0, 3.0];

/// The square pyramid's splits near the apex, on that side and that edge (size 3), with
/// `u = (4, −13, −6)/√221` the side's direction square to the edge, away from it, and
/// `e = (2, 2, −3)/√17` the edge's from the apex: a strip, the plane square to the side
/// through the line `1.5 u` from the edge (origin `apex + 1.5 u`); a line from the apex at
/// 30° to the edge, `cos 30° e + sin 30° u` (the plane's normal that line × `(3, 0, 2)`); the
/// edge cut at `apex + 1.5 e`. Decimals to the last place: a split need only lie in the band.
const APEX_STRIP_IN: [Alter; 1] = [Alter::Plane {
    face_at: SIDE_AT,
    origin: [0.4036036763977875, -1.3117119482928092, 29.394594485403317],
    normal: [4.0, -13.0, -6.0],
}];
const APEX_THROUGH_VERTEX: [Alter; 1] = [Alter::Plane {
    face_at: SIDE_AT,
    origin: [0.0, 0.0, 30.0],
    normal: [
        -0.03430658177840018,
        -3.6050207960498257,
        0.05145987266760027,
    ],
}];
const APEX_ARM_CUT_NEAR: [Alter; 1] = [Alter::Edge {
    edge_at: [10.0, 10.0, 15.0],
    at: [0.7276068751089989, 0.7276068751089989, 28.9085896873365],
}];

const CHAMFER3: &[(&[V3], Kind, f64)] = &[(&[ALONG_X, ALONG_Y, UPRIGHT], Kind::Chamfer, 4.0)];

/// A row of every kind here.
const fn row(
    id: &'static str,
    body: fn() -> Result<Brep, String>,
    alters: &'static [Alter],
    asks: &'static [(&'static [V3], Kind, f64)],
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

const SQUARE_ROUND: &[(&[V3], Kind, f64)] = &[(&SQUARE_SLANTS, Kind::Round, 3.0)];
const SQUARE_CHAMFER: &[(&[V3], Kind, f64)] = &[(&SQUARE_SLANTS, Kind::Chamfer, 3.0)];
const SQUARE_ROUND_BOUNDS: Expect = Expect::Bounds {
    lo: square_round_lo,
    hi: square_round_hi,
};

/// The family's rows.
const CASES: &[CaseN] = &[
    // chamfers at the box corner, mitred and faceted, and their splits
    row(
        "chamfer3-mitre",
        corner3,
        &[],
        CHAMFER3,
        plain,
        Expect::Volume {
            mm3: chamfer3_mitre,
            faces: 9,
        },
    ),
    row(
        "chamfer3-facet",
        corner3,
        &[],
        CHAMFER3,
        facet,
        Expect::Volume {
            mm3: chamfer3_facet,
            faces: 10,
        },
    ),
    row(
        "chamfer3-mitre-strip-in",
        corner3,
        &BOX_STRIP_IN,
        CHAMFER3,
        plain,
        Expect::Same {
            of: "chamfer3-mitre",
        },
    ),
    row(
        "chamfer3-mitre-through-vertex",
        corner3,
        &BOX_THROUGH_VERTEX,
        CHAMFER3,
        plain,
        Expect::Same {
            of: "chamfer3-mitre",
        },
    ),
    row(
        "chamfer3-mitre-arm-cut-near",
        corner3,
        &BOX_ARM_CUT_NEAR,
        CHAMFER3,
        plain,
        Expect::Same {
            of: "chamfer3-mitre",
        },
    ),
    row(
        "chamfer3-facet-strip-in",
        corner3,
        &BOX_STRIP_IN,
        CHAMFER3,
        facet,
        Expect::Same {
            of: "chamfer3-facet",
        },
    ),
    row(
        "chamfer3-facet-through-vertex",
        corner3,
        &BOX_THROUGH_VERTEX,
        CHAMFER3,
        facet,
        Expect::Same {
            of: "chamfer3-facet",
        },
    ),
    row(
        "chamfer3-facet-arm-cut-near",
        corner3,
        &BOX_ARM_CUT_NEAR,
        CHAMFER3,
        facet,
        Expect::Same {
            of: "chamfer3-facet",
        },
    ),
    // unequal and two-distance chamfers at the box corner, and a turn of two
    row(
        "chamfer3-1-2-2.5",
        corner3,
        &[],
        &[
            (&[ALONG_X], Kind::Chamfer, 1.0),
            (&[ALONG_Y], Kind::Chamfer, 2.0),
            (&[UPRIGHT], Kind::Chamfer, 2.5),
        ],
        plain,
        Expect::Volume {
            mm3: chamfer3_unequal,
            faces: 9,
        },
    ),
    row(
        "chamfer3-two-distance",
        corner3,
        &[],
        &[
            (
                &[ALONG_X, ALONG_Y],
                Kind::Chamfer2 {
                    second: 0.625,
                    along: [1.0, 1.0, 0.0],
                },
                4.0,
            ),
            (&[UPRIGHT], Kind::Chamfer, 3.0),
        ],
        plain,
        Expect::Volume {
            mm3: chamfer3_two_distance,
            faces: 9,
        },
    ),
    row(
        "chamfer-turn",
        corner3,
        &[],
        &[(&[ALONG_X, ALONG_Y], Kind::Chamfer, 4.0)],
        plain,
        Expect::Volume {
            mm3: chamfer_turn,
            faces: 8,
        },
    ),
    // a chamfer on a cone's rim (a point on the top rim off its vertex at angle 0)
    row(
        "chamfer-cone-rim",
        cone,
        &[],
        &[(&[[0.0, 10.0, 12.0]], Kind::Chamfer, 2.0)],
        plain,
        Expect::Volume {
            mm3: cone_chamfer,
            faces: 4,
        },
    ),
    // chamfers at a pyramid's apex, and their splits
    row(
        "apex4-pyramid-chamfer",
        square_pyramid,
        &[],
        SQUARE_CHAMFER,
        plain,
        Expect::Volume {
            mm3: square_chamfer,
            faces: 9,
        },
    ),
    row(
        "apex4-pyramid-chamfer-strip-in",
        square_pyramid,
        &APEX_STRIP_IN,
        SQUARE_CHAMFER,
        plain,
        Expect::Same {
            of: "apex4-pyramid-chamfer",
        },
    ),
    row(
        "apex4-pyramid-chamfer-through-vertex",
        square_pyramid,
        &APEX_THROUGH_VERTEX,
        SQUARE_CHAMFER,
        plain,
        Expect::Same {
            of: "apex4-pyramid-chamfer",
        },
    ),
    row(
        "apex4-pyramid-chamfer-arm-cut-near",
        square_pyramid,
        &APEX_ARM_CUT_NEAR,
        SQUARE_CHAMFER,
        plain,
        Expect::Same {
            of: "apex4-pyramid-chamfer",
        },
    ),
    row(
        "apex6-hex-pyramid-chamfer",
        hex_pyramid,
        &[],
        &[(&HEX_SLANTS, Kind::Chamfer, 2.0)],
        plain,
        Expect::Volume {
            mm3: hex_chamfer,
            faces: 13,
        },
    ),
    // rounds at a pyramid's apex on one ball, and their splits
    row(
        "apex4-square-pyramid-round",
        square_pyramid,
        &[],
        SQUARE_ROUND,
        plain,
        SQUARE_ROUND_BOUNDS,
    ),
    row(
        "apex4-square-pyramid-round-strip-in",
        square_pyramid,
        &APEX_STRIP_IN,
        SQUARE_ROUND,
        plain,
        Expect::Same {
            of: "apex4-square-pyramid-round",
        },
    ),
    row(
        "apex4-square-pyramid-round-through-vertex",
        square_pyramid,
        &APEX_THROUGH_VERTEX,
        SQUARE_ROUND,
        plain,
        Expect::Same {
            of: "apex4-square-pyramid-round",
        },
    ),
    row(
        "apex4-square-pyramid-round-arm-cut-near",
        square_pyramid,
        &APEX_ARM_CUT_NEAR,
        SQUARE_ROUND,
        plain,
        Expect::Same {
            of: "apex4-square-pyramid-round",
        },
    ),
    row(
        "apex6-hex-pyramid-round",
        hex_pyramid,
        &[],
        &[(&HEX_SLANTS, Kind::Round, 2.0)],
        plain,
        Expect::Bounds {
            lo: hex_round_lo,
            hi: hex_round_hi,
        },
    ),
];

/// A row that may build within its bounds or be refused by one of `names` (kind `Refused` or
/// `Unsupported`: the plan's "refused by name"): either is right. Anything else (a defect, a
/// body off its bounds, another refusal) is judged as its row.
struct Either {
    case: CaseN,
    names: &'static [&'static str],
}

/// The rows plan 3.6 lets build or be refused by name. The hip roof's picks are its four hips
/// and its ridge (the plan's "four hip edges at one ridge end and the ridge" names more hips
/// than one ridge end has): each ridge end is a corner of three rounds, which has one ball, so
/// the row is two such corners joined by the ridge round, its acceptance of
/// `blend_split_apex` the plan's. Three of a pyramid's four slant edges leave a vertex of four
/// edges with no one ball.
const EITHER: &[Either] = &[
    Either {
        case: row(
            "apex4-hip-roof-round",
            hip_roof,
            &[],
            &[(&HIP_EDGES, Kind::Round, 2.0)],
            plain,
            Expect::Bounds {
                lo: hip_lo,
                hi: hip_hi,
            },
        ),
        names: &["blend_split_apex"],
    },
    Either {
        case: row(
            "apex4-three-of-four",
            square_pyramid,
            &[],
            &[(
                &[SQUARE_SLANTS[0], SQUARE_SLANTS[1], SQUARE_SLANTS[2]],
                Kind::Round,
                3.0,
            )],
            plain,
            Expect::Bounds {
                lo: three_of_four_lo,
                hi: three_of_four_hi,
            },
        ),
        names: &["blend_crowded", "blend_via_setback"],
    },
];

/// A symmetry row: its id, body, picks, radius, the order of its turn and the base's
/// circumradius.
type Symmetric = (
    &'static str,
    fn() -> Result<Brep, String>,
    &'static [V3],
    f64,
    usize,
    f64,
);

/// The rows whose body is judged for its symmetry too: the rounds of every slant edge turn
/// into themselves by a `1/n` turn about the axis.
const SYMMETRIC: &[Symmetric] = &[
    (
        "apex4-square-pyramid-round-quarter-turn",
        square_pyramid,
        &SQUARE_SLANTS,
        3.0,
        4,
        28.284271247461902,
    ),
    (
        "apex6-hex-pyramid-round-sixth-turn",
        hex_pyramid,
        &HEX_SLANTS,
        2.0,
        6,
        15.0,
    ),
];

/// The rows of the family that are tables (not the symmetry checks): what the suite's
/// report (`suite_report`) and the sized-refusal sweep read.
pub(crate) fn cases() -> Vec<CaseN> {
    CASES
        .iter()
        .copied()
        .chain(EITHER.iter().map(|e| e.case))
        .collect()
}

/// Cases that do not meet their expectation at the scx commit in the module doc.
const KNOWN: &[Known] = &[
    Known {
        case: "chamfer3-*-strip-in",
        cause: "differs from unsplit: blend_unrolled (BL16), Unsupported: the face the chamfer is off runs on smoothly across the edge (the strip's split line); unsplit, it builds",
        row: "C/chamfer3-strip-in",
    },
    Known {
        case: "apex4-*-strip-in",
        cause: "differs from unsplit: blend_unrolled (BL16), Unsupported: the face the blend is off runs on smoothly across the edge (the strip's split line); unsplit, it builds",
        row: "C/apex4-strip-in",
    },
    Known {
        case: "chamfer3-*-through-vertex",
        cause: "differs from unsplit: blend_corner (BL9), Unsupported: a split line at the vertex makes it a meeting of three or more rounds; unsplit, it builds",
        row: "C/chamfer3-through-vertex",
    },
    Known {
        case: "apex4-pyramid-chamfer-through-vertex",
        cause: "differs from unsplit: blend_corner (BL9), Unsupported: a split line at the apex makes it a meeting of three or more rounds; unsplit, it builds",
        row: "C/apex4-pyramid-chamfer-through-vertex",
    },
    Known {
        case: "chamfer3-facet-arm-cut-near",
        cause: "differs from unsplit: Refused blend_too_large (-), fits 1.9900000000000004: the size asked along the edge is too large; it builds up to 1.9900000000000004 mm (rows BL42, BL43); the reference builds",
        row: "C/chamfer3-arm-cut-near",
    },
    Known {
        case: "chamfer3-mitre-arm-cut-near",
        cause: "differs from unsplit: Refused blend_too_large (-), fits 1.9900000000000004: the size asked along the edge is too large; it builds up to 1.9900000000000004 mm (rows BL42, BL43); the reference builds",
        row: "C/chamfer3-arm-cut-near",
    },
    Known {
        case: "apex4-square-pyramid-round-arm-cut-near",
        cause: "defect: Defect blend_corner_solve (-): the corner at the vertex does not close: a rail of the edge does not cross the corner",
        row: "C/apex4-arm-cut-near",
    },
    Known {
        case: "apex4-pyramid-chamfer-arm-cut-near",
        cause: "differs from unsplit: blend_unrolled (BL16), Unsupported: chain 1 changes the same faces (the slant edge cut 1.5 from the apex, both pieces asked); unsplit, it builds",
        row: "C/apex4-arm-cut-near",
    },
];

/// A body unchanged by a `1/n` turn about z: its centroid on the axis (to `1e-9` of `size`,
/// the base's circumradius) and its made faces' areas in sets of equal area, each of `n` faces
/// or a multiple (one orbit or several of one area), or of one face (a patch on the axis), at
/// least `n` made faces in all, and one such patch at most. A break is a broken relation of a built body: `Defect`, as I6
/// and I7 class theirs.
fn symmetry(body: &Brep, picks: &[V3], r: f64, n: usize, size: f64) -> Verdict {
    let a = match asks(body, picks, Kind::Round, r) {
        Ok(a) => a,
        Err(e) => return Verdict::new(Class::NotJudged, e),
    };
    let blended = match blend_raw(body, &a, &plain(), BUDGET) {
        Ok(b) => b,
        Err(e) => {
            return Verdict::new(
                Class::NotJudged,
                format!("the row does not build: {}", e.name()),
            );
        }
    };
    let out = &blended.done.body;
    let acc = RelAccuracy::new(1e-12).unwrap();
    let spec = MassSpec::new(acc).with_about(Point3::ORIGIN);
    let m = match mass(
        out,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    ) {
        Ok(m) => m,
        Err(e) => return Verdict::new(Class::NotJudged, format!("mass: {e:?}")),
    };
    let off = fmath::hypot(m.first.x, m.first.y) / m.volume;
    let mut areas = Vec::new();
    for f in &blended.made {
        let Some(face) = out.face(f.face()) else {
            return Verdict::new(Class::Defect, "a made face is not in the body");
        };
        match face_area(
            face,
            acc,
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        ) {
            Ok(e) => areas.push(e.value),
            Err(e) => return Verdict::new(Class::NotJudged, format!("area: {e:?}")),
        }
    }
    areas.sort_by(f64::total_cmp);
    let mut sets: Vec<Vec<f64>> = Vec::new();
    for a in &areas {
        match sets.last_mut() {
            Some(s) if a - s[0] <= 1e-9 * a.abs().max(1.0) => s.push(*a),
            _ => sets.push(vec![*a]),
        }
    }
    let lone = sets.iter().filter(|s| s.len() == 1).count();
    let unequal =
        areas.len() < n || lone > 1 || sets.iter().any(|s| s.len() != 1 && s.len() % n != 0);
    if off > 1e-9 * size || unequal {
        Verdict::new(
            Class::Defect,
            format!(
                "not unchanged by a 1/{n} turn: centroid {off} off the axis, made-face areas {areas:?}"
            ),
        )
    } else {
        Verdict::new(
            Class::Right,
            format!(
                "centroid {off} off the axis; {} made faces in {} sets of equal area",
                areas.len(),
                sets.len()
            ),
        )
    }
}

/// Runs the [`EITHER`] rows into `tally`.
fn either(tally: &mut Tally) {
    for e in EITHER {
        let accepted = (e.case.body)().ok().and_then(|b| {
            let mut a = Vec::new();
            for &(picks, kind, size) in e.case.asks {
                a.extend(asks(&b, picks, kind, size).ok()?);
            }
            let opts = (e.case.opts)();
            match run(&b, &a, &opts) {
                Outcome::Refused {
                    kind: kind @ (ErrorKind::Refused | ErrorKind::Unsupported),
                    name,
                    ..
                } if e.names.contains(&name) => Some((b, a, opts, kind, name)),
                _ => None,
            }
        });
        let Some((b, a, opts, kind, name)) = accepted else {
            table_n(core::slice::from_ref(&e.case), |_| true, tally);
            continue;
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
        tally.judge(e.case.id, v);
    }
}

/// Judges the [`SYMMETRIC`] rows' symmetry into `tally`.
fn symmetric(tally: &mut Tally) {
    for &(id, body, picks, r, n, size) in SYMMETRIC {
        let v = match body() {
            Ok(b) => symmetry(&b, picks, r, n, size),
            Err(e) => Verdict::new(Class::NotJudged, e),
        };
        tally.judge(id, v);
    }
}

/// Every row and check of the family judged into one tally, as its five tests judge them:
/// what the suite's report (`suite_report`) reads.
pub(crate) fn tallies() -> Vec<(&'static str, Tally)> {
    let mut tally = Tally::new(KNOWN);
    table_n(CASES, |_| true, &mut tally);
    symmetric(&mut tally);
    either(&mut tally);
    vec![("chamfer corners and apexes", tally)]
}

fn finish(tally: &Tally, name: &str) {
    let report = tally.report(name);
    println!("{report}");
    assert!(tally.clean(), "{report}");
}

fn starts(id: &str, heads: &[&str]) -> bool {
    heads.iter().any(|h| id.starts_with(h))
}

/// Which test runs a row of [`CASES`].
const GROUPS: [&[&str]; 4] = [
    &["chamfer3-mitre", "chamfer3-facet"],
    &[
        "chamfer3-1-2-2.5",
        "chamfer3-two-distance",
        "chamfer-turn",
        "chamfer-cone-rim",
    ],
    &["apex4-pyramid-chamfer", "apex6-hex-pyramid-chamfer"],
    &["apex4-square-pyramid-round", "apex6-hex-pyramid-round"],
];

#[test]
fn three_chamfers_at_a_box_corner_mitre_or_facet_however_the_top_is_split() {
    let mut tally = Tally::new(KNOWN);
    table_n(CASES, |c| starts(c.id, GROUPS[0]), &mut tally);
    finish(&tally, "chamfer corners, box");
}

#[test]
fn unequal_two_distance_turned_and_cone_chamfers_cut_their_closed_forms() {
    let mut tally = Tally::new(KNOWN);
    table_n(CASES, |c| starts(c.id, GROUPS[1]), &mut tally);
    finish(&tally, "chamfer corners, unequal, turn, cone");
}

#[test]
fn chamfers_at_a_pyramid_apex_mitre_to_the_planes_polytope() {
    let mut tally = Tally::new(KNOWN);
    table_n(CASES, |c| starts(c.id, GROUPS[2]), &mut tally);
    finish(&tally, "apex chamfers");
}

#[test]
fn rounds_at_a_pyramid_apex_meet_on_one_ball_and_keep_its_symmetry() {
    let mut tally = Tally::new(KNOWN);
    table_n(CASES, |c| starts(c.id, GROUPS[3]), &mut tally);
    symmetric(&mut tally);
    finish(&tally, "apex rounds");
}

#[test]
fn rounds_where_no_one_ball_meets_them_build_in_bounds_or_are_refused_by_name() {
    let mut tally = Tally::new(KNOWN);
    either(&mut tally);
    finish(&tally, "apex rounds, no one ball");
}

#[test]
fn every_row_is_in_one_test_and_every_known_entry_covers_a_row() {
    for c in CASES {
        let n = GROUPS.iter().filter(|g| starts(c.id, g)).count();
        assert_eq!(n, 1, "{} is in {n} tests", c.id);
    }
    let ids: Vec<&str> = CASES
        .iter()
        .map(|c| c.id)
        .chain(EITHER.iter().map(|e| e.case.id))
        .chain(SYMMETRIC.iter().map(|s| s.0))
        .collect();
    for k in KNOWN {
        assert!(
            ids.iter().any(|id| k.covers(id)),
            "{} covers no row",
            k.case
        );
    }
}
