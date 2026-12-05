// Written for solidcorex. Apache-2.0.
//! Family I, groups F11 and F12 (plan 3.9): chamfers sized by two distances or by a distance
//! and an angle, equal chamfers whose distance meets a curved face (F11), and small chamfers
//! on ordinary edges (F12). Each row is a stand-in, the smallest synthetic body that shows
//! the geometry a public issue's text describes:
//!
//! - F11: a distance-and-angle chamfer on an L block's upright whose plane, carried on past
//!   its feet, would run into the base (and the same chamfer asked as two distances); the
//!   four end edges of a plug whose sides are 1° off square, and of the square control (the
//!   issue was closed as by design: the short edges at the corners are the exact geometry,
//!   so the truth is the convex polyhedron's volume and face count, not a vertex count);
//!   two-distance chamfers up to 12 on the end of an arm that is 12 long and 5 thick, and an
//!   equal 12 whose leg is longer than the 5 mm end face (built across onto the arm's
//!   bottom, `BL16`); equal and two-distance chamfers on a
//!   hemisphere's rim, a sphere cut at 120° and a half cylinder's straight edge; a frustum's
//!   top rim; end chamfers whose band on the end face comes exactly tangent to a neck's
//!   circle (and the control just short of it); an upright edge whose top end meets a
//!   sliver face 0.02 wide; an arc chain and a notch edge, apart, in one ask; a small
//!   concave two-distance chamfer at a web's foot, on the body built two ways and with one
//!   profile point moved by 1e-7; a 20 × 20 corner chamfer on a plate that carries a tube.
//! - F12: a 0.5 chamfer round a pocket's rim through its corner arcs, the arcs extruded and
//!   made by rounding the pocket's upright edges first; an outer rounded rim; a bar's rounded
//!   end with a hole in it; a slot's rim through a plate; one box edge, and a box's top loop
//!   with its four upright edges (three chamfers meeting at each top corner); a hole's rim
//!   beside a plate edge.
//!
//! **What a chamfer's distance means on a curved face.** The truth follows scx's own
//! definition (`scx_blend::size`'s module doc; rows `BL17`, `BL30`): the size becomes two
//! offsets at the wedge `a` between the faces at the edge, `r1 = (d2 − d1 cos a)/sin a` off
//! face 1 and `r2 = (d1 − d2 cos a)/sin a` off face 2 (an equal `d` is the ball
//! `d tan(a/2)`), and the chamfer is the chord between the feet of the point at those
//! offsets. Between planes, and a plane and a cone's meridian, the legs are exactly the
//! distances. Against a sphere or a cylinder curving across the edge they are not: on the
//! hemisphere R 5 at 0.5 the plane's leg is 0.528 and the sphere's 0.556, as #19966 and
//! #20162 measure. Those issues ask for legs measured along each face; that is a different
//! definition, not a closed form of this one, and it is noted here, not asserted. A
//! distance and angle measured along a plane ends on the curved face's true section
//! (`BL30`); measured along a curved face it is refused by name
//! ([`a_distance_and_angle_measured_along_the_sphere_is_refused_by_name`]).
//!
//! Recipes: synthetic stand-ins from the public text of the issues each row names (read with
//! `gh issue view`, and `-R tangency-labs/solidcore` for `core#N`); no reporter file, name,
//! part or attachment coordinate is in any of them. Sizes and numbers a reporter wrote in
//! an issue's own text or script (the plug's 14.8 × 12 × 6.5 with 1° sides, the neck's
//! bar 4 × 11 × 5 and diameter 3, the 0.321 / 0.341 chamfer, the 16.2 at 15°) are kept; the
//! rest is ours. #15082's bar is our probe's earlier recipe, re-expressed. Truths are closed
//! forms derived here or in `suite::truth`, the convex-clip volume, or closed-form bounds;
//! never a kernel's output. The sections of revolution and the outlines with arcs are
//! measured by Green's theorem on lines and arcs ([`green`]); a second derivation checks
//! them ([`the_chamfer_closed_forms_agree_with_a_second_derivation`]).
//!
//! The distance-and-angle rows ([`ANGLE_ROWS`]) are not [`CaseN`]s (the suite's `Kind` has
//! no distance and angle), so `cases()` does not hold them; they run through the same judges
//! here ([`angle_rows`]).
//!
//! Not written: #15082's reporter part (a sailing block's half, its edges given only as two
//! pick points; our bar with a rounded end is the probe's reduction of it); core#3420's and
//! core#3461's designs are private to their tickets, so their rows are generic: a slot's rim
//! loop of lines and arcs, small chamfers on ordinary edges, a corner of three chamfers.
//! #13203's time is SX-21's (speed); here only its geometry. core#3429 is closed (fixed by
//! a sheet change upstream) and stays as a control.
//!
//! The table is piece SX-22 (#2692 #4101 #5141 #19966 #19967 #20162 #24507 core#3429 #13203
//! #15082 core#3420 core#3461). `KNOWN` measured at scx
//! `2b14edd0aa518ce52554b3fdd6845d3310245911` (the suite's base on the fork's `blend-suite`
//! branch).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size};
use scx_boolean::BooleanOp;
use scx_brep::Brep;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};
use scx_testkit::relations::{self, Known};

use crate::suite::bodies::{Base, Build, base, block_at, combine, cylinder_at, prism_in};
use crate::suite::judge::{
    CaseN, Class, Expect, Invariant, Tally, Verdict, against_truth, any_order, table_n, twice,
};
use crate::suite::run::{Kind, Outcome, chain, doc, edge_at, face_at, mm, run, vol};
use crate::suite::truth::{convex_volume, integral, ring_chamfer, straight_chamfer};

/// One stand-in: the issue it stands in for, its group and what its body shows, and the case.
pub(crate) struct Standin {
    /// `#N` (a SolidCraft issue) or `core#N`.
    pub issue: &'static str,
    /// The issue group of plan 3.9: `F11` (chamfer distance types) or `F12` (small chamfers).
    pub group: &'static str,
    /// What the body and the ask show, from the issue's text.
    pub what: &'static str,
    /// The case.
    pub case: CaseN,
}

// ---- plane sections: Green's theorem on lines and arcs -------------------------------------

/// A piece of a closed path in a plane `(u, v)`, from the end of the piece before it.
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

/// The angles an arc runs between, from `p` about `c` to `q`, the end unwrapped so the arc
/// runs the asked way (less than a whole turn).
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

/// The area of the region the closed path from `start` through `pieces` bounds, and its
/// first moment about the `v` axis, `∬ u dA`, both made positive (the path's sense
/// dropped). Green's theorem: `A = ½ ∮ (u dv − v du)` and `∬ u dA = ½ ∮ u² dv`. A line from
/// `p` to `q` gives `½ (p_u q_v − q_u p_v)` and `(q_v − p_v)(p_u² + p_u q_u + q_u²)/6`. An
/// arc of radius `r` about `c` (`u = c_u + r cos t`, `v = c_v + r sin t`) gives
/// `½ [r (c_u sin t − c_v cos t) + r² t]` and `½ [G]` with
/// `G(t) = r (c_u² sin t + c_u r (t + sin t cos t) + r² (sin t − sin³ t / 3))`, each from
/// `t₀` to `t₁`.
fn green(start: [f64; 2], pieces: &[Piece]) -> (f64, f64) {
    let mut p = start;
    let (mut area, mut moment) = (0.0, 0.0);
    for piece in pieces {
        match *piece {
            Piece::To(q) => {
                area += 0.5 * (p[0] * q[1] - q[0] * p[1]);
                moment += (q[1] - p[1]) * (p[0] * p[0] + p[0] * q[0] + q[0] * q[0]) / 6.0;
                p = q;
            }
            Piece::Arc { centre: c, to, ccw } => {
                let r = fmath::hypot(p[0] - c[0], p[1] - c[1]);
                let (t0, t1) = arc_angles(p, c, to, ccw);
                let a = |t: f64| r * (c[0] * fmath::sin(t) - c[1] * fmath::cos(t)) + r * r * t;
                let g = |t: f64| {
                    let (s, co) = (fmath::sin(t), fmath::cos(t));
                    r * (c[0] * c[0] * s + c[0] * r * (t + s * co) + r * r * (s - s * s * s / 3.0))
                };
                area += 0.5 * (a(t1) - a(t0));
                moment += 0.5 * (g(t1) - g(t0));
                p = to;
            }
        }
    }
    if area < 0.0 {
        (-area, -moment)
    } else {
        (area, moment)
    }
}

/// The volume the section `start`, `pieces` (in the half-plane `(ρ, z)`) sweeps in a whole
/// turn about the axis: Pappus, `2π ∬ ρ dA`.
fn turned(start: [f64; 2], pieces: &[Piece]) -> f64 {
    2.0 * PI * green(start, pieces).1
}

/// The area the closed path bounds.
fn area(start: [f64; 2], pieces: &[Piece]) -> f64 {
    green(start, pieces).0
}

// ---- the chamfer on a rim between a plane and a sphere ------------------------------------

/// The rim of the ball of radius `big_r` about the origin cut by the plane `z = h`, the
/// material below the plane and inside the ball, in the half-plane `(ρ, z)`: the rim point
/// `E = (√(R² − h²), h)`; the wedge `a` between the plane (inwards, `(−1, 0)`) and the
/// sphere's meridian (downwards from `E`, `(h, −ρ_E)/R`), `cos a = −h/R`.
fn rim(big_r: f64, h: f64) -> ([f64; 2], f64) {
    ([(big_r * big_r - h * h).sqrt(), h], -h / big_r)
}

/// The offsets off the plane and off the sphere of a chamfer with setbacks `dp` on the plane
/// and `ds` on the sphere, converted at the rim's wedge as scx does (`BL17`):
/// `r_plane = (ds − dp cos a)/sin a`, `r_sphere = (dp − ds cos a)/sin a`.
fn rim_offsets(big_r: f64, h: f64, dp: f64, ds: f64) -> (f64, f64) {
    let (_, c) = rim(big_r, h);
    let s = (1.0 - c * c).sqrt();
    ((ds - dp * c) / s, (dp - ds * c) / s)
}

/// The volume a chord chamfer takes off the rim: the point `rp` below the plane and `rs`
/// inside the sphere has its feet at `F_p = (ρ_c, h)` and `F_s = c R / (R − rs)`, with
/// `z_c = h − rp`, `|c| = R − rs`, `ρ_c = √((R − rs)² − z_c²)`; the section `F_p → E` (the
/// plane), `E → F_s` (the sphere's meridian, clockwise), `F_s → F_p` (the chord), turned.
fn rim_taken(big_r: f64, h: f64, rp: f64, rs: f64) -> f64 {
    let (e, _) = rim(big_r, h);
    let (fp, fs) = rim_feet(big_r, h, rp, rs);
    turned(
        fp,
        &[
            Piece::To(e),
            Piece::Arc {
                centre: [0.0, 0.0],
                to: fs,
                ccw: false,
            },
            Piece::To(fp),
        ],
    )
}

/// The feet `F_p`, `F_s` of [`rim_taken`].
fn rim_feet(big_r: f64, h: f64, rp: f64, rs: f64) -> ([f64; 2], [f64; 2]) {
    let zc = h - rp;
    let dist = big_r - rs;
    let rho = (dist * dist - zc * zc).sqrt();
    ([rho, h], [rho * big_r / dist, zc * big_r / dist])
}

/// The area a chord chamfer takes off the straight edge of a half cylinder of radius `big_r`
/// cut through its axis (`h = 0`): the same section as [`rim_taken`]'s, not turned.
fn half_cylinder_section(big_r: f64, rp: f64, rs: f64) -> f64 {
    let (e, _) = rim(big_r, 0.0);
    let (fp, fs) = rim_feet(big_r, 0.0, rp, rs);
    area(
        fp,
        &[
            Piece::To(e),
            Piece::Arc {
                centre: [0.0, 0.0],
                to: fs,
                ccw: false,
            },
            Piece::To(fp),
        ],
    )
}

/// The far foot of a distance-and-angle chamfer measured `d` along the plane at the angle
/// `θ` to it (`BL30`): from `a = E + d (−1, 0)` the line `a + t u`, `u = (cos θ, −sin θ)`,
/// meets the sphere's circle at the positive root of `t² + 2 t u·a + |a|² − R² = 0`.
fn angle_feet(big_r: f64, h: f64, d: f64, theta: f64) -> ([f64; 2], [f64; 2]) {
    let (e, _) = rim(big_r, h);
    let a = [e[0] - d, e[1]];
    let u = [fmath::cos(theta), -fmath::sin(theta)];
    let b = u[0] * a[0] + u[1] * a[1];
    let cc = a[0] * a[0] + a[1] * a[1] - big_r * big_r;
    let t = -b + (b * b - cc).sqrt();
    (a, [a[0] + t * u[0], a[1] + t * u[1]])
}

// ---- small helpers ---------------------------------------------------------------------------

fn opts() -> BlendOptions {
    BlendOptions::default()
}

fn pt(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn e<T: core::fmt::Debug>(x: T) -> String {
    format!("{x:?}")
}

/// `body` if its volume is `want` to `1e-10` relative (leave the measure room on the curved
/// bodies).
fn checked(body: Brep, want: f64, name: &str) -> Result<Brep, String> {
    let v = vol(&body)?;
    if (v - want).abs() > 1e-10 * want {
        return Err(format!("{name} measures {v}, not {want}"));
    }
    Ok(body)
}

/// The frame at `o` with the axes `z` and (towards) `x`.
fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Result<Frame, String> {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .ok_or_else(|| "frame".into())
}

/// The frame whose `(x, y)` is world `(y, z)`: an extrusion in it runs along world `x`.
fn yz() -> Result<Frame, String> {
    frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0])
}

/// The world frame at the origin.
fn xy() -> Result<Frame, String> {
    frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

/// The region `outer` with the `holes`, extruded in `f` from `z0` to `z1`.
fn extruded(
    outer: Vec<Segment>,
    holes: Vec<Vec<Segment>>,
    f: &Frame,
    z0: f64,
    z1: f64,
) -> Result<Brep, String> {
    let doc = doc();
    let region = Region::new(outer, holes, doc.resolution()).map_err(e)?;
    Ok(made::extrude(&region, f, Span::new(mm(z0), mm(z1)), &doc)
        .map_err(e)?
        .body)
}

/// The rectangle `[x0, x1] × [y0, y1]` with its corners rounded `r`, counter-clockwise.
fn rounded_rect(x0: f64, y0: f64, x1: f64, y1: f64, r: f64) -> Vec<Segment> {
    let arc = |c: [f64; 2], a: [f64; 2], b: [f64; 2]| {
        Segment::arc(
            pt(c[0], c[1]),
            pt(a[0], a[1]),
            pt(b[0], b[1]),
            Sense::Forward,
        )
    };
    vec![
        Segment::line(pt(x0 + r, y0), pt(x1 - r, y0)),
        arc([x1 - r, y0 + r], [x1 - r, y0], [x1, y0 + r]),
        Segment::line(pt(x1, y0 + r), pt(x1, y1 - r)),
        arc([x1 - r, y1 - r], [x1, y1 - r], [x1 - r, y1]),
        Segment::line(pt(x1 - r, y1), pt(x0 + r, y1)),
        arc([x0 + r, y1 - r], [x0 + r, y1], [x0, y1 - r]),
        Segment::line(pt(x0, y1 - r), pt(x0, y0 + r)),
        arc([x0 + r, y0 + r], [x0, y0 + r], [x0 + r, y0]),
    ]
}

/// The rounded rectangle's area: `w h − (4 − π) r²`.
fn rounded_rect_area(w: f64, h: f64, r: f64) -> f64 {
    w * h - (4.0 - PI) * r * r
}

/// A unit vector.
fn unit(v: [f64; 3]) -> [f64; 3] {
    let l = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    [v[0] / l, v[1] / l, v[2] / l]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn add(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

/// The half-space of an equal chamfer `d` on a straight edge through `edge_pt` between two
/// planes of outward normals `n1`, `n2`: its plane passes through the foot `d` back along
/// face 1 (`into1`, the unit direction square to the edge into face 1) and is square to the
/// bisector `n̂1 + n̂2`, so the foot on face 2 is `d` back too (the wedge is symmetric about
/// it).
fn chamfer_plane(
    n1: [f64; 3],
    n2: [f64; 3],
    edge_pt: [f64; 3],
    into1: [f64; 3],
    d: f64,
) -> ([f64; 3], f64) {
    let n = add(unit(n1), unit(n2));
    let foot = add(edge_pt, into1.map(|x| x * d));
    (n, dot(n, foot))
}

// ---- F11: #2692, a distance and angle whose plane would run into the base -----------------

/// `tan 15° = 2 − √3`.
const TAN15: f64 = 0.267_949_192_431_122_7;

/// The L block (`suite::bodies`): its upright's inner face `y = 20` is 20 tall, its top
/// `z = 30` 10 wide. 16.2 down the inner face at 15° takes `16.2 tan 15° = 4.34` off the
/// top: the plane through the feet, carried on below, would meet the base at `y ≈ 21`.
fn lblock() -> Result<Brep, String> {
    base(Base::LBlock, Build::Direct)
}

/// `20000 − ½ · 16.2 · 16.2 tan 15° · 40`.
fn v2692() -> f64 {
    20000.0 - straight_chamfer(16.2, 16.2 * TAN15, 40.0)
}

const UPRIGHT_INNER_TOP: &[[f64; 3]] = &[[20.0, 20.0, 30.0]];

// ---- F11: #4101, a plug with 1° sides ------------------------------------------------------

/// The plug's top width less its bottom's, on each side: `0.2` (the sides 1° off square over
/// its 12), or `0` for the square control.
const TAPER: f64 = 0.2;

/// The prism on `(0,0) (14.8,0) (14.8 − i, 12) (i, 12)`, `6.5` tall.
fn plug(i: f64) -> Result<Brep, String> {
    prism_in(
        &xy()?,
        &[[0.0, 0.0], [14.8, 0.0], [14.8 - i, 12.0], [i, 12.0]],
        6.5,
    )
}

fn plug_tapered() -> Result<Brep, String> {
    let b = plug(TAPER)?;
    checked(b, plug_v0(TAPER), "the tapered plug")
}

fn plug_square() -> Result<Brep, String> {
    let b = plug(0.0)?;
    checked(b, plug_v0(0.0), "the square plug")
}

fn plug_v0(i: f64) -> f64 {
    (14.8 + (14.8 - 2.0 * i)) / 2.0 * 12.0 * 6.5
}

/// The plug's planes and one per chamfer `d` on the four edges of its end `y = 12`.
fn plug_planes(i: f64, d: f64) -> Vec<([f64; 3], f64)> {
    let right = [12.0, i, 0.0];
    let left = [-12.0, i, 0.0];
    let end = [0.0, 1.0, 0.0];
    vec![
        ([0.0, 0.0, -1.0], 0.0),
        ([0.0, 0.0, 1.0], 6.5),
        ([0.0, -1.0, 0.0], 0.0),
        (end, 12.0),
        (right, 12.0 * 14.8),
        (left, 0.0),
        // the end's top and bottom edges: feet d back on the end face and on the cap
        ([0.0, 1.0, 1.0], 12.0 - d + 6.5),
        ([0.0, 1.0, -1.0], 12.0 - d),
        // its side edges: the foot d back along the end face, towards the middle
        chamfer_plane(end, right, [14.8 - i, 12.0, 0.0], [-1.0, 0.0, 0.0], d),
        chamfer_plane(end, left, [i, 12.0, 0.0], [1.0, 0.0, 0.0], d),
    ]
}

fn plug_chamfered(i: f64) -> f64 {
    convex_volume(
        &plug_planes(i, 0.8),
        [[-1.0, -1.0, -1.0], [16.0, 13.0, 8.0]],
    )
}

fn v4101_tapered() -> f64 {
    plug_chamfered(TAPER)
}

fn v4101_square() -> f64 {
    plug_chamfered(0.0)
}

const PLUG_END_TAPERED: &[[f64; 3]] = &[
    [7.4, 12.0, 6.5],
    [7.4, 12.0, 0.0],
    [TAPER, 12.0, 3.25],
    [14.8 - TAPER, 12.0, 3.25],
];

const PLUG_END_SQUARE: &[[f64; 3]] = &[
    [7.4, 12.0, 6.5],
    [7.4, 12.0, 0.0],
    [0.0, 12.0, 3.25],
    [14.8, 12.0, 3.25],
];

// ---- F11: #5141, two distances on an arm's end -----------------------------------------------

/// A plate `40 × 30 × 5` with an arm `12 × 4 × 5` out of its side `x = 40`, its top and
/// bottom flush with the plate's.
fn arm() -> Result<Brep, String> {
    let b = combine(
        &block_at([0.0; 3], [40.0, 30.0, 5.0])?,
        &block_at([40.0, 13.0, 0.0], [12.0, 4.0, 5.0])?,
        BooleanOp::Union,
    )?;
    checked(b, 6240.0, "the plate with an arm")
}

/// The arm's end edge, between its top and its end face `x = 52`.
const ARM_END: &[[f64; 3]] = &[[52.0, 15.0, 5.0]];

/// From the arm's end edge into its top.
const ALONG_TOP: [f64; 3] = [-1.0, 0.0, 0.0];

fn v5141_12_3() -> f64 {
    6240.0 - straight_chamfer(12.0, 3.0, 4.0)
}

fn v5141_12_1() -> f64 {
    6240.0 - straight_chamfer(12.0, 1.0, 4.0)
}

fn v5141_12_25() -> f64 {
    6240.0 - straight_chamfer(12.0, 2.5, 4.0)
}

fn v5141_8_3() -> f64 {
    6240.0 - straight_chamfer(8.0, 3.0, 4.0)
}

/// An equal 12 asks a leg of 12 down an end face only 5 tall. scx's overflow (`BL16`,
/// `overflow.rs`: "where a rail leaves its face, the round is built across, never refused
/// for it") keeps the chamfer's definition, the plane through the feet 12 back on the top and
/// 12 down the end face carried on, and trims it where it meets the face across, the arm's
/// bottom. In the arm's `(x, z)` section that is the half-plane `x + z ≤ 45`: it takes the
/// end face whole and, at height `z`, `7 + z` of the arm's length, so `4 ∫₀⁵ (7 + z) dz =
/// 190` (the plan's rule for a face too narrow, a refusal naming at most 5, predates that
/// definition). The faces: the plate's six (its side `x = 40` in two beside the arm), the
/// arm's two sides and the chamfer, the end face gone: 10.
fn v5141_equal_12() -> f64 {
    6240.0 - 4.0 * (7.0 * 5.0 + 25.0 / 2.0)
}

// ---- F11: #19966, #20162, rims between a plane and a sphere ----------------------------------

/// The ball of radius 5 below `z = 0`.
fn hemisphere() -> Result<Brep, String> {
    let ball = made::sphere(&xy()?, mm(5.0), &doc()).map_err(e)?.body;
    let b = combine(
        &ball,
        &block_at([-6.0, -6.0, -6.0], [12.0, 12.0, 6.0])?,
        BooleanOp::Intersect,
    )?;
    checked(b, hemisphere_v0(), "the hemisphere")
}

/// `2π R³ / 3`, `R = 5`.
fn hemisphere_v0() -> f64 {
    2.0 * PI * 125.0 / 3.0
}

/// `5/√2`: a rim point off the sphere's seam.
const H5: f64 = 3.535_533_905_932_737_6;
const HEMI_RIM: &[[f64; 3]] = &[[H5, H5, 0.0]];

/// From the hemisphere's rim into the sphere.
const DOWN: [f64; 3] = [0.0, 0.0, -1.0];

fn v19966_equal_05() -> f64 {
    let (rp, rs) = rim_offsets(5.0, 0.0, 0.5, 0.5);
    hemisphere_v0() - rim_taken(5.0, 0.0, rp, rs)
}

fn v20162_equal_2() -> f64 {
    let (rp, rs) = rim_offsets(5.0, 0.0, 2.0, 2.0);
    hemisphere_v0() - rim_taken(5.0, 0.0, rp, rs)
}

/// 1 on the sphere, 2 on the plane (#20162's two-distance case).
fn v20162_two() -> f64 {
    let (rp, rs) = rim_offsets(5.0, 0.0, 2.0, 1.0);
    hemisphere_v0() - rim_taken(5.0, 0.0, rp, rs)
}

/// 1 along the plane at 45° (#20162's distance-and-angle case, measured on the flat face).
fn v20162_angle() -> f64 {
    let (e, _) = rim(5.0, 0.0);
    let (a, f) = angle_feet(5.0, 0.0, 1.0, FRAC_PI_4);
    hemisphere_v0()
        - turned(
            a,
            &[
                Piece::To(e),
                Piece::Arc {
                    centre: [0.0, 0.0],
                    to: f,
                    ccw: false,
                },
                Piece::To(a),
            ],
        )
}

/// The ball of radius 10 below `z = 5`: its rim's wedge is 120°.
fn sphere_cut_at_5() -> Result<Brep, String> {
    // the frame's y axis is world z: z = −y, x = x, so y = z × x = +z
    let f = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0])?;
    let b = made::cut_sphere(&f, mm(10.0), mm(5.0), &doc())
        .map_err(e)?
        .body;
    checked(b, sphere_cut_v0(), "the ball cut at z = 5")
}

/// The ball less its cap of height `t = 5`: `4π R³/3 − π t² (3R − t)/3`.
fn sphere_cut_v0() -> f64 {
    4.0 * PI * 1000.0 / 3.0 - PI * 25.0 * 25.0 / 3.0
}

/// `√75 / √2`.
const H75: f64 = 6.123_724_356_957_945;
const RIM_AT_5: &[[f64; 3]] = &[[H75, H75, 5.0]];

fn v19966_120() -> f64 {
    let (rp, rs) = rim_offsets(10.0, 5.0, 1.0, 1.0);
    sphere_cut_v0() - rim_taken(10.0, 5.0, rp, rs)
}

/// The half cylinder of radius 5 along `x` from 0 to 20, below `z = 0`.
fn half_cylinder() -> Result<Brep, String> {
    let b = extruded(
        vec![
            Segment::line(pt(5.0, 0.0), pt(-5.0, 0.0)),
            Segment::arc(pt(0.0, 0.0), pt(-5.0, 0.0), pt(5.0, 0.0), Sense::Forward),
        ],
        vec![],
        &yz()?,
        0.0,
        20.0,
    )?;
    checked(b, 250.0 * PI, "the half cylinder")
}

const HALF_CYL_EDGE: &[[f64; 3]] = &[[10.0, 5.0, 0.0]];

fn v19966_half_cylinder() -> f64 {
    let (rp, rs) = rim_offsets(5.0, 0.0, 0.5, 0.5);
    250.0 * PI - 20.0 * half_cylinder_section(5.0, rp, rs)
}

// ---- F11: #19967, four refusals of one report ------------------------------------------------

/// The frustum from radius 10 at `z = 0` to 6 at `z = 10`.
fn frustum() -> Result<Brep, String> {
    let b = made::cone(&xy()?, [mm(10.0), mm(6.0)], mm(10.0), &doc())
        .map_err(e)?
        .body;
    checked(b, 1960.0 * PI / 3.0, "the frustum")
}

/// `6/√2`.
const H6: f64 = 4.242_640_687_119_285;
const FRUSTUM_TOP: &[[f64; 3]] = &[[H6, H6, 10.0]];

/// Both sections are lines, so the legs are `d` on each: the triangle `E`, `E + d (−1, 0)`,
/// `E + d (4, −10)/√116`, turned.
fn v19967_frustum() -> f64 {
    let d = 0.5;
    let k = 116f64.sqrt();
    let e = [6.0, 10.0];
    let f1 = [6.0 - d, 10.0];
    let f2 = [6.0 + d * 4.0 / k, 10.0 - d * 10.0 / k];
    1960.0 * PI / 3.0 - turned(f1, &[Piece::To(e), Piece::To(f2), Piece::To(f1)])
}

/// The bar `[−2, 2] × [−11, 0] × [0, 5]` with a neck of diameter 3 along `y` from `−15` to
/// `−10` about `x = 0`, `z = 2.5`, standing 4 out of the bar's end `y = −11`.
fn bar_and_neck() -> Result<Brep, String> {
    let neck = made::cylinder(
        &frame([0.0, -15.0, 2.5], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0])?,
        mm(1.5),
        mm(5.0),
        &doc(),
    )
    .map_err(e)?
    .body;
    let b = combine(
        &block_at([-2.0, -11.0, 0.0], [4.0, 11.0, 5.0])?,
        &neck,
        BooleanOp::Union,
    )?;
    checked(b, neck_v0(), "the bar and neck")
}

/// `4 · 11 · 5 + π 1.5² · 4`.
fn neck_v0() -> f64 {
    220.0 + 9.0 * PI
}

/// The bar's two upright edges at its end.
const BAR_END_EDGES: &[[f64; 3]] = &[[2.0, -11.0, 1.0], [-2.0, -11.0, 1.0]];

/// Two chamfers `d` along the bar's 5 high end edges. Their bands on the end face reach
/// `|x| = 2 − d`; at `d = 0.5` exactly the neck's circle's sides, which they touch at one
/// point each and take nothing of.
fn v19967_tangent() -> f64 {
    neck_v0() - 2.0 * straight_chamfer(0.5, 0.5, 5.0)
}

/// The tangent case's volume to `1e-9` either way, its faces not asserted: the end face's
/// region (the rectangle `|x| ≤ 1.5` less the neck's disc) touches itself at the two tangent
/// points, and a B-rep may hold it as one face whose loops meet there or as two faces.
fn v19967_tangent_lo() -> f64 {
    v19967_tangent() * (1.0 - 1e-9)
}

fn v19967_tangent_hi() -> f64 {
    v19967_tangent() * (1.0 + 1e-9)
}

fn v19967_short() -> f64 {
    neck_v0() - 2.0 * straight_chamfer(0.49, 0.49, 5.0)
}

/// The box `[0, 10]² × [0, 4]` with its top front edge bevelled by a sliver `0.02` wide
/// (`z − y ≤ 3.98`): its upright edge `x = 10`, `y = 0` ends on the sliver.
fn sliver_box() -> Result<Brep, String> {
    let b = prism_in(
        &yz()?,
        &[
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 4.0],
            [0.02, 4.0],
            [0.0, 3.98],
        ],
        10.0,
    )?;
    checked(b, 400.0 - 0.002, "the box with a sliver")
}

fn sliver_planes(d: f64) -> Vec<([f64; 3], f64)> {
    vec![
        ([-1.0, 0.0, 0.0], 0.0),
        ([1.0, 0.0, 0.0], 10.0),
        ([0.0, -1.0, 0.0], 0.0),
        ([0.0, 1.0, 0.0], 10.0),
        ([0.0, 0.0, -1.0], 0.0),
        ([0.0, 0.0, 1.0], 4.0),
        ([0.0, -1.0, 1.0], 3.98),
        // the upright edge's chamfer: through (10 − d, 0) and (10, d)
        ([1.0, -1.0, 0.0], 10.0 - d),
    ]
}

/// The chamfer's plane runs out across the sliver and the top: a convex polyhedron.
fn v19967_sliver() -> f64 {
    convex_volume(&sliver_planes(0.5), [[-1.0; 3], [11.0, 11.0, 5.0]])
}

const SLIVER_UPRIGHT: &[[f64; 3]] = &[[10.0, 0.0, 2.0]];

/// The outline of the arc-chain block, `(x, y)`: a wall `x = 4.5` from `y = −5` to `0`, the
/// arc of radius 4.5 about the origin on to 30°, a short line to `(3.3, 2.3)`, a notch line
/// back to the origin, and the line down to `(0, −5)`.
const NOTCH_P3: [f64; 2] = [3.897_114_317_029_974, 2.25];
const NOTCH_P4: [f64; 2] = [3.3, 2.3];

fn notch_start_and_pieces() -> ([f64; 2], Vec<Piece>) {
    (
        [0.0, -5.0],
        vec![
            Piece::To([4.5, -5.0]),
            Piece::To([4.5, 0.0]),
            Piece::Arc {
                centre: [0.0, 0.0],
                to: NOTCH_P3,
                ccw: true,
            },
            Piece::To(NOTCH_P4),
            Piece::To([0.0, 0.0]),
            Piece::To([0.0, -5.0]),
        ],
    )
}

/// The outline extruded 5 along `z`.
fn notch_block() -> Result<Brep, String> {
    let b = extruded(
        vec![
            Segment::line(pt(0.0, -5.0), pt(4.5, -5.0)),
            Segment::line(pt(4.5, -5.0), pt(4.5, 0.0)),
            Segment::arc(
                pt(0.0, 0.0),
                pt(4.5, 0.0),
                pt(NOTCH_P3[0], NOTCH_P3[1]),
                Sense::Forward,
            ),
            Segment::line(pt(NOTCH_P3[0], NOTCH_P3[1]), pt(NOTCH_P4[0], NOTCH_P4[1])),
            Segment::line(pt(NOTCH_P4[0], NOTCH_P4[1]), pt(0.0, 0.0)),
            Segment::line(pt(0.0, 0.0), pt(0.0, -5.0)),
        ],
        vec![],
        &xy()?,
        0.0,
        5.0,
    )?;
    checked(b, notch_v0(), "the notched block")
}

fn notch_v0() -> f64 {
    let (s, p) = notch_start_and_pieces();
    5.0 * area(s, &p)
}

/// The bottom edges of the wall (its run goes on round the arc) and of the notch line.
const NOTCH_BOTTOM: &[[f64; 3]] = &[[4.5, -2.5, 0.0], [1.65, 1.15, 0.0]];

/// The two runs' lengths: the wall 5 and the arc `4.5 π/6`; the notch line `|P4|`.
fn notch_runs() -> f64 {
    5.0 + 4.5 * PI / 6.0 + fmath::hypot(NOTCH_P4[0], NOTCH_P4[1])
}

/// At most the square prisms `d²` along both runs, each run one `2d` longer for its ends
/// running out across slanted faces.
fn v19967_notch_lo() -> f64 {
    let d = 0.5;
    notch_v0() - d * d * (notch_runs() + 4.0 * d)
}

/// At least the wall's own wedge, which runs out square into the face `y = −5` and stands
/// far from the notch: `d²/2 · 5`.
fn v19967_notch_hi() -> f64 {
    notch_v0() - straight_chamfer(0.5, 0.5, 5.0)
}

// ---- F11: #24507, a small concave two-distance chamfer at a web's foot -----------------------

/// The L profile `(y, z)`: a flange 20 wide and 3 thick, a web 3 thick up to `z = 14.7`,
/// extruded 3.25 along `x`; its web's top inner corner moved `dy` in `y`.
fn web(dy: f64) -> Result<Brep, String> {
    prism_in(
        &yz()?,
        &[
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0, 3.0],
            [3.0, 3.0],
            [3.0 + dy, 14.7],
            [0.0, 14.7],
        ],
        3.25,
    )
}

/// The profile's area by the shoelace formula, the web's corner moved `dy`.
fn web_area(dy: f64) -> f64 {
    let p = [
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 3.0],
        [3.0, 3.0],
        [3.0 + dy, 14.7],
        [0.0, 14.7],
    ];
    let mut s = 0.0;
    for i in 0..p.len() {
        let (a, b) = (p[i], p[(i + 1) % p.len()]);
        s += a[0] * b[1] - b[0] * a[1];
    }
    s / 2.0
}

/// The moved corner: `1e-7`, as the issue's sketch points read back.
const WEB_SHIFT: f64 = 1e-7;

fn web_direct() -> Result<Brep, String> {
    let b = web(0.0)?;
    checked(b, 3.25 * web_area(0.0), "the web")
}

fn web_joined() -> Result<Brep, String> {
    let b = combine(
        &block_at([0.0; 3], [3.25, 20.0, 3.0])?,
        &block_at([0.0, 0.0, 3.0], [3.25, 3.0, 11.7])?,
        BooleanOp::Union,
    )?;
    checked(b, 3.25 * web_area(0.0), "the web, joined")
}

fn web_shifted() -> Result<Brep, String> {
    let b = web(WEB_SHIFT)?;
    checked(b, 3.25 * web_area(WEB_SHIFT), "the web, its corner moved")
}

/// The foot's concave edge.
const WEB_FOOT: &[[f64; 3]] = &[[1.625, 3.0, 3.0]];

/// From the foot into the flange's top.
const ALONG_FLANGE: [f64; 3] = [0.0, 1.0, 0.0];

/// A concave chamfer adds the triangle of its legs: `½ d1 d2 sin a` along 3.25, `a` the
/// angle between the flange's top `(1, 0)` and the web's face `(dy, 11.7)`.
fn web_chamfered(dy: f64, d1: f64, d2: f64) -> f64 {
    let sin_a = 11.7 / fmath::hypot(dy, 11.7);
    3.25 * web_area(dy) + 0.5 * d1 * d2 * sin_a * 3.25
}

fn v24507() -> f64 {
    web_chamfered(0.0, 0.321, 0.341)
}

fn v24507_shifted() -> f64 {
    web_chamfered(WEB_SHIFT, 0.321, 0.341)
}

fn v24507_equal() -> f64 {
    web_chamfered(0.0, 0.341, 0.341)
}

// ---- F11: core#3429, a 20 × 20 corner chamfer beside a tube ---------------------------------

/// A plate `80 × 60 × 10` carrying a tube (radius 8, 20 high, at `(55, 35)`) bored 5 down to
/// a floor at `z = 12`.
fn bracket() -> Result<Brep, String> {
    let plate = combine(
        &block_at([0.0; 3], [80.0, 60.0, 10.0])?,
        &cylinder_at([55.0, 35.0, 10.0], 8.0, 20.0)?,
        BooleanOp::Union,
    )?;
    let b = combine(
        &plate,
        &cylinder_at([55.0, 35.0, 12.0], 5.0, 19.0)?,
        BooleanOp::Subtract,
    )?;
    checked(b, bracket_v0(), "the bracket")
}

/// `48000 + π 8² 20 − π 5² 18`.
fn bracket_v0() -> f64 {
    48000.0 + 830.0 * PI
}

const BRACKET_CORNER: &[[f64; 3]] = &[[0.0, 0.0, 5.0]];
const ALONG_X: [f64; 3] = [1.0, 0.0, 0.0];

fn v3429_20_20() -> f64 {
    bracket_v0() - straight_chamfer(20.0, 20.0, 10.0)
}

fn v3429_20_30() -> f64 {
    bracket_v0() - straight_chamfer(20.0, 30.0, 10.0)
}

// ---- F12: #13203, a pocket's rim through its corner arcs ---------------------------------------

/// A plate `60 × 40 × 6` with a pocket `50 × 30`, its corners rounded 2, 4 deep.
fn pocket_arcs() -> Result<Brep, String> {
    let tool = extruded(
        rounded_rect(5.0, 5.0, 55.0, 35.0, 2.0),
        vec![],
        &xy()?,
        2.0,
        7.0,
    )?;
    let b = combine(
        &block_at([0.0; 3], [60.0, 40.0, 6.0])?,
        &tool,
        BooleanOp::Subtract,
    )?;
    checked(b, pocket_v0(), "the pocket with arcs")
}

/// The same pocket cut square, its four upright edges then rounded 2 (concave: the rounds add
/// the corners' spandrels back, and the point set is the arcs' pocket's).
fn pocket_rounded() -> Result<Brep, String> {
    let square = combine(
        &block_at([0.0; 3], [60.0, 40.0, 6.0])?,
        &block_at([5.0, 5.0, 2.0], [50.0, 30.0, 5.0])?,
        BooleanOp::Subtract,
    )?;
    let a = crate::suite::run::asks(
        &square,
        &[
            [5.0, 5.0, 4.0],
            [55.0, 5.0, 4.0],
            [55.0, 35.0, 4.0],
            [5.0, 35.0, 4.0],
        ],
        Kind::Round,
        2.0,
    )?;
    let b = run(&square, &a, &opts())
        .body()
        .cloned()
        .ok_or("the pocket's corner rounds do not build")?;
    checked(b, pocket_v0(), "the pocket with rounded corners")
}

/// `60 · 40 · 6 − (50 · 30 − (4 − π) 2²) · 4`.
fn pocket_v0() -> f64 {
    14400.0 - rounded_rect_area(50.0, 30.0, 2.0) * 4.0
}

/// A pick on the pocket's rim (its long side); the run goes round the whole loop.
const POCKET_RIM: &[[f64; 3]] = &[[30.0, 5.0, 6.0]];

/// The rim's four lines (`2 · 46 + 2 · 26`) and four quarter arcs of radius 2 with the
/// material outside them (`R + d/3`).
fn v13203_pocket() -> f64 {
    let d = 0.5;
    pocket_v0()
        - straight_chamfer(d, d, 2.0 * 46.0 + 2.0 * 26.0)
        - 4.0 * ring_chamfer(2.0, d, false, FRAC_PI_2)
}

/// A plate `60 × 40 × 6`, its corners rounded 3.
fn rounded_plate() -> Result<Brep, String> {
    let b = extruded(
        rounded_rect(0.0, 0.0, 60.0, 40.0, 3.0),
        vec![],
        &xy()?,
        0.0,
        6.0,
    )?;
    checked(
        b,
        6.0 * rounded_rect_area(60.0, 40.0, 3.0),
        "the rounded plate",
    )
}

const PLATE_RIM: &[[f64; 3]] = &[[30.0, 0.0, 6.0]];

fn v13203_outer() -> f64 {
    let d = 0.5;
    6.0 * rounded_rect_area(60.0, 40.0, 3.0)
        - straight_chamfer(d, d, 2.0 * 54.0 + 2.0 * 34.0)
        - 4.0 * ring_chamfer(3.0, d, true, FRAC_PI_2)
}

// ---- F12: #15082, a bar's rounded end with a hole --------------------------------------------

/// The bar `[−60, −20] × [−4.5, 4.5] × [0, 3.5]` ending in a half disc of radius 4.5 about
/// `(−60, 0)`, with a hole of radius 2 there (our probe's reduction of the report's part).
fn rounded_bar() -> Result<Brep, String> {
    let b = extruded(
        vec![
            Segment::line(pt(-60.0, -4.5), pt(-20.0, -4.5)),
            Segment::line(pt(-20.0, -4.5), pt(-20.0, 4.5)),
            Segment::line(pt(-20.0, 4.5), pt(-60.0, 4.5)),
            Segment::arc(
                pt(-60.0, 0.0),
                pt(-60.0, 4.5),
                pt(-60.0, -4.5),
                Sense::Forward,
            ),
        ],
        vec![vec![Segment::circle(pt(-60.0, 0.0), 2.0, Sense::Reversed)]],
        &xy()?,
        0.0,
        3.5,
    )?;
    checked(b, bar_v0(), "the rounded bar")
}

/// `3.5 (40 · 9 + π 4.5²/2 − π 2²)`.
fn bar_v0() -> f64 {
    3.5 * (360.0 + PI * 20.25 / 2.0 - 4.0 * PI)
}

/// A pick on a straight side of the top rim; the run goes on round the end arc to the other
/// side, and stops at the square corners at `x = −20`.
const BAR_RIM: &[[f64; 3]] = &[[-40.0, 4.5, 3.5]];

fn v15082() -> f64 {
    bar_v0() - straight_chamfer(1.0, 1.0, 80.0) - ring_chamfer(4.5, 1.0, true, PI)
}

// ---- F12: core#3420, a slot's rim loop -------------------------------------------------------

/// A plate `40 × 30 × 6` with a slot through it: centres `(15, 15)` and `(25, 15)`,
/// radius 4.
fn slotted_plate() -> Result<Brep, String> {
    let b = extruded(
        vec![
            Segment::line(pt(0.0, 0.0), pt(40.0, 0.0)),
            Segment::line(pt(40.0, 0.0), pt(40.0, 30.0)),
            Segment::line(pt(40.0, 30.0), pt(0.0, 30.0)),
            Segment::line(pt(0.0, 30.0), pt(0.0, 0.0)),
        ],
        vec![vec![
            Segment::line(pt(15.0, 11.0), pt(25.0, 11.0)),
            Segment::arc(
                pt(25.0, 15.0),
                pt(25.0, 11.0),
                pt(25.0, 19.0),
                Sense::Forward,
            ),
            Segment::line(pt(25.0, 19.0), pt(15.0, 19.0)),
            Segment::arc(
                pt(15.0, 15.0),
                pt(15.0, 19.0),
                pt(15.0, 11.0),
                Sense::Forward,
            ),
        ]],
        &xy()?,
        0.0,
        6.0,
    )?;
    checked(b, slot_v0(), "the slotted plate")
}

/// `6 (40 · 30 − 10 · 8 − π 4²)`.
fn slot_v0() -> f64 {
    6.0 * (1200.0 - 80.0 - 16.0 * PI)
}

const SLOT_RIM: &[[f64; 3]] = &[[20.0, 11.0, 6.0]];

/// The two lines 10 long and the two half arcs of radius 4, the material outside them.
fn v3420() -> f64 {
    let d = 0.5;
    slot_v0() - straight_chamfer(d, d, 20.0) - 2.0 * ring_chamfer(4.0, d, false, PI)
}

// ---- F12: core#3461, small chamfers on ordinary edges -----------------------------------------

fn box40() -> Result<Brep, String> {
    base(Base::Box, Build::Direct)
}

const BOX_TOP_FRONT: &[[f64; 3]] = &[[20.0, 0.0, 20.0]];

fn v3461_one() -> f64 {
    24000.0 - straight_chamfer(1.0, 1.0, 40.0)
}

/// The box's top loop and its four upright edges.
const BOX_TOP_AND_UPRIGHTS: &[[f64; 3]] = &[
    [20.0, 0.0, 20.0],
    [40.0, 15.0, 20.0],
    [20.0, 30.0, 20.0],
    [0.0, 15.0, 20.0],
    [0.0, 0.0, 10.0],
    [40.0, 0.0, 10.0],
    [40.0, 30.0, 10.0],
    [0.0, 30.0, 10.0],
];

/// `0.05 in`.
const INCH20: f64 = 1.27;

/// The box's planes and one per chamfer `d` (mitred corners).
fn box_loop_planes(d: f64) -> Vec<([f64; 3], f64)> {
    vec![
        ([-1.0, 0.0, 0.0], 0.0),
        ([1.0, 0.0, 0.0], 40.0),
        ([0.0, -1.0, 0.0], 0.0),
        ([0.0, 1.0, 0.0], 30.0),
        ([0.0, 0.0, -1.0], 0.0),
        ([0.0, 0.0, 1.0], 20.0),
        ([0.0, -1.0, 1.0], 20.0 - d),
        ([1.0, 0.0, 1.0], 60.0 - d),
        ([0.0, 1.0, 1.0], 50.0 - d),
        ([-1.0, 0.0, 1.0], 20.0 - d),
        ([-1.0, -1.0, 0.0], -d),
        ([1.0, -1.0, 0.0], 40.0 - d),
        ([1.0, 1.0, 0.0], 70.0 - d),
        ([-1.0, 1.0, 0.0], 30.0 - d),
    ]
}

fn v3461_loop() -> f64 {
    convex_volume(
        &box_loop_planes(INCH20),
        [[-1.0, -1.0, -1.0], [41.0, 31.0, 21.0]],
    )
}

/// A plate `30 × 20 × 5` with a hole of radius 3 at `(8, 10)`, 5 from its edge `x = 0`.
fn holed_plate() -> Result<Brep, String> {
    let b = extruded(
        vec![
            Segment::line(pt(0.0, 0.0), pt(30.0, 0.0)),
            Segment::line(pt(30.0, 0.0), pt(30.0, 20.0)),
            Segment::line(pt(30.0, 20.0), pt(0.0, 20.0)),
            Segment::line(pt(0.0, 20.0), pt(0.0, 0.0)),
        ],
        vec![vec![Segment::circle(pt(8.0, 10.0), 3.0, Sense::Reversed)]],
        &xy()?,
        0.0,
        5.0,
    )?;
    checked(b, holed_v0(), "the holed plate")
}

fn holed_v0() -> f64 {
    5.0 * (600.0 - 9.0 * PI)
}

/// `3/√2` off the hole's centre: a rim point off its seam.
const H3: f64 = 2.121_320_343_559_642_4;
const HOLE_RIM_AND_EDGE: &[[f64; 3]] = &[[8.0 + H3, 10.0 + H3, 5.0], [0.0, 10.0, 5.0]];

/// The hole's rim (material outside, `R + d/3`) and the edge, 20 long; their bands, out to
/// `x = 4.5` and in to `x = 0.5`, stay apart.
fn v3461_hole() -> f64 {
    let d = 0.5;
    holed_v0() - ring_chamfer(3.0, d, false, 2.0 * PI) - straight_chamfer(d, d, 20.0)
}

// ---- the table -------------------------------------------------------------------------------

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

const fn two(second: f64, along: [f64; 3]) -> Kind {
    Kind::Chamfer2 { second, along }
}

/// The stand-ins of SX-22.
pub(crate) const PART_1: &[Standin] = &[
    // -- F11 --
    Standin {
        issue: "#2692",
        group: "F11",
        what: "the distance-and-angle chamfer's legs asked as two distances: 16.2 down the L block's upright inner face and 16.2 tan 15° on its top; carried on, the plane would meet the base",
        case: row(
            "2692-two-distances-plane-would-meet-the-base",
            lblock,
            &[(UPRIGHT_INNER_TOP, two(TAN15, DOWN), 16.2)],
            volume(v2692, 9),
        ),
    },
    Standin {
        issue: "#4101",
        group: "F11",
        what: "chamfer 0.8 on the four end edges of a plug whose sides are 1° off square: the convex polyhedron's volume and 10 faces (the corners' short edges are exact)",
        case: row(
            "4101-plug-with-1-degree-sides-end-loop-0.8",
            plug_tapered,
            &[(PLUG_END_TAPERED, Kind::Chamfer, 0.8)],
            volume(v4101_tapered, 10),
        ),
    },
    Standin {
        issue: "#4101",
        group: "F11",
        what: "control: the same on the square plug",
        case: row(
            "4101-square-plug-end-loop-0.8",
            plug_square,
            &[(PLUG_END_SQUARE, Kind::Chamfer, 0.8)],
            volume(v4101_square, 10),
        ),
    },
    Standin {
        issue: "#5141",
        group: "F11",
        what: "two distances 12 on the arm's top (its whole length) and 3 down its 5 mm end",
        case: row(
            "5141-arm-end-12-by-3",
            arm,
            &[(ARM_END, two(0.25, ALONG_TOP), 12.0)],
            volume(v5141_12_3, 11),
        ),
    },
    Standin {
        issue: "#5141",
        group: "F11",
        what: "12 by 1, which the report built",
        case: row(
            "5141-arm-end-12-by-1",
            arm,
            &[(ARM_END, two(1.0 / 12.0, ALONG_TOP), 12.0)],
            volume(v5141_12_1, 11),
        ),
    },
    Standin {
        issue: "#5141",
        group: "F11",
        what: "12 by 2.5, the report's largest that built",
        case: row(
            "5141-arm-end-12-by-2.5",
            arm,
            &[(ARM_END, two(2.5 / 12.0, ALONG_TOP), 12.0)],
            volume(v5141_12_25, 11),
        ),
    },
    Standin {
        issue: "#5141",
        group: "F11",
        what: "8 by 3, refused in the report",
        case: row(
            "5141-arm-end-8-by-3",
            arm,
            &[(ARM_END, two(0.375, ALONG_TOP), 8.0)],
            volume(v5141_8_3, 11),
        ),
    },
    Standin {
        issue: "#5141",
        group: "F11",
        what: "an equal 12, whose leg is longer than the 5 mm end face: the plane carried on across the arm's bottom (BL16)",
        case: row(
            "5141-arm-end-equal-12-across-the-bottom",
            arm,
            &[(ARM_END, Kind::Chamfer, 12.0)],
            volume(v5141_equal_12, 10),
        ),
    },
    Standin {
        issue: "#19966",
        group: "F11",
        what: "equal 0.5 on a hemisphere's rim (plane to sphere, 90°): the ball 0.5 tan 45°'s chord",
        case: row(
            "19966-hemisphere-rim-equal-0.5",
            hemisphere,
            &[(HEMI_RIM, Kind::Chamfer, 0.5)],
            volume(v19966_equal_05, 3),
        ),
    },
    Standin {
        issue: "#19966",
        group: "F11",
        what: "equal 1 on the rim of a ball of radius 10 cut at z = 5 (120°): the ball √3's chord",
        case: row(
            "19966-ball-cut-at-120-degrees-equal-1",
            sphere_cut_at_5,
            &[(RIM_AT_5, Kind::Chamfer, 1.0)],
            volume(v19966_120, 3),
        ),
    },
    Standin {
        issue: "#19966",
        group: "F11",
        what: "equal 0.5 on a half cylinder's straight edge (plane to cylinder curving across the edge)",
        case: row(
            "19966-half-cylinder-edge-equal-0.5",
            half_cylinder,
            &[(HALF_CYL_EDGE, Kind::Chamfer, 0.5)],
            volume(v19966_half_cylinder, 5),
        ),
    },
    Standin {
        issue: "#19967",
        group: "F11",
        what: "case 1, plane against cone: equal 0.5 on a frustum's top rim, both sections lines",
        case: row(
            "19967-frustum-top-rim-equal-0.5",
            frustum,
            &[(FRUSTUM_TOP, Kind::Chamfer, 0.5)],
            volume(v19967_frustum, 4),
        ),
    },
    Standin {
        issue: "#19967",
        group: "F11",
        what: "case 2: end chamfers 0.5 whose bands come exactly tangent to the neck's circle (the end face pinches at two points)",
        case: row(
            "19967-end-chamfers-tangent-to-the-neck-0.5",
            bar_and_neck,
            &[(BAR_END_EDGES, Kind::Chamfer, 0.5)],
            bounds(v19967_tangent_lo, v19967_tangent_hi),
        ),
    },
    Standin {
        issue: "#19967",
        group: "F11",
        what: "control: 0.49, short of the neck",
        case: row(
            "19967-end-chamfers-short-of-the-neck-0.49",
            bar_and_neck,
            &[(BAR_END_EDGES, Kind::Chamfer, 0.49)],
            volume(v19967_short, 10),
        ),
    },
    Standin {
        issue: "#19967",
        group: "F11",
        what: "case 3: equal 0.5 on an upright edge whose top end meets a sliver face 0.02 wide",
        case: row(
            "19967-upright-edge-ending-on-a-sliver-0.5",
            sliver_box,
            &[(SLIVER_UPRIGHT, Kind::Chamfer, 0.5)],
            volume(v19967_sliver, 8),
        ),
    },
    Standin {
        issue: "#19967",
        group: "F11",
        what: "case 4: a wall-and-arc chain and a notch edge, apart, chamfered 0.5 in one ask; their bands come close near their free ends",
        case: row(
            "19967-arc-chain-and-notch-edge-in-one-ask-0.5",
            notch_block,
            &[(NOTCH_BOTTOM, Kind::Chamfer, 0.5)],
            bounds(v19967_notch_lo, v19967_notch_hi),
        ),
    },
    Standin {
        issue: "#20162",
        group: "F11",
        what: "equal 2 on the hemisphere's rim: the ball 2's chord",
        case: row(
            "20162-hemisphere-rim-equal-2",
            hemisphere,
            &[(HEMI_RIM, Kind::Chamfer, 2.0)],
            volume(v20162_equal_2, 3),
        ),
    },
    Standin {
        issue: "#20162",
        group: "F11",
        what: "two distances on the hemisphere's rim: 1 on the sphere, 2 on the plane",
        case: row(
            "20162-hemisphere-rim-1-on-sphere-2-on-plane",
            hemisphere,
            &[(HEMI_RIM, two(2.0, DOWN), 1.0)],
            volume(v20162_two, 3),
        ),
    },
    Standin {
        issue: "#24507",
        group: "F11",
        what: "a concave two-distance chamfer 0.321 on the flange, 0.341 up the web, at the foot of an L web 3.25 long",
        case: row(
            "24507-web-foot-0.321-by-0.341",
            web_direct,
            &[(WEB_FOOT, two(0.341 / 0.321, ALONG_FLANGE), 0.321)],
            volume(v24507, 9),
        ),
    },
    Standin {
        issue: "#24507",
        group: "F11",
        what: "the same on the web built again another way (a dimension set to its own value)",
        case: row(
            "24507-web-foot-0.321-by-0.341-joined",
            web_joined,
            &[(WEB_FOOT, two(0.341 / 0.321, ALONG_FLANGE), 0.321)],
            volume(v24507, 9),
        ),
    },
    Standin {
        issue: "#24507",
        group: "F11",
        what: "the same with the web's top corner 1e-7 off (the sketch points read back that far off)",
        case: row(
            "24507-web-foot-0.321-by-0.341-corner-off-1e-7",
            web_shifted,
            &[(WEB_FOOT, two(0.341 / 0.321, ALONG_FLANGE), 0.321)],
            volume(v24507_shifted, 9),
        ),
    },
    Standin {
        issue: "#24507",
        group: "F11",
        what: "control: equal 0.341, which the report built",
        case: row(
            "24507-web-foot-equal-0.341",
            web_direct,
            &[(WEB_FOOT, Kind::Chamfer, 0.341)],
            volume(v24507_equal, 9),
        ),
    },
    Standin {
        issue: "core#3429",
        group: "F11",
        what: "two distances 20 by 20 on a bracket plate's upright corner edge, a tube standing on the plate",
        case: row(
            "core3429-bracket-corner-20-by-20",
            bracket,
            &[(BRACKET_CORNER, two(1.0, ALONG_X), 20.0)],
            volume(v3429_20_20, 11),
        ),
    },
    Standin {
        issue: "core#3429",
        group: "F11",
        what: "the same equal 20",
        case: row(
            "core3429-bracket-corner-equal-20",
            bracket,
            &[(BRACKET_CORNER, Kind::Chamfer, 20.0)],
            volume(v3429_20_20, 11),
        ),
    },
    Standin {
        issue: "core#3429",
        group: "F11",
        what: "20 along x by 30 along y",
        case: row(
            "core3429-bracket-corner-20-by-30",
            bracket,
            &[(BRACKET_CORNER, two(1.5, ALONG_X), 20.0)],
            volume(v3429_20_30, 11),
        ),
    },
    // -- F12 --
    Standin {
        issue: "#13203",
        group: "F12",
        what: "chamfer 0.5 round a pocket's rim from one pick, the run through its four corner arcs (radius 2, extruded)",
        case: row(
            "13203-pocket-rim-through-arcs-0.5",
            pocket_arcs,
            &[(POCKET_RIM, Kind::Chamfer, 0.5)],
            volume(v13203_pocket, 23),
        ),
    },
    Standin {
        issue: "#13203",
        group: "F12",
        what: "the same, the pocket's corner arcs made by rounding its upright edges 2 first",
        case: row(
            "13203-pocket-rim-through-rounds-0.5",
            pocket_rounded,
            &[(POCKET_RIM, Kind::Chamfer, 0.5)],
            volume(v13203_pocket, 23),
        ),
    },
    Standin {
        issue: "#13203",
        group: "F12",
        what: "chamfer 0.5 round a plate's outer rim, four lines and four arcs of radius 3",
        case: row(
            "13203-outer-rim-through-arcs-0.5",
            rounded_plate,
            &[(PLATE_RIM, Kind::Chamfer, 0.5)],
            volume(v13203_outer, 18),
        ),
    },
    Standin {
        issue: "#15082",
        group: "F12",
        what: "chamfer 1 on a bar's top rim, two sides and the rounded end between them, a hole in the end",
        case: row(
            "15082-bar-rounded-end-rim-1",
            rounded_bar,
            &[(BAR_RIM, Kind::Chamfer, 1.0)],
            volume(v15082, 10),
        ),
    },
    Standin {
        issue: "core#3420",
        group: "F12",
        what: "chamfer 0.5 on a slot's rim loop through a plate (two lines, two half arcs)",
        case: row(
            "core3420-slot-rim-loop-0.5",
            slotted_plate,
            &[(SLOT_RIM, Kind::Chamfer, 0.5)],
            volume(v3420, 14),
        ),
    },
    Standin {
        issue: "core#3461",
        group: "F12",
        what: "chamfer 1 on one box edge",
        case: row(
            "core3461-one-box-edge-1",
            box40,
            &[(BOX_TOP_FRONT, Kind::Chamfer, 1.0)],
            volume(v3461_one, 7),
        ),
    },
    Standin {
        issue: "core#3461",
        group: "F12",
        what: "chamfer 0.05 in on a box's top loop and its four upright edges: three chamfers meet at each top corner",
        case: row(
            "core3461-box-top-loop-and-uprights-1.27",
            box40,
            &[(BOX_TOP_AND_UPRIGHTS, Kind::Chamfer, INCH20)],
            volume(v3461_loop, 14),
        ),
    },
    Standin {
        issue: "core#3461",
        group: "F12",
        what: "chamfer 0.5 on a hole's rim and a plate edge beside it, in one ask",
        case: row(
            "core3461-hole-rim-and-edge-0.5",
            holed_plate,
            &[(HOLE_RIM_AND_EDGE, Kind::Chamfer, 0.5)],
            volume(v3461_hole, 9),
        ),
    },
];

/// Every case of the file's table (SX-05's sweep and SX-27's report read it).
#[allow(dead_code, reason = "read by the suite's report (SX-27)")]
pub(crate) fn cases() -> Vec<CaseN> {
    PART_1.iter().map(|s| s.case).collect()
}

// ---- distance-and-angle rows -----------------------------------------------------------------

/// A distance-and-angle chamfer: `distance` along the face through `along_at`, at `angle`
/// (radians) to it, on the pick's smooth run.
pub(crate) struct AngleRow {
    /// `#N` or `core#N`.
    pub issue: &'static str,
    /// What the body and the ask show.
    pub what: &'static str,
    /// The id.
    pub id: &'static str,
    /// The body.
    pub body: fn() -> Result<Brep, String>,
    /// A point on the edge.
    pub pick: [f64; 3],
    /// A point inside the face the distance is measured along.
    pub along_at: [f64; 3],
    /// The distance, mm.
    pub distance: f64,
    /// The angle to that face, radians.
    pub angle: f64,
    /// What it must give.
    pub expect: Expect,
}

/// `15°`.
const DEG15: f64 = PI / 12.0;

pub(crate) const ANGLE_ROWS: &[AngleRow] = &[
    AngleRow {
        issue: "#2692",
        what: "16.2 down the L block's upright inner face at 15°: the plane through the feet, carried on, would meet the base; the chamfer takes only its wedge",
        id: "2692-distance-angle-plane-would-meet-the-base",
        body: lblock,
        pick: [20.0, 20.0, 30.0],
        along_at: [20.0, 20.0, 20.0],
        distance: 16.2,
        angle: DEG15,
        expect: volume(v2692, 9),
    },
    AngleRow {
        issue: "#20162",
        what: "1 along the hemisphere's flat face at 45°, the line ending on the sphere (BL30)",
        id: "20162-hemisphere-rim-1-along-the-plane-at-45",
        body: hemisphere,
        pick: [H5, H5, 0.0],
        along_at: [1.0, 1.0, 0.0],
        distance: 1.0,
        angle: FRAC_PI_4,
        expect: volume(v20162_angle, 3),
    },
];

/// The ask of an angle row on `body`.
fn angle_ask(body: &Brep, r: &AngleRow) -> Result<BlendAsk, String> {
    let edge = crate::suite::run::try_edge_at(body, r.pick)?;
    let along = crate::suite::run::try_face_at(body, r.along_at)?;
    Ok(BlendAsk {
        edges: chain(body, edge),
        size: Size::Chamfer(Chamfer::DistanceAngle {
            distance: mm(r.distance),
            angle: r.angle,
            along,
        }),
        section: Section::Chord,
    })
}

/// Judges the angle rows into `tally` as `suite::judge` judges a table's: I1, I2 with I5,
/// I6 and I7.
fn angle_rows(rows: &[AngleRow], tally: &mut Tally) {
    for r in rows {
        let set_up = (r.body)().and_then(|b| angle_ask(&b, r).map(|a| (b, vec![a])));
        let v = match set_up {
            Err(why) => Verdict::new(Class::NotJudged, why),
            Ok((body, asks)) => {
                let out = run(&body, &asks, &opts());
                if let Outcome::Built { sound, .. } = &out {
                    tally.count(Invariant::Contract, sound.is_ok());
                }
                let mut v = against_truth(&out, &r.expect);
                if out.body().is_some() {
                    tally.count(Invariant::Truth, v.class.passes());
                }
                let d = twice(&body, &asks, &opts());
                tally.count(Invariant::Determinism, d.is_ok());
                let o = any_order(&body, &asks, &opts());
                if !matches!(o, relations::Outcome::NotJudged(_)) {
                    tally.count(Invariant::Order, !o.is_broken());
                }
                for x in [d.err(), o.is_broken().then(|| o.to_string())]
                    .into_iter()
                    .flatten()
                {
                    if v.class.passes() {
                        v = Verdict::new(Class::Defect, x);
                    } else {
                        v.why = format!("{}; {x}", v.why);
                    }
                }
                v
            }
        };
        tally.judge(r.id, v);
    }
}

/// Cases scx does not meet at the commit in the module doc.
const KNOWN: &[Known] = &[
    Known {
        case: "19967-arc-chain-and-notch-edge-in-one-ask-0.5",
        cause: "unsupported: blend_unrolled (BL16): the overflow is not built: the corner at the vertex is no turn of two rounds or end face",
        row: "I/19967-arc-chain-and-notch-edge-in-one-ask-0.5",
    },
    Known {
        case: "19967-end-chamfers-tangent-to-the-neck-0.5",
        cause: "defect: built, but check: 1 findings (Some(LoopNotNested { face: FaceId(2), inner: 1, within: None })), 0 undecided (None); BROKEN: as given: check: 1 findings (Some(LoopNotNested { face: FaceId(2), inner: 1, within: None })), 0 undecided (None)",
        row: "I/19967-end-chamfers-tangent-to-the-neck-0.5",
    },
];

// ---- the tests -------------------------------------------------------------------------------

/// Every row of the file judged into one tally against its `KNOWN`, as its tests judge them
/// slice by slice: what the suite's report (`suite_report`) reads.
pub(crate) fn tallies() -> Vec<(&'static str, Tally)> {
    let mut tally = Tally::new(KNOWN);
    table_n(&cases(), |_| true, &mut tally);
    angle_rows(ANGLE_ROWS, &mut tally);
    vec![("reported: F11 F12 chamfers", tally)]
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
fn chamfer_reports_f11_distance_types() {
    run_part(&of_group("F11"), "reported: F11 chamfer distance types");
}

#[test]
fn chamfer_reports_f11_distance_and_angle() {
    let mut tally = Tally::new(KNOWN);
    angle_rows(ANGLE_ROWS, &mut tally);
    let report = tally.report("reported: F11 distance and angle");
    println!("{report}");
    assert!(tally.clean(), "{report}");
}

#[test]
fn chamfer_reports_f12_small_chamfers() {
    run_part(&of_group("F12"), "reported: F12 small chamfers");
}

/// `BL30`: a distance measured along a curved face could be read along the arc, as a chord
/// or on the tangent plane; scx refuses it by name rather than pick one.
#[test]
fn a_distance_and_angle_measured_along_the_sphere_is_refused_by_name() {
    let body = hemisphere().unwrap();
    let edge = edge_at(&body, [H5, H5, 0.0]);
    let along = face_at(&body, [0.0, 0.0, -5.0]);
    let ask = BlendAsk {
        edges: chain(&body, edge),
        size: Size::Chamfer(Chamfer::DistanceAngle {
            distance: mm(1.0),
            angle: FRAC_PI_4,
            along,
        }),
        section: Section::Chord,
    };
    match run(&body, &[ask], &opts()) {
        Outcome::Refused { kind, text, .. } => {
            assert_eq!(kind, ErrorKind::Refused, "{text}");
            assert!(text.contains("curved"), "{text}");
        }
        other => panic!("not refused: {}", other.line()),
    }
}

#[test]
fn the_chamfer_closed_forms_agree_with_a_second_derivation() {
    let close = |a: f64, b: f64, what: &str| {
        assert!(
            (a - b).abs() <= 1e-11 * a.abs().max(b.abs()).max(1.0),
            "{what}: {a} against {b}"
        );
    };
    // Green on a quarter disc of radius 2: area π, first moment r³/3
    let (a, m) = green(
        [0.0, 0.0],
        &[
            Piece::To([2.0, 0.0]),
            Piece::Arc {
                centre: [0.0, 0.0],
                to: [0.0, 2.0],
                ccw: true,
            },
            Piece::To([0.0, 0.0]),
        ],
    );
    close(a, PI, "quarter disc area");
    close(m, 8.0 / 3.0, "quarter disc moment");
    // the rim's section by slices: ∬ ρ dA = ∫ (R² − z² − ρ_chord(z)²)/2 dz from F_s to the
    // plane, the chord ρ linear in z
    for (big_r, h, dp, ds) in [
        (5.0, 0.0, 0.5, 0.5),
        (5.0, 0.0, 2.0, 2.0),
        (5.0, 0.0, 2.0, 1.0),
        (10.0, 5.0, 1.0, 1.0),
    ] {
        let (rp, rs) = rim_offsets(big_r, h, dp, ds);
        let (fp, fs) = rim_feet(big_r, h, rp, rs);
        let chord = |z: f64| fs[0] + (fp[0] - fs[0]) * (z - fs[1]) / (fp[1] - fs[1]);
        let m = integral(
            |z| (big_r * big_r - z * z - chord(z) * chord(z)) / 2.0,
            fs[1],
            h,
        );
        close(
            rim_taken(big_r, h, rp, rs),
            2.0 * PI * m,
            "rim section by slices",
        );
    }
    // at 90° the plane's leg is R − √((R − d)² − d²): 0.5279 at R 5, d 0.5 (#20162's table)
    let (rp, rs) = rim_offsets(5.0, 0.0, 0.5, 0.5);
    let (fp, _) = rim_feet(5.0, 0.0, rp, rs);
    close(5.0 - fp[0], 5.0 - 20f64.sqrt(), "the plane's leg at 0.5");
    // the half cylinder's section by slices, area
    let (fp, fs) = rim_feet(5.0, 0.0, rp, rs);
    let chord = |z: f64| fs[0] + (fp[0] - fs[0]) * (z - fs[1]) / (fp[1] - fs[1]);
    let a = integral(|z| (25.0 - z * z).sqrt() - chord(z), fs[1], 0.0);
    close(
        half_cylinder_section(5.0, rp, rs),
        a,
        "half cylinder section",
    );
    // the square plug's chamfers: the four prisms less the four corner pyramids d³/3 each
    // pair of square chamfers shares
    let d = 0.8;
    let by_hand =
        14.8 * 12.0 * 6.5 - straight_chamfer(d, d, 2.0 * 14.8 + 2.0 * 6.5) + 4.0 * d * d * d / 3.0;
    close(v4101_square(), by_hand, "the square plug");
    // the box's top loop and uprights: 8 prisms, the 4 top corners' three-chamfer overlap
    // (chamfer_mitre3's 3d³/4) and the bottom corners' upright prisms run out square
    let d = INCH20;
    let by_hand = 24000.0 - straight_chamfer(d, d, 2.0 * 40.0 + 2.0 * 30.0 + 4.0 * 20.0)
        + 4.0 * 3.0 * d * d * d / 4.0;
    close(v3461_loop(), by_hand, "the box's loop and uprights");
    // the sliver box: the box less the sliver's prism and the chamfer's, plus what both
    // take: at each y in [0, s], z from 3.98 + y to 4 (s − y high) and x from 9.5 + y to 10
    // (d − y long), so ∫₀^s (s − y)(d − y) dy
    let s = 0.02;
    let d = 0.5;
    let overlap = integral(|y| (s - y) * (d - y), 0.0, s);
    let by_hand = 400.0 - s * s / 2.0 * 10.0 - straight_chamfer(d, d, 4.0) + overlap;
    close(v19967_sliver(), by_hand, "the sliver box");
}

#[test]
fn every_chamfer_row_names_its_issue_and_every_known_entry_covers_a_case() {
    let mut seen = std::collections::BTreeSet::new();
    let ids = PART_1
        .iter()
        .map(|s| (s.issue, s.case.id, s.what))
        .chain(ANGLE_ROWS.iter().map(|r| (r.issue, r.id, r.what)));
    for (issue, id, what) in ids {
        assert!(seen.insert(id), "{id} is in the tables twice");
        let n = issue.trim_start_matches('#').replace("core#", "core");
        assert!(
            id.starts_with(&format!("{n}-")),
            "{id}: the id does not start with its issue {issue}"
        );
        assert!(!what.is_empty(), "{id}");
    }
    for s in PART_1 {
        assert!(
            s.group == "F11" || s.group == "F12",
            "{}: group {}",
            s.case.id,
            s.group
        );
    }
    // the three family tests run every row once between them, so an entry that covers no
    // row of either table covers no case of any tally
    let unused: Vec<&str> = KNOWN
        .iter()
        .filter(|k| {
            !PART_1.iter().any(|s| k.covers(s.case.id))
                && !ANGLE_ROWS.iter().any(|r| k.covers(r.id))
        })
        .map(|k| k.case)
        .collect();
    assert!(
        unused.is_empty(),
        "known entries that cover no case: {unused:?}"
    );
}
