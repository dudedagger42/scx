// Written for solidcorex. Apache-2.0.
//! Family I, group F7 (plan 3.9): rounds and chamfers on free-form faces. Each row is a
//! stand-in, the smallest synthetic body that shows the geometry a public issue's text
//! describes, built from primitives, lofts and extrusions of cubics and ellipse arcs, or with
//! an analytic face replaced by its exact NURBS image (`Surface::to_nurbs`, as
//! `nurbs_support.rs` does: the same point set, so the analytic closed form holds):
//!
//! - **Spline outlines** (#3779, #18294, core#3299): the top loop of a prism on a closed
//!   outline of four cubic Bézier quarters, tangent and curvature continuous at the joints,
//!   chamfered or rounded; core#3299's is lofted and hollowed by a smaller copy of itself
//!   from inside, open at the top (a shelled loft), and rounded on its outer rim. The truths
//!   are the tube formula below.
//! - **Lofts** (#13515, #17015, #18859, #21547, core#3373, #19187): a round on the foot of a
//!   loft of two circles, straight (the control) and tilted (an oblique cylinder, the
//!   report's elliptic-cylinder side), and on the foot of the right elliptic cylinder whose
//!   section is that oblique cylinder's normal section; on the large rim of a frustum (the
//!   control) and of a loft of two similar ellipses (#17015: the report's two ends differ in
//!   shape, a loft whose volume has no closed form here, so the ends here are similar); on
//!   the top rim of a cone leaning 40° (the control) and of a loft of two similar ellipses
//!   whose major ends lean 40° (#21547's drafted ellipse: the draft's offset wall is not
//!   built here); the rim of a loft through fluted sections of arcs (#18859) and its circular
//!   control; a long edge of a hexagon lofted to itself turned 20° (core#3373's twisted
//!   sweep; the report's twist and its scale reduced to one turn of two sections); and the
//!   edges where a sphere trims the twisted ruled walls of a square lofted to itself turned
//!   30° (#19187, acid-9 stage 4 at half size, without its bore).
//! - **NURBS images** (#5535, #13253, #15326, core#3303): the rim under a sphere band (a
//!   mushroom top on a stem, the report's revolved spline), analytic and with the band as
//!   its NURBS image; the valley between two parallel pipes joined side by side (the report's
//!   mirrored sweep, at its straight part), analytic and with both walls as images; a
//!   cylindrical cap's rim rounded and chamfered with its side as an image, and the root of
//!   a curved arm (closed into a ring, so the root has no end) rounded on a plate; the
//!   upright edge where a cylinder joins a block on its cubic side face.
//!
//! **The tube formula.** A round `r` on the edge between a plane and a wall square to it,
//! along a closed convex plane curve of length `L` with radius of curvature above `r`
//! everywhere, removes `A(r) (L − 2π c(r))`: in the section square to the edge at arc length
//! `s` a point `u` inside the wall sweeps `(1 − κ(s) u) ds`, so the removed volume is
//! `∫ (A − κ M) ds = A L − M ∫ κ ds = A L − 2π M`, `M = c A` the section's first moment about
//! the wall (Pappus's theorem along a plane curve). An equal chamfer `d`: `d²/2 (L − 2π d/3)`.
//! The second derivation in `the_freeform_closed_forms_agree_with_a_second_derivation`
//! integrates the inset outline's area layer by layer (Steiner: inset by `w` a convex outline
//! loses `L w − π w²`).
//!
//! **Bounds** (the plan's rule for anything else): the body's closed-form volume above, and
//! below it the body less a square prism along each picked edge, its side `t` at least the
//! reach of the round's tangent lines from the edge (`r` for an interior angle of 90° or
//! more, `r cot(α/2)` below it) with a margin of half again for the faces' curvature over
//! that reach; for #19187 the body less everything within `2r` of the trimming sphere (no
//! ball of radius `r` in the body touching the sphere reaches deeper).
//!
//! Not written: core#3408 (a stitched-and-combined body round a moulded nozzle; its text
//! gives no shape to build, so it needs the reporter's file).
//!
//! Recipes: synthetic stand-ins from the public text of the issues each row names (read with
//! `gh issue view`, and `-R tangency-labs/solidcore` for `core#N`); no reporter file, name,
//! part or attachment coordinate is in any of them, and every size is the suite's own.
//! Truths are closed forms derived here or in `suite::truth` (some by `truth::integral` of an
//! exact section), or closed-form bounds; never a kernel's output. The table is piece SX-23
//! (#3779 #5535 #13253 #13515 #15326 #17015 #18294 #18859 #19187 #21547 core#3299 core#3303
//! core#3373 core#3408).
//!
//! `KNOWN` measured at scx `2b14edd0aa518ce52554b3fdd6845d3310245911` (the suite's base on
//! the fork's `blend-suite` branch).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{PI, TAU};
use std::sync::Arc;

use scx_blend::BlendOptions;
use scx_boolean::BooleanOp;
use scx_brep::Brep;
use scx_brep::op::PlainCx;
use scx_make::loft::{Loft, Section, loft};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made::{self, Region, Segment, Span};
use scx_testkit::relations::Known;

use crate::suite::bodies::{block_at, combine, cylinder_at};
use crate::suite::judge::{CaseN, Expect, Tally, table_n};
use crate::suite::run::{Kind, doc, mm, vol, with_cx};
use crate::suite::truth::{
    integral, ring_chamfer, ring_round, spandrel, spandrel_centroid, wedge_spandrel,
};

/// Which test runs a row: the issue slices of the module doc.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Slice {
    /// Prisms and lofts on outlines of cubics.
    Outline,
    /// Lofts of circles, ellipses, arcs and twisted polygons.
    Loft,
    /// Analytic bodies and their faces' NURBS images.
    Image,
}

/// One stand-in: the issue it stands in for, its group, what its body shows, and the case.
pub(crate) struct Standin {
    /// `#N` (a SolidCraft issue) or `core#N`.
    pub issue: &'static str,
    /// The issue group of plan 3.9: `F7`.
    pub group: &'static str,
    /// The test that runs it.
    pub slice: Slice,
    /// What the body and the ask show, from the issue's text.
    pub what: &'static str,
    /// The case.
    pub case: CaseN,
}

// ---- plane loops, by Green's theorem ------------------------------------------------------

/// A cubic Bézier's four points.
type Bez = [[f64; 2]; 4];

/// The point of `b` at `s`.
fn bez(b: &Bez, s: f64) -> [f64; 2] {
    let t = 1.0 - s;
    let w = [t * t * t, 3.0 * t * t * s, 3.0 * t * s * s, s * s * s];
    [0, 1].map(|k| (0..4).map(|i| w[i] * b[i][k]).sum())
}

/// The derivative of `b` at `s`.
fn bez_d(b: &Bez, s: f64) -> [f64; 2] {
    let t = 1.0 - s;
    let w = [3.0 * t * t, 6.0 * t * s, 3.0 * s * s];
    [0, 1].map(|k| (0..3).map(|i| w[i] * (b[i + 1][k] - b[i][k])).sum())
}

/// A piece of a plane loop, from the end of the piece before it.
#[derive(Clone, Copy)]
enum Piece {
    /// A straight line to this point.
    To([f64; 2]),
    /// The arc about `centre` to `to`, the shorter way round (every arc here turns less than
    /// a half turn).
    Arc { centre: [f64; 2], to: [f64; 2] },
    /// The cubic `b` from its parameter `from` to `to`.
    Cubic { b: Bez, from: f64, to: f64 },
}

/// `∮ g(p, p')` over the loop from `start` through `pieces`, each piece mapped from `[0, 1]`
/// and integrated by `truth::integral` (a polynomial on lines and cubics, trigonometric on
/// arcs).
fn around(start: [f64; 2], pieces: &[Piece], g: impl Fn([f64; 2], [f64; 2]) -> f64) -> f64 {
    let mut p = start;
    let mut sum = 0.0;
    for piece in pieces {
        match *piece {
            Piece::To(q) => {
                let d = [q[0] - p[0], q[1] - p[1]];
                sum += integral(|t| g([p[0] + t * d[0], p[1] + t * d[1]], d), 0.0, 1.0);
                p = q;
            }
            Piece::Arc { centre: c, to } => {
                let r = fmath::hypot(p[0] - c[0], p[1] - c[1]);
                let a0 = fmath::atan2(p[1] - c[1], p[0] - c[0]);
                let mut a1 = fmath::atan2(to[1] - c[1], to[0] - c[0]);
                if a1 - a0 > PI {
                    a1 -= TAU;
                }
                if a0 - a1 > PI {
                    a1 += TAU;
                }
                let sweep = a1 - a0;
                sum += integral(
                    |t| {
                        let (s, co) = fmath::sin_cos(a0 + t * sweep);
                        g(
                            [c[0] + r * co, c[1] + r * s],
                            [-r * sweep * s, r * sweep * co],
                        )
                    },
                    0.0,
                    1.0,
                );
                p = to;
            }
            Piece::Cubic { b, from, to } => {
                let span = to - from;
                sum += integral(
                    |t| {
                        let d = bez_d(&b, from + t * span);
                        g(bez(&b, from + t * span), [d[0] * span, d[1] * span])
                    },
                    0.0,
                    1.0,
                );
                p = bez(&b, to);
            }
        }
    }
    sum
}

/// The signed area the loop bounds, `½ ∮ x dy − y dx`.
fn area(start: [f64; 2], pieces: &[Piece]) -> f64 {
    around(start, pieces, |p, d| (p[0] * d[1] - p[1] * d[0]) / 2.0)
}

/// The loop's length.
fn length(start: [f64; 2], pieces: &[Piece]) -> f64 {
    around(start, pieces, |_, d| fmath::hypot(d[0], d[1]))
}

/// The volume the region a loop bounds in the `(ρ, z)` half-plane sweeps in a whole turn
/// about the `z` axis: `∬ 2π ρ dA = π |∮ ρ² dz|` (Green's theorem).
fn swept(start: [f64; 2], pieces: &[Piece]) -> f64 {
    (PI * around(start, pieces, |p, d| p[0] * p[0] * d[1])).abs()
}

fn unit2(v: [f64; 2]) -> [f64; 2] {
    let n = fmath::hypot(v[0], v[1]);
    [v[0] / n, v[1] / n]
}

/// The section a round `r` takes from the corner at `p` between two straight faces leaving
/// it along the unit directions `d1` and `d2` (into the material's boundary): the tangent
/// points `p + r cot(α/2) dᵢ`, the ball's centre `r / sin(α/2)` along the bisector, the loop
/// `p`, `T₁`, the ball's arc, `T₂`, back to `p`.
fn corner_loop(p: [f64; 2], d1: [f64; 2], d2: [f64; 2], r: f64) -> ([f64; 2], Vec<Piece>) {
    let alpha = fmath::acos(d1[0] * d2[0] + d1[1] * d2[1]);
    let reach = r / fmath::tan(alpha / 2.0);
    let bis = unit2([d1[0] + d2[0], d1[1] + d2[1]]);
    let to_c = r / fmath::sin(alpha / 2.0);
    let c = [p[0] + to_c * bis[0], p[1] + to_c * bis[1]];
    let t1 = [p[0] + reach * d1[0], p[1] + reach * d1[1]];
    let t2 = [p[0] + reach * d2[0], p[1] + reach * d2[1]];
    (
        p,
        vec![
            Piece::To(t1),
            Piece::Arc { centre: c, to: t2 },
            Piece::To(p),
        ],
    )
}

// ---- bodies ---------------------------------------------------------------------------------

fn pt(q: [f64; 2]) -> Point2 {
    Point2::new(q[0], q[1])
}

fn level(z: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn e(x: impl core::fmt::Debug) -> String {
    format!("{x:?}")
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

/// The prism on the closed loop `segs` of the world `x, y` plane from `z = lo` to `hi`.
fn extruded(segs: Vec<Segment>, lo: f64, hi: f64) -> Result<Brep, String> {
    let doc = doc();
    let region = Region::new(segs, vec![], doc.resolution()).map_err(e)?;
    let span = scx_make::Span {
        start: mm(lo),
        end: mm(hi),
    };
    with_cx(|cx| scx_make::extrude(&region, &Frame::WORLD, span, cx))
        .map(|m| m.body)
        .map_err(e)
}

/// The loft through `sections` (each a loop at a height), free at both ends.
fn lofted(sections: Vec<(f64, Vec<Segment>)>) -> Result<Brep, String> {
    let doc = doc();
    let s: Vec<Section> = sections
        .into_iter()
        .map(|(z, segs)| Section::new(level(z), segs))
        .collect();
    loft(&s, &Loft::new(), &mut PlainCx::new().cx(&doc))
        .map(|m| m.body)
        .map_err(|x| format!("loft: {x:?}"))
}

/// `body` with each face whose surface `pick` takes replaced by its exact NURBS image: over
/// the face's box, or over one whole turn from the box's start where `turn` (a closed face,
/// whose box may pass the period by a rounding).
fn imaged(body: &Brep, pick: impl Fn(&Surface) -> bool, turn: bool) -> Result<Brep, String> {
    let ids: Vec<_> = body
        .faces()
        .filter(|f| pick(f.surface()))
        .map(scx_brep::Face::id)
        .collect();
    if ids.is_empty() {
        return Err("no face to image".into());
    }
    let mut draft = body.clone().into_draft();
    for f in ids {
        let face = body.face(f).ok_or("face")?;
        let b = face.uv_box().ok_or("no uv box")?;
        let over = if turn {
            let p = face.surface().domain().u.period().ok_or("not closed")?;
            Extent2d::from_bounds(b.min().x, b.min().y, b.min().x + p, b.max().y).ok_or("box")?
        } else {
            b
        };
        let image = face.surface().to_nurbs(&over).map_err(e)?;
        draft.face_mut(f).ok_or("face")?.surface = Surface::Nurbs(Arc::new(image));
    }
    draft
        .finish(&doc())
        .map(|(b, _)| b)
        .map_err(|u| format!("finish: {:?}", u.cause))
}

// ---- outlines of four cubic quarters ------------------------------------------------------

/// The closed outline of four cubic quarters through `(±a, 0)` and `(0, ±b)`, counter-
/// clockwise, the quarter from `(a, 0)` to `(0, b)` on the inner points `(a, k b)` and
/// `(k a, b)`, the others its mirror images: tangent and curvature continuous at the joints
/// (a mirror image meets itself so), convex for `0 < k < 1`.
#[derive(Clone, Copy, Debug)]
struct Blob {
    a: f64,
    b: f64,
    k: f64,
}

impl Blob {
    fn quarters(self) -> [Bez; 4] {
        let (a, b, k) = (self.a, self.b, self.k);
        [
            [[a, 0.0], [a, k * b], [k * a, b], [0.0, b]],
            [[0.0, b], [-k * a, b], [-a, k * b], [-a, 0.0]],
            [[-a, 0.0], [-a, -k * b], [-k * a, -b], [0.0, -b]],
            [[0.0, -b], [k * a, -b], [a, -k * b], [a, 0.0]],
        ]
    }

    /// The outline scaled by `f` about the origin.
    const fn scaled(self, f: f64) -> Self {
        Self {
            a: f * self.a,
            b: f * self.b,
            k: self.k,
        }
    }

    fn segments(self) -> Vec<Segment> {
        self.quarters()
            .iter()
            .map(|q| Segment::cubic(pt(q[0]), pt(q[1]), pt(q[2]), pt(q[3])))
            .collect()
    }

    fn pieces(self) -> Vec<Piece> {
        self.quarters()
            .iter()
            .map(|&b| Piece::Cubic {
                b,
                from: 0.0,
                to: 1.0,
            })
            .collect()
    }

    fn area(self) -> f64 {
        area([self.a, 0.0], &self.pieces())
    }

    fn length(self) -> f64 {
        length([self.a, 0.0], &self.pieces())
    }

    /// The middle of the first quarter, `(P₀ + 3P₁ + 3P₂ + P₃)/8`, at height `z`.
    const fn mid(self, z: f64) -> [f64; 3] {
        [
            self.a * (4.0 + 3.0 * self.k) / 8.0,
            self.b * (4.0 + 3.0 * self.k) / 8.0,
            z,
        ]
    }
}

/// The tube formula (module doc): a round `r` on a closed convex loop `l` long square to a
/// plane.
fn tube_round(l: f64, r: f64) -> f64 {
    spandrel(r) * (l - TAU * spandrel_centroid(r))
}

/// The same for an equal chamfer `d`.
fn tube_chamfer(l: f64, d: f64) -> f64 {
    d * d / 2.0 * (l - TAU * d / 3.0)
}

/// #3779: the outline `30 × 20`, its quarters on `k = 0.7`, 10 high.
const B3779: Blob = Blob {
    a: 15.0,
    b: 10.0,
    k: 0.7,
};

fn spline3779() -> Result<Brep, String> {
    let body = extruded(B3779.segments(), 0.0, 10.0)?;
    checked(body, B3779.area() * 10.0, "#3779's prism")
}

fn spline3779_c01() -> f64 {
    B3779.area() * 10.0 - tube_chamfer(B3779.length(), 0.1)
}

fn spline3779_c1() -> f64 {
    B3779.area() * 10.0 - tube_chamfer(B3779.length(), 1.0)
}

/// #18294: the outline `40 × 24` (the report's 200 × 120 at a fifth), its quarters on
/// `k = 0.55`, 10 high; and ten times that.
const B18294: Blob = Blob {
    a: 20.0,
    b: 12.0,
    k: 0.55,
};

fn spline18294(f: f64) -> Result<Brep, String> {
    let o = B18294.scaled(f);
    let body = extruded(o.segments(), 0.0, 10.0 * f)?;
    checked(body, o.area() * 10.0 * f, "#18294's prism")
}

fn spline18294_x1() -> Result<Brep, String> {
    spline18294(1.0)
}

fn spline18294_x10() -> Result<Brep, String> {
    spline18294(10.0)
}

fn spline18294_r06() -> f64 {
    B18294.area() * 10.0 - tube_round(B18294.length(), 0.6)
}

fn spline18294_x10_r6() -> f64 {
    let o = B18294.scaled(10.0);
    o.area() * 100.0 - tube_round(o.length(), 6.0)
}

/// core#3299: the outline `50 × 50` on `k = 0.75` lofted from `z = 0` to 60, less the
/// outline scaled by 0.9 lofted from `z = 5` up through the top: a cup with walls 2.5 thick
/// or more and a floor 5 thick.
const B3299: Blob = Blob {
    a: 25.0,
    b: 25.0,
    k: 0.75,
};

const CUP_IN: f64 = 0.9;

fn cup3299_v0() -> f64 {
    B3299.area() * (60.0 - 55.0 * CUP_IN * CUP_IN)
}

fn cup3299() -> Result<Brep, String> {
    let outer = lofted(vec![(0.0, B3299.segments()), (60.0, B3299.segments())])?;
    let inner = B3299.scaled(CUP_IN);
    let inner = lofted(vec![(5.0, inner.segments()), (65.0, inner.segments())])?;
    let cup = combine(&outer, &inner, BooleanOp::Subtract)?;
    checked(cup, cup3299_v0(), "core#3299's cup")
}

fn cup3299_r1() -> f64 {
    cup3299_v0() - tube_round(B3299.length(), 1.0)
}

fn cup3299_r05() -> f64 {
    cup3299_v0() - tube_round(B3299.length(), 0.5)
}

// ---- lofts --------------------------------------------------------------------------------

fn circle(c: [f64; 2], r: f64) -> Vec<Segment> {
    vec![Segment::circle(pt(c), r, Sense::Forward)]
}

/// The ellipse about the origin of half axes `a` (along x) and `b`, as two halves.
fn ellipse(a: f64, b: f64) -> Vec<Segment> {
    let o = Point2::new(0.0, 0.0);
    let major = Vec2::new(a, 0.0);
    let (p, q) = (o + major, o - major);
    vec![
        Segment::ellipse(o, major, b / a, [p, q], Sense::Forward),
        Segment::ellipse(o, major, b / a, [q, p], Sense::Forward),
    ]
}

/// The ellipse's perimeter, `∫ √(a² sin² t + b² cos² t) dt` over a turn.
fn ellipse_length(a: f64, b: f64) -> f64 {
    integral(
        |t| {
            let (s, c) = fmath::sin_cos(t);
            fmath::hypot(a * s, b * c)
        },
        0.0,
        TAU,
    )
}

/// The frustum of radii `r0` at `z = 0` and `r1` at `h`: `π h (r0² + r0 r1 + r1²) / 3`.
fn frustum(r0: f64, r1: f64, h: f64) -> f64 {
    PI * h * (r0 * r0 + r0 * r1 + r1 * r1) / 3.0
}

/// The volume a round `r` takes from the rim at the top `z = h` of the frustum of radii
/// `r0` at 0 and `r1` at `h` (material inside): its section at the corner between the top
/// (inward, `−ρ`) and the wall (down to `(r0, 0)`), turned about the axis.
fn frustum_top_round(r0: f64, r1: f64, h: f64, r: f64) -> f64 {
    let (p, pieces) = corner_loop([r1, h], [-1.0, 0.0], unit2([r0 - r1, -h]), r);
    swept(p, &pieces)
}

/// #13515: a loft of two circles of radius 4, at `z = 0` and 10, the top one's centre moved
/// `dx` along x (0 for the control; 2.1256, the report's, tilts it 12°).
fn loft13515(dx: f64) -> Result<Brep, String> {
    let body = lofted(vec![
        (0.0, circle([0.0, 0.0], 4.0)),
        (10.0, circle([dx, 0.0], 4.0)),
    ])?;
    checked(body, PI * 160.0, "#13515's loft")
}

fn loft13515_straight() -> Result<Brep, String> {
    loft13515(0.0)
}

fn loft13515_tilted() -> Result<Brep, String> {
    loft13515(DX13515)
}

const DX13515: f64 = 2.1256;

/// The control: the cylinder's foot rounded 1.5, a convex rim of radius 4.
fn loft13515_straight_r15() -> f64 {
    PI * 160.0 - ring_round(4.0, 1.5, true, TAU)
}

/// The oblique cylinder's foot rounded 1.5. Every ball touching the foot plane lies below
/// `z = 2r`, and the round's tangent lines reach less than `2r` across (the wall leans 12°
/// at most: `r cot(39°) + 2r tan 12° < 2r`), so the round takes at most the annulus `2r`
/// wide under `2r`; it takes something.
fn loft13515_tilted_lo() -> f64 {
    let (big, w) = (4.0, 3.0);
    PI * 160.0 - w * PI * (big * big - (big - w) * (big - w))
}

fn loft13515_tilted_hi() -> f64 {
    PI * 160.0
}

/// The oblique cylinder's normal section: the ellipse of half axes 4 and `4 cos θ`,
/// `tan θ = 2.1256 / 10`.
fn ellipse13515_b() -> f64 {
    4.0 * fmath::cos(fmath::atan2(DX13515, 10.0))
}

fn ellipse13515() -> Result<Brep, String> {
    let b = ellipse13515_b();
    let body = lofted(vec![(0.0, ellipse(4.0, b)), (10.0, ellipse(4.0, b))])?;
    checked(body, PI * 4.0 * b * 10.0, "#13515's elliptic cylinder")
}

/// Its foot rounded 1.5 by the tube formula (the least radius of curvature is
/// `b²/a ≈ 3.8`).
fn ellipse13515_r15() -> f64 {
    let b = ellipse13515_b();
    PI * 40.0 * b - tube_round(ellipse_length(4.0, b), 1.5)
}

/// #17015: the frustum from the circle of radius 15 at `z = 0` to 20 at 60 (the control),
/// and the loft from the ellipse `15 × 13.5` to `20 × 18` (similar, so the elliptic
/// frustum `h (A₀ + √(A₀A₁) + A₁)/3`).
fn frustum17015() -> Result<Brep, String> {
    let body = lofted(vec![
        (0.0, circle([0.0, 0.0], 15.0)),
        (60.0, circle([0.0, 0.0], 20.0)),
    ])?;
    checked(body, frustum(15.0, 20.0, 60.0), "#17015's frustum")
}

fn frustum17015_r2() -> f64 {
    frustum(15.0, 20.0, 60.0) - frustum_top_round(15.0, 20.0, 60.0, 2.0)
}

fn ellipses17015_v0() -> f64 {
    let (a0, a1) = (PI * 15.0 * 13.5, PI * 20.0 * 18.0);
    60.0 * (a0 + (a0 * a1).sqrt() + a1) / 3.0
}

fn ellipses17015() -> Result<Brep, String> {
    let body = lofted(vec![
        (0.0, ellipse(15.0, 13.5)),
        (60.0, ellipse(20.0, 18.0)),
    ])?;
    checked(body, ellipses17015_v0(), "#17015's elliptic loft")
}

/// The rim's interior angle is at least `90° − atan(5/60)`: the tangent lines reach
/// `r cot(42.6°) < 1.09 r`; a prism of side `1.5 r` along the rim, 20 × 18's perimeter.
fn ellipses17015_lo() -> f64 {
    let t = 1.5 * 2.0;
    ellipses17015_v0() - t * t * ellipse_length(20.0, 18.0)
}

fn ellipses17015_hi() -> f64 {
    ellipses17015_v0()
}

/// #21547: the cone from radius `5 + 6 tan 40°` at `z = 0` to 5 at 6 (its wall leans 40°
/// out going down, the control), and the loft from the ellipse `7.5 × 2.5` scaled by
/// `k = 1 + 6 tan 40° / 7.5` at `z = 0` to `7.5 × 2.5` at 6: the major ends lean 40°.
fn cone21547_r0() -> f64 {
    5.0 + 6.0 * fmath::tan(40f64.to_radians())
}

fn cone21547() -> Result<Brep, String> {
    let body = lofted(vec![
        (0.0, circle([0.0, 0.0], cone21547_r0())),
        (6.0, circle([0.0, 0.0], 5.0)),
    ])?;
    checked(body, frustum(cone21547_r0(), 5.0, 6.0), "#21547's cone")
}

fn cone21547_r02() -> f64 {
    frustum(cone21547_r0(), 5.0, 6.0) - frustum_top_round(cone21547_r0(), 5.0, 6.0, 0.2)
}

fn draft21547_k() -> f64 {
    1.0 + 6.0 * fmath::tan(40f64.to_radians()) / 7.5
}

fn draft21547_v0() -> f64 {
    let k = draft21547_k();
    6.0 * PI * 7.5 * 2.5 * (k * k + k + 1.0) / 3.0
}

fn draft21547() -> Result<Brep, String> {
    let k = draft21547_k();
    let body = lofted(vec![
        (0.0, ellipse(7.5 * k, 2.5 * k)),
        (6.0, ellipse(7.5, 2.5)),
    ])?;
    checked(body, draft21547_v0(), "#21547's drafted ellipse")
}

/// The top rim's interior angle is above 90° all round: a prism of side `1.5 r` along it.
fn draft21547_lo() -> f64 {
    let t = 1.5 * 0.2;
    draft21547_v0() - t * t * ellipse_length(7.5, 2.5)
}

fn draft21547_hi() -> f64 {
    draft21547_v0()
}

/// #18859: six arcs from valley to valley through crests 20 from the axis, the valleys 17
/// from it (the report's 3-point arcs), lofted from `z = 0` to 10 to itself. By symmetry arc
/// `i`'s centre lies on its crest's ray, `c` from the axis:
/// `(R − c)² = (V cos 30° − c)² + (V sin 30°)²`.
const FLUTE_R: f64 = 20.0;
const FLUTE_V: f64 = 17.0;
const FLUTE_H: f64 = 10.0;

/// The arcs' centre distance, radius and half sweep.
fn flute() -> (f64, f64, f64) {
    let (vc, vs) = (
        FLUTE_V * fmath::cos(PI / 6.0),
        FLUTE_V * fmath::sin(PI / 6.0),
    );
    let c = (FLUTE_R * FLUTE_R - FLUTE_V * FLUTE_V) / (2.0 * (FLUTE_R - vc));
    (c, FLUTE_R - c, fmath::atan2(vs, vc - c))
}

fn fluted_segments() -> Vec<Segment> {
    let (c, _, _) = flute();
    let at = |r: f64, deg: f64| {
        let (s, co) = fmath::sin_cos(deg.to_radians());
        Point2::new(r * co, r * s)
    };
    (0..6)
        .map(|i| {
            let mid = 60.0 * f64::from(i);
            Segment::arc(
                at(c, mid),
                at(FLUTE_V, mid - 30.0),
                at(FLUTE_V, mid + 30.0),
                Sense::Forward,
            )
        })
        .collect()
}

/// The hexagon of the valleys and six segments `ρ² (θ − sin θ)/2`, `θ` the arcs' sweep.
fn fluted_area() -> f64 {
    let (_, rho, half) = flute();
    let th = 2.0 * half;
    1.5 * 3f64.sqrt() * FLUTE_V * FLUTE_V + 6.0 * rho * rho * (th - fmath::sin(th)) / 2.0
}

fn fluted18859() -> Result<Brep, String> {
    let body = lofted(vec![(0.0, fluted_segments()), (FLUTE_H, fluted_segments())])?;
    checked(body, fluted_area() * FLUTE_H, "#18859's fluted loft")
}

/// The top rim rounded 0.5: each arc's round is the plain one (Pappus about the arc's axis)
/// at least `4r` from the valleys, where the rounds of two arcs meet; at most the prisms
/// `r × r` along the arcs and a cube `2r` at each valley.
fn fluted18859_hi() -> f64 {
    let (_, rho, half) = flute();
    let r = 0.5;
    let keep = 2.0 * half - 2.0 * (4.0 * r) / rho;
    fluted_area() * FLUTE_H - 6.0 * keep * (rho - spandrel_centroid(r)) * spandrel(r)
}

fn fluted18859_lo() -> f64 {
    let (_, rho, half) = flute();
    let r = 0.5;
    fluted_area() * FLUTE_H - 6.0 * r * r * rho * 2.0 * half - 6.0 * 8.0 * r * r * r
}

fn drum18859() -> Result<Brep, String> {
    let body = lofted(vec![
        (0.0, circle([0.0, 0.0], FLUTE_R)),
        (FLUTE_H, circle([0.0, 0.0], FLUTE_R)),
    ])?;
    checked(body, PI * 400.0 * FLUTE_H, "#18859's round lid")
}

fn drum18859_r05() -> f64 {
    PI * 400.0 * FLUTE_H - ring_round(FLUTE_R, 0.5, true, TAU)
}

/// The regular `n`-gon of circumradius `r` turned by `turn` radians, counter-clockwise.
fn polygon(n: u32, r: f64, turn: f64) -> Vec<Segment> {
    let at = |i: u32| {
        let (s, c) = fmath::sin_cos(turn + TAU * f64::from(i) / f64::from(n));
        Point2::new(r * c, r * s)
    };
    (0..n)
        .map(|i| Segment::line(at(i), at((i + 1) % n)))
        .collect()
}

/// A section of a two-section loft of an `n`-gon to itself turned by `φ` is the `n`-gon of
/// circumradius `R |(1 − t) + t e^{iφ}|`, its area quadratic in `t`:
/// `∫₀¹ |(1 − t) + t e^{iφ}|² dt = (2 + cos φ)/3`.
fn twisted_volume(area0: f64, h: f64, phi: f64) -> f64 {
    area0 * h * (2.0 + fmath::cos(phi)) / 3.0
}

/// core#3373: a hexagon of circumradius 5 lofted from `z = 0` to itself turned 20° at 20.
const HEX_TURN: f64 = 20.0;

fn hex3373_v0() -> f64 {
    twisted_volume(1.5 * 3f64.sqrt() * 25.0, 20.0, HEX_TURN.to_radians())
}

fn hex3373() -> Result<Brep, String> {
    let body = lofted(vec![
        (0.0, polygon(6, 5.0, 0.0)),
        (20.0, polygon(6, 5.0, HEX_TURN.to_radians())),
    ])?;
    checked(body, hex3373_v0(), "core#3373's twisted hexagon")
}

/// A long edge, from `(5, 0, 0)` to the turned vertex at 20: `√(20² + (10 sin 10°)²)` long;
/// its interior angle stays near the hexagon's 120°, so a prism of side `1.5 r` along it, and
/// a cube `2r` at each end.
fn hex3373_lo() -> f64 {
    let r = 0.1;
    let chord = 10.0 * fmath::sin((HEX_TURN / 2.0).to_radians());
    let len = fmath::hypot(20.0, chord);
    hex3373_v0() - (1.5 * r) * (1.5 * r) * len - 2.0 * 8.0 * r * r * r
}

fn hex3373_hi() -> f64 {
    hex3373_v0()
}

/// #19187: the square of half side 10 lofted from `z = 0` to itself turned 30° at 50, and
/// the ball of radius 27.5 about `(0, 0, 25)` (acid-9 at half size, its turn 30° so each
/// corner pairs with one corner, without the bore).
const TOWER_H: f64 = 50.0;
const TOWER_TURN: f64 = 30.0;
const TOWER_BALL: f64 = 27.5;

fn tower19187() -> Result<Brep, String> {
    let tower = lofted(vec![
        (0.0, polygon(4, 10.0 * 2f64.sqrt(), PI / 4.0)),
        (
            TOWER_H,
            polygon(4, 10.0 * 2f64.sqrt(), PI / 4.0 + TOWER_TURN.to_radians()),
        ),
    ])?;
    let f = Frame::new(
        Point3::new(0.0, 0.0, TOWER_H / 2.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .ok_or("frame")?;
    let ball = made::sphere(&f, mm(TOWER_BALL), &doc()).map_err(e)?.body;
    let body = combine(&tower, &ball, BooleanOp::Intersect)?;
    checked(body, tower_in_ball(TOWER_BALL), "#19187's tower")
}

/// The square of circumradius `q` (about the axis) inside the disc of radius `d` about it:
/// the disc less four segments beyond the sides, `q/√2` from the centre.
fn square_in_disc(q: f64, d: f64) -> f64 {
    let a = q / 2f64.sqrt();
    if d <= a {
        PI * d * d
    } else if d >= q {
        2.0 * q * q
    } else {
        PI * d * d - 4.0 * (d * d * fmath::acos(a / d) - a * (d * d - a * a).sqrt())
    }
}

/// The twisted tower's circumradius at height `z`.
fn tower_q(z: f64) -> f64 {
    let t = z / TOWER_H;
    let c = fmath::cos(TOWER_TURN.to_radians());
    10.0 * 2f64.sqrt() * ((1.0 - t) * (1.0 - t) + t * t + 2.0 * t * (1.0 - t) * c).sqrt()
}

/// The twisted tower's inradius at height `z`.
fn tower_in(z: f64) -> f64 {
    tower_q(z) / 2f64.sqrt()
}

/// The tower within the ball of radius `big` about `(0, 0, 25)`: `∫ square_in_disc dz`,
/// by panels between the heights where the disc passes a side's middle or a corner (found by
/// bisection) or the ball ends, each mapped by `z₀ + (z₁ − z₀)(3u² − 2u³)` so the section's square-root
/// onsets are smooth in `u`.
fn tower_in_ball(big: f64) -> f64 {
    let disc = |z: f64| {
        let h = z - TOWER_H / 2.0;
        (big * big - h * h).max(0.0).sqrt()
    };
    let mut cuts = vec![0.0, TOWER_H];
    // where the ball ends, when it ends inside the tower's height
    cuts.extend(
        [TOWER_H / 2.0 - big, TOWER_H / 2.0 + big]
            .into_iter()
            .filter(|z| *z > 0.0 && *z < TOWER_H),
    );
    let sides: [fn(f64) -> f64; 2] = [tower_in, tower_q];
    for f in sides {
        let g = |z: f64| disc(z) - f(z);
        let n = 400;
        for i in 0..n {
            let (mut a, mut b) = (
                TOWER_H * f64::from(i) / f64::from(n),
                TOWER_H * f64::from(i + 1) / f64::from(n),
            );
            if g(a) * g(b) < 0.0 {
                for _ in 0..200 {
                    let m = (a + b) / 2.0;
                    if g(a) * g(m) <= 0.0 {
                        b = m;
                    } else {
                        a = m;
                    }
                }
                cuts.push((a + b) / 2.0);
            }
        }
    }
    cuts.sort_by(f64::total_cmp);
    cuts.windows(2)
        .map(|w| {
            let (z0, span) = (w[0], w[1] - w[0]);
            integral(
                |u| {
                    let z = z0 + span * u * u * (3.0 - 2.0 * u);
                    square_in_disc(tower_q(z), disc(z)) * span * 6.0 * u * (1.0 - u)
                },
                0.0,
                1.0,
            )
        })
        .sum()
}

fn tower19187_lo() -> f64 {
    tower_in_ball(TOWER_BALL - 2.0 * 0.5)
}

fn tower19187_hi() -> f64 {
    tower_in_ball(TOWER_BALL)
}

// ---- NURBS images -------------------------------------------------------------------------

fn is_sphere(s: &Surface) -> bool {
    matches!(s, Surface::Sphere(_))
}

fn is_cylinder(s: &Surface) -> bool {
    matches!(s, Surface::Cylinder(_))
}

/// #5535: the ball of radius 30 about the origin between `z = 10` and 25 (a mushroom top),
/// on a stem of radius 8 from `z = −10` up into it. The band's volume is
/// `π h (3a² + 3b² + h²)/6`, `a² = 800`, `b² = 275`, `h = 15`: `8625π`; the stem adds
/// `1280π` below the band.
fn mushroom5535_v0() -> f64 {
    9905.0 * PI
}

fn mushroom5535() -> Result<Brep, String> {
    let ball = made::sphere(&Frame::WORLD, mm(30.0), &doc())
        .map_err(e)?
        .body;
    let band = combine(
        &ball,
        &block_at([-40.0, -40.0, 10.0], [80.0, 80.0, 15.0])?,
        BooleanOp::Intersect,
    )?;
    let body = combine(
        &band,
        &cylinder_at([0.0, 0.0, -10.0], 8.0, 25.0)?,
        BooleanOp::Union,
    )?;
    checked(body, mushroom5535_v0(), "#5535's mushroom")
}

fn mushroom5535_nurbs() -> Result<Brep, String> {
    imaged(&mushroom5535()?, is_sphere, true)
}

/// The section a round `r` takes under the band's rim `P = (√800, 10)`: the ball's centre
/// `C = (√((30 − r)² − (10 + r)²), 10 + r)` (on the plane's normal `r` up, `30 − r` from the
/// sphere's centre), the loop `P`, the foot `(C_ρ, 10)`, the ball's arc to its touch on the
/// sphere `C · 30/(30 − r)`, the sphere's arc back to `P`; turned about the axis.
fn mushroom_rim_loop(r: f64) -> ([f64; 2], Vec<Piece>) {
    let c = [
        ((30.0 - r) * (30.0 - r) - (10.0 + r) * (10.0 + r)).sqrt(),
        10.0 + r,
    ];
    let k = 30.0 / (30.0 - r);
    (
        [800f64.sqrt(), 10.0],
        vec![
            Piece::To([c[0], 10.0]),
            Piece::Arc {
                centre: c,
                to: [k * c[0], k * c[1]],
            },
            Piece::Arc {
                centre: [0.0, 0.0],
                to: [800f64.sqrt(), 10.0],
            },
        ],
    )
}

fn mushroom5535_r2() -> f64 {
    let (p, l) = mushroom_rim_loop(2.0);
    mushroom5535_v0() - swept(p, &l)
}

/// #13253: two pipes of radius 10, 30 long, their axes upright at `x = ±6`, joined: the
/// valleys are the lines `x = 0`, `y = ±8`. The right pipe's frame turns its seam to
/// `(−4, 0)`, inside the left pipe, so neither wall keeps a seam.
const PIPE_E: f64 = 6.0;
const PIPE_R: f64 = 10.0;
const PIPE_H: f64 = 30.0;

/// The lens two discs of radius `R` with centres `2e` apart share:
/// `2R² acos(e/R) − 2e √(R² − e²)`.
fn lens(big: f64, e: f64) -> f64 {
    2.0 * big * big * fmath::acos(e / big) - 2.0 * e * (big * big - e * e).sqrt()
}

fn pipes13253_v0() -> f64 {
    PIPE_H * (2.0 * PI * PIPE_R * PIPE_R - lens(PIPE_R, PIPE_E))
}

fn pipes13253() -> Result<Brep, String> {
    let left = cylinder_at([-PIPE_E, 0.0, 0.0], PIPE_R, PIPE_H)?;
    let f = Frame::new(
        Point3::new(PIPE_E, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(-1.0, 0.0, 0.0),
    )
    .ok_or("frame")?;
    let right = made::cylinder(&f, mm(PIPE_R), mm(PIPE_H), &doc())
        .map_err(e)?
        .body;
    let body = combine(&left, &right, BooleanOp::Union)?;
    checked(body, pipes13253_v0(), "#13253's pipes")
}

fn pipes13253_nurbs() -> Result<Brep, String> {
    imaged(&pipes13253()?, is_cylinder, false)
}

/// The valley's section filled by a round `r`, the pipes' centres `A = (−e, 0)` and
/// `B = (e, 0)`, the ball's centre `C = (0, y)`, `y = √((R + r)² − e²)`: the triangle
/// `A B C`, less the two pipes' sectors in it (angle `θ = atan2(y, e)` each, overlapping in
/// half the lens), less the ball's sector (angle `π − 2θ`).
fn valley(r: f64) -> f64 {
    let y = ((PIPE_R + r) * (PIPE_R + r) - PIPE_E * PIPE_E).sqrt();
    let th = fmath::atan2(y, PIPE_E);
    PIPE_E * y - PIPE_R * PIPE_R * th + lens(PIPE_R, PIPE_E) / 2.0 - r * r * (PI - 2.0 * th) / 2.0
}

fn pipes13253_r2() -> f64 {
    pipes13253_v0() + valley(2.0) * PIPE_H
}

/// #15326: the cylinder of radius 10, 20 high, its side the NURBS image of one turn (a
/// cylindrical cap).
fn cap15326() -> Result<Brep, String> {
    let body = cylinder_at([0.0; 3], 10.0, 20.0)?;
    imaged(&body, is_cylinder, true)
}

fn cap15326_r2() -> f64 {
    2000.0 * PI - ring_round(10.0, 2.0, true, TAU)
}

fn cap15326_c1() -> f64 {
    2000.0 * PI - ring_chamfer(10.0, 1.0, true, TAU)
}

/// #15326's curved arm, closed into a ring: radii 10 to 12, from the plate `40 × 40 × 5`
/// (its top `z = 5`) up to 20.
fn arm15326_v0() -> f64 {
    8000.0 + 660.0 * PI
}

fn arm15326() -> Result<Brep, String> {
    let doc = doc();
    let region = Region::new(
        circle([0.0, 0.0], 12.0),
        vec![circle([0.0, 0.0], 10.0)],
        doc.resolution(),
    )
    .map_err(e)?;
    let ring = made::extrude(&region, &Frame::WORLD, Span::new(mm(4.0), mm(20.0)), &doc)
        .map_err(e)?
        .body;
    let body = combine(
        &block_at([-20.0, -20.0, 0.0], [40.0, 40.0, 5.0])?,
        &ring,
        BooleanOp::Union,
    )?;
    checked(body, arm15326_v0(), "#15326's arm")
}

/// The outer root rounded 1: a concave foot outside radius 12.
fn arm15326_out_r1() -> f64 {
    arm15326_v0() + ring_round(12.0, 1.0, false, TAU)
}

/// Both roots rounded 1: the inner foot is concave inside radius 10, its centroid `c` toward
/// the axis.
fn arm15326_both_r1() -> f64 {
    arm15326_out_r1() + ring_round(10.0, 1.0, true, TAU)
}

/// core#3303: the block on `(0, 0)`, `(40, 0)`, `(40, 20)`, the cubic below back to
/// `(0, 20)`, and `(0, 0)` again, 30 high, joined with the cylinder of 30 high about the
/// cubic's middle `(20, 20)` through its quarter point `B(¼)`.
const SIDE3303: Bez = [[40.0, 20.0], [28.0, 28.0], [12.0, 12.0], [0.0, 20.0]];
const H3303: f64 = 30.0;

/// `B(¼) = (27 P₀ + 27 P₁ + 9 P₂ + P₃) / 64`.
const fn quarter3303(k: usize) -> f64 {
    (27.0 * SIDE3303[0][k] + 27.0 * SIDE3303[1][k] + 9.0 * SIDE3303[2][k] + SIDE3303[3][k]) / 64.0
}

fn boss3303_r() -> f64 {
    fmath::hypot(quarter3303(0) - 20.0, quarter3303(1) - 20.0)
}

/// The cubic's parameter where it leaves the boss on the far side, beyond the middle.
fn boss3303_exit() -> f64 {
    let g = |s: f64| {
        let p = bez(&SIDE3303, s);
        fmath::hypot(p[0] - 20.0, p[1] - 20.0) - boss3303_r()
    };
    let (mut a, mut b) = (0.5, 1.0);
    for _ in 0..200 {
        let m = (a + b) / 2.0;
        if g(m) < 0.0 {
            a = m;
        } else {
            b = m;
        }
    }
    (a + b) / 2.0
}

/// The boss's point farthest out of the block: from its centre along the cubic's normal
/// there, right of `B'(½) = (−42, −12)`.
fn boss3303_top() -> [f64; 2] {
    let n = unit2([-12.0, 42.0]);
    let r = boss3303_r();
    [20.0 + r * n[0], 20.0 + r * n[1]]
}

/// The union's outline: the block's three lines, the cubic to `B(¼)`, the boss's arc over
/// its top to the exit, the cubic on to `(0, 20)`.
fn boss3303_area() -> f64 {
    let out = boss3303_exit();
    area(
        [0.0, 0.0],
        &[
            Piece::To([40.0, 0.0]),
            Piece::To([40.0, 20.0]),
            Piece::Cubic {
                b: SIDE3303,
                from: 0.0,
                to: 0.25,
            },
            Piece::Arc {
                centre: [20.0, 20.0],
                to: boss3303_top(),
            },
            Piece::Arc {
                centre: [20.0, 20.0],
                to: bez(&SIDE3303, out),
            },
            Piece::Cubic {
                b: SIDE3303,
                from: out,
                to: 1.0,
            },
            Piece::To([0.0, 0.0]),
        ],
    )
}

fn boss3303() -> Result<Brep, String> {
    let s = SIDE3303;
    let outline = || {
        vec![
            Segment::line(pt([0.0, 0.0]), pt([40.0, 0.0])),
            Segment::line(pt([40.0, 0.0]), pt(s[0])),
            Segment::cubic(pt(s[0]), pt(s[1]), pt(s[2]), pt(s[3])),
            Segment::line(pt(s[3]), pt([0.0, 0.0])),
        ]
    };
    let block = lofted(vec![(0.0, outline()), (H3303, outline())])?;
    let boss = cylinder_at([20.0, 20.0, 0.0], boss3303_r(), H3303)?;
    let body = combine(&block, &boss, BooleanOp::Union)?;
    checked(body, boss3303_area() * H3303, "core#3303's block and boss")
}

/// The round `r` in the concave corner at `B(¼)`: its centre `B(s) + r n(s)` (`n` the
/// cubic's normal out of the block, right of its travel) `R + r` from the boss's axis, `s`
/// below ¼ by bisection; the section it fills is the loop from its foot on the cubic along
/// the cubic to `B(¼)`, the boss's arc to its touch, the ball's arc back.
fn boss3303_fillet(r: f64) -> f64 {
    let centre = |s: f64| {
        let (p, d) = (bez(&SIDE3303, s), unit2(bez_d(&SIDE3303, s)));
        [p[0] + r * d[1], p[1] - r * d[0]]
    };
    let big = boss3303_r();
    let g = |s: f64| {
        let c = centre(s);
        fmath::hypot(c[0] - 20.0, c[1] - 20.0) - (big + r)
    };
    let (mut a, mut b) = (0.0, 0.25);
    for _ in 0..200 {
        let m = (a + b) / 2.0;
        if g(m) > 0.0 {
            a = m;
        } else {
            b = m;
        }
    }
    let s = (a + b) / 2.0;
    let c = centre(s);
    let k = big / (big + r);
    let touch = [20.0 + k * (c[0] - 20.0), 20.0 + k * (c[1] - 20.0)];
    area(
        bez(&SIDE3303, s),
        &[
            Piece::Cubic {
                b: SIDE3303,
                from: s,
                to: 0.25,
            },
            Piece::Arc {
                centre: [20.0, 20.0],
                to: touch,
            },
            Piece::Arc {
                centre: c,
                to: bez(&SIDE3303, s),
            },
        ],
    )
    .abs()
}

fn boss3303_r15() -> f64 {
    (boss3303_area() + boss3303_fillet(1.5)) * H3303
}

// ---- the table ----------------------------------------------------------------------------

fn opts() -> BlendOptions {
    BlendOptions::default()
}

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

const B3779_TOP: &[[f64; 3]] = &[B3779.mid(10.0)];
const B18294_TOP: &[[f64; 3]] = &[B18294.mid(10.0)];
const B18294_X10_TOP: &[[f64; 3]] = &[B18294.scaled(10.0).mid(100.0)];
const CUP_RIM: &[[f64; 3]] = &[B3299.mid(60.0)];
const FOOT_4: &[[f64; 3]] = &[[0.0, 4.0, 0.0]];
/// The elliptic cylinder's foot at the end of its minor axis, `(0, 4 / √(1 + 0.21256²), 0)`
/// (checked in the guard test).
const ELLIPSE13515_FOOT: &[[f64; 3]] = &[[0.0, 3.912587667047311, 0.0]];
const RIM_20_AT_60: &[[f64; 3]] = &[[0.0, 20.0, 60.0]];
const ELLIPSE_RIM_AT_60: &[[f64; 3]] = &[[0.0, 18.0, 60.0]];
const RIM_5_AT_6: &[[f64; 3]] = &[[0.0, 5.0, 6.0]];
const ELLIPSE_RIM_AT_6: &[[f64; 3]] = &[[0.0, 2.5, 6.0]];
const RIM_20_AT_10: &[[f64; 3]] = &[[0.0, 20.0, 10.0]];
/// The six crests at the top: `20 (cos 60°i, sin 60°i)`.
const CRESTS: &[[f64; 3]] = &[
    [20.0, 0.0, 10.0],
    [10.0, 17.320508075688775, 10.0],
    [-10.0, 17.320508075688775, 10.0],
    [-20.0, 0.0, 10.0],
    [-10.0, -17.320508075688775, 10.0],
    [10.0, -17.320508075688775, 10.0],
];
/// The middle of the long edge from `(5, 0, 0)` to `5 (cos 20°, sin 20°, 0) + (0, 0, 20)`
/// (checked in the guard test).
const HEX_EDGE: &[[f64; 3]] = &[[4.849231551964771, 0.8550503583141718, 10.0]];
/// A point on each of the sixteen edges where the ball trims a twisted wall: on wall `j`
/// (from corner `j` to `j + 1`, its ruled map `(1 − t) B(s) + t T(s)`) at `s = 0.1` and 0.9,
/// near the foot and near the top, the root of `|P(s, t) − (0, 0, 25)| = 27.5` in `t`
/// (checked in the guard test).
const TOWER_EDGES: &[[f64; 3]] = &[
    [-7.920800364018793, -10.03469996763814, 0.6521927444617095],
    [-2.007402866256718, -12.625554070206245, 49.34780725553829],
    [8.051238912911135, -9.930349128524266, 0.6521927444617095],
    [11.876964317364374, -4.729904909320119, 49.34780725553829],
    [10.03469996763814, -7.920800364018793, 0.6521927444617095],
    [12.625554070206245, -2.007402866256718, 49.34780725553829],
    [9.930349128524266, 8.051238912911135, 0.6521927444617095],
    [4.729904909320119, 11.876964317364374, 49.34780725553829],
    [7.920800364018793, 10.03469996763814, 0.6521927444617095],
    [2.007402866256718, 12.625554070206245, 49.34780725553829],
    [-8.051238912911135, 9.930349128524266, 0.6521927444617095],
    [-11.876964317364374, 4.729904909320119, 49.34780725553829],
    [-10.03469996763814, 7.920800364018793, 0.6521927444617095],
    [-12.625554070206245, 2.007402866256718, 49.34780725553829],
    [-9.930349128524266, -8.051238912911135, 0.6521927444617095],
    [-4.729904909320119, -11.876964317364374, 49.34780725553829],
];
/// The band's rim under it, `(0, √800, 10)`, off the sphere's seam meridian.
const MUSHROOM_RIM: &[[f64; 3]] = &[[0.0, 28.284271247461902, 10.0]];
const VALLEY: &[[f64; 3]] = &[[0.0, 8.0, 15.0]];
const CAP_RIM: &[[f64; 3]] = &[[0.0, 10.0, 20.0]];
const ARM_OUT: &[[f64; 3]] = &[[0.0, 12.0, 5.0]];
const ARM_BOTH: &[[f64; 3]] = &[[0.0, 12.0, 5.0], [0.0, 10.0, 5.0]];
const BOSS_CORNER: &[[f64; 3]] = &[[quarter3303(0), quarter3303(1), 15.0]];

/// The table (SX-23).
pub(crate) const PART_1: &[Standin] = &[
    // #3779
    Standin {
        issue: "#3779",
        group: "F7",
        slice: Slice::Outline,
        what: "chamfer 0.1 on every top edge of a prism on a closed spline outline",
        case: row(
            "3779-small-chamfer-on-a-spline-outline",
            spline3779,
            &[(B3779_TOP, Kind::Chamfer, 0.1)],
            volume(spline3779_c01, 10),
        ),
    },
    Standin {
        issue: "#3779",
        group: "F7",
        slice: Slice::Outline,
        what: "chamfer 1 on the same loop",
        case: row(
            "3779-chamfer-on-a-spline-outline",
            spline3779,
            &[(B3779_TOP, Kind::Chamfer, 1.0)],
            volume(spline3779_c1, 10),
        ),
    },
    // #18294
    Standin {
        issue: "#18294",
        group: "F7",
        slice: Slice::Outline,
        what: "round 0.6 on the top loop of an extruded closed spline outline 40 × 24 × 10",
        case: row(
            "18294-round-on-a-spline-outline",
            spline18294_x1,
            &[(B18294_TOP, Kind::Round, 0.6)],
            volume(spline18294_r06, 10),
        ),
    },
    Standin {
        issue: "#18294",
        group: "F7",
        slice: Slice::Outline,
        what: "the same ten times larger, round 6",
        case: row(
            "18294-round-on-a-spline-outline-ten-times-larger",
            spline18294_x10,
            &[(B18294_X10_TOP, Kind::Round, 6.0)],
            volume(spline18294_x10_r6, 10),
        ),
    },
    // core#3299
    Standin {
        issue: "core#3299",
        group: "F7",
        slice: Slice::Outline,
        what: "round 1 on the outer top rim of a spline loft hollowed from inside, open at the top",
        case: row(
            "core3299-round-on-the-rim-of-a-shelled-loft",
            cup3299,
            &[(CUP_RIM, Kind::Round, 1.0)],
            volume(cup3299_r1, 15),
        ),
    },
    Standin {
        issue: "core#3299",
        group: "F7",
        slice: Slice::Outline,
        what: "the same at 0.5",
        case: row(
            "core3299-small-round-on-the-rim-of-a-shelled-loft",
            cup3299,
            &[(CUP_RIM, Kind::Round, 0.5)],
            volume(cup3299_r05, 15),
        ),
    },
    // #13515
    Standin {
        issue: "#13515",
        group: "F7",
        slice: Slice::Loft,
        what: "control: round 1.5 on the foot of a loft of two circles on one axis",
        case: row(
            "13515-control-round-on-a-straight-loft",
            loft13515_straight,
            &[(FOOT_4, Kind::Round, 1.5)],
            volume(loft13515_straight_r15, 4),
        ),
    },
    Standin {
        issue: "#13515",
        group: "F7",
        slice: Slice::Loft,
        what: "round 1.5 on the foot of the same loft with its top circle moved 2.1256 aside (tilted 12°)",
        case: row(
            "13515-round-on-the-foot-of-a-tilted-loft",
            loft13515_tilted,
            &[(FOOT_4, Kind::Round, 1.5)],
            bounds(loft13515_tilted_lo, loft13515_tilted_hi),
        ),
    },
    Standin {
        issue: "#13515",
        group: "F7",
        slice: Slice::Loft,
        what: "round 1.5 on the foot of the right elliptic cylinder on the tilted loft's normal section",
        case: row(
            "13515-round-on-the-foot-of-an-elliptic-cylinder",
            ellipse13515,
            &[(ELLIPSE13515_FOOT, Kind::Round, 1.5)],
            volume(ellipse13515_r15, 6),
        ),
    },
    // #17015
    Standin {
        issue: "#17015",
        group: "F7",
        slice: Slice::Loft,
        what: "control: round 2 on the large rim of a loft from a circle of radius 15 to one of 20",
        case: row(
            "17015-control-round-on-a-frustum-rim",
            frustum17015,
            &[(RIM_20_AT_60, Kind::Round, 2.0)],
            volume(frustum17015_r2, 4),
        ),
    },
    Standin {
        issue: "#17015",
        group: "F7",
        slice: Slice::Loft,
        what: "round 2 on the large rim of a loft between two similar ellipses",
        case: row(
            "17015-round-on-an-elliptic-loft-rim",
            ellipses17015,
            &[(ELLIPSE_RIM_AT_60, Kind::Round, 2.0)],
            bounds(ellipses17015_lo, ellipses17015_hi),
        ),
    },
    // #21547
    Standin {
        issue: "#21547",
        group: "F7",
        slice: Slice::Loft,
        what: "control: round 0.2 on the top rim of a cone whose wall leans 40° out",
        case: row(
            "21547-control-round-on-a-drafted-circle",
            cone21547,
            &[(RIM_5_AT_6, Kind::Round, 0.2)],
            volume(cone21547_r02, 4),
        ),
    },
    Standin {
        issue: "#21547",
        group: "F7",
        slice: Slice::Loft,
        what: "round 0.2 on the top rim of an ellipse 7.5 × 2.5 lofted down to a larger similar one, its major ends leaning 40°",
        case: row(
            "21547-round-on-a-drafted-ellipse",
            draft21547,
            &[(ELLIPSE_RIM_AT_6, Kind::Round, 0.2)],
            bounds(draft21547_lo, draft21547_hi),
        ),
    },
    // #18859
    Standin {
        issue: "#18859",
        group: "F7",
        slice: Slice::Loft,
        what: "control: round 0.5 on the rim of a loft of circles",
        case: row(
            "18859-control-round-on-a-circular-lid",
            drum18859,
            &[(RIM_20_AT_10, Kind::Round, 0.5)],
            volume(drum18859_r05, 4),
        ),
    },
    Standin {
        issue: "#18859",
        group: "F7",
        slice: Slice::Loft,
        what: "round 0.5 on the top rim of a loft through sections of six arcs (a fluted lid)",
        case: row(
            "18859-round-on-a-fluted-lid",
            fluted18859,
            &[(CRESTS, Kind::Round, 0.5)],
            bounds(fluted18859_lo, fluted18859_hi),
        ),
    },
    // core#3373
    Standin {
        issue: "core#3373",
        group: "F7",
        slice: Slice::Loft,
        what: "round 0.1 on a long edge of a hexagon lofted to itself turned 20°",
        case: row(
            "core3373-round-on-a-twisted-hexagon",
            hex3373,
            &[(HEX_EDGE, Kind::Round, 0.1)],
            bounds(hex3373_lo, hex3373_hi),
        ),
    },
    // #19187
    Standin {
        issue: "#19187",
        group: "F7",
        slice: Slice::Loft,
        what: "round 0.5 on every edge where a ball trims the twisted walls of a square lofted to itself turned 30°",
        case: row(
            "19187-round-where-a-sphere-meets-twisted-walls",
            tower19187,
            &[(TOWER_EDGES, Kind::Round, 0.5)],
            bounds(tower19187_lo, tower19187_hi),
        ),
    },
    // #5535
    Standin {
        issue: "#5535",
        group: "F7",
        slice: Slice::Image,
        what: "control: round 2 on the rim under a sphere band on a stem (a mushroom top)",
        case: row(
            "5535-control-round-under-a-sphere-band",
            mushroom5535,
            &[(MUSHROOM_RIM, Kind::Round, 2.0)],
            volume(mushroom5535_r2, 6),
        ),
    },
    Standin {
        issue: "#5535",
        group: "F7",
        slice: Slice::Image,
        what: "the same with the band as its NURBS image (the report's revolved spline)",
        case: row(
            "5535-round-under-a-nurbs-band",
            mushroom5535_nurbs,
            &[(MUSHROOM_RIM, Kind::Round, 2.0)],
            volume(mushroom5535_r2, 6),
        ),
    },
    // #13253
    Standin {
        issue: "#13253",
        group: "F7",
        slice: Slice::Image,
        what: "control: round 2 in the valley between two parallel pipes joined side by side",
        case: row(
            "13253-control-round-in-a-valley-between-pipes",
            pipes13253,
            &[(VALLEY, Kind::Round, 2.0)],
            volume(pipes13253_r2, 5),
        ),
    },
    Standin {
        issue: "#13253",
        group: "F7",
        slice: Slice::Image,
        what: "the same with both pipe walls as their NURBS images (the report's swept pipes)",
        case: row(
            "13253-round-in-a-valley-between-nurbs-pipes",
            pipes13253_nurbs,
            &[(VALLEY, Kind::Round, 2.0)],
            volume(pipes13253_r2, 5),
        ),
    },
    // #15326
    Standin {
        issue: "#15326",
        group: "F7",
        slice: Slice::Image,
        what: "round 2 on the rim of a cylindrical cap whose side is its NURBS image",
        case: row(
            "15326-round-on-a-nurbs-cap-rim",
            cap15326,
            &[(CAP_RIM, Kind::Round, 2.0)],
            volume(cap15326_r2, 4),
        ),
    },
    Standin {
        issue: "#15326",
        group: "F7",
        slice: Slice::Image,
        what: "chamfer 1 on the same rim",
        case: row(
            "15326-chamfer-on-a-nurbs-cap-rim",
            cap15326,
            &[(CAP_RIM, Kind::Chamfer, 1.0)],
            volume(cap15326_c1, 4),
        ),
    },
    Standin {
        issue: "#15326",
        group: "F7",
        slice: Slice::Image,
        what: "root round 1 outside a curved arm (closed into a ring) standing on a plate",
        case: row(
            "15326-root-round-outside-a-curved-arm",
            arm15326,
            &[(ARM_OUT, Kind::Round, 1.0)],
            volume(arm15326_out_r1, 11),
        ),
    },
    Standin {
        issue: "#15326",
        group: "F7",
        slice: Slice::Image,
        what: "root rounds 1 on both sides of the arm",
        case: row(
            "15326-root-rounds-on-both-sides-of-a-curved-arm",
            arm15326,
            &[(ARM_BOTH, Kind::Round, 1.0)],
            volume(arm15326_both_r1, 12),
        ),
    },
    // core#3303
    Standin {
        issue: "core#3303",
        group: "F7",
        slice: Slice::Image,
        what: "round 1.5 on the upright edge where a cylinder joins a block on its cubic side face",
        case: row(
            "core3303-round-between-a-spline-face-and-a-cylinder",
            boss3303,
            &[(BOSS_CORNER, Kind::Round, 1.5)],
            volume(boss3303_r15, 9),
        ),
    },
];

/// Cases that do not meet their expectation at the scx commit in the module doc.
const KNOWN: &[Known] = &[
    Known {
        case: "13515-control-round-on-a-straight-loft",
        cause: "wrong: volume off by -8.9e-8 relative (491.535834, truth 491.535878): round 1.5 on the foot of a loft of two equal circles on one axis; sound, 4 faces; a tolerance artefact, not a wrong body: a mean offset of about 9e-7 mm over the round's 51 mm², inside scx's 1e-5 mm zone (the truth's 1e-9 relative is tighter)",
        row: "I/13515-control-round-on-a-straight-loft",
    },
    Known {
        case: "17015-control-round-on-a-frustum-rim",
        cause: "wrong: volume off by -1.9e-9 relative (57992.336181, truth 57992.336291): round 2 on the large rim of a loft of two circles; sound, 4 faces; a tolerance artefact, not a wrong body: a mean offset of about 3e-7 mm over the round's 400 mm², inside scx's 1e-5 mm zone (the truth's 1e-9 relative is tighter)",
        row: "I/17015-control-round-on-a-frustum-rim",
    },
    Known {
        case: "21547-control-round-on-a-drafted-circle",
        cause: "wrong: volume off by -3.5e-9 relative (1104.961937, truth 1104.961941): round 0.2 on the top rim of a lofted cone leaning 40 degrees; sound, 4 faces; a tolerance artefact, not a wrong body: a mean offset of about 3e-7 mm over the round's 14 mm², inside scx's 1e-5 mm zone (the truth's 1e-9 relative is tighter)",
        row: "I/21547-control-round-on-a-drafted-circle",
    },
    Known {
        case: "18859-control-round-on-a-circular-lid",
        cause: "wrong: volume off by -2.1e-9 relative (12559.666321, truth 12559.666347): round 0.5 on the rim of a loft of two equal circles; sound, 4 faces; a tolerance artefact, not a wrong body: a mean offset of about 3e-7 mm over the round's 98 mm², inside scx's 1e-5 mm zone (the truth's 1e-9 relative is tighter)",
        row: "I/18859-control-round-on-a-circular-lid",
    },
    Known {
        case: "18859-round-on-a-fluted-lid",
        cause: "unsupported: plan_trace: along the edge the rails over t in [1, 1]: Krawczyk's test proves no box (the rim of six arcs meeting at the valleys' corners)",
        row: "I/18859-round-on-a-fluted-lid",
    },
    Known {
        case: "19187-round-where-a-sphere-meets-twisted-walls",
        cause: "unsupported: plan_trace: along the edge the spine turns at its knot t = 2.236: the rails jump by 1.4e-4 there (the ball's trim curves on the twisted ruled walls)",
        row: "I/19187-round-where-a-sphere-meets-twisted-walls",
    },
    Known {
        case: "5535-round-under-a-nurbs-band",
        cause: "unsupported: plan_trace: the closed edge's rail must cross the face's own seam, which a rail on a NURBS support does not run across (the analytic control builds right)",
        row: "I/5535-round-under-a-nurbs-band",
    },
    Known {
        case: "15326-*-on-a-nurbs-cap-rim",
        cause: "unsupported: plan_trace: the closed edge's rail must cross the face's own seam, which a rail on a NURBS support does not run across (round and chamfer alike)",
        row: "I/15326-on-a-nurbs-cap-rim",
    },
];

/// Rows too slow for tier 1 (each over ten seconds with I6 and I7 on a desktop): they run in
/// `wide_freeform_reports_slow_rows` only.
const SLOW: &[&str] = &[
    "18294-round-on-a-spline-outline",
    "18294-round-on-a-spline-outline-ten-times-larger",
    "core3299-round-on-the-rim-of-a-shelled-loft",
    "core3299-small-round-on-the-rim-of-a-shelled-loft",
    "13515-round-on-the-foot-of-an-elliptic-cylinder",
    "17015-round-on-an-elliptic-loft-rim",
    "21547-round-on-a-drafted-ellipse",
];

// ---- the tests ----------------------------------------------------------------------------

/// Every case of the file's table: what the suite's report (`suite_report`) and the
/// sized-refusal sweep read.
pub(crate) fn cases() -> Vec<CaseN> {
    PART_1.iter().map(|s| s.case).collect()
}

/// Every row of the file judged into one tally against its `KNOWN`, as its tests judge them
/// slice by slice: what the suite's report (`suite_report`) reads.
pub(crate) fn tallies() -> Vec<(&'static str, Tally)> {
    let mut tally = Tally::new(KNOWN);
    table_n(&cases(), |_| true, &mut tally);
    vec![("reported: F7 free-form", tally)]
}

/// The rows `pick` takes, run into one tally, reported.
fn run_rows(pick: impl Fn(&Standin) -> bool, name: &str) {
    let mut tally = Tally::new(KNOWN);
    let rows: Vec<CaseN> = PART_1.iter().filter(|s| pick(s)).map(|s| s.case).collect();
    table_n(&rows, |_| true, &mut tally);
    let report = tally.report(name);
    println!("{report}");
    assert!(tally.clean(), "{report}");
}

/// The rows of `slice` but the slow ones.
fn run_slice(slice: Slice, name: &str) {
    run_rows(|s| s.slice == slice && !SLOW.contains(&s.case.id), name);
}

#[test]
fn freeform_reports_spline_outlines() {
    run_slice(Slice::Outline, "reported: F7 spline outlines");
}

#[test]
fn freeform_reports_lofts() {
    run_slice(Slice::Loft, "reported: F7 lofts");
}

#[test]
fn freeform_reports_nurbs_images() {
    run_slice(Slice::Image, "reported: F7 NURBS images");
}

#[test]
#[ignore = "wide sweep: CI's slow tier"]
fn wide_freeform_reports_slow_rows() {
    run_rows(|s| SLOW.contains(&s.case.id), "reported: F7 slow rows");
}

/// `½ ∫ P × P'` over a cubic Bézier, exactly: with `P = Σ Bᵢ³ Pᵢ` and
/// `P' = 3 Σ Bⱼ² (Pⱼ₊₁ − Pⱼ)`, `∫₀¹ Bᵢ³ Bⱼ² = C(3,i) C(2,j) (i+j)! (5−i−j)! / 6!`.
fn bez_area(b: &Bez) -> f64 {
    let fact = |n: usize| (1..=n).product::<usize>() as f64;
    let choose = |n: usize, k: usize| fact(n) / (fact(k) * fact(n - k));
    let cross = |p: [f64; 2], q: [f64; 2]| p[0] * q[1] - p[1] * q[0];
    let mut sum = 0.0;
    for i in 0..4 {
        for j in 0..3 {
            let w = choose(3, i) * choose(2, j) * fact(i + j) * fact(5 - i - j) / fact(6);
            let d = [b[j + 1][0] - b[j][0], b[j + 1][1] - b[j][1]];
            sum += 3.0 * w * cross(b[i], d);
        }
    }
    sum / 2.0
}

/// The curvature of `b` at `s`.
fn bez_curvature(b: &Bez, s: f64) -> f64 {
    let t = 1.0 - s;
    let d = bez_d(b, s);
    let dd = [0, 1].map(|k| {
        6.0 * t * (b[2][k] - 2.0 * b[1][k] + b[0][k])
            + 6.0 * s * (b[3][k] - 2.0 * b[2][k] + b[1][k])
    });
    (d[0] * dd[1] - d[1] * dd[0]).abs() / fmath::powi(fmath::hypot(d[0], d[1]), 3)
}

fn close(a: f64, b: f64, tol: f64, what: &str) {
    assert!(
        (a - b).abs() <= tol * b.abs().max(1.0),
        "{what}: {a} != {b}"
    );
}

#[test]
fn the_freeform_closed_forms_agree_with_a_second_derivation() {
    for (blob, r) in [(B3779, 1.0), (B18294, 0.6), (B3299, 1.0)] {
        // the area by the exact Bernstein sum
        let exact: f64 = blob.quarters().iter().map(bez_area).sum();
        close(blob.area(), exact, 1e-13, "outline area");
        // the length by a fine polyline (its error falls as the square of the step)
        let n = 100_000;
        let mut poly = 0.0;
        for q in blob.quarters() {
            for i in 0..n {
                let (a, b) = (
                    bez(&q, f64::from(i) / f64::from(n)),
                    bez(&q, f64::from(i + 1) / f64::from(n)),
                );
                poly += fmath::hypot(b[0] - a[0], b[1] - a[1]);
            }
        }
        close(blob.length(), poly, 1e-9, "outline length");
        // the tube formula holds only for rounds under the least radius of curvature
        let most = blob
            .quarters()
            .iter()
            .flat_map(|q| (0..=1000).map(move |i| bez_curvature(q, f64::from(i) / 1000.0)))
            .fold(0.0, f64::max);
        assert!(
            r * most < 0.5,
            "{blob:?}: radius of curvature {}",
            1.0 / most
        );
        // the tube formula against the inset outline layer by layer (Steiner): at the depth
        // where the round's arc stands `w` in from the wall the section has lost
        // `L w − π w²`; `z = r (1 − cos φ)`, `w = r (1 − sin φ)`
        let l = blob.length();
        let layers = integral(
            |phi| {
                let w = r * (1.0 - fmath::sin(phi));
                (l * w - PI * w * w) * r * fmath::sin(phi)
            },
            0.0,
            PI / 2.0,
        );
        close(tube_round(l, r), layers, 1e-12, "tube round");
        let d = r;
        let layers = integral(|z| l * (d - z) - PI * (d - z) * (d - z), 0.0, d);
        close(tube_chamfer(l, d), layers, 1e-12, "tube chamfer");
    }
    // on a circle the tube formula is Pappus's ring
    close(
        tube_round(TAU * 10.0, 2.0),
        ring_round(10.0, 2.0, true, TAU),
        1e-14,
        "tube on a circle",
    );
    // the corner section against `truth::wedge_spandrel`, and turned at a square corner
    // against `truth::ring_round`
    for (deg, r) in [(130.0_f64, 0.2), (85.0, 2.0), (90.0, 1.0)] {
        let a = deg.to_radians();
        let (p, l) = corner_loop(
            [10.0, 5.0],
            [-1.0, 0.0],
            [-fmath::cos(a), -fmath::sin(a)],
            r,
        );
        close(
            area(p, &l).abs(),
            wedge_spandrel(r, a),
            1e-12,
            "corner section",
        );
    }
    close(
        frustum_top_round(10.0, 10.0, 20.0, 2.0),
        ring_round(10.0, 2.0, true, TAU),
        1e-12,
        "square rim",
    );
    // the mushroom's rim section, turned, by slices: between the ball's outer side
    // `(C_ρ + r sin φ, C_z − r cos φ)` and the sphere, from the plane (`φ = 0`) up to the touch
    // (`φ = atan2(C_ρ, −C_z)`, where the ball's normal points at the sphere's centre's far side)
    let r: f64 = 2.0;
    let c = [
        ((30.0 - r) * (30.0 - r) - (10.0 + r) * (10.0 + r)).sqrt(),
        10.0 + r,
    ];
    let slices = integral(
        |phi| {
            let (s, co) = fmath::sin_cos(phi);
            let (z, rho) = (c[1] - r * co, c[0] + r * s);
            PI * (900.0 - z * z - rho * rho) * r * s
        },
        0.0,
        fmath::atan2(c[0], -c[1]),
    );
    let (p, l) = mushroom_rim_loop(r);
    close(swept(p, &l), slices, 1e-11, "mushroom rim");
    // the valley by Green's theorem on its three arcs
    let y = ((PIPE_R + r) * (PIPE_R + r) - PIPE_E * PIPE_E).sqrt();
    let k = PIPE_R / (PIPE_R + r);
    let (ta, tb) = ([-PIPE_E + k * PIPE_E, k * y], [PIPE_E - k * PIPE_E, k * y]);
    let v = [0.0, (PIPE_R * PIPE_R - PIPE_E * PIPE_E).sqrt()];
    let green = area(
        ta,
        &[
            Piece::Arc {
                centre: [0.0, y],
                to: tb,
            },
            Piece::Arc {
                centre: [PIPE_E, 0.0],
                to: v,
            },
            Piece::Arc {
                centre: [-PIPE_E, 0.0],
                to: ta,
            },
        ],
    );
    close(valley(r), green.abs(), 1e-12, "valley");
    // the fluted section by Green's theorem on its arcs
    let (fc, _, _) = flute();
    let at = |rr: f64, deg: f64| {
        let (s, co) = fmath::sin_cos(f64::to_radians(deg));
        [rr * co, rr * s]
    };
    let arcs: Vec<Piece> = (0..6)
        .map(|i| {
            let mid = 60.0 * f64::from(i);
            Piece::Arc {
                centre: at(fc, mid),
                to: at(FLUTE_V, mid + 30.0),
            }
        })
        .collect();
    close(
        fluted_area(),
        area(at(FLUTE_V, -30.0), &arcs),
        1e-12,
        "fluted section",
    );
    // the tower: in a ball that holds it, the twisted prism; in one inside it, the ball
    close(
        tower_in_ball(1000.0),
        twisted_volume(400.0, TOWER_H, TOWER_TURN.to_radians()),
        1e-12,
        "tower in a large ball",
    );
    close(
        tower_in_ball(8.0),
        4.0 / 3.0 * PI * 512.0,
        1e-12,
        "small ball in the tower",
    );
    // the block and boss: the block (its lines give `½ ∮ x dy = 400`, the cubic its exact
    // Bernstein sum), plus the disc, less what they share (the cubic from `B(¼)` to the exit,
    // the disc's arc back under it)
    let out = boss3303_exit();
    let big = boss3303_r();
    let q = [quarter3303(0), quarter3303(1)];
    let n = unit2([-12.0, 42.0]);
    let shared = area(
        q,
        &[
            Piece::Cubic {
                b: SIDE3303,
                from: 0.25,
                to: out,
            },
            Piece::Arc {
                centre: [20.0, 20.0],
                to: [20.0 - big * n[0], 20.0 - big * n[1]],
            },
            Piece::Arc {
                centre: [20.0, 20.0],
                to: q,
            },
        ],
    );
    assert!(shared > 0.0);
    close(
        boss3303_area(),
        400.0 + bez_area(&SIDE3303) + PI * big * big - shared,
        1e-12,
        "block and boss",
    );
}

#[test]
fn the_freeform_picks_and_bounds_are_where_they_say() {
    // the tower's picks: on the ball, and on a wall's ruled map
    let c = fmath::cos(TOWER_TURN.to_radians());
    let sn = fmath::sin(TOWER_TURN.to_radians());
    let corners = [[-10.0, -10.0], [10.0, -10.0], [10.0, 10.0], [-10.0, 10.0]];
    let turned = corners.map(|p: [f64; 2]| [p[0] * c - p[1] * sn, p[0] * sn + p[1] * c]);
    for q in TOWER_EDGES {
        let d = fmath::hypot(fmath::hypot(q[0], q[1]), q[2] - TOWER_H / 2.0);
        close(d, TOWER_BALL, 1e-13, "tower pick on the ball");
        let t = q[2] / TOWER_H;
        let on_a_wall = (0..4).any(|j| {
            let at = |s: f64| {
                [0, 1].map(|k| {
                    (1.0 - t) * ((1.0 - s) * corners[j][k] + s * corners[(j + 1) % 4][k])
                        + t * ((1.0 - s) * turned[j][k] + s * turned[(j + 1) % 4][k])
                })
            };
            let (p0, p1) = (at(0.0), at(1.0));
            let s = ((q[0] - p0[0]) * (p1[0] - p0[0]) + (q[1] - p0[1]) * (p1[1] - p0[1]))
                / (fmath::powi(p1[0] - p0[0], 2) + fmath::powi(p1[1] - p0[1], 2));
            let p = at(s);
            (0.0..=1.0).contains(&s) && fmath::hypot(p[0] - q[0], p[1] - q[1]) < 1e-12
        });
        assert!(on_a_wall, "{q:?} is on no twisted wall");
    }
    // the hexagon's long edge's middle
    let (s, co) = fmath::sin_cos(HEX_TURN.to_radians());
    close(HEX_EDGE[0][0], 2.5 * (1.0 + co), 1e-15, "hexagon edge x");
    close(HEX_EDGE[0][1], 2.5 * s, 1e-15, "hexagon edge y");
    // the elliptic foot and the band's rim
    close(
        ELLIPSE13515_FOOT[0][1],
        ellipse13515_b(),
        1e-15,
        "elliptic foot",
    );
    close(MUSHROOM_RIM[0][1], 800f64.sqrt(), 1e-15, "band's rim");
    // the cup's wall is thicker than the round's reach everywhere: the outer and inner
    // outlines more than 2 apart
    let pts = |o: Blob| -> Vec<[f64; 2]> {
        o.quarters()
            .iter()
            .flat_map(|q| (0..500).map(move |i| bez(q, f64::from(i) / 500.0)))
            .collect()
    };
    let (outer, inner) = (pts(B3299), pts(B3299.scaled(CUP_IN)));
    let thin = outer
        .iter()
        .flat_map(|p| {
            inner
                .iter()
                .map(move |q| fmath::hypot(p[0] - q[0], p[1] - q[1]))
        })
        .fold(f64::INFINITY, f64::min);
    assert!(thin > 2.0, "the cup's wall is {thin} thick");
    // bounds in order, and the controls' truths below their bodies
    for s in PART_1 {
        if let Expect::Bounds { lo, hi } = s.case.expect {
            assert!(lo() < hi(), "{}: bounds out of order", s.case.id);
        }
    }
}

#[test]
fn every_freeform_row_names_its_issue_and_every_known_entry_covers_a_case() {
    let mut seen = std::collections::BTreeSet::new();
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
        assert_eq!(s.group, "F7", "{}", s.case.id);
        assert!(!s.what.is_empty(), "{}", s.case.id);
    }
    // every issue of the piece but core#3408 (no shape in its text) has a row
    for issue in [
        "#3779",
        "#5535",
        "#13253",
        "#13515",
        "#15326",
        "#17015",
        "#18294",
        "#18859",
        "#19187",
        "#21547",
        "core#3299",
        "core#3303",
        "core#3373",
    ] {
        assert!(
            PART_1.iter().any(|s| s.issue == issue),
            "{issue} has no row"
        );
    }
    // every slow id is a row of the table
    for id in SLOW {
        assert!(
            PART_1.iter().any(|s| s.case.id == *id),
            "slow {id} is no row"
        );
    }
    // the slice tests and the slow test run every row once between them, so an entry that covers no row
    // of the table covers no case of any tally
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
