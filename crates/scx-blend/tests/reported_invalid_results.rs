// Written for solidcorex. Apache-2.0.
//! Family I, group F14 (plan 3.9): blends reported to build invalid or inexact results. Each
//! row is a stand-in, the smallest synthetic body that shows the geometry a public SolidCraft
//! issue's text describes: a fillet on a concave edge between two joined extrusions, which
//! must add material; a round of a rim whose wall is a ruled B-spline, as a loft writes it; a
//! round whose tangent chain runs into an earlier round's end arc; the rims of a sphere less
//! three crossing holes, and the crossing of two of the holes; a closed profile meeting
//! itself at a tip, its rim rounded; a concave corner round whose band ends just short of,
//! just past or well past its face's far vertex; a round whose ends lie past its wall's domain, on an
//! exact rational B-spline wall and on the analytic one; and a chord on both rims of a wall
//! too thin for it. Invariant I1 is the gate of every row (the reports are of bodies that
//! build but are not valid); a closed form or closed-form bounds judges the volume. Rows whose
//! asks no `Kind` writes (a chord width; one edge asked without its smooth run) are hand rows,
//! run with the same invariants beside the table.
//!
//! Recipes: synthetic stand-ins from the public text of the issues each row names (read with
//! `gh issue view`); no reporter file, name, part or attachment coordinate is in any of them.
//! Truths are closed forms derived here, from `suite::truth`, or closed-form bounds; never a
//! kernel's output. `PART_1` is piece SX-19 (#10293 #13670 #13682 #13696 #13700 #13748
//! #14807 #16657 #16822 #17390). #13670 has no row: its text names a test fixture (a Coons
//! patch with degenerate caps) without its geometry.
//!
//! `KNOWN` measured at scx `59563c0e47a609df98ed7aafd9ad393138411985` (the suite's base on
//! the fork's `blend-suite` branch).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_3, PI, SQRT_2};
use std::sync::Arc;

use scx_blend::{BlendAsk, BlendOptions, Size};
use scx_boolean::BooleanOp;
use scx_brep::Brep;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_testkit::bodies::made;
use scx_testkit::relations::Known;

use crate::suite::alter::split_by_plane;
use crate::suite::bodies::{block_at, combine, prism_in};
use crate::suite::judge::{
    CaseN, Class, Expect, Invariant, Tally, Verdict, against_truth, any_order, named_size, table_n,
    twice,
};
use crate::suite::run::{
    Kind, Outcome, ask_of, asks, doc, mm, run, try_edge_at, try_face_at, vol, with_cx,
};
use crate::suite::truth::{
    integral, ring_chamfer, ring_round, spandrel, spandrel_centroid, straight_round, wedge_spandrel,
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

fn opts() -> BlendOptions {
    BlendOptions::default()
}

fn pt(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// `body` with the face through `at` on its surface's exact NURBS image over the face's own
/// box: the same point set, its wall written as a loft writes it, its domain ending where the
/// face ends. A closed face (its box one whole period wide) is imaged over one whole turn from
/// the start of its box, so its seam stays where it was.
fn as_nurbs(body: &Brep, at: [f64; 3]) -> Result<Brep, String> {
    let f = try_face_at(body, at)?;
    let face = body.face(f).ok_or("face gone")?;
    let b = face.uv_box().ok_or("the face has no uv box")?;
    let over = match face.surface().domain().u.period() {
        Some(turn) if b.x_length() >= turn - 1e-9 => {
            Extent2d::from_bounds(b.x_min(), b.y_min(), b.x_min() + turn, b.y_max())
        }
        _ => Some(b),
    }
    .ok_or("an empty box")?;
    let image = face
        .surface()
        .to_nurbs(&over)
        .map_err(|e| format!("to_nurbs: {e:?}"))?;
    let mut draft = body.clone().into_draft();
    draft.face_mut(f).ok_or("face gone")?.surface = Surface::Nurbs(Arc::new(image));
    draft
        .finish(&doc())
        .map(|(b, _)| b)
        .map_err(|u| format!("finish after the NURBS image: {:?}", u.cause))
}

// #10293: a second extrusion joined on a plate, the concave edge between them.

/// The L: the plate `[0, 30] × [0, 20] × [0, 3]` and the upright `[0, 10] × [0, 20] × [3, 13]`
/// flush with its left end, joined.
fn l10293() -> Result<Brep, String> {
    let b = combine(
        &block_at([0.0; 3], [30.0, 20.0, 3.0])?,
        &block_at([0.0, 0.0, 3.0], [10.0, 20.0, 10.0])?,
        BooleanOp::Union,
    )?;
    checked(b, v10293(), "#10293's L")
}

/// The T: the same plate with the upright `[10, 20] × [0, 20] × [3, 13]` in its middle.
fn t10293() -> Result<Brep, String> {
    let b = combine(
        &block_at([0.0; 3], [30.0, 20.0, 3.0])?,
        &block_at([10.0, 0.0, 3.0], [10.0, 20.0, 10.0])?,
        BooleanOp::Union,
    )?;
    checked(b, v10293(), "#10293's T")
}

fn v10293() -> f64 {
    30.0 * 20.0 * 3.0 + 10.0 * 20.0 * 10.0
}

// #13682: a rim between a plane top and a ruled wall.

/// The frustum's rims and height: from radius 15 at `z = 0` (the half width of the loft's
/// square of side 30) to radius 10 at `z = 30` (the loft's circle).
const FRUSTUM: (f64, f64, f64) = (15.0, 10.0, 30.0);

fn frustum_analytic() -> Result<Brep, String> {
    let (r0, r1, h) = FRUSTUM;
    let b = made::cone(&Frame::WORLD, [mm(r0), mm(r1)], mm(h), &doc())
        .map(|m| m.body)
        .map_err(|e| format!("{e:?}"))?;
    checked(b, frustum_v0(), "#13682's frustum")
}

/// A point on each quarter of the frustum's wall at mid height (radius 12.5, at 45°, 135°,
/// 225° and 315°).
const FRUSTUM_QUARTERS: [[f64; 3]; 4] = [
    [Q45, Q45, 15.0],
    [-Q45, Q45, 15.0],
    [-Q45, -Q45, 15.0],
    [Q45, -Q45, 15.0],
];

/// `12.5 cos 45°`.
const Q45: f64 = 8.838_834_764_831_844;

/// The frustum with its wall cut through the axis into four quarters, as the loft from a
/// square to a circle in four quarter arcs has four walls, and each quarter put on its exact
/// NURBS image: degree 1 along the rulings, a ruled B-spline as the loft's walls are. The rim
/// is then four quarter arcs, each between the top and its own B-spline patch, and no rail
/// crosses a seam.
fn frustum_nurbs() -> Result<Brep, String> {
    let b = frustum_analytic()?;
    let [a, bq, c, d] = FRUSTUM_QUARTERS;
    // the cut through x = 0 leaves the wall's seam (at y = 0, x > 0) an edge between the two
    // quarters on that side, so only the half x < 0 is cut through y = 0
    let b = split_by_plane(&b, d, [0.0; 3], [1.0, 0.0, 0.0])?;
    let mut b = split_by_plane(&b, c, [0.0; 3], [0.0, 1.0, 0.0])?;
    if b.faces().len() != 6 {
        return Err(format!(
            "the wall in {} faces, not 4 quarters",
            b.faces().len() - 2
        ));
    }
    for q in [a, bq, c, d] {
        b = as_nurbs(&b, q)?;
    }
    checked(b, frustum_v0(), "#13682's NURBS frustum")
}

/// `π h (R₀² + R₀ R₁ + R₁²) / 3`.
fn frustum_v0() -> f64 {
    let (r0, r1, h) = FRUSTUM;
    PI * h * (r0 * r0 + r0 * r1 + r1 * r1) / 3.0
}

// #13696: the 20 mm cube, its back top edge rounded 3 before.

/// The cube `[0, 20]³` with the edge along `x` at `y = 20`, `z = 20` rounded 3 by `blend`.
fn cube13696() -> Result<Brep, String> {
    let b = block_at([0.0; 3], [20.0; 3])?;
    let a = asks(&b, &[[10.0, 20.0, 20.0]], Kind::Round, 3.0)?;
    let out = run(&b, &a, &opts());
    let b = out
        .body()
        .cloned()
        .ok_or_else(|| format!("#13696's earlier round does not build: {}", out.line()))?;
    checked(b, cube13696_v0(), "#13696's cube")
}

fn cube13696_v0() -> f64 {
    8000.0 - straight_round(3.0, 20.0)
}

// #13700 and #14807: a sphere less three holes along the axes.

/// The sphere's radius and the holes'.
const SPHERE: (f64, f64) = (10.0, 2.0);

/// The hole of radius `SPHERE.1` along `axis` through the centre, 30 long.
fn hole(axis: Vec3, x: Vec3) -> Result<Brep, String> {
    let f = Frame::new(Point3::ORIGIN + axis * -15.0, axis, x).ok_or("frame")?;
    made::cylinder(&f, mm(SPHERE.1), mm(30.0), &doc())
        .map(|m| m.body)
        .map_err(|e| format!("{e:?}"))
}

fn sphere_less_three_holes() -> Result<Brep, String> {
    let (x, y, z) = (
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    );
    let mut b = made::sphere(&Frame::WORLD, mm(SPHERE.0), &doc())
        .map(|m| m.body)
        .map_err(|e| format!("{e:?}"))?;
    for (axis, across) in [(z, x), (x, y), (y, z)] {
        b = combine(&b, &hole(axis, across)?, BooleanOp::Subtract)?;
    }
    checked(b, sphere_v0(), "the sphere less three holes")
}

/// The ball of radius `R` less the union of three holes of radius `a` along the axes, by
/// inclusion and exclusion. One hole takes the ball less the napkin ring outside it,
/// `4π/3 (R³ − (R² − a²)^{3/2})`; two cross in the bicylinder `16a³/3` and all three in the
/// tricylinder `8 (2 − √2) a³`, both inside the ball (their points lie within `a√2 < R` of
/// the centre).
fn sphere_v0() -> f64 {
    let (r, a) = SPHERE;
    let one = 4.0 * PI / 3.0 * (r * r * r - fmath::powf(r * r - a * a, 1.5));
    let holes = 3.0 * one - 3.0 * 16.0 * a * a * a / 3.0 + 8.0 * (2.0 - SQRT_2) * a * a * a;
    4.0 * PI / 3.0 * r * r * r - holes
}

// #13748: the teardrop.

/// The teardrop's profile, the cubic with poles (0, 0), (20, −10), (20, 10), (0, 0), split at
/// its middle (de Casteljau) into two cubics whose tangents each keep within a half turn.
fn teardrop_halves() -> [[[f64; 2]; 4]; 2] {
    [
        [[0.0, 0.0], [10.0, -5.0], [15.0, -2.5], [15.0, 0.0]],
        [[15.0, 0.0], [15.0, 2.5], [10.0, 5.0], [0.0, 0.0]],
    ]
}

/// The teardrop extruded 10 along `z`.
fn teardrop() -> Result<Brep, String> {
    let segs = teardrop_halves()
        .iter()
        .map(|c| {
            Segment::cubic(
                pt(c[0][0], c[0][1]),
                pt(c[1][0], c[1][1]),
                pt(c[2][0], c[2][1]),
                pt(c[3][0], c[3][1]),
            )
        })
        .collect();
    let doc = doc();
    let region = Region::new(segs, vec![], doc.resolution()).map_err(|e| format!("{e:?}"))?;
    let span = scx_make::Span {
        start: mm(0.0),
        end: mm(10.0),
    };
    let b = with_cx(|cx| scx_make::extrude(&region, &Frame::WORLD, span, cx))
        .map(|m| m.body)
        .map_err(|e| format!("{e:?}"))?;
    checked(b, teardrop_v0(), "#13748's teardrop")
}

/// The profile's area: with both ends at the origin, the cubic is
/// `B = 3 (1−s)² s P₁ + 3 (1−s) s² P₂`, and `B × B′ = 9 s² (1−s)² (P₁ × P₂)`, so the area
/// `½ ∫₀¹ B × B′ ds = (3/20) (P₁ × P₂) = (3/20) (20 · 10 + 10 · 20) = 60`.
fn teardrop_v0() -> f64 {
    10.0 * 60.0
}

/// The rim's length, `∫₀¹ |B′(s)| ds` of the whole cubic.
fn teardrop_rim() -> f64 {
    let d = |s: f64| {
        // B′ = 3 (1−s)² P₁ + 6 (1−s) s (P₂ − P₁) − 3 s² P₂, with P₀ = P₃ = 0
        let (a, b, c) = (
            3.0 * (1.0 - s) * (1.0 - s),
            6.0 * (1.0 - s) * s,
            -3.0 * s * s,
        );
        let x = a * 20.0 + b * 0.0 + c * 20.0;
        let y = a * -10.0 + b * 20.0 + c * 10.0;
        fmath::hypot(x, y)
    };
    integral(d, 0.0, 1.0)
}

// #16657: a concave corner round whose band ends at its face's far vertex.

/// The plate's plan, counter-clockwise: the concave corner at the origin between the face
/// `x = 0` (10 long, from the corner to a convex corner at `(0, −10)`) and the face `y = 0`
/// (30 long).
const NOTCH_PLAN: [[f64; 2]; 6] = [
    [-30.0, -10.0],
    [0.0, -10.0],
    [0.0, 0.0],
    [30.0, 0.0],
    [30.0, 20.0],
    [-30.0, 20.0],
];

/// The face `x = 0`'s width from the corner, which a concave round's band on it may not pass.
const NOTCH_FACE: f64 = 10.0;

/// The plate, 5 thick.
fn notch16657() -> Result<Brep, String> {
    let b = prism_in(&Frame::WORLD, &NOTCH_PLAN, 5.0)?;
    checked(b, notch16657_v0(), "#16657's plate")
}

/// `5 (60 · 20 + 30 · 10)`.
fn notch16657_v0() -> f64 {
    5.0 * (60.0 * 20.0 + 30.0 * NOTCH_FACE)
}

// #16822: a 240° arc closed by its chord.

/// The arc's radius; the chord is at `x = −5`, so the arc runs from 120° through 0° to 240°.
const D_R: f64 = 10.0;

/// The D prism, 10 high: the arc about the origin from `(−5, −5√3)` counter-clockwise to
/// `(−5, 5√3)`, and the chord back.
fn d_prism_analytic() -> Result<Brep, String> {
    let h = 5.0 * 3f64.sqrt();
    let segs = vec![
        Segment::arc(pt(0.0, 0.0), pt(-5.0, -h), pt(-5.0, h), Sense::Forward),
        Segment::line(pt(-5.0, h), pt(-5.0, -h)),
    ];
    let doc = doc();
    let region = Region::new(segs, vec![], doc.resolution()).map_err(|e| format!("{e:?}"))?;
    let b = made::extrude(
        &region,
        &Frame::WORLD,
        made::Span::new(mm(0.0), mm(10.0)),
        &doc,
    )
    .map(|m| m.body)
    .map_err(|e| format!("{e:?}"))?;
    checked(b, d_prism_v0(), "#16822's D prism")
}

/// The D prism with its arc wall on the wall's exact rational B-spline image.
fn d_prism_nurbs() -> Result<Brep, String> {
    let b = as_nurbs(&d_prism_analytic()?, [D_R, 0.0, 5.0])?;
    checked(b, d_prism_v0(), "#16822's NURBS D prism")
}

/// The major segment of the circle cut off by the chord, `R²/2 (θ − sin θ)` at `θ = 4π/3`,
/// times 10.
fn d_prism_v0() -> f64 {
    10.0 * D_R * D_R / 2.0 * (4.0 * FRAC_PI_3 + 3f64.sqrt() / 2.0)
}

// #17390: a wall on a plate.

/// The plate `[−30, 30] × [−20, 24] × [−5, 0]` and the wall `[−20, 20] × [0, 4] × [0, 10]`
/// on it, joined: the wall 4 thick.
fn wall17390() -> Result<Brep, String> {
    let b = combine(
        &block_at([-30.0, -20.0, -5.0], [60.0, 44.0, 5.0])?,
        &block_at([-20.0, 0.0, 0.0], [40.0, 4.0, 10.0])?,
        BooleanOp::Union,
    )?;
    checked(b, wall17390_v0(), "#17390's wall")
}

fn wall17390_v0() -> f64 {
    60.0 * 44.0 * 5.0 + 40.0 * 4.0 * 10.0
}

// ---- truths -------------------------------------------------------------------------------

/// #10293: the concave edges are 20 long between square ends; a round there adds `A(r)` along
/// each.
fn l10293_r01() -> f64 {
    v10293() + straight_round(0.1, 20.0)
}

fn l10293_r2() -> f64 {
    v10293() + straight_round(2.0, 20.0)
}

fn t10293_r01() -> f64 {
    v10293() + straight_round(0.1, 20.0)
}

fn t10293_both_r2() -> f64 {
    v10293() + straight_round(2.0, 40.0)
}

/// The section a round `r` takes at the rim of a plane top and a wall that leans out by `β`
/// below it (the interior angle `α = π/2 + β`), and the section's first moment about the rim
/// edge measured inward along the top: `(S, M)`.
///
/// In the plane `(u, w)` across the rim, `u` inward along the top and `w` down, the edge `E`
/// is the origin, the top runs along `(1, 0)` and the wall along `(cos α, sin α)`. The ball's
/// centre lies on the bisector at `d = r / sin(α/2)`, `C = d (cos(α/2), sin(α/2))`; it touches
/// the top at `T₁ = (t, 0)` and the wall at `T₂ = t (cos α, sin α)`, `t = r cot(α/2)`. The
/// section is the kite `E T₁ C T₂` less the sector at `C` of angle `φ = π − α`:
/// `S = t r − φ r²/2` (`truth::wedge_spandrel`). The kite's two triangles `E T₁ C` and
/// `E C T₂` each have area `t r / 2` and their centroids' `u` is the mean of their corners';
/// the sector's centroid lies `g = 4 r sin(φ/2) / (3φ)` from `C` toward `E`. So
/// `M = (t r/2)(t + C_u)/3 + (t r/2)(C_u + T₂_u)/3 − (φ r²/2)(C_u − g cos(α/2))`.
/// At `β = 0` it is `truth::spandrel` and its moment `r³ (5/6 − π/4)`.
fn leaning_rim(r: f64, beta: f64) -> (f64, f64) {
    let alpha = FRAC_PI_2 + beta;
    let half = alpha / 2.0;
    let t = r / fmath::tan(half);
    let d = r / fmath::sin(half);
    let cu = d * fmath::cos(half);
    let t2u = t * fmath::cos(alpha);
    let phi = PI - alpha;
    let g = 4.0 * r * fmath::sin(phi / 2.0) / (3.0 * phi);
    let s = wedge_spandrel(r, alpha);
    let m = t * r / 2.0 * (t + cu) / 3.0 + t * r / 2.0 * (cu + t2u) / 3.0
        - phi * r * r / 2.0 * (cu - g * fmath::cos(half));
    (s, m)
}

/// The frustum wall's lean below its top rim: out 5 over 30.
fn frustum_lean() -> f64 {
    let (r0, r1, h) = FRUSTUM;
    fmath::atan((r0 - r1) / h)
}

/// #13682: the top rim rounded `r` all round. By Pappus, the section of [`leaning_rim`]
/// turned about the axis at its centroid's radius `R₁ − M/S`: `2π (R₁ S − M)` taken.
fn frustum_round(r: f64) -> f64 {
    let (s, m) = leaning_rim(r, frustum_lean());
    frustum_v0() - 2.0 * PI * (FRUSTUM.1 * s - m)
}

fn frustum_r05() -> f64 {
    frustum_round(0.5)
}

fn frustum_r2() -> f64 {
    frustum_round(2.0)
}

/// #13682: the top rim chamfered `d` along both faces: the triangle `E`, `(d, 0)`,
/// `d (cos α, sin α)`, of area `d² sin α / 2` and centroid `u = d (1 + cos α) / 3`, turned
/// about the axis (Pappus).
fn frustum_chamfer1() -> f64 {
    let d = 1.0;
    let alpha = FRAC_PI_2 + frustum_lean();
    let area = d * d * fmath::sin(alpha) / 2.0;
    let u = d * (1.0 + fmath::cos(alpha)) / 3.0;
    frustum_v0() - 2.0 * PI * (FRUSTUM.1 - u) * area
}

/// #13696: the round `r` on the end face's top edge runs on smoothly into the earlier round's
/// end arc and down the back upright edge. The straight pieces (17 on the top, 17 down the
/// back, each between square planes and ended square by the front face or the bottom) take
/// `A(r)` along; the piece over the end arc is a round on the rim of the earlier round's
/// cylinder (radius 3, its axis square to the end face) through a quarter turn,
/// `truth::ring_round(3, r, convex)`.
fn chain13696(r: f64) -> f64 {
    cube13696_v0() - straight_round(r, 17.0 + 17.0) - ring_round(3.0, r, true, FRAC_PI_2)
}

fn chain13696_r05() -> f64 {
    chain13696(0.5)
}

fn chain13696_r06() -> f64 {
    chain13696(0.6)
}

fn chain13696_r1() -> f64 {
    chain13696(1.0)
}

fn chain13696_r2() -> f64 {
    chain13696(2.0)
}

/// #13700: what a round `r` on one rim of a hole can take. At the rim (radius `a`, height
/// `h = √(R² − a²)`) the ball and the hole meet at the interior angle `acos(a/R)`, about 78°,
/// so the ball touches each face within `r cot(39°) < 2r` of the rim: everything it takes
/// lies in the ring `a ≤ ρ ≤ a + 2r` and within `2r` of the rim's height, of volume
/// `π ((a + 2r)² − a²) · 2r`. A convex rim's round only takes.
fn rim_ring(r: f64) -> f64 {
    let a = SPHERE.1;
    PI * ((a + 2.0 * r) * (a + 2.0 * r) - a * a) * 2.0 * r
}

fn sphere_one_rim_r05_lo() -> f64 {
    sphere_v0() - rim_ring(0.5)
}

fn sphere_six_rims_r05_lo() -> f64 {
    sphere_v0() - 6.0 * rim_ring(0.5)
}

fn sphere_six_rims_r01_lo() -> f64 {
    sphere_v0() - 6.0 * rim_ring(0.1)
}

/// #14807: the edge where the holes along `x` and `y` cross, `(a cos t, a cos t, a sin t)` for
/// `|t| ≤ π/4` (beyond, it is inside the hole along `z`), of length
/// `a ∫ √(1 + sin² t) dt`. The interior angle there runs from 90° to 120°, so a round `r`
/// takes only points within `2r` of the edge: at most the tube `π (2r)² L` and its two end
/// balls `4π (2r)³ / 3`. A convex edge's round only takes.
fn crossing14807_lo() -> f64 {
    let (r, a) = (0.1, SPHERE.1);
    let len = a * integral(
        |t| (1.0 + fmath::sin(t) * fmath::sin(t)).sqrt(),
        -PI / 4.0,
        PI / 4.0,
    );
    sphere_v0() - PI * 4.0 * r * r * len - 4.0 * PI * 8.0 * r * r * r / 3.0
}

fn sphere_v0_hi() -> f64 {
    sphere_v0()
}

/// The teardrop's interior angle at its tip: its two tangents there are `(2, −1)` and
/// `(2, 1)`, so `2 atan(1/2)`, about 53°.
fn teardrop_tip() -> f64 {
    2.0 * fmath::atan(0.5)
}

/// #13748: the rim's round `r` counted along the whole smooth run to the tip from both sides.
/// The profile is convex with its least radius of curvature 1.875 (at its far end), more than
/// `r`, so by Pappus the section `A(r)` sweeps with its centroid `c(r)` inside the wall, along
/// a path `L − c(r) Θ` long, `Θ = ∫ κ ds = π + tip` the tangent's turn along the smooth run
/// (the whole turn less the tip's outer angle).
fn teardrop_counted(r: f64) -> f64 {
    spandrel(r) * (teardrop_rim() - spandrel_centroid(r) * (PI + teardrop_tip()))
}

/// The two ends meet at the tip in a mitre: each end's counted round past the mitre's plane
/// is given back, at most `A(r)` along `r cot(tip/2) = 2r` per end, so the round takes between
/// the counted volume less `4r A(r)` (doubled for the ends' slight curvature, `8r A(r)`) and
/// the counted volume.
fn teardrop_lo(r: f64) -> f64 {
    teardrop_v0() - teardrop_counted(r)
}

fn teardrop_hi(r: f64) -> f64 {
    teardrop_v0() - teardrop_counted(r) + 8.0 * r * spandrel(r)
}

fn teardrop_r05_lo() -> f64 {
    teardrop_lo(0.5)
}

fn teardrop_r05_hi() -> f64 {
    teardrop_hi(0.5)
}

fn teardrop_r1_lo() -> f64 {
    teardrop_lo(1.0)
}

fn teardrop_r1_hi() -> f64 {
    teardrop_hi(1.0)
}

/// #16657: the concave upright corner rounded `r ≤ 10`: the notch is empty up to the top, so
/// the round adds `A(r)` over the plate's 5.
fn notch16657_round(r: f64) -> f64 {
    notch16657_v0() + 5.0 * spandrel(r)
}

/// The band 1e-3 short of the far vertex.
const NOTCH_SHORT: f64 = NOTCH_FACE - 1e-3;
/// The band 5e-6 short of it: inside the zone of the vertex, but it fits.
const NOTCH_GRAZE: f64 = NOTCH_FACE - 5e-6;

fn notch16657_short() -> f64 {
    notch16657_round(NOTCH_SHORT)
}

fn notch16657_graze() -> f64 {
    notch16657_round(NOTCH_GRAZE)
}

/// The band 5e-6 past the far vertex, inside its zone (the issue's case). Whether the rail is
/// ended at the vertex or the round left whole, the volume lies between the round of 10 and
/// the round of `10 + 5e-6`, `1.4e-8` relative apart.
const NOTCH_PAST_ZONE: f64 = NOTCH_FACE + 5e-6;

fn notch16657_at_face() -> f64 {
    notch16657_round(NOTCH_FACE)
}

fn notch16657_past_zone() -> f64 {
    notch16657_round(NOTCH_PAST_ZONE)
}

/// A band wider than the face `x = 0` passes its sharp far edge. As plan 3.7's
/// `roll-sharp-rim-step`, the round rests on the sharp rim at `(0, −10)`: in plan, the ball of
/// radius `R` touches `y = 0` (its centre at `y = −R`) and passes through the rim, so its
/// centre is at `x = c = √(R² − (R − 10)²) = √(20R − 100)`. It fills the notch between the
/// two faces' planes and its arc, `∫₀^c (R − √(R² − (x − c)²)) dx
/// = cR − ½ (c (R − 10) + R² asin(c/R))`, over the plate's 5. The face `x = 0` is filled over
/// whole, so the body keeps 8 faces. (Plan 3.7 also takes a refusal naming at most 10, which
/// this table would judge `refused, buildable`.)
const NOTCH_PAST: f64 = 10.5;

fn notch16657_on_the_rim() -> f64 {
    let r = NOTCH_PAST;
    let c = (20.0 * r - 100.0).sqrt();
    notch16657_v0() + 5.0 * (c * r - 0.5 * (c * (r - NOTCH_FACE) + r * r * fmath::asin(c / r)))
}

/// #16822: the round `r` on the arc's rim takes at least the ring of its 240°
/// (`truth::ring_round`); past each end of the arc it may run on to the chord's plane, but no
/// further than the angle `δ` at which its innermost section point (radius `R − r`) leaves the
/// solid: the chord is at `R cos 60° = 5` from the axis, so `δ = π/3 − acos(5 / (R − r))`.
fn d_prism_round(r: f64, past: bool) -> f64 {
    let turn = 4.0 * FRAC_PI_3;
    let delta = FRAC_PI_3 - fmath::acos(5.0 / (D_R - r));
    let turn = if past { turn + 2.0 * delta } else { turn };
    d_prism_v0() - ring_round(D_R, r, true, turn)
}

fn d_prism_r1_lo() -> f64 {
    d_prism_round(1.0, true)
}

fn d_prism_r1_hi() -> f64 {
    d_prism_round(1.0, false)
}

fn d_prism_r3_lo() -> f64 {
    d_prism_round(3.0, true)
}

fn d_prism_r3_hi() -> f64 {
    d_prism_round(3.0, false)
}

/// #17390: the chord 5 on a square edge is the round of radius `5/√2` (a quarter circle's
/// chord is `r√2`). Two rounds on the rims of the 4 mm wall's top meet at `r = 2`: refused,
/// naming at most 2.
const CHORD_AS_ROUND: f64 = 5.0 / SQRT_2;

fn wall_half() -> f64 {
    2.0
}

fn just_under_wall_half() -> f64 {
    2.0 * (1.0 - 2e-3)
}

/// The same in chord width: `2√2`.
fn wall_half_chord() -> f64 {
    2.0 * SQRT_2
}

fn just_under_wall_half_chord() -> f64 {
    2.0 * SQRT_2 * (1.0 - 2e-3)
}

/// #17390's control: both rims rounded 1.5, 40 long between square ends.
fn wall17390_r15() -> f64 {
    wall17390_v0() - straight_round(1.5, 80.0)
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

/// The NURBS frustum's faces after its rim's blend: the top, the bottom, the four quarter
/// patches (four surfaces, which no heal merges) and the blend's four pieces, one along each
/// quarter arc on its own patch.
const NURBS_FRUSTUM_FACES: usize = 10;

const FRUSTUM_RIM: &[[f64; 3]] = &[[7.071_067_811_865_475_5, 7.071_067_811_865_475_5, 30.0]];

/// A rim point of each hole's two ends, at 45° from its seam.
const S2: f64 = SQRT_2;
const S96: f64 = 9.797_958_971_132_712;
const ONE_RIM: &[[f64; 3]] = &[[S2, S2, S96]];
const SIX_RIMS: &[[f64; 3]] = &[
    [S2, S2, S96],
    [S2, S2, -S96],
    [S96, S2, S2],
    [-S96, S2, S2],
    [S2, S96, S2],
    [S2, -S96, S2],
];

/// The crossing of the holes along `x` and `y` at `t = 0.3`, off the hole along `x`'s seam.
const CROSSING: &[[f64; 3]] = &[[
    1.910_672_978_251_212,
    1.910_672_978_251_212,
    0.591_040_413_322_679_1,
]];

/// The first half of the teardrop's rim at its middle: `(P₀ + 3P₁ + 3P₂ + P₃)/8`.
const TEARDROP_RIM: &[[f64; 3]] = &[[11.25, -2.8125, 10.0]];

const WALL_RIMS: &[[f64; 3]] = &[[0.0, 0.0, 10.0], [0.0, 4.0, 10.0]];

/// SX-19: group F14, part 1.
pub(crate) const PART_1: &[Standin] = &[
    Standin {
        issue: "#10293",
        group: "F14",
        what: "a fillet 0.1 on the concave edge between a plate and an upright joined at its end: it must add material",
        case: row(
            "10293-concave-fillet-adds-material-l-r0.1",
            l10293,
            &[(&[[10.0, 10.0, 3.0]], Kind::Round, 0.1)],
            volume(l10293_r01, 9),
        ),
    },
    Standin {
        issue: "#10293",
        group: "F14",
        what: "the same at 2",
        case: row(
            "10293-concave-fillet-adds-material-l-r2",
            l10293,
            &[(&[[10.0, 10.0, 3.0]], Kind::Round, 2.0)],
            volume(l10293_r2, 9),
        ),
    },
    Standin {
        issue: "#10293",
        group: "F14",
        what: "a fillet 0.1 on one concave edge of an upright joined in the middle of a plate",
        case: row(
            "10293-concave-fillet-adds-material-t-r0.1",
            t10293,
            &[(&[[10.0, 10.0, 3.0]], Kind::Round, 0.1)],
            volume(t10293_r01, 11),
        ),
    },
    Standin {
        issue: "#10293",
        group: "F14",
        what: "both concave edges of the middle upright filleted 2",
        case: row(
            "10293-concave-fillet-adds-material-t-both-r2",
            t10293,
            &[(&[[10.0, 10.0, 3.0], [20.0, 10.0, 3.0]], Kind::Round, 2.0)],
            volume(t10293_both_r2, 12),
        ),
    },
    Standin {
        issue: "#13682",
        group: "F14",
        what: "control: the top rim of an analytic frustum (radius 15 at the base to 10 at the top, 30 high) rounded 0.5",
        case: row(
            "13682-control-analytic-frustum-rim-r0.5",
            frustum_analytic,
            &[(FRUSTUM_RIM, Kind::Round, 0.5)],
            volume(frustum_r05, 4),
        ),
    },
    Standin {
        issue: "#13682",
        group: "F14",
        what: "the frustum's wall a ruled B-spline, as a loft from a square to a circle writes it, its top rim rounded 0.5",
        case: row(
            "13682-ruled-bspline-rim-r0.5",
            frustum_nurbs,
            &[(FRUSTUM_RIM, Kind::Round, 0.5)],
            volume(frustum_r05, NURBS_FRUSTUM_FACES),
        ),
    },
    Standin {
        issue: "#13682",
        group: "F14",
        what: "the same rounded 2",
        case: row(
            "13682-ruled-bspline-rim-r2",
            frustum_nurbs,
            &[(FRUSTUM_RIM, Kind::Round, 2.0)],
            volume(frustum_r2, NURBS_FRUSTUM_FACES),
        ),
    },
    Standin {
        issue: "#13682",
        group: "F14",
        what: "the same chamfered 1",
        case: row(
            "13682-ruled-bspline-rim-chamfer1",
            frustum_nurbs,
            &[(FRUSTUM_RIM, Kind::Chamfer, 1.0)],
            volume(frustum_chamfer1, NURBS_FRUSTUM_FACES),
        ),
    },
    Standin {
        issue: "#13696",
        group: "F14",
        what: "a 20 mm cube's back top edge rounded 3, then the end face's top edge, which runs on into that round's end arc, rounded 0.5 over its tangent chain",
        case: row(
            "13696-chain-into-an-earlier-round-s-end-arc-r0.5",
            cube13696,
            &[(&[[0.0, 8.0, 20.0]], Kind::Round, 0.5)],
            volume(chain13696_r05, 10),
        ),
    },
    Standin {
        issue: "#13696",
        group: "F14",
        what: "the same at 0.6",
        case: row(
            "13696-chain-into-an-earlier-round-s-end-arc-r0.6",
            cube13696,
            &[(&[[0.0, 8.0, 20.0]], Kind::Round, 0.6)],
            volume(chain13696_r06, 10),
        ),
    },
    Standin {
        issue: "#13696",
        group: "F14",
        what: "the same at 1",
        case: row(
            "13696-chain-into-an-earlier-round-s-end-arc-r1",
            cube13696,
            &[(&[[0.0, 8.0, 20.0]], Kind::Round, 1.0)],
            volume(chain13696_r1, 10),
        ),
    },
    Standin {
        issue: "#13696",
        group: "F14",
        what: "the same at 2",
        case: row(
            "13696-chain-into-an-earlier-round-s-end-arc-r2",
            cube13696,
            &[(&[[0.0, 8.0, 20.0]], Kind::Round, 2.0)],
            volume(chain13696_r2, 10),
        ),
    },
    Standin {
        issue: "#13700",
        group: "F14",
        what: "a sphere 10 less three holes 2 along the axes, one rim rounded 0.5",
        case: row(
            "13700-sphere-less-three-holes-one-rim-r0.5",
            sphere_less_three_holes,
            &[(ONE_RIM, Kind::Round, 0.5)],
            bounds(sphere_one_rim_r05_lo, sphere_v0_hi),
        ),
    },
    Standin {
        issue: "#13700",
        group: "F14",
        what: "all six rims rounded 0.5",
        case: row(
            "13700-sphere-less-three-holes-six-rims-r0.5",
            sphere_less_three_holes,
            &[(SIX_RIMS, Kind::Round, 0.5)],
            bounds(sphere_six_rims_r05_lo, sphere_v0_hi),
        ),
    },
    Standin {
        issue: "#13700",
        group: "F14",
        what: "all six rims rounded 0.1",
        case: row(
            "13700-sphere-less-three-holes-six-rims-r0.1",
            sphere_less_three_holes,
            &[(SIX_RIMS, Kind::Round, 0.1)],
            bounds(sphere_six_rims_r01_lo, sphere_v0_hi),
        ),
    },
    Standin {
        issue: "#13748",
        group: "F14",
        what: "a closed cubic profile meeting itself at a 53° tip, extruded 10, its top rim rounded 0.5",
        case: row(
            "13748-teardrop-rim-r0.5",
            teardrop,
            &[(TEARDROP_RIM, Kind::Round, 0.5)],
            bounds(teardrop_r05_lo, teardrop_r05_hi),
        ),
    },
    Standin {
        issue: "#13748",
        group: "F14",
        what: "the same at 1",
        case: row(
            "13748-teardrop-rim-r1",
            teardrop,
            &[(TEARDROP_RIM, Kind::Round, 1.0)],
            bounds(teardrop_r1_lo, teardrop_r1_hi),
        ),
    },
    Standin {
        issue: "#14807",
        group: "F14",
        what: "on the sphere less three holes, the edge where two holes cross rounded 0.1: its surface must be made or the round refused by name",
        case: row(
            "14807-crossing-of-two-holes-r0.1",
            sphere_less_three_holes,
            &[(CROSSING, Kind::Round, 0.1)],
            bounds(crossing14807_lo, sphere_v0_hi),
        ),
    },
    Standin {
        issue: "#16657",
        group: "F14",
        what: "a concave upright corner rounded so its band on one face ends 1e-3 short of that face's far vertex",
        case: row(
            "16657-concave-corner-band-ends-short-of-the-far-vertex",
            notch16657,
            &[(&[[0.0, 0.0, 2.5]], Kind::Round, NOTCH_SHORT)],
            volume(notch16657_short, 9),
        ),
    },
    Standin {
        issue: "#16657",
        group: "F14",
        what: "the same 5e-6 short, inside the vertex's zone: the volume to its closed form (the face's sliver left is below the zone, so faces are not counted)",
        case: row(
            "16657-concave-corner-band-ends-within-the-zone-of-the-far-vertex",
            notch16657,
            &[(&[[0.0, 0.0, 2.5]], Kind::Round, NOTCH_GRAZE)],
            bounds(notch16657_graze, notch16657_graze),
        ),
    },
    Standin {
        issue: "#16657",
        group: "F14",
        what: "the band 10.5 wider than the face, past its sharp far edge: the round rests on the sharp rim",
        case: row(
            "16657-concave-corner-band-past-the-far-vertex",
            notch16657,
            &[(&[[0.0, 0.0, 2.5]], Kind::Round, NOTCH_PAST)],
            volume(notch16657_on_the_rim, 8),
        ),
    },
    Standin {
        issue: "#16657",
        group: "F14",
        what: "the band 5e-6 past the far vertex, inside its zone, as the issue measured it: the volume between the rounds of 10 and 10 + 5e-6",
        case: row(
            "16657-concave-corner-band-ends-within-the-zone-past-the-far-vertex",
            notch16657,
            &[(&[[0.0, 0.0, 2.5]], Kind::Round, NOTCH_PAST_ZONE)],
            bounds(notch16657_at_face, notch16657_past_zone),
        ),
    },
    Standin {
        issue: "#16822",
        group: "F14",
        what: "control: the rim of a 240° arc wall closed by its chord rounded 1: the round's ends lie past the arc's domain",
        case: row(
            "16822-control-analytic-240-arc-rim-r1",
            d_prism_analytic,
            &[(&[[D_R, 0.0, 10.0]], Kind::Round, 1.0)],
            bounds(d_prism_r1_lo, d_prism_r1_hi),
        ),
    },
    Standin {
        issue: "#16822",
        group: "F14",
        what: "the arc wall a rational B-spline, its rim rounded 1: the wall continued past its domain must stay one surface",
        case: row(
            "16822-rational-bspline-240-arc-rim-r1",
            d_prism_nurbs,
            &[(&[[D_R, 0.0, 10.0]], Kind::Round, 1.0)],
            bounds(d_prism_r1_lo, d_prism_r1_hi),
        ),
    },
    Standin {
        issue: "#16822",
        group: "F14",
        what: "the same rounded 3",
        case: row(
            "16822-rational-bspline-240-arc-rim-r3",
            d_prism_nurbs,
            &[(&[[D_R, 0.0, 10.0]], Kind::Round, 3.0)],
            bounds(d_prism_r3_lo, d_prism_r3_hi),
        ),
    },
    Standin {
        issue: "#17390",
        group: "F14",
        what: "a chord 5 on both rims of a 4 mm wall, as the round 5/√2 it is on a square edge: the two meet, refused naming at most 2",
        case: row(
            "17390-chord-on-a-thin-wall",
            wall17390,
            &[(WALL_RIMS, Kind::Round, CHORD_AS_ROUND)],
            refused(just_under_wall_half, wall_half),
        ),
    },
    Standin {
        issue: "#17390",
        group: "F14",
        what: "control: both rims rounded 1.5, which the wall holds",
        case: row(
            "17390-control-both-rims-r1.5",
            wall17390,
            &[(WALL_RIMS, Kind::Round, 1.5)],
            volume(wall17390_r15, 13),
        ),
    },
];

/// A stand-in whose asks no `Kind` and smooth run write: a chord width (`Size::ChordWidth`),
/// or one edge asked without the edges it runs on into (an End at a smooth run-on, scx's
/// row `BL41`). Run beside the table by
/// [`judge_hand`], with the invariants `judge::table_n` runs, into the same `KNOWN`.
pub(crate) struct Hand {
    /// `#N`.
    pub issue: &'static str,
    /// What the body and the ask show.
    pub what: &'static str,
    /// The case id.
    pub id: &'static str,
    /// The body.
    pub body: fn() -> Result<Brep, String>,
    /// The asks on it.
    pub asks: fn(&Brep) -> Result<Vec<BlendAsk>, String>,
    /// What it must give.
    pub expect: Expect,
}

/// #17390's two rims asked as a chord width of 5.
fn chord_asks(body: &Brep) -> Result<Vec<BlendAsk>, String> {
    let mut a = asks(body, WALL_RIMS, Kind::Round, 1.0)?;
    for x in &mut a {
        x.size = Size::ChordWidth(mm(5.0));
    }
    Ok(a)
}

/// #13696's end face top edge alone (from the front to where it runs on into the earlier
/// round's end arc), rounded `r`.
fn end13696(body: &Brep, r: f64) -> Result<Vec<BlendAsk>, String> {
    Ok(vec![ask_of(
        body,
        vec![try_edge_at(body, [0.0, 8.0, 20.0])?],
        Kind::Round,
        r,
    )?])
}

fn end13696_r05(body: &Brep) -> Result<Vec<BlendAsk>, String> {
    end13696(body, 0.5)
}

fn end13696_r06(body: &Brep) -> Result<Vec<BlendAsk>, String> {
    end13696(body, 0.6)
}

fn end13696_r1(body: &Brep) -> Result<Vec<BlendAsk>, String> {
    end13696(body, 1.0)
}

/// #13696's End at a smooth run-on (scx's row `BL41`, `tests/run_on.rs`): past `y = 17` the
/// earlier round's end arc turns down into the face `x = 0`, away from the round, so the
/// rolling ball runs on past the vertex until it leaves the material, with no cap. The round
/// takes `17 A(r)` up to the vertex; past it, the top is `z = 17 + √(9 − s²)` at
/// `y = 17 + s`, `h = r − 3 + √(9 − s²)` above the ball's centre line `z = 20 − r`, and the
/// round takes the part of the corner square above that line and under the top that lies
/// outside the ball's circle, `r h − (h/2 √(r² − h²) + r²/2 asin(h/r))`, until `h = 0` at
/// `s = √(6r − r²)`: a one-dimensional integral of an exact section area.
fn end13696_truth(r: f64) -> f64 {
    let outside = |s: f64| {
        let h = r - 3.0 + (9.0 - s * s).sqrt();
        r * h - (0.5 * h * (r * r - h * h).max(0.0).sqrt() + 0.5 * r * r * fmath::asin(h / r))
    };
    let past = integral(outside, 0.0, (6.0 * r - r * r).sqrt());
    cube13696_v0() - straight_round(r, 17.0) - past
}

fn end13696_t05() -> f64 {
    end13696_truth(0.5)
}

fn end13696_t06() -> f64 {
    end13696_truth(0.6)
}

fn end13696_t1() -> f64 {
    end13696_truth(1.0)
}

/// SX-19's hand-asked rows.
pub(crate) const HAND_1: &[Hand] = &[
    Hand {
        issue: "#13696",
        what: "the end face's top edge alone rounded 0.5: an End at the earlier round's smooth end arc, the ball running on past the vertex",
        id: "13696-end-at-an-earlier-round-s-end-arc-r0.5",
        body: cube13696,
        asks: end13696_r05,
        expect: volume(end13696_t05, 8),
    },
    Hand {
        issue: "#13696",
        what: "the same at 0.6",
        id: "13696-end-at-an-earlier-round-s-end-arc-r0.6",
        body: cube13696,
        asks: end13696_r06,
        expect: volume(end13696_t06, 8),
    },
    Hand {
        issue: "#13696",
        what: "the same at 1",
        id: "13696-end-at-an-earlier-round-s-end-arc-r1",
        body: cube13696,
        asks: end13696_r1,
        expect: volume(end13696_t1, 8),
    },
    Hand {
        issue: "#17390",
        what: "a chord width 5 on both rims of the 4 mm wall, as the report asked it: the chords meet at 2√2",
        id: "17390-chord-width-on-a-thin-wall",
        body: wall17390,
        asks: chord_asks,
        expect: refused(just_under_wall_half_chord, wall_half_chord),
    },
];

/// One hand row judged into `tally` as `judge::table_n` judges a table's row: I1 and the
/// truth, I4 on a sized refusal, I6 and I7.
pub(crate) fn judge_hand(h: &Hand, tally: &mut Tally) {
    let (body, a) = match (h.body)().and_then(|b| (h.asks)(&b).map(|a| (b, a))) {
        Ok(x) => x,
        Err(e) => {
            tally.judge(h.id, Verdict::new(Class::NotJudged, e));
            return;
        }
    };
    let out = run(&body, &a, &opts());
    let mut v = against_truth(&out, &h.expect);
    if let Outcome::Built { sound, .. } = &out {
        tally.count(Invariant::Contract, sound.is_ok());
        tally.count(Invariant::Truth, v.class.passes());
    }
    if let Outcome::Refused { fits: Some(_), .. } = out {
        let n = named_size(&body, &a, &opts(), &out);
        tally.count(Invariant::NamedSize, n.is_ok());
        if let Err(e) = n {
            v = if v.class == Class::RefusedRight {
                Verdict::new(Class::RefusedWrongSize, e)
            } else {
                Verdict::new(v.class, format!("{}; named size: {e}", v.why))
            };
        }
    }
    let d = twice(&body, &a, &opts());
    tally.count(Invariant::Determinism, d.is_ok());
    let o = any_order(&body, &a, &opts());
    if !matches!(o, scx_testkit::relations::Outcome::NotJudged(_)) {
        tally.count(Invariant::Order, !o.is_broken());
    }
    for e in [d.err(), o.is_broken().then(|| o.to_string())]
        .into_iter()
        .flatten()
    {
        v = if v.class.passes() {
            Verdict::new(Class::Defect, e)
        } else {
            Verdict::new(v.class, format!("{}; {e}", v.why))
        };
    }
    tally.judge(h.id, v);
}

/// The ids of the hand rows (`HAND_1`), which are not `CaseN`s and so not in [`cases`].
pub(crate) fn hand_ids() -> Vec<&'static str> {
    HAND_1.iter().map(|h| h.id).collect()
}

/// Every table row of the file as a `CaseN` (SX-05's sweep and SX-27's report read it).
pub(crate) fn cases() -> Vec<CaseN> {
    PART_1.iter().map(|s| s.case).collect()
}

/// Cases scx does not meet at the commit in the module doc.
const KNOWN: &[Known] = &[
    Known {
        case: "13696-chain-into-an-earlier-round-s-end-arc-r2",
        cause: "defect: the blend builds and passes I1, but scx_mass::volume refuses the body (the radii 0.5, 0.6 and 1 meet the closed form)",
        row: "I/13696-chain-into-an-earlier-round-s-end-arc-r2",
    },
    Known {
        case: "13696-end-at-an-earlier-round-s-end-arc-r0.6",
        cause: "unsupported: blend_corner (BL10): the corner at the vertex is a chain whose rail runs out of its reach; the radii 0.5 and 1 run on to the closed form",
        row: "I/13696-end-at-an-earlier-round-s-end-arc-r0.6",
    },
    Known {
        case: "13748-teardrop-rim-*",
        cause: "refused, buildable: plan_trace: the chain turns at the vertex; the rim is one smooth run that meets itself at the 53° tip, whose truth is a round mitred there",
        row: "I/13748-teardrop-rim",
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
const PART_1_SPLIT: u32 = 13748;

fn number(s: &Standin) -> u32 {
    s.issue.trim_start_matches('#').parse().unwrap()
}

#[test]
fn invalid_results_reports_part_1_up_to_13700() {
    let rows: Vec<&Standin> = PART_1.iter().filter(|s| number(s) < PART_1_SPLIT).collect();
    run_part(&rows, "reported: invalid results, part 1, #10293 to #13700");
}

#[test]
fn invalid_results_reports_part_1_from_13748() {
    let rows: Vec<&Standin> = PART_1
        .iter()
        .filter(|s| number(s) >= PART_1_SPLIT)
        .collect();
    run_part(&rows, "reported: invalid results, part 1, #13748 to #17390");
}

#[test]
fn invalid_results_hand_asked_rows_part_1() {
    let mut tally = Tally::new(KNOWN);
    for h in HAND_1 {
        judge_hand(h, &mut tally);
    }
    let report = tally.report("reported: invalid results, part 1, hand-asked rows");
    println!("{report}");
    assert!(tally.clean(), "{report}");
}

#[test]
fn the_invalid_result_closed_forms_agree_with_a_second_derivation() {
    let close = |a: f64, b: f64, what: &str| {
        assert!(
            (a - b).abs() <= 1e-11 * b.abs().max(1.0),
            "{what}: {a} != {b}"
        );
    };
    // the leaning rim at a right angle is the spandrel, its moment r³ (5/6 − π/4)
    for r in [0.5, 2.0] {
        let (s, m) = leaning_rim(r, 0.0);
        close(s, spandrel(r), "upright section");
        close(m, r * r * r * (5.0 / 6.0 - PI / 4.0), "upright moment");
        close(
            2.0 * PI * (10.0 * s - m),
            ring_round(10.0, r, true, 2.0 * PI),
            "upright ring",
        );
    }
    // at a right angle the chamfer is truth::ring_chamfer
    {
        let d: f64 = 1.0;
        let area = d * d / 2.0;
        close(
            2.0 * PI * (10.0 - d / 3.0) * area,
            ring_chamfer(10.0, d, true, 2.0 * PI),
            "upright chamfer",
        );
    }
    // the leaning rim's section and moment by Green's theorem along its boundary: the top
    // (w = 0 adds nothing), the ball's arc from T₁ (at −π/2 about C) back through E's side to
    // T₂ (at α − 3π/2), and the wall's line back to E
    for r in [0.5, 2.0] {
        let beta = frustum_lean();
        let alpha = FRAC_PI_2 + beta;
        let half = alpha / 2.0;
        let d = r / fmath::sin(half);
        let c = [d * fmath::cos(half), d * fmath::sin(half)];
        let t = r / fmath::tan(half);
        let t2 = [t * fmath::cos(alpha), t * fmath::sin(alpha)];
        let (a0, a1) = (-FRAC_PI_2, alpha - 1.5 * PI);
        let u = |th: f64| c[0] + r * fmath::cos(th);
        let dw = |th: f64| r * fmath::cos(th);
        let area = integral(|th| u(th) * dw(th), a0, a1) - t2[1] * t2[0] / 2.0;
        let moment =
            integral(|th| u(th) * u(th) / 2.0 * dw(th), a0, a1) - t2[1] * t2[0] * t2[0] / 6.0;
        let (s, m) = leaning_rim(r, beta);
        close(area.abs(), s, "leaning section");
        close(moment.abs(), m, "leaning moment");
    }
    // the teardrop's area by Green's theorem on its two halves
    let mut area = 0.0;
    for c in teardrop_halves() {
        let b = |s: f64, k: usize| {
            let m = 1.0 - s;
            m * m * m * c[0][k]
                + 3.0 * m * m * s * c[1][k]
                + 3.0 * m * s * s * c[2][k]
                + s * s * s * c[3][k]
        };
        let db = |s: f64, k: usize| {
            let m = 1.0 - s;
            3.0 * m * m * (c[1][k] - c[0][k])
                + 6.0 * m * s * (c[2][k] - c[1][k])
                + 3.0 * s * s * (c[3][k] - c[2][k])
        };
        area += integral(
            |s| (b(s, 0) * db(s, 1) - b(s, 1) * db(s, 0)) / 2.0,
            0.0,
            1.0,
        );
    }
    close(10.0 * area, teardrop_v0(), "teardrop");
    // the whole cubic's least radius of curvature, |B′|³ / |B′ × B″|, is 1.875 at its middle,
    // more than every radius asked of the rim
    let radius = |s: f64| {
        let m = 1.0 - s;
        let d = [
            3.0 * m * m * 20.0 - 3.0 * s * s * 20.0,
            -3.0 * m * m * 10.0 + 6.0 * m * s * 20.0 - 3.0 * s * s * 10.0,
        ];
        // B″ = 6 (1 − s)(P₂ − 2P₁) + 6 s (P₁ − 2P₂)
        let dd = [
            6.0 * m * (20.0 - 40.0) + 6.0 * s * (20.0 - 40.0),
            6.0 * m * (10.0 + 20.0) + 6.0 * s * (-10.0 - 20.0),
        ];
        let speed = fmath::hypot(d[0], d[1]);
        speed * speed * speed / (d[0] * dd[1] - d[1] * dd[0]).abs()
    };
    close(radius(0.5), 1.875, "least radius");
    for k in 0..=1000 {
        assert!(
            radius(f64::from(k) / 1000.0) >= 1.875 - 1e-12,
            "radius at {k}"
        );
    }
    // the pick is on the first half's middle
    let h = teardrop_halves()[0];
    close(
        TEARDROP_RIM[0][0],
        (h[0][0] + 3.0 * h[1][0] + 3.0 * h[2][0] + h[3][0]) / 8.0,
        "pick x",
    );
    close(
        TEARDROP_RIM[0][1],
        (h[0][1] + 3.0 * h[1][1] + 3.0 * h[2][1] + h[3][1]) / 8.0,
        "pick y",
    );
    // the sphere: one hole's share by the shell integral 2π ∫ ρ · 2√(R² − ρ²) dρ over ρ ≤ a
    let (rr, a) = SPHERE;
    let one = integral(|p| 2.0 * PI * p * 2.0 * (rr * rr - p * p).sqrt(), 0.0, a);
    close(
        one,
        4.0 * PI / 3.0 * (rr * rr * rr - fmath::powf(rr * rr - a * a, 1.5)),
        "one hole",
    );
    // the bicylinder by its square sections 4 (a² − z²)
    close(
        integral(|z| 4.0 * (a * a - z * z), -a, a),
        16.0 * a * a * a / 3.0,
        "bicylinder",
    );
    // the tricylinder by its sections: at height z the first two give the square of half
    // side s = √(a² − z²), which the third's disc of radius a cuts once s > a/√2
    let section = |z: f64| {
        let s = (a * a - z * z).sqrt();
        if s <= a / SQRT_2 {
            4.0 * s * s
        } else {
            PI * a * a - 4.0 * (a * a * fmath::acos(s / a) - s * (a * a - s * s).sqrt())
        }
    };
    let k = a / SQRT_2;
    close(
        2.0 * (integral(section, 0.0, k) + integral(section, k, a)),
        8.0 * (2.0 - SQRT_2) * a * a * a,
        "tricylinder",
    );
    // the picks lie on their edges
    for q in SIX_RIMS {
        let on = |p: f64, q: f64| (p * p + q * q - a * a).abs() < 1e-12;
        let n = q.iter().filter(|x| (x.abs() - S96).abs() < 1e-15).count();
        assert_eq!(n, 1, "{q:?}");
        assert!(
            on(q[0], q[1]) || on(q[1], q[2]) || on(q[0], q[2]),
            "{q:?} off its hole"
        );
        close(
            q[0] * q[0] + q[1] * q[1] + q[2] * q[2],
            rr * rr,
            "on the sphere",
        );
    }
    let x = CROSSING[0];
    close(
        x[1] * x[1] + x[2] * x[2],
        a * a,
        "crossing on the hole along x",
    );
    close(
        x[0] * x[0] + x[2] * x[2],
        a * a,
        "crossing on the hole along y",
    );
    close(
        fmath::hypot(FRUSTUM_RIM[0][0], FRUSTUM_RIM[0][1]),
        FRUSTUM.1,
        "rim pick",
    );
    close(CHORD_AS_ROUND * SQRT_2, 5.0, "chord");
    // the D prism's overshoot: at δ past the arc's end the section's inner point (R − r)
    // lies on the chord's plane x = −5
    for r in [1.0, 3.0] {
        let delta = FRAC_PI_3 - fmath::acos(5.0 / (D_R - r));
        let end = 2.0 * FRAC_PI_3 + delta;
        close((D_R - r) * fmath::cos(end), -5.0, "overshoot");
        assert!(delta > 0.0);
    }
    // every body this file builds is set up (a failure here would leave its rows not judged)
    for (name, body) in [
        ("L", l10293 as fn() -> Result<Brep, String>),
        ("T", t10293),
        ("frustum", frustum_analytic),
        ("NURBS frustum", frustum_nurbs),
        ("cube", cube13696),
        ("sphere", sphere_less_three_holes),
        ("teardrop", teardrop),
        ("notch", notch16657),
        ("D prism", d_prism_analytic),
        ("NURBS D prism", d_prism_nurbs),
        ("wall", wall17390),
    ] {
        if let Err(e) = body() {
            panic!("{name}: {e}");
        }
    }
    // the ball resting on the notch's rim: tangent to y = 0, through (0, −10)
    let c = (20.0 * NOTCH_PAST - 100.0).sqrt();
    close(
        fmath::hypot(c, NOTCH_PAST - NOTCH_FACE),
        NOTCH_PAST,
        "rim ball",
    );
    let arc = |x: f64| NOTCH_PAST - (NOTCH_PAST * NOTCH_PAST - (x - c) * (x - c)).sqrt();
    close(
        notch16657_v0() + 5.0 * integral(arc, 0.0, c),
        notch16657_on_the_rim(),
        "rim fill",
    );
    // #13696's run-on piece: at the vertex the whole spandrel is outside the ball, and it
    // closes at s = √(6r − r²), where the top comes down to the ball's centre line
    for r in [0.5, 1.0] {
        let h = |s: f64| r - 3.0 + (9.0 - s * s).sqrt();
        close(h(0.0), r, "run-on starts with the whole square");
        close(
            h((6.0 * r - r * r).sqrt()),
            0.0,
            "run-on ends on the centre line",
        );
        let full = cube13696_v0() - straight_round(r, 17.0);
        let past = full - end13696_truth(r);
        assert!(past > 0.0 && past < spandrel(r) * (6.0 * r - r * r).sqrt());
    }
    // the notch plan's area
    let n = NOTCH_PLAN.len();
    let twice_area: f64 = (0..n)
        .map(|i| {
            let (p, q) = (NOTCH_PLAN[i], NOTCH_PLAN[(i + 1) % n]);
            p[0] * q[1] - q[0] * p[1]
        })
        .sum();
    close(5.0 * twice_area / 2.0, notch16657_v0(), "notch plan");
    // every bounded row's bounds are ordered
    for s in PART_1 {
        if let Expect::Bounds { lo, hi } = s.case.expect {
            assert!(lo() <= hi(), "{}: bounds out of order", s.case.id);
        }
    }
}

#[test]
fn every_part_1_row_names_its_issue_and_every_known_entry_covers_a_case() {
    let mut seen = std::collections::BTreeSet::new();
    assert_eq!(cases().len(), PART_1.len());
    assert_eq!(hand_ids().len(), HAND_1.len());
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
        assert_eq!(s.group, "F14", "{}", s.case.id);
        assert!(!s.what.is_empty(), "{}", s.case.id);
    }
    for h in HAND_1 {
        assert!(seen.insert(h.id), "{} is in the tables twice", h.id);
        let n = h.issue.trim_start_matches('#');
        assert!(h.id.starts_with(&format!("{n}-")), "{}", h.id);
        assert!(!h.what.is_empty(), "{}", h.id);
    }
    let unused: Vec<&str> = KNOWN
        .iter()
        .filter(|k| !seen.iter().any(|id| k.covers(id)))
        .map(|k| k.case)
        .collect();
    assert!(
        unused.is_empty(),
        "known entries that cover no case: {unused:?}"
    );
}
