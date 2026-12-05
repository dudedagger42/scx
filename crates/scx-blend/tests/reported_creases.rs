// Written for solidcorex. Apache-2.0.
//! Family I, group F6 (plan 3.9): creases and near-tangent edges. Each row is a stand-in, the
//! smallest synthetic body that shows the geometry a public SolidCraft or solidcore issue's
//! text describes: a blend on an arc that ends where other faces meet, on a drafted face's
//! edge, on a shallow crease beside a narrow strip, on an edge where the two faces fade into
//! tangency, on a junction whose faces a tangent plane splits into slivers, on a knife-edge
//! loop where a sphere and a cylinder meet a few degrees apart, on a rim that crosses a sharp
//! crease, and on the tangent loop a slot cuts in a cylinder.
//!
//! Recipes: synthetic stand-ins from the public text of the issues each row names (read with
//! `gh issue view`); no reporter file, name, part or attachment coordinate is in any of them.
//! Truths are closed forms derived here, from `suite::truth`, one-dimensional integrals of
//! exact sections (`truth::integral`), or closed-form bounds; never a kernel's output. Where
//! a row's truth is a bound, the bound on what a blend of size `s` takes is the body's inner
//! offset by `s` (no point farther than `s` from the boundary lies outside every ball of
//! radius `s` in the body, so no round of `s` takes it), or the square prisms `s × s` along
//! the picked edges grown by the edges' curvature. This file is piece SX-18 (#4047 #4989
//! #12047 #14549 #17354 #20980 #22694 core#3293).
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
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{self, Region, Segment};
use scx_testkit::relations::Known;

use crate::suite::alter::Alter;
use crate::suite::bodies::{block_at, combine, cylinder_at, prism_in};
use crate::suite::judge::{CaseN, Expect, Tally, table_n};
use crate::suite::run::{Kind, doc, mm, vol, with_cx};
use crate::suite::truth::{integral, ring_chamfer, ring_round, wedge_spandrel};

/// One stand-in: the issue it stands in for, its group and what its body shows, and the case.
pub(crate) struct Standin {
    /// `#N` (a SolidCraft issue) or `core#N` (a solidcore issue).
    pub issue: &'static str,
    /// The issue group of plan 3.9.
    pub group: &'static str,
    /// What the body and the ask show, from the issue's text.
    pub what: &'static str,
    /// The case.
    pub case: CaseN,
}

// ---- plane geometry -----------------------------------------------------------------------

/// `½ ∮ (x dy − y dx)` along the segment from `a` to `b`: a line's share of the area of a
/// loop by Green's theorem.
fn green_line(a: [f64; 2], b: [f64; 2]) -> f64 {
    0.5 * (a[0] * b[1] - b[0] * a[1])
}

/// `½ ∮ (x dy − y dx)` along the arc of the circle about `c` of radius `r` from the angle
/// `t0` to `t1`, either way: with `x = cₓ + r cos t`, `y = c_y + r sin t` the integrand is
/// `r² + cₓ r cos t + c_y r sin t`.
fn green_arc(c: [f64; 2], r: f64, t0: f64, t1: f64) -> f64 {
    0.5 * (r * r * (t1 - t0) + c[0] * r * (fmath::sin(t1) - fmath::sin(t0))
        - c[1] * r * (fmath::cos(t1) - fmath::cos(t0)))
}

/// The polygon's area by the shoelace, its corners counter-clockwise.
fn shoelace(pts: &[[f64; 2]]) -> f64 {
    let n = pts.len();
    (0..n).map(|i| green_line(pts[i], pts[(i + 1) % n])).sum()
}

/// `∫ √(R² − x²) dx`: `½ (x √(R² − x²) + R² asin(x/R))`.
fn disc_strip(big_r: f64, x: f64) -> f64 {
    0.5 * (x * (big_r * big_r - x * x).sqrt() + big_r * big_r * fmath::asin(x / big_r))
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

fn frame(origin: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Result<Frame, String> {
    Frame::new(
        Point3::new(origin[0], origin[1], origin[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .ok_or_else(|| "frame".into())
}

fn made_err(e: impl core::fmt::Debug) -> String {
    format!("{e:?}")
}

fn sq(x: f64) -> f64 {
    x * x
}

fn cube(x: f64) -> f64 {
    x * x * x
}

fn pt(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

// #4047: a cylinder whose top rim arc ends at a notch's two off-axis walls.

/// The cylinder's radius and height; the notch is `x <= −2, y <= −3` above `z = 5`.
const N_R: f64 = 8.0;
const N_H: f64 = 10.0;
const N_X: f64 = 2.0;
const N_Y: f64 = 3.0;
const N_FLOOR: f64 = 5.0;

/// The disc's area inside the notch's corner `x <= −2, y <= −3`: over `x` from where the
/// circle meets `y = −3` to `x = −2`, the strip from the circle up to `y = −3`,
/// `∫ (√(R² − x²) − 3) dx`.
fn notch_area() -> f64 {
    let x1 = -(N_R * N_R - N_Y * N_Y).sqrt();
    disc_strip(N_R, -N_X) - disc_strip(N_R, x1) - N_Y * (-N_X - x1)
}

fn notched_v0() -> f64 {
    PI * N_R * N_R * N_H - (N_H - N_FLOOR) * notch_area()
}

/// The cylinder r 8, h 10, less the notch block `[−10, −2] × [−12, −3] × [5, 11]`.
fn notched4047() -> Result<Brep, String> {
    let c = cylinder_at([0.0; 3], N_R, N_H)?;
    let n = block_at([-10.0, -12.0, N_FLOOR], [8.0, 9.0, 6.0])?;
    let b = combine(&c, &n, BooleanOp::Subtract)?;
    checked(b, notched_v0(), "#4047's notched cylinder")
}

/// The turn the notch leaves the circle of radius `ρ` about the axis: in the third quadrant
/// at `π + φ`, a point is in the notch while `cos φ >= 2/ρ` and `sin φ >= 3/ρ`, so the notch
/// takes `acos(2/ρ) − asin(3/ρ)` of the turn.
fn notch_turn(rho: f64) -> f64 {
    fmath::acos(N_X / rho) - fmath::asin(N_Y / rho)
}

/// What a blend on the rim takes: the rim's section, `depth(ρ)` deep at the radius `ρ` from
/// the axis, swept round the turn the notch leaves, `∫ depth(ρ) ρ (2π − turn(ρ)) dρ`. The
/// rim's arc ends on the notch's walls, which stand on the top face square to it but off the
/// axis: the blend runs on to each wall and is cut by it, so it takes the ring's section
/// wherever the body is.
fn rim4047_chamfer(d: f64) -> f64 {
    integral(
        |rho| (rho - (N_R - d)) * rho * (2.0 * PI - notch_turn(rho)),
        N_R - d,
        N_R,
    )
}

/// As [`rim4047_chamfer`] for a round `r`: the spandrel is `r − √(r² − u²)` deep at
/// `u = ρ − (R − r)`; with `u = r sin t` the integrand is smooth up to the rim.
fn rim4047_round(r: f64) -> f64 {
    integral(
        |t| {
            let rho = N_R - r + r * fmath::sin(t);
            let depth = r - r * fmath::cos(t);
            depth * rho * (2.0 * PI - notch_turn(rho)) * r * fmath::cos(t)
        },
        0.0,
        FRAC_PI_2,
    )
}

fn notched4047_chamfer1() -> f64 {
    notched_v0() - rim4047_chamfer(1.0)
}

fn notched4047_round1() -> f64 {
    notched_v0() - rim4047_round(1.0)
}

// #4989: a face drafted 10°, and a shallow crease beside a narrow strip.

/// The draft, from upright.
const DRAFT: f64 = 10.0 * PI / 180.0;

/// The plan, in `(y, z)`, of the block 30 long in `x`: 20 deep, 15 high, its front face
/// drafted 10° back from upright.
fn drafted_plan() -> [[f64; 2]; 4] {
    [
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 15.0],
        [15.0 * fmath::tan(DRAFT), 15.0],
    ]
}

/// The frame whose `x, y` plane is the world's `(y, z)` and whose `z` is the world's `x`.
fn yz_frame() -> Result<Frame, String> {
    frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0])
}

fn drafted_v0() -> f64 {
    30.0 * shoelace(&drafted_plan())
}

fn drafted4989() -> Result<Brep, String> {
    let b = prism_in(&yz_frame()?, &drafted_plan(), 30.0)?;
    checked(b, drafted_v0(), "#4989's drafted block")
}

/// The top face meets the drafted face at `90° + 10°` inside.
const DRAFTED_ANGLE: f64 = FRAC_PI_2 + DRAFT;

/// An equal chamfer `d` on an edge of interior angle `α` cuts the triangle of sides `d`, `d`
/// about the angle, `½ d² sin α`, all along the edge between the square ends.
fn drafted4989_chamfer1() -> f64 {
    drafted_v0() - 30.0 * 0.5 * fmath::sin(DRAFTED_ANGLE)
}

fn drafted4989_round1() -> f64 {
    drafted_v0() - 30.0 * wedge_spandrel(1.0, DRAFTED_ANGLE)
}

/// The crease's turn and the strip's width: the top face `z = 10` turns down 10° at `y = 5`
/// into a strip 1 wide, whose far edge is sharp on the upright front face.
const CREASE: f64 = 10.0 * PI / 180.0;
const STRIP: f64 = 1.0;

fn strip_plan() -> [[f64; 2]; 5] {
    let (c, s) = (fmath::cos(CREASE), fmath::sin(CREASE));
    [
        [5.0 - STRIP * c, 0.0],
        [20.0, 0.0],
        [20.0, 10.0],
        [5.0, 10.0],
        [5.0 - STRIP * c, 10.0 - STRIP * s],
    ]
}

fn strip_v0() -> f64 {
    30.0 * shoelace(&strip_plan())
}

fn strip4989() -> Result<Brep, String> {
    let b = prism_in(&yz_frame()?, &strip_plan(), 30.0)?;
    checked(b, strip_v0(), "#4989's strip block")
}

/// A round `r` on the crease (interior angle `π − 10°`): its contacts lie `r tan 5°` from the
/// crease, inside the strip while `r <= 1 / tan 5°`; then the section is
/// `truth::wedge_spandrel(r, π − 10°) = r² (tan 5° − 5°)` all along the 30.
fn strip4989_round5() -> f64 {
    strip_v0() - 30.0 * wedge_spandrel(5.0, PI - CREASE)
}

/// The largest round the strip holds: its contact on the strip reaches the strip's sharp far
/// edge at `r tan 5° = 1`.
fn strip_fits() -> f64 {
    STRIP / fmath::tan(CREASE / 2.0)
}

/// scx finds a fit by building and stops within about `1e-3` below it (plan 2.4, I4).
fn strip_fits_less() -> f64 {
    strip_fits() * (1.0 - 2e-3)
}

// #12047, #22694: a cone that touches a cylinder along a line, the rim between them fading
// to tangency where it crosses that line.

/// The cylinder's radius and the cone's `tan α`, apex height, slant reach along its axis to
/// its base, and the body's top.
const FADE_R: f64 = 15.0;
const FADE_T: f64 = 0.5;
const FADE_APEX: f64 = 60.0;
const FADE_H: f64 = 50.0;
const FADE_TOP: f64 = 50.0;

/// The height of the plane `Π` of the rim at `x`. The cylinder `(x − R)² + y² = R²` and the
/// cone of half-angle `α` whose apex `A = (0, 0, h)` lies on the cylinder's line `x = y = 0`,
/// its axis `(sin α, 0, −cos α)` in the plane `y = 0`, share that line and their tangent
/// plane `x = 0` along it, so they touch along it. Put in the cone `(x sin α − z' cos α)² =
/// (x² + y² + z'²) cos² α` (`z' = z − h`) the cylinder's `x² + y² = 2 R x`:
/// `x (x sin² α − 2 z' sin α cos α − 2 R cos² α) = 0`. Besides the line `x = 0` they meet
/// on the plane `z' = x tan α / 2 − R / tan α`, in the ellipse the cylinder cuts from it.
fn fade_plane_z(x: f64) -> f64 {
    FADE_APEX - FADE_R / FADE_T + FADE_T / 2.0 * x
}

/// The unit normal of `Π`, upward.
fn fade_normal() -> [f64; 3] {
    let n = (1.0 + FADE_T * FADE_T / 4.0).sqrt();
    [-FADE_T / 2.0 / n, 0.0, 1.0 / n]
}

/// The body: below `Π` the cone from its apex to its base square to its axis `H` from the
/// apex; above `Π` the cylinder, to `z = 50`. They meet on `Π` in the ellipse.
///
/// The cone's piece is the cone from the apex to `Π` taken from the cone to its base, each a
/// cone on a plane base, `⅓ · base · height`: `⅓ π (H t)² H` less `⅓ A_E d_E`, where the
/// ellipse's area is the cylinder's section `π R²` over `cos γ = 1/√(1 + t²/4)` and the
/// apex lies `(R/t)/√(1 + t²/4)` from `Π`: so `⅓ π (H³ t² − R³/t)`. The cylinder's piece is
/// its section times its height at its axis, `π R² (50 − z_Π(R))`.
fn fade_v0() -> f64 {
    let (r, t, h) = (FADE_R, FADE_T, FADE_H);
    PI / 3.0 * (h * h * h * t * t - r * r * r / t) + PI * r * r * (FADE_TOP - fade_plane_z(r))
}

/// The half-space chunk on `Π`'s side `up` (or its other), 300 across and 200 deep.
fn fade_side(up: bool) -> Result<Brep, String> {
    let n = fade_normal();
    let x0 = 0.0;
    let o = [x0, 0.0, fade_plane_z(x0)];
    let at = if up {
        o
    } else {
        [o[0] - 200.0 * n[0], o[1], o[2] - 200.0 * n[2]]
    };
    let f = frame(at, n, [1.0, 0.0, FADE_T / 2.0])?;
    prism_in(
        &f,
        &[
            [-150.0, -150.0],
            [150.0, -150.0],
            [150.0, 150.0],
            [-150.0, 150.0],
        ],
        200.0,
    )
}

/// The body of [`fade_v0`]. At the commit in the module doc scx's Boolean does not make it
/// (`Unsupported(SsiPair)`, unresolved where the cone and the cylinder touch), so its rows
/// are counted as not judged; they stay, so the set-up's fix brings them in.
fn fade() -> Result<Brep, String> {
    let (t, h) = (FADE_T, FADE_H);
    let ca = 1.0 / (1.0 + t * t).sqrt();
    let sa = t * ca;
    let axis = [sa, 0.0, -ca];
    let base = [h * axis[0], 0.0, FADE_APEX + h * axis[2]];
    let f = frame(base, [-axis[0], 0.0, -axis[2]], [ca, 0.0, sa])?;
    let doc = doc();
    let cone = made::cone(&f, [mm(h * t), mm(0.0)], mm(h), &doc)
        .map_err(made_err)?
        .body;
    let cone = combine(&cone, &fade_side(true)?, BooleanOp::Subtract)?;
    let cyl = cylinder_at([FADE_R, 0.0, 20.0], FADE_R, FADE_TOP - 20.0)?;
    let cyl = combine(&cyl, &fade_side(false)?, BooleanOp::Subtract)?;
    let b = combine(&cone, &cyl, BooleanOp::Union)?;
    checked(b, fade_v0(), "the cone touching the cylinder")
}

/// The ellipse's half axes: `R` across, `R √(1 + t²/4)` along the slope.
fn fade_axes() -> (f64, f64) {
    (FADE_R, FADE_R * (1.0 + FADE_T * FADE_T / 4.0).sqrt())
}

/// The ellipse's perimeter, `∫ √(a² sin² u + b² cos² u) du` over a turn.
fn fade_rim() -> f64 {
    let (a, b) = fade_axes();
    integral(
        |u| {
            let (s, c) = (fmath::sin(u), fmath::cos(u));
            (a * a * s * s + b * b * c * c).sqrt()
        },
        0.0,
        2.0 * PI,
    )
}

/// What a blend `s` on the concave rim adds at most: its section lies in the square `s × s`
/// at the edge (it is `s² (tan(φ/2) − φ/2)` for a round where the faces turn by `φ`, which
/// fades to nothing where they touch), swept along the rim, grown by `1 + s κ` with `κ` at
/// most the ellipse's greatest curvature `b/a²`.
fn fade_hi(s: f64) -> f64 {
    let (a, b) = fade_axes();
    fade_v0() + s * s * fade_rim() * (1.0 + s * b / (a * a))
}

fn fade_hi_2() -> f64 {
    fade_hi(2.0)
}

fn fade_hi_1() -> f64 {
    fade_hi(1.0)
}

// #14549: a bar joined to a cylinder of radius 35, the plane x = 35 tangent to it.

const CUP_R: f64 = 35.0;
const CUP_H: f64 = 20.0;
/// The bar's half width in `y`; it runs from `x = 30` to 60.
const BAR_W: f64 = 5.0;
/// The handle's height and its floor.
const BAR_H: f64 = 4.8;
const BAR_Z: f64 = 7.6;

/// The bar's plan outside the cup's circle: `10 · 60 − ∫ √(R² − y²) dy` over `|y| <= 5`.
fn bar_plan_outside() -> f64 {
    2.0 * BAR_W * 60.0 - 2.0 * disc_strip(CUP_R, BAR_W)
}

fn fin_v0() -> f64 {
    PI * CUP_R * CUP_R * CUP_H + CUP_H * bar_plan_outside()
}

/// The fin: the bar the cup's whole height.
fn fin14549() -> Result<Brep, String> {
    let c = cylinder_at([0.0; 3], CUP_R, CUP_H)?;
    let b = block_at([30.0, -BAR_W, 0.0], [30.0, 2.0 * BAR_W, CUP_H])?;
    let b = combine(&c, &b, BooleanOp::Union)?;
    checked(b, fin_v0(), "#14549's fin")
}

fn handle_v0() -> f64 {
    PI * CUP_R * CUP_R * CUP_H + BAR_H * bar_plan_outside()
}

/// The handle: the bar 4.8 high across the cup's side.
fn handle14549() -> Result<Brep, String> {
    let c = cylinder_at([0.0; 3], CUP_R, CUP_H)?;
    let b = block_at([30.0, -BAR_W, BAR_Z], [30.0, 2.0 * BAR_W, BAR_H])?;
    let b = combine(&c, &b, BooleanOp::Union)?;
    checked(b, handle_v0(), "#14549's handle")
}

/// The fillet `r` in the concave corner where the side `y = 5` meets the cup, in plan: its
/// circle lies `r` off the side and `R + r` from the axis, centre `c = (√((R + r)² −
/// (5 + r)²), 5 + r)`; it touches the side at `T₁ = (cₓ, 5)` and the cup at
/// `T₂ = c R/(R + r)`. The section is the loop from the corner `E = (√(R² − 25), 5)` along
/// the side to `T₁`, back along the fillet's circle to `T₂` and down the cup's circle to `E`,
/// by Green's theorem.
fn fin_fillet_section(r: f64) -> f64 {
    let c = [(sq(CUP_R + r) - sq(BAR_W + r)).sqrt(), BAR_W + r];
    let e = [(CUP_R * CUP_R - BAR_W * BAR_W).sqrt(), BAR_W];
    let t1 = [c[0], BAR_W];
    let k = CUP_R / (CUP_R + r);
    let t2 = [c[0] * k, c[1] * k];
    let a2 = fmath::atan2(t2[1] - c[1], t2[0] - c[0]);
    (green_line(e, t1)
        + green_arc(c, r, -FRAC_PI_2, a2)
        + green_arc(
            [0.0, 0.0],
            CUP_R,
            fmath::atan2(t2[1], t2[0]),
            fmath::atan2(e[1], e[0]),
        ))
    .abs()
}

/// #14549, the fin: the two upright fillets, each its section all along the 20, ending
/// square on the top and the bottom.
fn fin14549_r28() -> f64 {
    fin_v0() + 2.0 * CUP_H * fin_fillet_section(2.8)
}

/// The handle's junction: two upright edges 4.8 long and two arcs of the cup's circle across
/// the bar, `2 asin(5/35)` each.
fn handle_junction() -> f64 {
    2.0 * BAR_H + 2.0 * CUP_R * 2.0 * fmath::asin(BAR_W / CUP_R)
}

/// The fillet `r` round the handle's junction adds at most `r²` of section along it (the
/// upright edges' corner is 81.8° open, the arcs' 90°: a section `r² (cot(α/2) − (π − α)/2)`
/// is under `r²` for both, though at 81.8° it runs `r cot 40.9°` along each face, past the
/// square `r × r`), the arcs grown by `(R + r)/R`, and a cube `(2r)³` at each of its four
/// corners.
fn handle14549_hi() -> f64 {
    let r: f64 = 2.8;
    handle_v0() + r * r * handle_junction() * (1.0 + r / CUP_R) + 4.0 * cube(2.0 * r)
}

fn handle14549_lo() -> f64 {
    handle_v0()
}

/// The plane `x = 35`, tangent to the cup, splitting the bar's faces into the pieces the
/// report's two extrusions left: slivers 0.36 long on the bar's sides beside the cup.
const TANGENT_SPLITS: &[Alter] = &[
    Alter::Plane {
        face_at: [45.0, 0.0, CUP_H],
        origin: [CUP_R, 0.0, 0.0],
        normal: [1.0, 0.0, 0.0],
    },
    Alter::Plane {
        face_at: [45.0, 0.0, 0.0],
        origin: [CUP_R, 0.0, 0.0],
        normal: [1.0, 0.0, 0.0],
    },
    Alter::Plane {
        face_at: [45.0, BAR_W, 10.0],
        origin: [CUP_R, 0.0, 0.0],
        normal: [1.0, 0.0, 0.0],
    },
    Alter::Plane {
        face_at: [45.0, -BAR_W, 10.0],
        origin: [CUP_R, 0.0, 0.0],
        normal: [1.0, 0.0, 0.0],
    },
];

// #17354: a sphere of radius 25 less a cylinder of radius 15 along y, its axis at z = 10.1.

const KNIFE_RS: f64 = 25.0;
const KNIFE_RC: f64 = 15.0;
const KNIFE_ZC: f64 = 10.1;

/// The volume the ball of radius `rs` about the origin shares with the cylinder of radius
/// `rc` along `y` whose axis is at `x = 0, z = zc` (`zc > 0`; the cylinder reaches past the
/// ball's top, `zc + rc > rs`). At the height `z` the cylinder is `|x| <= w`,
/// `w = √(rc² − (z − zc)²)`, and the ball the disc of radius `ρ = √(rs² − z²)`: their common
/// section is `∫ 2 √(ρ² − x²) dx` over `|x| <= min(w, ρ)`, `2 (m √(ρ² − m²) + ρ² asin(m/ρ))`.
/// `w` and `ρ` cross once, at `z_k = (rs² − rc² + zc²)/(2 zc)`, where `ρ² − w² =
/// 2 zc (z_k − z)`; above it the section is the whole disc `π ρ²`. Below it the integral runs
/// from `zc − rc`, where `w` starts as a square root, to `z_k`, where `√(ρ² − w²)` ends as
/// one; `z = zc − rc + s²` and `z = z_k − s²` make each half smooth.
fn ball_and_cylinder(rs: f64, rc: f64, zc: f64) -> f64 {
    let zlo = zc - rc;
    let zk = (rs * rs - rc * rc + zc * zc) / (2.0 * zc);
    assert!(
        zlo < zk && zk < rs,
        "the cylinder does not cross the ball's top"
    );
    let section = |z: f64, w: f64, q: f64| {
        let rho2 = rs * rs - z * z;
        2.0 * (w * q + rho2 * fmath::atan2(w, q))
    };
    let zm = 0.5 * (zlo + zk);
    let low = integral(
        |s| {
            let z = zlo + s * s;
            let w = s * (2.0 * rc - s * s).sqrt();
            let q = (2.0 * zc * (zk - z)).sqrt();
            section(z, w, q) * 2.0 * s
        },
        0.0,
        (zm - zlo).sqrt(),
    );
    let high = integral(
        |s| {
            let z = zk - s * s;
            let w = (rc * rc - (z - zc) * (z - zc)).sqrt();
            let q = s * (2.0 * zc).sqrt();
            section(z, w, q) * 2.0 * s
        },
        0.0,
        (zk - zm).sqrt(),
    );
    let top = PI * (rs * rs * (rs - zk) - (rs * rs * rs - zk * zk * zk) / 3.0);
    low + high + top
}

fn knife_v0() -> f64 {
    4.0 / 3.0 * PI * cube(KNIFE_RS) - ball_and_cylinder(KNIFE_RS, KNIFE_RC, KNIFE_ZC)
}

fn knife17354() -> Result<Brep, String> {
    let doc = doc();
    let s = made::sphere(&Frame::WORLD, mm(KNIFE_RS), &doc)
        .map_err(made_err)?
        .body;
    let f = frame([0.0, -30.0, KNIFE_ZC], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0])?;
    let c = made::cylinder(&f, mm(KNIFE_RC), mm(60.0), &doc)
        .map_err(made_err)?
        .body;
    let b = combine(&s, &c, BooleanOp::Subtract)?;
    checked(b, knife_v0(), "#17354's sphere less the cylinder")
}

/// What a round `r` on the loop leaves at least: the body's inner offset by `r`, the ball of
/// radius `25 − r` less the cylinder of radius `15 + r` on the same axis.
fn knife_lo(r: f64) -> f64 {
    4.0 / 3.0 * PI * cube(KNIFE_RS - r) - ball_and_cylinder(KNIFE_RS - r, KNIFE_RC + r, KNIFE_ZC)
}

fn knife17354_lo6() -> f64 {
    knife_lo(6.0)
}

fn knife17354_lo2() -> f64 {
    knife_lo(2.0)
}

// #20980: a sphere dimple across a sharp crease, and a capped tube along one.

/// The crease's slope: the floor `z = 0` (for `x >= 0`) and the slope `z = −x tan 30°` meet
/// at 150° inside along the `y` axis; the dimple is the ball of radius 8 about the origin.
const SLOPE: f64 = 30.0 * PI / 180.0;
const DIMPLE: f64 = 8.0;

/// The plate's plan in `(x, z)`, counter-clockwise.
fn dimple_plan() -> [[f64; 2]; 5] {
    let t = fmath::tan(SLOPE);
    [
        [0.0, 0.0],
        [40.0, 0.0],
        [40.0, 20.0],
        [-20.0, 20.0],
        [-20.0, 20.0 * t],
    ]
}

/// The plate 60 long in `y` less the ball: the ball's centre lies on the crease, so every
/// section of the ball square to it is a disc about the crease, of which the 150° wedge holds
/// `150/360`.
fn dimple_v0() -> f64 {
    60.0 * shoelace(&dimple_plan()) - (5.0 / 12.0) * 4.0 / 3.0 * PI * cube(DIMPLE)
}

fn dimple20980() -> Result<Brep, String> {
    let f = frame([0.0, 30.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0])?;
    let p = prism_in(&f, &dimple_plan(), 60.0)?;
    let doc = doc();
    let s = made::sphere(&Frame::WORLD, mm(DIMPLE), &doc)
        .map_err(made_err)?
        .body;
    let b = combine(&p, &s, BooleanOp::Subtract)?;
    checked(b, dimple_v0(), "#20980's dimpled plate")
}

/// What a round `r` round the dimple's rim takes at most. The rim is two half great circles
/// of the ball (its centre is on both planes), so the ball meets each plane square; the
/// round's section then lies in the square `r × r` at the rim, at most `8 + r` from the
/// ball's axis square to the plane: `r² · 2π 8 · (8 + r)/8`, and a cube `(2r)³` at each of
/// the two points where the rim crosses the crease.
fn dimple_lo(r: f64) -> f64 {
    dimple_v0() - r * r * 2.0 * PI * DIMPLE * (DIMPLE + r) / DIMPLE - 2.0 * cube(2.0 * r)
}

fn dimple20980_lo2() -> f64 {
    dimple_lo(2.0)
}

fn dimple20980_lo4() -> f64 {
    dimple_lo(4.0)
}

/// The capped tube's radius; its axis runs along the crease between the block's upright
/// front `y = 0` and its slope `z = 25 + y/2`, from `x = 20` to 80.
const TUBE: f64 = 3.0;

fn tube_block_plan() -> [[f64; 2]; 5] {
    [
        [0.0, 0.0],
        [60.0, 0.0],
        [60.0, 40.0],
        [30.0, 40.0],
        [0.0, 25.0],
    ]
}

/// The crease's angle inside the block: the front runs down `(0, −1)`, the slope up
/// `(2, 1)/√5`, so `acos(−1/√5)`.
fn tube_crease() -> f64 {
    fmath::acos(-1.0 / 5f64.sqrt())
}

/// The block 100 long and the part of the tube outside it: every section of the tube square
/// to its axis is a disc about the crease, of which the outside holds `(2π − β)/2π`; the
/// tube is `π 3² 60` and the two half balls `4/3 π 3³`.
fn tube_v0() -> f64 {
    let out = (2.0 * PI - tube_crease()) / (2.0 * PI);
    100.0 * shoelace(&tube_block_plan())
        + out * (PI * TUBE * TUBE * 60.0 + 4.0 / 3.0 * PI * cube(TUBE))
}

fn tube20980() -> Result<Brep, String> {
    let block = prism_in(&yz_frame()?, &tube_block_plan(), 100.0)?;
    // the half capsule in (radius, along the axis), turned about the axis
    let segs = vec![
        Segment::arc(
            pt(0.0, 20.0),
            pt(0.0, 20.0 - TUBE),
            pt(TUBE, 20.0),
            Sense::Forward,
        ),
        Segment::line(pt(TUBE, 20.0), pt(TUBE, 80.0)),
        Segment::arc(
            pt(0.0, 80.0),
            pt(TUBE, 80.0),
            pt(0.0, 80.0 + TUBE),
            Sense::Forward,
        ),
        Segment::line(pt(0.0, 80.0 + TUBE), pt(0.0, 20.0 - TUBE)),
    ];
    let doc = doc();
    let region = Region::new(segs, vec![], doc.resolution()).map_err(made_err)?;
    let on = frame([0.0, 0.0, 25.0], [0.0, 0.0, -1.0], [0.0, 1.0, 0.0])?;
    let tube = with_cx(|cx| scx_make::revolve(&region, &on, scx_make::Turn::Full, cx))
        .map_err(made_err)?
        .body;
    let b = combine(&block, &tube, BooleanOp::Union)?;
    checked(b, tube_v0(), "#20980's block and capped tube")
}

/// The tube's foot: on each face a line 60 long and two quarter circles of radius 3 (each
/// cap's great circle in the face), `2 · 60 + 4 · 3π/2`. A fillet `r` there adds at most the
/// square prisms along it, the arcs grown by `(3 + r)/3`, and a cube `(2r)³` at each of the
/// two points where the foot crosses the crease.
fn tube20980_hi() -> f64 {
    let r: f64 = 1.0;
    let foot = 120.0 + 6.0 * PI;
    tube_v0() + r * r * foot * (1.0 + r / TUBE) + 2.0 * cube(2.0 * r)
}

fn tube20980_lo() -> f64 {
    tube_v0()
}

// core#3293: a slot whose ends are tangent arcs, cut down into the side of a cylinder.

/// The cylinder of radius 15 along `y`, 40 long; the slot's section in `(y, z)` is the
/// stadium of the half circles of radius 5 about `(14, 17)` and `(26, 17)` and their tangent
/// lines `z = 12` and `z = 22`, cut through along `x`.
const SLOT_RC: f64 = 15.0;
const SLOT_A: f64 = 5.0;
const SLOT_ZC: f64 = 17.0;
const SLOT_LINE: f64 = 12.0;

/// The volume the cylinder of radius `rc` along `y` shares with the slot whose half circles
/// have radius `a` (straight part 12 long, centre height 17, `17 − a < rc < 17`): at the
/// height `z` the slot is `12 + 2 √(a² − (z − 17)²)` wide in `y` and the cylinder
/// `2 √(rc² − z²)` across in `x`, from the slot's floor `17 − a` up to the cylinder's top
/// `rc`. Both widths start or end as square roots, so the integral is split halfway and each
/// half taken with `z` a square from its end.
fn cylinder_and_slot(rc: f64, a: f64) -> f64 {
    let zb = SLOT_ZC - a;
    let zm = 0.5 * (zb + rc);
    let low = integral(
        |s| {
            let z = zb + s * s;
            let half = s * (2.0 * a - s * s).sqrt();
            let across = 2.0 * (rc * rc - z * z).sqrt();
            across * (SLOT_LINE + 2.0 * half) * 2.0 * s
        },
        0.0,
        (zm - zb).sqrt(),
    );
    let high = integral(
        |s| {
            let z = rc - s * s;
            let half = (a * a - (z - SLOT_ZC) * (z - SLOT_ZC)).sqrt();
            let across = 2.0 * s * (2.0 * rc - s * s).sqrt();
            across * (SLOT_LINE + 2.0 * half) * 2.0 * s
        },
        0.0,
        (rc - zm).sqrt(),
    );
    low + high
}

fn slot_v0() -> f64 {
    40.0 * PI * SLOT_RC * SLOT_RC - cylinder_and_slot(SLOT_RC, SLOT_A)
}

fn slot3293() -> Result<Brep, String> {
    let doc = doc();
    let f = frame([0.0; 3], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0])?;
    let c = made::cylinder(&f, mm(SLOT_RC), mm(40.0), &doc)
        .map_err(made_err)?
        .body;
    let segs = vec![
        Segment::line(pt(14.0, SLOT_ZC - SLOT_A), pt(26.0, SLOT_ZC - SLOT_A)),
        Segment::arc(
            pt(26.0, SLOT_ZC),
            pt(26.0, SLOT_ZC - SLOT_A),
            pt(26.0, SLOT_ZC + SLOT_A),
            Sense::Forward,
        ),
        Segment::line(pt(26.0, SLOT_ZC + SLOT_A), pt(14.0, SLOT_ZC + SLOT_A)),
        Segment::arc(
            pt(14.0, SLOT_ZC),
            pt(14.0, SLOT_ZC + SLOT_A),
            pt(14.0, SLOT_ZC - SLOT_A),
            Sense::Forward,
        ),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).map_err(made_err)?;
    // the plane (y, z) at x = −20, extruded 40 along x
    let on = frame([-20.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0])?;
    let slot = made::extrude(&region, &on, made::Span::new(mm(0.0), mm(40.0)), &doc)
        .map_err(made_err)?
        .body;
    let b = combine(&c, &slot, BooleanOp::Subtract)?;
    checked(b, slot_v0(), "core#3293's slotted cylinder")
}

/// What a round `r` on the slot's loop leaves at least: the inner offset by `r`, the cylinder
/// of radius `15 − r` between `y = r` and `40 − r` less the slot grown by `r` (half circles
/// of `5 + r`, which still lie between those ends).
fn slot_lo(r: f64) -> f64 {
    (40.0 - 2.0 * r) * PI * sq(SLOT_RC - r) - cylinder_and_slot(SLOT_RC - r, SLOT_A + r)
}

fn slot3293_lo05() -> f64 {
    slot_lo(0.5)
}

fn slot3293_lo2() -> f64 {
    slot_lo(2.0)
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

const NOTCH_RIM: &[[f64; 3]] = &[[0.0, N_R, N_H]];
/// The drafted edge's middle, `(15, 15 tan 10°, 15)`.
const DRAFTED_EDGE: &[[f64; 3]] = &[[15.0, 2.644_904_710_626_974_5, 15.0]];
const STRIP_CREASE: &[[f64; 3]] = &[[15.0, 5.0, 10.0]];
/// A point of the ellipse: on the cylinder at `(15, 15)`, on `Π` at `z = 30 + 15/4`.
const FADE_RIM: &[[f64; 3]] = &[[15.0, 15.0, 33.75]];
/// The fin's two upright junction edges, at `x = √(35² − 5²)`.
const FIN_EDGES: &[[f64; 3]] = &[
    [34.641_016_151_377_55, BAR_W, 10.0],
    [34.641_016_151_377_55, -BAR_W, 10.0],
];
/// The handle's junction: its two upright edges and the two arcs across the bar, picked at
/// `y = 2`, `x = √(35² − 2²)` (the cup's seam crosses them at `y = 0`).
const HANDLE_EDGES: &[[f64; 3]] = &[
    [34.641_016_151_377_55, BAR_W, 10.0],
    [34.641_016_151_377_55, -BAR_W, 10.0],
    [34.942_810_419_312_295, 2.0, BAR_Z],
    [34.942_810_419_312_295, 2.0, BAR_Z + BAR_H],
];
/// The loop's lowest point, `(0, √(25² − 4.9²), −4.9)`.
const KNIFE_LOOP: &[[f64; 3]] = &[[0.0, 24.515_097_389_160_01, -4.9]];
/// The rim's two halves, each picked 30° from its middle (the ball's seam crosses the floor's
/// half at its middle): `8 (cos 30°, sin 30°, 0)` on the floor and
/// `8 (cos 30° (−cos 30°, 0, sin 30°) + sin 30° (0, 1, 0))` on the slope.
const DIMPLE_RIM: &[[f64; 3]] = &[
    [6.928_203_230_275_509, 4.0, 0.0],
    [-6.0, 4.0, 3.464_101_615_137_754_4],
];
/// The tube's foot on the front, `3` below the crease, and on the slope, `3` up it.
const TUBE_FOOT: &[[f64; 3]] = &[
    [50.0, 0.0, 22.0],
    [50.0, 2.683_281_572_999_747_7, 26.341_640_786_499_873],
];
/// The loop's straight piece on the slot's floor, `x = √(15² − 12²) = 9`.
const SLOT_LOOP: &[[f64; 3]] = &[[9.0, 20.0, 12.0]];

/// SX-18: group F6.
pub(crate) const PART: &[Standin] = &[
    Standin {
        issue: "#4047",
        group: "F6",
        what: "a chamfer 1 on a cylinder's top rim arc that ends on a notch's two walls, off the axis: a vertex of the chain where other faces meet",
        case: row(
            "4047-chamfer-on-a-rim-arc-ending-at-a-notch",
            notched4047,
            &[(NOTCH_RIM, Kind::Chamfer, 1.0)],
            volume(notched4047_chamfer1, 7),
        ),
    },
    Standin {
        issue: "#4047",
        group: "F6",
        what: "the same rim rounded 1",
        case: row(
            "4047-round-on-a-rim-arc-ending-at-a-notch",
            notched4047,
            &[(NOTCH_RIM, Kind::Round, 1.0)],
            volume(notched4047_round1, 7),
        ),
    },
    Standin {
        issue: "#4989",
        group: "F6",
        what: "a chamfer 1 on the top edge of a face drafted 10°",
        case: row(
            "4989-chamfer-on-a-drafted-face-s-edge",
            drafted4989,
            &[(DRAFTED_EDGE, Kind::Chamfer, 1.0)],
            volume(drafted4989_chamfer1, 7),
        ),
    },
    Standin {
        issue: "#4989",
        group: "F6",
        what: "a round 1 on the same edge",
        case: row(
            "4989-round-on-a-drafted-face-s-edge",
            drafted4989,
            &[(DRAFTED_EDGE, Kind::Round, 1.0)],
            volume(drafted4989_round1, 7),
        ),
    },
    Standin {
        issue: "#4989",
        group: "F6",
        what: "a round 5 on a 10° crease beside a strip 1 wide with a sharp far edge: it fits",
        case: row(
            "4989-round-on-a-shallow-crease-beside-a-strip-r5",
            strip4989,
            &[(STRIP_CREASE, Kind::Round, 5.0)],
            volume(strip4989_round5, 8),
        ),
    },
    Standin {
        issue: "#4989",
        group: "F6",
        what: "a round 12 on the same crease: wider than the strip, refused naming 1 / tan 5°",
        case: row(
            "4989-round-on-a-shallow-crease-wider-than-the-strip",
            strip4989,
            &[(STRIP_CREASE, Kind::Round, 12.0)],
            refused(strip_fits_less, strip_fits),
        ),
    },
    Standin {
        issue: "#12047",
        group: "F6",
        what: "a fillet 2 on the rim where a cone that touches a cylinder along a line meets it: the faces fade into tangency where the rim crosses that line",
        case: row(
            "12047-fillet-on-a-rim-fading-into-tangency",
            fade,
            &[(FADE_RIM, Kind::Round, 2.0)],
            bounds(fade_v0, fade_hi_2),
        ),
    },
    Standin {
        issue: "#14549",
        group: "F6",
        what: "a fillet 2.8 on a fin's upright junction with a cup of radius 35",
        case: row(
            "14549-fillet-on-a-fin-s-junction-with-a-cup",
            fin14549,
            &[(FIN_EDGES, Kind::Round, 2.8)],
            volume(fin14549_r28, 8),
        ),
    },
    Standin {
        issue: "#14549",
        group: "F6",
        what: "the same with the fin's faces split by the plane tangent to the cup, leaving slivers 0.36 long beside the junction",
        case: CaseN {
            alters: TANGENT_SPLITS,
            ..row(
                "14549-fillet-on-a-junction-split-by-the-tangent-plane",
                fin14549,
                &[(FIN_EDGES, Kind::Round, 2.8)],
                volume(fin14549_r28, 8),
            )
        },
    },
    Standin {
        issue: "#14549",
        group: "F6",
        what: "a fillet 2.8 round a handle 4.8 high where it meets the cup, the loop of two upright edges and two arcs",
        case: row(
            "14549-fillet-round-a-handle-s-junction",
            handle14549,
            &[(HANDLE_EDGES, Kind::Round, 2.8)],
            bounds(handle14549_lo, handle14549_hi),
        ),
    },
    Standin {
        issue: "#17354",
        group: "F6",
        what: "a round 6 on the loop where a cylinder cut through a sphere comes out at the top, the faces meeting about 4° apart",
        case: row(
            "17354-round-on-a-knife-edge-loop-r6",
            knife17354,
            &[(KNIFE_LOOP, Kind::Round, 6.0)],
            bounds(knife17354_lo6, knife_v0),
        ),
    },
    Standin {
        issue: "#17354",
        group: "F6",
        what: "the same at 2",
        case: row(
            "17354-round-on-a-knife-edge-loop-r2",
            knife17354,
            &[(KNIFE_LOOP, Kind::Round, 2.0)],
            bounds(knife17354_lo2, knife_v0),
        ),
    },
    Standin {
        issue: "#20980",
        group: "F6",
        what: "a round 2 on a sphere dimple's rim where it crosses the sharp crease between a floor and a slope",
        case: row(
            "20980-round-on-a-dimple-rim-across-a-crease-r2",
            dimple20980,
            &[(DIMPLE_RIM, Kind::Round, 2.0)],
            bounds(dimple20980_lo2, dimple_v0),
        ),
    },
    Standin {
        issue: "#20980",
        group: "F6",
        what: "the same at 4",
        case: row(
            "20980-round-on-a-dimple-rim-across-a-crease-r4",
            dimple20980,
            &[(DIMPLE_RIM, Kind::Round, 4.0)],
            bounds(dimple20980_lo4, dimple_v0),
        ),
    },
    Standin {
        issue: "#20980",
        group: "F6",
        what: "a fillet 1 round the foot of a capped tube lying along the sharp crease between a block's front and its slope, on both faces",
        case: row(
            "20980-fillet-round-a-capped-tube-along-a-crease",
            tube20980,
            &[(TUBE_FOOT, Kind::Round, 1.0)],
            bounds(tube20980_lo, tube20980_hi),
        ),
    },
    Standin {
        issue: "#22694",
        group: "F6",
        what: "a fillet 1 on the rim between a cone and a cylinder that touch along a line",
        case: row(
            "22694-fillet-on-a-rim-fading-into-tangency",
            fade,
            &[(FADE_RIM, Kind::Round, 1.0)],
            bounds(fade_v0, fade_hi_1),
        ),
    },
    Standin {
        issue: "#22694",
        group: "F6",
        what: "a chamfer 1 on the same rim",
        case: row(
            "22694-chamfer-on-a-rim-fading-into-tangency",
            fade,
            &[(FADE_RIM, Kind::Chamfer, 1.0)],
            bounds(fade_v0, fade_hi_1),
        ),
    },
    Standin {
        issue: "core#3293",
        group: "F6",
        what: "a round 0.5 on the tangent loop a slot with arc ends cuts in a cylinder's side",
        case: row(
            "core3293-round-on-a-slot-s-tangent-loop-r0.5",
            slot3293,
            &[(SLOT_LOOP, Kind::Round, 0.5)],
            bounds(slot3293_lo05, slot_v0),
        ),
    },
    Standin {
        issue: "core#3293",
        group: "F6",
        what: "the same at 2",
        case: row(
            "core3293-round-on-a-slot-s-tangent-loop-r2",
            slot3293,
            &[(SLOT_LOOP, Kind::Round, 2.0)],
            bounds(slot3293_lo2, slot_v0),
        ),
    },
];

/// Every case of the file's table (SX-05's sweep and SX-27's report read it).
pub(crate) fn cases() -> Vec<CaseN> {
    PART.iter().map(|s| s.case).collect()
}

/// Cases scx does not meet at the commit in the module doc.
const KNOWN: &[Known] = &[
    Known {
        case: "4989-round-on-a-shallow-crease-wider-than-the-strip",
        cause: "wrong: built where the strip holds no round 12 (volume off by 1: no body). The body is valid, 4791.917 mm³: the round rolls over the strip's sharp far edge instead of being refused naming 1 / tan 5°",
        row: "I/4989-round-on-a-shallow-crease-wider-than-the-strip",
    },
    Known {
        case: "14549-fillet-on-a-junction-split-by-the-tangent-plane",
        cause: "unsupported: blend_unrolled (BL16): the overflow is not built: the chain is concave; the unsplit fin builds right, so the slivers the tangent plane leaves are what stops it",
        row: "I/14549-fillet-on-a-junction-split-by-the-tangent-plane",
    },
    Known {
        case: "14549-fillet-round-a-handle-s-junction",
        cause: "defect: blend_corner_solve: the corner where an upright junction edge meets an arc does not close, two rail ends 0.48 apart",
        row: "I/14549-fillet-round-a-handle-s-junction",
    },
    Known {
        case: "17354-round-on-a-knife-edge-loop-r*",
        cause: "unsupported: plan_trace: along the edge the spine turns at a knot and the rails jump there (by 0.028 at r 6, 0.016 at r 2)",
        row: "I/17354-round-on-a-knife-edge-loop",
    },
    Known {
        case: "20980-fillet-round-a-capped-tube-along-a-crease",
        cause: "unsupported: blend_via_setback (BL14g): the corner where the foot crosses the crease is a mitre turn, a round not between two planes along a line, a hole the fill does not take yet",
        row: "I/20980-fillet-round-a-capped-tube-along-a-crease",
    },
    Known {
        case: "core3293-round-on-a-slot-s-tangent-loop-r*",
        cause: "defect: the round builds, but scx_check leaves 4 checks undecided (RadialOrder at one edge, Exhausted), so the body is not shown sound",
        row: "I/core3293-round-on-a-slot-s-tangent-loop",
    },
];

// ---- the tests ----------------------------------------------------------------------------

/// Every row of the file judged into one tally against its `KNOWN`, as its tests judge them
/// slice by slice: what the suite's report (`suite_report`) reads.
pub(crate) fn tallies() -> Vec<(&'static str, Tally)> {
    let mut tally = Tally::new(KNOWN);
    table_n(&cases(), |_| true, &mut tally);
    vec![("reported: F6 creases", tally)]
}

/// Rows too slow for tier 1 (each a minute or more, measured alone): the knife-edge loop at 2
/// and the slot's tangent loop, whose `scx_check` runs minutes before it gives up undecided.
/// They run in the `wide_*` tests.
const SLOW: &[&str] = &[
    "17354-round-on-a-knife-edge-loop-r2",
    "core3293-round-on-a-slot-s-tangent-loop-r0.5",
    "core3293-round-on-a-slot-s-tangent-loop-r2",
];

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

/// The issue's number, `core#N` counted past every SolidCraft issue.
fn number(s: &Standin) -> u32 {
    match s.issue.strip_prefix("core#") {
        Some(n) => 1_000_000 + n.parse::<u32>().unwrap(),
        None => s.issue.trim_start_matches('#').parse().unwrap(),
    }
}

/// The rows from issue `from` up to `to`, the slow ones only or all but them.
fn rows_in(from: u32, to: u32, slow: bool) -> Vec<&'static Standin> {
    PART.iter()
        .filter(|s| (from..to).contains(&number(s)) && SLOW.contains(&s.case.id) == slow)
        .collect()
}

#[test]
fn crease_reports_up_to_12047() {
    run_part(
        &rows_in(0, 14549, false),
        "reported: creases and near-tangent edges, #4047 to #12047",
    );
}

#[test]
fn crease_reports_from_14549_to_17354() {
    run_part(
        &rows_in(14549, 20980, false),
        "reported: creases and near-tangent edges, #14549 to #17354",
    );
}

#[test]
fn crease_reports_from_20980() {
    run_part(
        &rows_in(20980, u32::MAX, false),
        "reported: creases and near-tangent edges, #20980 to #22694",
    );
}

#[test]
#[ignore = "wide sweep: CI's slow tier"]
fn wide_crease_reports_from_14549_to_17354() {
    run_part(
        &rows_in(14549, 20980, true),
        "reported: creases and near-tangent edges, #14549 to #17354, slow rows",
    );
}

#[test]
#[ignore = "wide sweep: CI's slow tier"]
fn wide_crease_reports_from_20980() {
    run_part(
        &rows_in(20980, u32::MAX, true),
        "reported: creases and near-tangent edges, #20980 to core#3293, slow rows",
    );
}

#[test]
fn the_crease_closed_forms_agree_with_a_second_derivation() {
    let close = |a: f64, b: f64, what: &str| {
        assert!(
            (a - b).abs() <= 1e-11 * b.abs().max(1.0),
            "{what}: {a} != {b}"
        );
    };
    // #4047: the notch's area by strips across y instead of x
    let y1 = -(N_R * N_R - N_X * N_X).sqrt();
    let by_y = disc_strip(N_R, -N_Y) - disc_strip(N_R, y1) - N_X * (-N_Y - y1);
    close(notch_area(), by_y, "#4047 notch area");
    // the rim's integrals with no notch are the whole rings of Pappus
    let ring = |depth: &dyn Fn(f64) -> f64, s: f64| {
        integral(|rho| depth(rho) * rho * 2.0 * PI, N_R - s, N_R)
    };
    close(
        ring(&|rho| rho - (N_R - 1.0), 1.0),
        ring_chamfer(N_R, 1.0, true, 2.0 * PI),
        "#4047 whole chamfer ring",
    );
    close(
        integral(
            |t| {
                let rho = N_R - 1.0 + fmath::sin(t);
                (1.0 - fmath::cos(t)) * rho * 2.0 * PI * fmath::cos(t)
            },
            0.0,
            FRAC_PI_2,
        ),
        ring_round(N_R, 1.0, true, 2.0 * PI),
        "#4047 whole round ring",
    );
    // the notch takes a turn between 0 and a quarter all across the rim's section
    for rho in [N_R - 1.0, N_R - 0.5, N_R] {
        assert!(notch_turn(rho) > 0.0 && notch_turn(rho) < FRAC_PI_2);
    }
    // #4989: the strip's round fits; the drafted chamfer's triangle by its base and height
    assert!(5.0 * fmath::tan(CREASE / 2.0) < STRIP);
    let base = 2.0 * fmath::sin(DRAFTED_ANGLE / 2.0);
    let height = fmath::cos(DRAFTED_ANGLE / 2.0);
    close(
        drafted_v0() - 30.0 * 0.5 * base * height,
        drafted4989_chamfer1(),
        "#4989 chamfer",
    );
    // the fade: the cone's section by Π is the cylinder's. A point of the ellipse lies on
    // both surfaces
    let (t, h) = (FADE_T, FADE_APEX);
    let ca = 1.0 / (1.0 + t * t).sqrt();
    let sa = t * ca;
    for u in [0.3, 1.0, 2.0, 4.0, 5.5] {
        let p = [FADE_R + FADE_R * fmath::cos(u), FADE_R * fmath::sin(u), 0.0];
        let z = fade_plane_z(p[0]);
        let v = [p[0], p[1], z - h];
        let along = v[0] * sa - v[2] * ca;
        let len2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
        close(along * along, len2 * ca * ca, "the ellipse on the cone");
        assert!(along > 0.0, "the ellipse is on the cone's lower nappe");
    }
    // the fin's fillet section by strips across y, with y = c_y − r cos t
    let r = 2.8;
    let c = [(sq(CUP_R + r) - sq(BAR_W + r)).sqrt(), BAR_W + r];
    let k = CUP_R / (CUP_R + r);
    let t2 = fmath::acos((c[1] - c[1] * k) / r);
    let by_strips = integral(
        |tt| {
            let y = c[1] - r * fmath::cos(tt);
            let right = c[0] - r * fmath::sin(tt);
            let left = (CUP_R * CUP_R - y * y).sqrt();
            (right - left) * r * fmath::sin(tt)
        },
        0.0,
        t2,
    );
    close(fin_fillet_section(r), by_strips, "#14549 fillet section");
    // #17354: the ball and the cylinder by slices square to x, with x = rc sin t, split where
    // the ball's top leaves the cylinder (from there the slice's top is the cylinder's, and
    // t = t_k + u² keeps it smooth)
    let (rs, rc, zc) = (KNIFE_RS, KNIFE_RC, KNIFE_ZC);
    let seg = |rho: f64, z: f64| {
        let z = z.clamp(-rho, rho);
        rho * rho * (fmath::asin(z / rho) + FRAC_PI_2) + z * (rho * rho - z * z).sqrt()
    };
    let hk = (rs * rs - rc * rc - zc * zc) / (2.0 * zc);
    let tk = fmath::acos(hk / rc);
    let slice = |tt: f64| {
        let x = rc * fmath::sin(tt);
        let hh = rc * fmath::cos(tt);
        let rho = (rs * rs - x * x).sqrt();
        (seg(rho, zc + hh) - seg(rho, zc - hh)) * rc * fmath::cos(tt)
    };
    let by_x = 2.0
        * (integral(slice, 0.0, tk)
            + integral(
                |u| slice(tk + u * u) * 2.0 * u,
                0.0,
                (FRAC_PI_2 - tk).sqrt(),
            ));
    close(
        ball_and_cylinder(rs, rc, zc),
        by_x,
        "#17354 ball and cylinder",
    );
    // core#3293: the cylinder and the slot by slices square to y; at each y the slot's floor
    // z_b(y) and the cylinder give `F(15) − F(z_b)`, F(z) = z √(225 − z²) + 225 asin(z/15)
    let f = |z: f64| z * (225.0 - z * z).sqrt() + 225.0 * fmath::asin(z / 15.0);
    let above = |zb: f64| f(15.0) - f(zb);
    let ye = 14.0 - 21f64.sqrt();
    let arc = |y: f64| above(SLOT_ZC - (25.0 - (y - 14.0) * (y - 14.0)).sqrt());
    let by_y =
        12.0 * above(12.0) + 2.0 * integral(|u| arc(ye + u * u) * 2.0 * u, 0.0, (14.0 - ye).sqrt());
    close(cylinder_and_slot(SLOT_RC, SLOT_A), by_y, "core#3293 slot");
    // every bounded row's bounds are ordered, and every inner offset is below its body
    for s in PART {
        if let Expect::Bounds { lo, hi } = s.case.expect {
            assert!(lo() < hi(), "{}: bounds out of order", s.case.id);
        }
    }
}

#[test]
fn every_crease_row_names_its_issue_and_every_known_entry_covers_a_case() {
    let mut seen = std::collections::BTreeSet::new();
    assert_eq!(cases().len(), PART.len());
    for s in PART {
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
        assert_eq!(s.group, "F6", "{}", s.case.id);
        assert!(!s.what.is_empty(), "{}", s.case.id);
    }
    for id in SLOW {
        assert!(
            PART.iter().any(|s| s.case.id == *id),
            "{id} is slow but no row"
        );
    }
    let unused: Vec<&str> = KNOWN
        .iter()
        .filter(|k| !PART.iter().any(|s| k.covers(s.case.id)))
        .map(|k| k.case)
        .collect();
    assert!(
        unused.is_empty(),
        "known entries that cover no case: {unused:?}"
    );
}
