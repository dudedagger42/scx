// Written for solidcorex. Apache-2.0.
//! Family I, group SHELL (blend-suite plan 3.9, piece SX-26): a blend, then
//! [`scx_offset::shell`]. Each row is a stand-in, the smallest synthetic body that shows the
//! geometry a public SolidCraft issue's text describes: the README's tray (a block, its four
//! upright edges rounded, shelled inward with the top removed) as the control; small chamfers
//! on a box's upright edges that an inward shell thicker than they can survive must drop out of
//! the cavity, and the same on a slot's rim; a top-rim chamfer that runs over rounded upright
//! edges; a box rounded on all twelve edges, shelled closed and open at the top; a chamfered
//! rim on a drafted square and on a rounded square; an outward and an inward shell of two
//! coaxial cylinders whose concave circular edge is rounded (constant and as a law); a pipe tee
//! with a chord round at the junction; a stadium base whose rim and tangent boss foot are
//! rounded. Two rows of the group are cuts, not shells (#7559, #10422: a cut through a round);
//! they run here because the group lists them.
//!
//! **Truths.** Where the blended body is prismatic or revolved, the shell's volume is the outer
//! volume less the inset cavity, in closed form. A convex body (or a convex piece of one) has
//! for its cavity the intersection of the half-spaces of its wall faces moved in by the wall
//! (`Join::Extend` extends each face's offset to its neighbour's), the open faces kept where
//! they are: a face whose offset is implied by its neighbours' drops out of the cavity, which
//! is #17130's rule (the chamfer face's offset closes at `t = d / (2 - √2)`). Its cross-section
//! at height `z` is the profile inset by the largest of the face families' insets there, so a
//! cavity is `∫ A(s(z)) dz` with `A` quadratic in the inset `s` and `s` piecewise linear in
//! `z`: Simpson's rule on each piece is exact. Revolved rows are Pappus. Elsewhere (a round
//! tangent to the open face, a saddle junction, rounds that meet at a tangent point) the truth
//! is a pair of closed-form bounds, and invariant I1 is the gate. No number here is a kernel's
//! output; the volumes the issues quote are only checked against by hand, in the derivations.
//!
//! Every row: the blended body passes I1 (and meets its closed form where it has one), the
//! shell or cut passes I1, its volume meets the truth, and a second run encodes to the same
//! bytes (I6). Helpers are local, as scx's test files have them (the blend suite's `suite/`
//! is in `scx-blend`'s tests); the verdict classes and `KNOWN` rows follow it
//! (`<class>: <name> ...`, row `I/<recipe id>`).
//!
//! Recipes: synthetic stand-ins from the public text of the issues each row names (read with
//! `gh issue view`); no reporter file, name, part or attachment coordinate is in any of them.
//! Issues with no row: #13628 (solidcore's defeature of a base patch; its case list is a
//! findings file, and it is no shell), #13765 (solidcore's exact extension; its shell case is
//! a test file's loft), #16457 (an upstream test file's defeature), #23618 (two stacked
//! twisted lofts whose sections are only in the attachment).
//!
//! `KNOWN` measured at scx `59563c0e47a609df98ed7aafd9ad393138411985` (the suite's base on the
//! fork's `blend-suite` branch).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_4, PI, SQRT_2};
use std::collections::BTreeMap;
use std::sync::Arc;

use scx_blend::{BlendAsk, Chamfer, EdgeLaw, Size, blend};
use scx_bodyq::pick_at;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Entity, EntityKind, FaceId};
use scx_check::{Contacts, Scope};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_planar::{Region, Segment};
use scx_surface::blend::{LawRound, Measure, Section};
use scx_testkit::relations::{Known, Outcome, Sweep};

// ---------------------------------------------------------------------------------------------
// Context and bodies

const BUDGET: u64 = 1_000_000_000;

/// How far a pick may lie from its edge or face.
const PICK: f64 = 1e-6;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn doc() -> Document {
    Document::default()
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = doc();
    let settings = Settings::new().with_budget(BUDGET);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn at(o: [f64; 3]) -> Frame {
    frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

fn block(o: [f64; 3], size: [f64; 3]) -> Result<Brep, String> {
    scx_make::block(&at(o), size.map(mm), &mut PlainCx::new().cx(&doc()))
        .map(|m| m.body)
        .map_err(|e| format!("block: {e:?}"))
}

fn cylinder_on(f: &Frame, r: f64, h: f64) -> Result<Brep, String> {
    scx_make::cylinder(f, mm(r), mm(h), &mut PlainCx::new().cx(&doc()))
        .map(|m| m.body)
        .map_err(|e| format!("cylinder: {e:?}"))
}

fn cylinder(base: [f64; 3], r: f64, h: f64) -> Result<Brep, String> {
    cylinder_on(&at(base), r, h)
}

fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// The rounded rectangle centred on `c`, half sizes `a` by `b`, corner radius `r`
/// (`r = b` is a stadium), counter-clockwise.
fn rounded_rect(c: [f64; 2], a: f64, b: f64, r: f64) -> Vec<Segment> {
    let p = |x: f64, y: f64| p2(c[0] + x, c[1] + y);
    let arc =
        |cx: f64, cy: f64, s: Point2, e: Point2| Segment::arc(p(cx, cy), s, e, Sense::Forward);
    let mut out = Vec::new();
    if a > r {
        out.push(Segment::line(p(-a + r, -b), p(a - r, -b)));
    }
    out.push(arc(a - r, -b + r, p(a - r, -b), p(a, -b + r)));
    if b > r {
        out.push(Segment::line(p(a, -b + r), p(a, b - r)));
    }
    out.push(arc(a - r, b - r, p(a, b - r), p(a - r, b)));
    if a > r {
        out.push(Segment::line(p(a - r, b), p(-a + r, b)));
    }
    out.push(arc(-a + r, b - r, p(-a + r, b), p(-a, b - r)));
    if b > r {
        out.push(Segment::line(p(-a, b - r), p(-a, -b + r)));
    }
    out.push(arc(-a + r, -b + r, p(-a, -b + r), p(-a + r, -b)));
    out
}

fn polygon(pts: &[[f64; 2]]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(p2(a[0], a[1]), p2(b[0], b[1]))
        })
        .collect()
}

/// `outline` in the plane `z = 0` extruded from `z0` to `z1`.
fn extrude(outline: Vec<Segment>, z0: f64, z1: f64) -> Result<Brep, String> {
    let region =
        Region::new(outline, vec![], doc().resolution()).map_err(|e| format!("region: {e:?}"))?;
    scx_make::extrude(
        &region,
        &Frame::WORLD,
        Span::new(mm(z0), mm(z1)),
        &mut PlainCx::new().cx(&doc()),
    )
    .map(|m| m.body)
    .map_err(|e| format!("extrude: {e:?}"))
}

fn combine(a: &Brep, b: &Brep, op: BooleanOp) -> Result<Brep, String> {
    with_cx(|cx| boolean(a, b, op, cx))
        .map(|d| d.body)
        .map_err(|e| format!("boolean {op:?}: {e:?}"))
}

/// The square frustum on `z = 0` of half width 20, height `h`, its walls drafted by `k`
/// (the half width at `z` is `20 - k z`).
fn drafted_square(k: f64, h: f64) -> Result<Brep, String> {
    let (b, t) = (20.0, 20.0 - k * h);
    let corners = [
        Point3::new(-b, -b, 0.0),
        Point3::new(b, -b, 0.0),
        Point3::new(b, b, 0.0),
        Point3::new(-b, b, 0.0),
        Point3::new(-t, -t, h),
        Point3::new(t, -t, h),
        Point3::new(t, t, h),
        Point3::new(-t, t, h),
    ];
    let rings: [[usize; 4]; 6] = [
        [0, 3, 2, 1],
        [4, 5, 6, 7],
        [0, 1, 5, 4],
        [1, 2, 6, 5],
        [2, 3, 7, 6],
        [3, 0, 4, 7],
    ];
    scx_make::polyhedron(&corners, &rings, &mut PlainCx::new().cx(&doc()))
        .map(|m| m.body)
        .map_err(|e| format!("polyhedron: {e:?}"))
}

// ---------------------------------------------------------------------------------------------
// Picks and asks

fn picked(body: &Brep, q: [f64; 3], want: EntityKind) -> Result<Vec<Entity>, String> {
    let found = pick_at(
        body,
        &[Point3::new(q[0], q[1], q[2])],
        want,
        mm(PICK),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map_err(|e| format!("pick at {q:?}: {e:?}"))?;
    Ok(found.into_iter().flatten().map(|p| p.entity).collect())
}

fn edge_at(body: &Brep, q: [f64; 3]) -> Result<EdgeId, String> {
    match picked(body, q, EntityKind::Edge)?.as_slice() {
        [Entity::Edge(e)] => Ok(*e),
        found => Err(format!("{} edges at {q:?}", found.len())),
    }
}

fn face_at(body: &Brep, q: [f64; 3]) -> Result<FaceId, String> {
    match picked(body, q, EntityKind::Face)?.as_slice() {
        [Entity::Face(f)] => Ok(*f),
        found => Err(format!("{} faces at {q:?}", found.len())),
    }
}

/// Every edge of `body` whose points (sampled inside it) all meet `on`; at least one.
fn edges_where(body: &Brep, on: impl Fn([f64; 3]) -> bool) -> Result<Vec<EdgeId>, String> {
    let found: Vec<EdgeId> = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (1..10).all(|i| {
                let u = f64::from(i) / 10.0;
                let p = curve.point(interval.min() + u * (interval.max() - interval.min()));
                on([p.x, p.y, p.z])
            }),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    if found.is_empty() {
        return Err("no edge meets the pick's rule".into());
    }
    Ok(found)
}

fn near(a: f64, b: f64) -> bool {
    (a - b).abs() < 1e-6
}

fn round(edges: Vec<EdgeId>, r: f64) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
}

fn chamfer(edges: Vec<EdgeId>, d: f64) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    }
}

fn chord(edges: Vec<EdgeId>, w: f64) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::ChordWidth(mm(w)),
        section: Section::Circle,
    }
}

/// A round whose radius is a law along the edge, `values` from the edge's first vertex.
fn law(body: &Brep, edges: Vec<EdgeId>, values: &[f64]) -> Result<BlendAsk, String> {
    let first = edges.first().ok_or("no edge")?;
    let from = body.edge(*first).ok_or("no such edge")?.ends()[0];
    let values: Vec<Length> = values.iter().map(|&v| mm(v)).collect();
    let law = EdgeLaw::new(Measure::Radius, LawRound::CrossSection, &values, from)
        .map_err(|e| format!("law: {e:?}"))?;
    Ok(BlendAsk {
        edges,
        size: Size::Law(Arc::new(law)),
        section: Section::Circle,
    })
}

fn picks(body: &Brep, qs: &[[f64; 3]]) -> Result<Vec<EdgeId>, String> {
    qs.iter().map(|&q| edge_at(body, q)).collect()
}

// ---------------------------------------------------------------------------------------------
// Closed forms (plain f64)

/// The cross-section a round of radius `r` takes from a right-angled edge: `r² (1 − π/4)`.
fn spandrel(r: f64) -> f64 {
    r * r * (1.0 - FRAC_PI_4)
}

/// The distance of that section's centroid from either face: `r (10 − 3π) / (3 (4 − π))`.
fn spandrel_centroid(r: f64) -> f64 {
    r * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI))
}

/// A whole turn of the spandrel about an axis at `big_r` from the edge (Pappus): the section's
/// centroid lies at `big_r − c` for a convex rim (the material inside) and `big_r + c` for a
/// concave foot (the round outside).
fn ring(big_r: f64, r: f64, convex: bool) -> f64 {
    let c = spandrel_centroid(r);
    2.0 * PI * (if convex { big_r - c } else { big_r + c }) * spandrel(r)
}

/// The rounded rectangle `l × w` with corner radius `r`: `l w − (4 − π) r²`.
fn rounded_area(l: f64, w: f64, r: f64) -> f64 {
    l * w - (4.0 - PI) * r * r
}

/// That rectangle inset by `s`: a rounded rectangle of radius `r − s` while `s ≤ r`; past it the
/// inset of the sharp rectangle (the inset of a convex region is the intersection of its
/// edges' insets, and the arcs' are implied once `s > r`).
fn inset_area(l: f64, w: f64, r: f64, s: f64) -> f64 {
    if s <= r {
        rounded_area(l - 2.0 * s, w - 2.0 * s, r - s)
    } else {
        (l - 2.0 * s) * (w - 2.0 * s)
    }
}

/// `∫ f` over `[breaks[0], breaks[last]]` by Simpson's rule on each piece between the breaks
/// (sorted, deduplicated here): exact where `f` is a polynomial of degree at most 3 on every
/// piece, as every section area here is.
fn simpson(f: impl Fn(f64) -> f64, breaks: &[f64]) -> f64 {
    let mut b = breaks.to_vec();
    b.sort_by(f64::total_cmp);
    b.dedup_by(|x, y| (*x - *y).abs() < 1e-12);
    b.windows(2)
        .map(|w| {
            let (a, c) = (w[0], w[1]);
            (c - a) / 6.0 * (f(a) + 4.0 * f(0.5 * (a + c)) + f(c))
        })
        .sum()
}

/// `∫ f` over `[a, b]` by 8-point Gauss-Legendre on `n` panels: to rounding for a smooth `f`.
fn gauss(f: impl Fn(f64) -> f64, a: f64, b: f64, n: u32) -> f64 {
    const X: [f64; 4] = [
        0.1834346424956498,
        0.5255324099163290,
        0.7966664774136267,
        0.9602898564975363,
    ];
    const W: [f64; 4] = [
        0.3626837833783620,
        0.3137066458778873,
        0.2223810344533745,
        0.1012285362903763,
    ];
    let h = (b - a) / f64::from(n);
    (0..n)
        .map(|i| {
            let m = a + h * (f64::from(i) + 0.5);
            let s: f64 = X
                .iter()
                .zip(W)
                .map(|(&x, w)| w * (f(m - 0.5 * h * x) + f(m + 0.5 * h * x)))
                .sum();
            0.5 * h * s
        })
        .sum()
}

/// A box `a × b × c` with every edge rounded `r` and a ball at every corner: its core
/// `(a − 2r)(b − 2r)(c − 2r)` grown by a ball of `r` (Steiner).
fn rounded_box(a: f64, b: f64, c: f64, r: f64) -> f64 {
    let (x, y, z) = (a - 2.0 * r, b - 2.0 * r, c - 2.0 * r);
    x * y * z
        + 2.0 * r * (x * y + y * z + x * z)
        + PI * r * r * (x + y + z)
        + 4.0 / 3.0 * PI * r * r * r
}

/// Where a chamfer `d` on a right-angled edge, offset inward by `t`, still meets the two walls'
/// offsets: its leg there `d − t (2 − √2)` (the chamfer's plane moves `t √2` along each wall,
/// the walls `t` each), or 0 once it is implied by them and drops out.
fn inner_chamfer_leg(d: f64, t: f64) -> f64 {
    (d - t * (2.0 - SQRT_2)).max(0.0)
}

// ---------------------------------------------------------------------------------------------
// Verdicts

/// What a row gave, in the blend suite's classes (`suite::judge::Class`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Class {
    Right,
    Unsupported,
    RefusedBuildable,
    Wrong,
    Defect,
    Exhausted,
    NotJudged,
}

impl Class {
    const FAILING: [Self; 5] = [
        Self::Unsupported,
        Self::RefusedBuildable,
        Self::Wrong,
        Self::Defect,
        Self::Exhausted,
    ];

    fn tag(self) -> &'static str {
        match self {
            Self::Right => "right",
            Self::Unsupported => "unsupported",
            Self::RefusedBuildable => "refused, buildable",
            Self::Wrong => "wrong",
            Self::Defect => "defect",
            Self::Exhausted => "exhausted",
            Self::NotJudged => "not judged",
        }
    }

    /// A refusal of an operation whose truth is a body.
    fn of(kind: ErrorKind) -> Self {
        match kind {
            ErrorKind::Unsupported => Self::Unsupported,
            ErrorKind::Refused => Self::RefusedBuildable,
            ErrorKind::Exhausted => Self::Exhausted,
            ErrorKind::Cancelled | ErrorKind::Defect => Self::Defect,
        }
    }
}

struct Verdict {
    class: Class,
    why: String,
}

fn verdict(class: Class, why: impl Into<String>) -> Verdict {
    Verdict {
        class,
        why: why.into(),
    }
}

/// What follows the blends.
enum Then {
    /// `shell` of the faces through `open` (none: closed), wall `wall` (negative: inward).
    Shell { open: Vec<[f64; 3]>, wall: f64 },
    /// The tool subtracted.
    Cut(fn() -> Result<Brep, String>),
}

/// What the result must be.
#[derive(Clone, Copy, Debug)]
enum Truth {
    /// This volume, to 1e-9 relative.
    Volume(f64),
    /// A volume in `[lo, hi]`.
    Bounds(f64, f64),
}

/// The tests a row runs in.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Test {
    Tray,
    ChamfersDrop,
    RimOverRounds,
    TwelveRounds,
    ChamferedRim,
    ConcaveRing,
    Tee,
    TangentBoss,
    Cut,
}

/// The blends of one stage: asks read from the body as it stands.
type Stage = Box<dyn Fn(&Brep) -> Result<Vec<BlendAsk>, String>>;

struct Row {
    id: String,
    test: Test,
    base: Box<dyn Fn() -> Result<Brep, String>>,
    stages: Vec<Stage>,
    /// The blended body's closed-form volume, where it has one.
    blended: Option<f64>,
    then: Then,
    truth: Truth,
}

fn sound(body: &Brep) -> Result<(), String> {
    with_cx(|cx| {
        let class = scx_check::check(body, cx, Scope::Import)
            .map_err(|e| format!("check: {e:?}"))?
            .class;
        if class != scx_check::Class::Solid {
            return Err(format!("check: {class:?}"));
        }
        scx_check::contract(body, cx, Contacts::Refused)
            .map(|_| ())
            .map_err(|e| format!("contract: {e:?}"))
    })
}

fn vol(body: &Brep) -> Result<f64, String> {
    volume(
        body,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map(|v| v.value)
    .map_err(|e| format!("volume: {e:?}"))
}

/// The blends, then the shell or cut: the result, or the verdict that stops the row.
fn build(row: &Row) -> Result<Brep, Verdict> {
    let mut body = (row.base)().map_err(|e| verdict(Class::NotJudged, format!("set-up: {e}")))?;
    for (i, stage) in row.stages.iter().enumerate() {
        let asks =
            stage(&body).map_err(|e| verdict(Class::NotJudged, format!("set-up, picks: {e}")))?;
        body = with_cx(|cx| blend(&body, &asks, cx))
            .map(|b| b.done.body)
            .map_err(|e| {
                verdict(
                    Class::of(e.kind()),
                    format!("{}: blend {}: {e:?}", e.name(), i + 1),
                )
            })?;
    }
    sound(&body).map_err(|e| verdict(Class::Defect, format!("the blended body fails I1: {e}")))?;
    if let Some(want) = row.blended {
        let got = vol(&body).map_err(|e| verdict(Class::Defect, format!("blended body: {e}")))?;
        let off = (got - want).abs() / want;
        if off > 1e-9 {
            return Err(verdict(
                Class::Wrong,
                format!("the blended body's volume off by {off:.2e} ({got} against {want})"),
            ));
        }
    }
    match &row.then {
        Then::Shell { open, wall } => {
            let faces: Vec<FaceId> = open
                .iter()
                .map(|&q| face_at(&body, q))
                .collect::<Result<_, _>>()
                .map_err(|e| verdict(Class::NotJudged, format!("set-up, open faces: {e}")))?;
            with_cx(|cx| shell(&body, &faces, mm(*wall), Join::Extend, cx))
                .map(|d| d.body)
                .map_err(|e| verdict(Class::of(e.kind()), format!("{}: shell: {e:?}", e.name())))
        }
        Then::Cut(tool) => {
            let tool = tool().map_err(|e| verdict(Class::NotJudged, format!("set-up: {e}")))?;
            with_cx(|cx| boolean(&body, &tool, BooleanOp::Subtract, cx))
                .map(|d| d.body)
                .map_err(|e| verdict(Class::of(e.kind()), format!("{}: cut: {e:?}", e.name())))
        }
    }
}

fn judge(row: &Row) -> Verdict {
    let made = match build(row) {
        Ok(b) => b,
        Err(v) => return v,
    };
    if let Err(e) = sound(&made) {
        return verdict(Class::Defect, format!("the result fails I1: {e}"));
    }
    let got = match vol(&made) {
        Ok(v) => v,
        Err(e) => return verdict(Class::Defect, format!("the result: {e}")),
    };
    match row.truth {
        Truth::Volume(want) => {
            let off = (got - want).abs() / want;
            if off > 1e-9 {
                return verdict(
                    Class::Wrong,
                    format!("volume off by {off:.2e} ({got} against {want})"),
                );
            }
        }
        Truth::Bounds(lo, hi) => {
            if !(lo..=hi).contains(&got) {
                let off = (if got < lo { lo - got } else { got - hi }) / hi;
                return verdict(
                    Class::Wrong,
                    format!(
                        "volume off by {off:.2e} outside its bounds ({got} not in [{lo}, {hi}])"
                    ),
                );
            }
        }
    }
    // I6: a second run encodes to the same bytes.
    let again = match build(row) {
        Ok(b) => b,
        Err(v) => {
            return verdict(
                Class::Defect,
                format!("a second run gave {}: {}", v.class.tag(), v.why),
            );
        }
    };
    match (scx_record::encode(&made), scx_record::encode(&again)) {
        (Ok(a), Ok(b)) if a == b => verdict(Class::Right, ""),
        (Ok(_), Ok(_)) => verdict(Class::Defect, "two runs encode to different bytes"),
        (Err(e), _) | (_, Err(e)) => verdict(Class::Defect, format!("encode: {e:?}")),
    }
}

/// Runs the rows of `test` against [`KNOWN`] and asserts the sweep clean.
fn run(test: Test, name: &str) {
    let mut sweep = Sweep::default();
    let mut classes: BTreeMap<Class, usize> = BTreeMap::new();
    for row in rows().into_iter().filter(|r| r.test == test) {
        let v = judge(&row);
        *classes.entry(v.class).or_default() += 1;
        let known = KNOWN.iter().find(|k| k.covers(&row.id));
        match (v.class, known) {
            (Class::Right, _) => sweep.case(KNOWN, &row.id, || Outcome::Holds),
            (Class::NotJudged, _) => sweep.case(KNOWN, &row.id, || Outcome::NotJudged(v.why)),
            (c, Some(k)) if !k.cause.starts_with(&format!("{}:", c.tag())) => sweep.broken.push((
                row.id.clone(),
                format!("known as `{}`, now {}: {}", k.cause, c.tag(), v.why),
            )),
            (c, _) => sweep.case(KNOWN, &row.id, || {
                Outcome::Broken(format!("{}: {}", c.tag(), v.why))
            }),
        }
    }
    let line: Vec<String> = classes
        .iter()
        .map(|(c, n)| format!("{} {n}", c.tag()))
        .collect();
    let report = format!("{}\n  classes: {}", sweep.report(name), line.join(" | "));
    println!("{report}");
    assert!(
        sweep.held + sweep.known.len() + sweep.not_judged.len() > 0,
        "{name}: no rows"
    );
    assert!(sweep.clean(), "{report}");
}

// ---------------------------------------------------------------------------------------------
// The rows

fn shell_of(open: &[[f64; 3]], wall: f64) -> Then {
    Then::Shell {
        open: open.to_vec(),
        wall,
    }
}

fn rows() -> Vec<Row> {
    let mut rows = Vec::new();

    // The README's tray: a 60 × 40 × 30 block, its four upright edges rounded 8, shelled 2.5
    // inward with the top removed. Body: the rounded rectangle × 30; cavity: it inset by 2.5,
    // from z = 2.5 to the top.
    let tray = rounded_area(60.0, 40.0, 8.0) * 30.0;
    rows.push(Row {
        id: "readme-tray-r8-shell2.5".into(),
        test: Test::Tray,
        base: Box::new(|| block([0.0; 3], [60.0, 40.0, 30.0])),
        stages: vec![Box::new(|b| {
            let e = picks(
                b,
                &[
                    [0.0, 0.0, 15.0],
                    [60.0, 0.0, 15.0],
                    [60.0, 40.0, 15.0],
                    [0.0, 40.0, 15.0],
                ],
            )?;
            Ok(vec![round(e, 8.0)])
        })],
        blended: Some(tray),
        then: shell_of(&[[30.0, 20.0, 30.0]], -2.5),
        truth: Truth::Volume(tray - inset_area(60.0, 40.0, 8.0, 2.5) * 27.5),
    });

    // #14775 §1: a 150 × 60 × 22 box, its upright edges chamfered d, shelled 4.5 inward, the
    // top open. The box loses 2 d² × 22; the cavity is 141 × 51 less the inner chamfers' corners
    // (leg `inner_chamfer_leg`), 17.5 tall. The issue's hand numbers at d 2 and 4 (71981.5,
    // 71518.614) agree with this form; they are not its source.
    for d in [1.0, 2.0, 4.0, 6.0] {
        let body = (150.0 * 60.0 - 2.0 * d * d) * 22.0;
        let e = inner_chamfer_leg(d, 4.5);
        let cavity = (141.0 * 51.0 - 2.0 * e * e) * 17.5;
        rows.push(Row {
            id: format!("14775-upright-chamfers-d{d}-shell4.5"),
            test: Test::ChamfersDrop,
            base: Box::new(|| block([-75.0, -30.0, 0.0], [150.0, 60.0, 22.0])),
            stages: vec![Box::new(move |b| upright_chamfers(b, d))],
            blended: Some(body),
            then: shell_of(&[[0.0, 0.0, 22.0]], -4.5),
            truth: Truth::Volume(body - cavity),
        });
    }

    // #17130: a U-shaped block (a slot down from the top edge), the slot wall's top edge
    // chamfered 0.5, shelled t. The chamfer's offset is implied by the wall's and the top's
    // from t = 0.5 / (2 − √2) ≈ 0.854 on, so the cavity is the unchamfered one: the profile's
    // edges moved in by t (the slot widened by 2t, its end moved by t), mitred.
    // First case: 37.5 square, slot x 12.5..22.5 from y 20, 7.5 tall, the bottom open.
    for t in [1.0, 1.5, 2.0, 3.0] {
        let body = (37.5 * 37.5 - 10.0 * 17.5) * 7.5 - 0.5 * 0.25 * 17.5;
        let cavity = ((37.5 - 2.0 * t) * (37.5 - 2.0 * t) - (10.0 + 2.0 * t) * 17.5) * (7.5 - t);
        rows.push(Row {
            id: format!("17130-slot-rim-chamfer-bottom-open-t{t}"),
            test: Test::ChamfersDrop,
            base: Box::new(|| {
                extrude(
                    polygon(&[
                        [0.0, 0.0],
                        [37.5, 0.0],
                        [37.5, 37.5],
                        [22.5, 37.5],
                        [22.5, 20.0],
                        [12.5, 20.0],
                        [12.5, 37.5],
                        [0.0, 37.5],
                    ]),
                    0.0,
                    7.5,
                )
            }),
            stages: vec![Box::new(|b| {
                Ok(vec![chamfer(picks(b, &[[22.5, 28.75, 7.5]])?, 0.5)])
            })],
            blended: Some(body),
            then: shell_of(&[[5.0, 5.0, 0.0]], -t),
            truth: Truth::Volume(body - cavity),
        });
    }
    // Second case: 20 × 40, slot x 5..12.5 from y 20, 15 tall, the side x = 20 open; the strip
    // between the outer wall and the slot is 5 wide, so t < 2.5.
    for t in [1.0, 1.5, 2.0] {
        let body = (20.0 * 40.0 - 7.5 * 20.0) * 15.0 - 0.5 * 0.25 * 20.0;
        let cavity = ((20.0 - t) * (40.0 - 2.0 * t) - (7.5 + 2.0 * t) * 20.0) * (15.0 - 2.0 * t);
        rows.push(Row {
            id: format!("17130-slot-rim-chamfer-side-open-t{t}"),
            test: Test::ChamfersDrop,
            base: Box::new(|| {
                extrude(
                    polygon(&[
                        [0.0, 0.0],
                        [20.0, 0.0],
                        [20.0, 40.0],
                        [12.5, 40.0],
                        [12.5, 20.0],
                        [5.0, 20.0],
                        [5.0, 40.0],
                        [0.0, 40.0],
                    ]),
                    0.0,
                    15.0,
                )
            }),
            stages: vec![Box::new(|b| {
                Ok(vec![chamfer(picks(b, &[[5.0, 30.0, 15.0]])?, 0.5)])
            })],
            blended: Some(body),
            then: shell_of(&[[20.0, 10.0, 7.5]], -t),
            truth: Truth::Volume(body - cavity),
        });
    }

    // #14775 §2: the 150 × 60 × 22 box, its upright edges rounded 4.6, then a chamfer of 2 all
    // round the top rim (cones over the rounds), shelled 4.5 inward with the top open. The body
    // is convex: its section at z is the rounded rectangle inset by max(0, z − 20). The cavity's
    // is it inset by max(4.5, z − 20 + 4.5 √2) (the chamfer's planes and cones moved 4.5 along
    // their normals move 4.5 √2 across), from z = 4.5 to the top.
    let (r, t) = (4.6, 4.5);
    let body = simpson(
        |z| inset_area(150.0, 60.0, r, (z - 20.0).max(0.0)),
        &[0.0, 20.0, 22.0],
    );
    let cavity = simpson(
        |z| inset_area(150.0, 60.0, r, t.max(z - 20.0 + t * SQRT_2)),
        &[t, 20.0 + t - t * SQRT_2, 20.0 + r - t * SQRT_2, 22.0],
    );
    rows.push(Row {
        id: "14775-rim-chamfer-over-upright-rounds-shell4.5".into(),
        test: Test::RimOverRounds,
        base: Box::new(|| block([-75.0, -30.0, 0.0], [150.0, 60.0, 22.0])),
        stages: vec![
            Box::new(|b| {
                let e = picks(
                    b,
                    &[
                        [-75.0, -30.0, 11.0],
                        [75.0, -30.0, 11.0],
                        [75.0, 30.0, 11.0],
                        [-75.0, 30.0, 11.0],
                    ],
                )?;
                Ok(vec![round(e, 4.6)])
            }),
            Box::new(|b| Ok(vec![chamfer(edges_where(b, |p| near(p[2], 22.0))?, 2.0)])),
        ],
        blended: Some(body),
        then: shell_of(&[[0.0, 0.0, 22.0]], -t),
        truth: Truth::Volume(body - cavity),
    });

    // #16352: a 30 × 20 × 10 box rounded 3 on all twelve edges (balls at the corners), shelled
    // 2 inward. Closed: the cavity is the body eroded by 2, the same core grown by a ball of 1.
    // Open at the top, whose face is tangent to every round round it: the walls' offsets never
    // reach it, so the result is bounded: below the closed shell, and above the body less the
    // footprint inset by 2 over z 2..10.
    let outer = rounded_box(30.0, 20.0, 10.0, 3.0);
    let closed = rounded_box(26.0, 16.0, 6.0, 1.0);
    let all_rounded = || -> Stage { Box::new(|b| Ok(vec![round(edges_where(b, |_| true)?, 3.0)])) };
    rows.push(Row {
        id: "16352-twelve-rounds-closed-shell2".into(),
        test: Test::TwelveRounds,
        base: Box::new(|| block([0.0; 3], [30.0, 20.0, 10.0])),
        stages: vec![all_rounded()],
        blended: Some(outer),
        then: shell_of(&[], -2.0),
        truth: Truth::Volume(outer - closed),
    });
    rows.push(Row {
        id: "16352-twelve-rounds-open-top-shell2".into(),
        test: Test::TwelveRounds,
        base: Box::new(|| block([0.0; 3], [30.0, 20.0, 10.0])),
        stages: vec![all_rounded()],
        blended: Some(outer),
        then: shell_of(&[[15.0, 10.0, 10.0]], -2.0),
        truth: Truth::Bounds(
            outer - inset_area(30.0, 20.0, 3.0, 2.0) * 8.0,
            outer - closed,
        ),
    });

    // core#3366: a 40 × 40 square with R8 corners, 60 tall, its top rim chamfered 3 (wider than
    // the wall) or rounded 3, shelled 2 inward with the top open. Chamfer: as #14775 §2, the
    // inset max(0, z − 57) and max(2, z − 57 + 2 √2). Round: Pappus on the arcs; the round is
    // tangent to the open top, so bounded: the cavity holds the inset prism up to z 57 and lies
    // in it up to z 60.
    let rim =
        || -> Stage { Box::new(|b| Ok(vec![chamfer(edges_where(b, |p| near(p[2], 60.0))?, 3.0)])) };
    let body = simpson(
        |z| inset_area(40.0, 40.0, 8.0, (z - 57.0).max(0.0)),
        &[0.0, 57.0, 60.0],
    );
    let cavity = simpson(
        |z| inset_area(40.0, 40.0, 8.0, 2.0f64.max(z - 57.0 + 2.0 * SQRT_2)),
        &[2.0, 59.0 - 2.0 * SQRT_2, 60.0],
    );
    rows.push(Row {
        id: "core3366-rounded-square-rim-chamfer3-shell2".into(),
        test: Test::ChamferedRim,
        base: Box::new(|| extrude(rounded_rect([0.0, 0.0], 20.0, 20.0, 8.0), 0.0, 60.0)),
        stages: vec![rim()],
        blended: Some(body),
        then: shell_of(&[[0.0, 0.0, 60.0]], -2.0),
        truth: Truth::Volume(body - cavity),
    });
    let body = rounded_area(40.0, 40.0, 8.0) * 60.0 - spandrel(3.0) * 96.0 - ring(8.0, 3.0, true);
    let wall = inset_area(40.0, 40.0, 8.0, 2.0);
    rows.push(Row {
        id: "core3366-rounded-square-rim-round3-shell2".into(),
        test: Test::ChamferedRim,
        base: Box::new(|| extrude(rounded_rect([0.0, 0.0], 20.0, 20.0, 8.0), 0.0, 60.0)),
        stages: vec![Box::new(|b| {
            Ok(vec![round(edges_where(b, |p| near(p[2], 60.0))?, 3.0)])
        })],
        blended: Some(body),
        then: shell_of(&[[0.0, 0.0, 60.0]], -2.0),
        truth: Truth::Bounds(body - wall * 58.0, body - wall * 55.0),
    });
    // The draft, on a square with sharp corners (a drafted rounded square's corners are cones
    // `scx_make` has no primitive for): half width 20 − k z, k = tan 3° (narrower at the top, the
    // case the issue reports refused), 0 and −tan 3°. All of it convex: the four walls, four
    // chamfers mitred at the corners, top, bottom.
    for (name, k) in [
        ("narrowing", fmath::tan(3.0f64.to_radians())),
        ("upright", 0.0),
        ("widening", -fmath::tan(3.0f64.to_radians())),
    ] {
        let (body, cavity) = drafted_chamfer_truth(k, 60.0, 3.0, 2.0);
        rows.push(Row {
            id: format!("core3366-drafted-square-{name}-rim-chamfer3-shell2"),
            test: Test::ChamferedRim,
            base: Box::new(move || drafted_square(k, 60.0)),
            stages: vec![rim()],
            blended: Some(body),
            then: shell_of(&[[0.0, 0.0, 60.0]], -2.0),
            truth: Truth::Volume(body - cavity),
        });
    }

    // core#3438: a cylinder ⌀80 × 20 under a cylinder ⌀100 × 100, the concave circular edge
    // between them rounded 5 (constant, and as a law of equal ends, the issue's "variable"
    // round), shelled 3 with the top open. Revolved, so Pappus throughout.
    // Outward: the offset body is ⌀86 from z −3 to 17 and ⌀106 from 17 to 120, its concave
    // corner rounded 5 − 3 = 2 about the same centre (ρ 45, z 15).
    // Inward: the cavity is ⌀74 from z 3 to 23 and ⌀94 from 23 to 120, its corner at (37, 23)
    // gaining the round 5 + 3 = 8 about that centre: the cavity's own concave corner, its
    // section outside ρ 37 like the body's foot.
    let body = PI * 1600.0 * 20.0 + PI * 2500.0 * 100.0 + ring(40.0, 5.0, false);
    let grown = PI * 43.0 * 43.0 * 20.0 + PI * 53.0 * 53.0 * 103.0 + ring(43.0, 2.0, false);
    let cavity = PI * 37.0 * 37.0 * 20.0 + PI * 47.0 * 47.0 * 97.0 + ring(37.0, 8.0, false);
    let stepped = || {
        let low = cylinder([0.0; 3], 40.0, 20.0)?;
        let high = cylinder([0.0, 0.0, 20.0], 50.0, 100.0)?;
        combine(&low, &high, BooleanOp::Union)
    };
    let foot = |b: &Brep| {
        edges_where(b, |p| {
            near(p[2], 20.0) && near(fmath::hypot(p[0], p[1]), 40.0)
        })
    };
    rows.push(Row {
        id: "core3438-concave-ring-round5-outward3".into(),
        test: Test::ConcaveRing,
        base: Box::new(stepped),
        stages: vec![Box::new(move |b| Ok(vec![round(foot(b)?, 5.0)]))],
        blended: Some(body),
        then: shell_of(&[[15.0, 15.0, 120.0]], 3.0),
        truth: Truth::Volume(grown - body),
    });
    rows.push(Row {
        id: "core3438-concave-ring-round5-inward3".into(),
        test: Test::ConcaveRing,
        base: Box::new(stepped),
        stages: vec![Box::new(move |b| Ok(vec![round(foot(b)?, 5.0)]))],
        blended: Some(body),
        then: shell_of(&[[15.0, 15.0, 120.0]], -3.0),
        truth: Truth::Volume(body - cavity),
    });
    rows.push(Row {
        id: "core3438-concave-ring-law5-outward3".into(),
        test: Test::ConcaveRing,
        base: Box::new(stepped),
        stages: vec![Box::new(move |b| Ok(vec![law(b, foot(b)?, &[5.0, 5.0])?]))],
        blended: Some(body),
        then: shell_of(&[[15.0, 15.0, 120.0]], 3.0),
        truth: Truth::Volume(grown - body),
    });

    // #20446: a pipe ⌀50 × 240 along x, a branch ⌀20 up to z 75 joined to it, the saddle edge
    // between them blended (a chord of 8, and a round of 4, which the issue says shells), then
    // shelled 1 inward with the three ends open. Bounded:
    // - below by the walls certainly plain: the pipe's annulus for |x| ≥ 30 and the branch's for
    //   z ≥ 45 (the blend lies within 8 of the saddle, so within 18 of the branch's axis and
    //   below z 33);
    // - above by the tee (its branch's part inside the pipe at least π 10² √(25² − 10²) deep)
    //   plus the blend's room (the ring 10..18 about the branch, from the pipe at
    //   √(25² − 18²) up to 33), less the pipe's bore ⌀48 and the branch's ⌀18 above z 24,
    //   which every point of lies at least 1 from every wall.
    let lo = PI * 49.0 * 180.0 + PI * 19.0 * 30.0;
    let hi = PI * 625.0 * 240.0
        + PI * 100.0 * (75.0 - 525.0f64.sqrt())
        + PI * 224.0 * (33.0 - 301.0f64.sqrt())
        - PI * 576.0 * 240.0
        - PI * 81.0 * 51.0;
    let tee = || {
        let pipe = cylinder_on(
            &frame([-120.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
            25.0,
            240.0,
        )?;
        let branch = cylinder([0.0; 3], 10.0, 75.0)?;
        combine(&pipe, &branch, BooleanOp::Union)
    };
    let saddle = |b: &Brep| {
        edges_where(b, |p| {
            near(fmath::hypot(p[1], p[2]), 25.0) && near(fmath::hypot(p[0], p[1]), 10.0)
        })
    };
    let ends = [[-120.0, 0.0, 0.0], [120.0, 0.0, 0.0], [0.0, 0.0, 75.0]];
    rows.push(Row {
        id: "20446-tee-chord8-shell1".into(),
        test: Test::Tee,
        base: Box::new(tee),
        stages: vec![Box::new(move |b| Ok(vec![chord(saddle(b)?, 8.0)]))],
        blended: None,
        then: shell_of(&ends, -1.0),
        truth: Truth::Bounds(lo, hi),
    });
    rows.push(Row {
        id: "20446-tee-round4-shell1".into(),
        test: Test::Tee,
        base: Box::new(tee),
        stages: vec![Box::new(move |b| Ok(vec![round(saddle(b)?, 4.0)]))],
        blended: None,
        then: shell_of(&ends, -1.0),
        truth: Truth::Bounds(lo, hi),
    });

    // #24642: a stadium 64 × 24 (centres x ±20), 8 tall, a boss ⌀24 on its left centre up to
    // z 16 (its wall continues the stadium's end, so the base's long sides run tangent into
    // it), the base's top rim and the boss's foot rounded 2, shelled 1.5 with the bottom open.
    // Without the rounds the shell is prismatic: the base's section inset by 1.5 up to z 6.5,
    // the boss's inset up to z 14.5. Each round moves the body and the cavity by at most the
    // square of its radius (the cavity's: 2 − 1.5 at the rim, 2 + 1.5 at the foot) along its
    // path: the rim 80 + 12π, the foot at most π (12 + 2).
    let (r, t) = (2.0, 1.5);
    let stadium = 40.0 * 24.0 + PI * 144.0;
    let shell0 = stadium * 8.0 + PI * 144.0 * 8.0
        - (40.0 * (24.0 - 2.0 * t) + PI * (12.0 - t) * (12.0 - t)) * (8.0 - t)
        - PI * (12.0 - t) * (12.0 - t) * 8.0;
    let (rim_path, foot_path) = (80.0 + 12.0 * PI, PI * (12.0 + r));
    let bounds = |rim: bool, foot: bool| {
        let on = |b: bool, v: f64| if b { v } else { 0.0 };
        Truth::Bounds(
            shell0 - on(rim, r * r * rim_path) - on(foot, (r + t) * (r + t) * foot_path),
            shell0 + on(foot, r * r * foot_path) + on(rim, (r - t) * (r - t) * rim_path),
        )
    };
    let boss = || {
        let base = extrude(rounded_rect([0.0, 0.0], 32.0, 12.0, 12.0), 0.0, 8.0)?;
        let boss = cylinder([-20.0, 0.0, 8.0], 12.0, 8.0)?;
        combine(&base, &boss, BooleanOp::Union)
    };
    for (name, rim, foot) in [
        ("rim-and-foot", true, true),
        ("rim", true, false),
        ("foot", false, true),
    ] {
        let stage: Stage = Box::new(move |b| {
            let mut asks = Vec::new();
            if rim {
                asks.push(round(rim_edges(b)?, 2.0));
            }
            if foot {
                asks.push(round(foot_edges(b)?, 2.0));
            }
            Ok(asks)
        });
        rows.push(Row {
            id: format!("24642-tangent-boss-{name}-round2-shell1.5"),
            test: Test::TangentBoss,
            base: Box::new(boss),
            stages: vec![stage],
            blended: None,
            then: shell_of(&[[0.0, 0.0, 0.0]], -t),
            truth: bounds(rim, foot),
        });
    }

    // #7559: a 60 × 40 × 10 plate, its top front edge rounded 5, then a round hole ⌀9 cut
    // through it across the round's tangent line (centre y 5). The hole takes the plate's
    // height over its disc: 10 behind y 5, 5 + √(25 − u²) in front (u = 5 − y), so
    // 15 · π 4.5² / 2 + ∫₀^4.5 2 √(4.5² − u²) √(25 − u²) du, the last by Gauss-Legendre in
    // u = 4.5 sin θ (smooth there).
    let plate = 60.0 * 40.0 * 10.0 - spandrel(5.0) * 60.0;
    let rho: f64 = 4.5;
    let lens = gauss(
        |th| {
            let c = fmath::cos(th);
            let s = fmath::sin(th);
            2.0 * rho * rho * c * c * (25.0 - rho * rho * s * s).sqrt()
        },
        0.0,
        PI / 2.0,
        64,
    );
    let hole = 15.0 * PI * rho * rho / 2.0 + lens;
    rows.push(Row {
        id: "7559-hole-across-a-round-s-tangent-line".into(),
        test: Test::Cut,
        base: Box::new(|| block([0.0; 3], [60.0, 40.0, 10.0])),
        stages: vec![Box::new(|b| {
            Ok(vec![round(picks(b, &[[30.0, 0.0, 10.0]])?, 5.0)])
        })],
        blended: Some(plate),
        then: Then::Cut(|| cylinder([30.0, 5.0, -1.0], 4.5, 12.0)),
        truth: Truth::Volume(plate - hole),
    });

    // #10422: a cylinder ⌀20 × 15, its top rim rounded 2, then its top face (⌀16) cut 9 down.
    // The pocket's wall passes through the round's upper edge.
    let can = PI * 100.0 * 15.0 - ring(10.0, 2.0, true);
    rows.push(Row {
        id: "10422-pocket-from-a-rounded-top".into(),
        test: Test::Cut,
        base: Box::new(|| cylinder([0.0; 3], 10.0, 15.0)),
        stages: vec![Box::new(|b| {
            Ok(vec![round(
                edges_where(b, |p| {
                    near(p[2], 15.0) && near(fmath::hypot(p[0], p[1]), 10.0)
                })?,
                2.0,
            )])
        })],
        blended: Some(can),
        then: Then::Cut(|| cylinder([0.0, 0.0, 6.0], 8.0, 10.0)),
        truth: Truth::Volume(can - PI * 64.0 * 9.0),
    });

    rows
}

fn upright_chamfers(b: &Brep, d: f64) -> Result<Vec<BlendAsk>, String> {
    let e = picks(
        b,
        &[
            [-75.0, -30.0, 11.0],
            [75.0, -30.0, 11.0],
            [75.0, 30.0, 11.0],
            [-75.0, 30.0, 11.0],
        ],
    )?;
    Ok(vec![chamfer(e, d)])
}

/// The base's top rim of #24642: its long sides and its right end, at z 8.
fn rim_edges(b: &Brep) -> Result<Vec<EdgeId>, String> {
    edges_where(b, |p| {
        near(p[2], 8.0)
            && ((near(p[1].abs(), 12.0) && p[0] > -20.0 + 1e-6)
                || (p[0] > 20.0 - 1e-6 && near(fmath::hypot(p[0] - 20.0, p[1]), 12.0)))
    })
}

/// The boss's foot of #24642: its half over the base, at z 8.
fn foot_edges(b: &Brep) -> Result<Vec<EdgeId>, String> {
    edges_where(b, |p| {
        near(p[2], 8.0) && p[0] > -20.0 + 1e-6 && near(fmath::hypot(p[0] + 20.0, p[1]), 12.0)
    })
}

/// The drafted square of [`drafted_square`] (`k`, height `h`), its top rim chamfered `d`, and
/// the cavity of a shell `t` inward with the top open: (body, cavity).
///
/// In the section square to a wall, with `s` the inset from the base's edge: the wall is
/// `s = k z`, its normal at `atan k` from the horizontal. The chamfer's feet lie `d` back along
/// the top (`s = k h + d`, `z = h`) and along the wall (`z = h − d / √(1 + k²)`), so its line
/// is `s = k h + d − m (h − z)` with `m = √(1 + k²) + k`. A face of slope `j` moved `t` along
/// its normal moves `t √(1 + j²)` across. The section at `z` is the square of half width
/// `20 − max(insets)`, its area quadratic on each piece between the crossings.
fn drafted_chamfer_truth(k: f64, h: f64, d: f64, t: f64) -> (f64, f64) {
    let m = (1.0 + k * k).sqrt() + k;
    let chamfer = |z: f64| k * h + d - m * (h - z);
    let sq = |s: f64| (2.0 * (20.0 - s)) * (2.0 * (20.0 - s));
    let body = simpson(
        |z| sq((k * z).max(chamfer(z))),
        &[0.0, h - d / (1.0 + k * k).sqrt(), h],
    );
    let (gw, gc) = (t * (1.0 + k * k).sqrt(), t * (1.0 + m * m).sqrt());
    // k z + gw = chamfer(z) + gc
    let cross = (k * h + d - m * h + gc - gw) / (k - m);
    let cavity = simpson(
        |z| sq((k * z + gw).max(chamfer(z) + gc)),
        &[t, cross.clamp(t, h), h],
    );
    (body, cavity)
}

// ---------------------------------------------------------------------------------------------
// Known

/// Rows that do not meet their truth at the scx commit in the module doc.
const KNOWN: &[Known] = &[
    Known {
        case: "14775-rim-chamfer-over-upright-rounds-shell4.5",
        cause: "unsupported: offset_local: the shell cannot delete the junction where the rim \
                chamfer's cones meet the upright rounds (Delete(Junction))",
        row: "I/14775-rim-chamfer-over-upright-rounds-shell4.5",
    },
    Known {
        case: "core3366-rounded-square-rim-chamfer3-shell2",
        cause: "unsupported: offset_local: a chamfer wider than the wall over rounded corners; \
                the shell cannot delete the junction at a cone's end (Delete(Junction))",
        row: "I/core3366-rounded-square-rim-chamfer3-shell2",
    },
    Known {
        case: "core3366-rounded-square-rim-round3-shell2",
        cause: "unsupported: offset_unsupported_blend: a rim round over rounded corners is a \
                chain of blend faces the shell does not offset (Blend, why Chain)",
        row: "I/core3366-rounded-square-rim-round3-shell2",
    },
    Known {
        case: "core3438-concave-ring-law5-outward3",
        cause: "refused, buildable: size_law_not_on_edge: a law on a closed edge has no start \
                vertex, by scx's contract (EdgeLaw::on), so the closed foot circle takes no law",
        row: "I/core3438-concave-ring-law5-outward3",
    },
    Known {
        case: "20446-tee-chord8-shell1",
        cause: "unsupported: offset_unsupported_blend: the chord blend on the saddle edge is not \
                an exact surface the shell offsets (Blend, why NotExact)",
        row: "I/20446-tee-chord8-shell1",
    },
    Known {
        case: "20446-tee-round4-shell1",
        cause: "unsupported: offset_local: the offset round's section on the saddle cannot be \
                certified at the branch's side (Replace(Section, Uncertified))",
        row: "I/20446-tee-round4-shell1",
    },
    Known {
        case: "24642-tangent-boss-rim-and-foot-round2-shell1.5",
        cause: "defect: offset_local: where the rim and the foot rounds meet tangent, the shell \
                reaches a NURBS face its tangency step does not take (Tangency(Unsupported(Nurbs)))",
        row: "I/24642-tangent-boss-rim-and-foot-round2-shell1.5",
    },
    Known {
        case: "24642-tangent-boss-rim-round2-shell1.5",
        cause: "unsupported: offset_unsupported_blend: the rim round running tangent into the \
                boss is a chain of blend faces the shell does not offset (Blend, why Chain)",
        row: "I/24642-tangent-boss-rim-round2-shell1.5",
    },
    Known {
        case: "24642-tangent-boss-foot-round2-shell1.5",
        cause: "unsupported: offset_local: the foot round's offset section is unresolved where \
                it ends tangent on the base's long side (Replace(Section, Unresolved))",
        row: "I/24642-tangent-boss-foot-round2-shell1.5",
    },
];

// ---------------------------------------------------------------------------------------------
// Tests

#[test]
fn the_readme_tray_shells_to_its_closed_form() {
    run(Test::Tray, "shell after blend, the README's tray");
}

#[test]
fn chamfers_thinner_than_an_inward_wall_drop_out_of_the_cavity() {
    run(
        Test::ChamfersDrop,
        "shell after blend, chamfers that drop out (#14775 #17130)",
    );
}

#[test]
fn a_rim_chamfer_over_rounded_upright_edges_shells_to_its_closed_form() {
    run(
        Test::RimOverRounds,
        "shell after blend, rim chamfer over rounds (#14775)",
    );
}

#[test]
fn a_box_rounded_on_all_twelve_edges_shells_closed_and_open() {
    run(
        Test::TwelveRounds,
        "shell after blend, twelve rounds (#16352)",
    );
}

#[test]
fn a_chamfered_or_rounded_rim_shells_with_and_without_a_draft() {
    run(
        Test::ChamferedRim,
        "shell after blend, rim chamfers and drafts (core#3366)",
    );
}

#[test]
fn a_rounded_concave_ring_shells_outward_and_inward() {
    run(
        Test::ConcaveRing,
        "shell after blend, concave ring (core#3438)",
    );
}

#[test]
fn a_pipe_tee_blended_at_its_junction_shells_with_its_ends_open() {
    run(Test::Tee, "shell after blend, pipe tee (#20446)");
}

#[test]
fn a_rim_and_a_tangent_boss_foot_rounded_still_shell() {
    run(
        Test::TangentBoss,
        "shell after blend, tangent boss (#24642)",
    );
}

#[test]
fn a_cut_through_a_round_takes_its_closed_form() {
    run(Test::Cut, "cut after blend (#7559 #10422)");
}

/// Every `KNOWN` entry is well formed (a failing class's tag, a `wrong:` with its volume error,
/// row `I/<recipe id>`) and covers a row; row ids are unique; the truths are finite and their
/// bounds ordered.
#[test]
fn every_known_entry_is_well_formed_and_covers_a_row() {
    let rows = rows();
    let mut ids: Vec<&str> = rows.iter().map(|r| r.id.as_str()).collect();
    ids.sort_unstable();
    let n = ids.len();
    ids.dedup();
    assert_eq!(ids.len(), n, "row ids repeat");
    for r in &rows {
        match r.truth {
            Truth::Volume(v) => assert!(v.is_finite() && v > 0.0, "{}: truth {v}", r.id),
            Truth::Bounds(lo, hi) => {
                assert!(
                    lo.is_finite() && lo > 0.0 && lo < hi,
                    "{}: bounds {lo} {hi}",
                    r.id
                );
            }
        }
    }
    for k in KNOWN {
        let class = Class::FAILING
            .into_iter()
            .find(|c| k.cause.starts_with(&format!("{}:", c.tag())));
        assert!(
            class.is_some(),
            "known {}: no failing class's tag: {}",
            k.case,
            k.cause
        );
        if class == Some(Class::Wrong) {
            assert!(
                k.cause.contains("volume off by"),
                "known {}: no volume error",
                k.case
            );
        }
        assert!(
            k.row.strip_prefix("I/").is_some_and(|s| !s.is_empty()),
            "known {}: row is not I/<recipe id>: {}",
            k.case,
            k.row
        );
        assert!(
            rows.iter().any(|r| k.covers(&r.id)),
            "known {} covers no row",
            k.case
        );
    }
}

/// The closed forms against hand numbers: the issue's own sums where it gives them, worked
/// by hand from the same geometry (#14775's 72157.5 for no chamfer, #17130's 4409.5 and
/// 5152 unchamfered).
#[test]
fn the_closed_forms_meet_hand_numbers() {
    let close = |a: f64, b: f64| assert!((a - b).abs() <= 1e-9 * b.abs(), "{a} against {b}");
    close(150.0 * 60.0 * 22.0 - 141.0 * 51.0 * 17.5, 72157.5);
    close((37.5 * 37.5 - 10.0 * 17.5) * 7.5 - 877.25 * 5.5, 4409.5);
    close((20.0 * 40.0 - 7.5 * 20.0) * 15.0 - 418.0 * 11.0, 5152.0);
    // A rounded rectangle inset past its radius is the sharp one inset.
    close(inset_area(40.0, 30.0, 2.0, 3.0), 34.0 * 24.0);
    // Steiner at r = 0 is the box; a cube rounded to a ball is the ball.
    close(rounded_box(3.0, 4.0, 5.0, 0.0), 60.0);
    close(rounded_box(2.0, 2.0, 2.0, 1.0), 4.0 / 3.0 * PI);
    // The undrafted square's chamfered body: the box less the 4 rim chamfers' prisms (d² / 2
    // along 40 each), the 4 mitred corners' overlaps (∫₀^d u² du = d³ / 3 each) counted once.
    let (body, _) = drafted_chamfer_truth(0.0, 60.0, 3.0, 2.0);
    close(body, 40.0 * 40.0 * 60.0 - 4.0 * 4.5 * 40.0 + 4.0 * 9.0);
    // Simpson and Gauss on a cubic and on ∫₀^{π/2} cos² = π/4.
    close(simpson(|x| x * x * x, &[0.0, 2.0]), 4.0);
    close(
        gauss(|x| fmath::cos(x) * fmath::cos(x), 0.0, PI / 2.0, 16),
        FRAC_PI_4,
    );
}
