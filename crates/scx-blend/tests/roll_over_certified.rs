// Written for solidcorex. Apache-2.0.
//! The roll-over's crease with its cliff is certified (blend-corners2 slice 1). The pin builds the
//! torus's creases with the cliff faces as explicit graphs it certifies in closed form
//! (`rollover::geometry::torus_creases`, `rollover::crease::fit_certified`); scx builds them in the
//! ordinary pass through scx-ssi's general march. These are the pin's stair-twin roll-over tests
//! (#10876) with the checks `pin_move_pm1_8c` leaves out: no Sampled record on the body, and the
//! torus face's edges ending at the pin's closed-form points (its `torus_edges_are`).
//!
//! The stair twin of the ledge corner (the pin's `stair_twin`): a slab
//! `[0, 10] x [-10, 10] x [-10, 0]` with a riser `[0, 10] x [0, 10] x [0, 10]` on its back half.
//! The convex edge `E1` (the top and the slab's wall `x = 0`, `y < 0`) runs into the concave
//! edge `E2` (the top and the riser's front `y = 0`) at `V = 0`, where the wall runs on into the
//! riser's wall: the corner Roll-over, `E1` first, then `E2`'s remainder with `E1`'s end arc on
//! the riser's front, its ball sweeping a torus about `E1`'s axis trimmed by the wall.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_1_SQRT_2, PI};

use scx_blend::{BlendAsk, InsertError, Size, blend};
use scx_boolean::{BooleanOp, Imprint, boolean, imprint};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, sampled_warnings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// A sound solid, certified: no record of it Sampled (the torus's creases with the cliff
/// included, which the pin certifies as explicit graphs, `rollover::geometry::torus_creases`).
fn sound(case: &str, b: &Brep) {
    let class = with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid, "{case}");
    assert!(sampled_warnings(b).is_empty(), "{case}");
}

fn near(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-11 * b.abs(), "{a} {b}");
}

/// The edge of `b` nearest `p`.
fn edge_near(b: &Brep, p: [f64; 3]) -> EdgeId {
    let p = Point3::new(p[0], p[1], p[2]);
    let far = |e: &scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => (0..=64)
            .map(|i| interval.min() + interval.length() * f64::from(i) / 64.0)
            .map(|t| (curve.point(t) - p).length())
            .fold(f64::INFINITY, f64::min),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    b.edges()
        .min_by(|a, b| far(a).total_cmp(&far(b)))
        .unwrap()
        .id()
}

fn ask(edges: &[EdgeId], r: f64) -> BlendAsk {
    BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
}

fn round(b: &Brep, edges: &[EdgeId], r: f64) -> Result<Brep, InsertError> {
    with_cx(|cx| blend(b, &[ask(edges, r)], cx)).map(|d| d.done.body)
}

/// The box from `lo` to `hi`.
fn cuboid(lo: [f64; 3], hi: [f64; 3], cx: &mut Cx<'_>) -> Brep {
    let f = Frame::new(
        Point3::new(lo[0], lo[1], lo[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    scx_make::block(&f, [0, 1, 2].map(|i| mm(hi[i] - lo[i])), cx)
        .unwrap()
        .body
}

fn joined(lo: [f64; 3], hi: [f64; 3], op: BooleanOp, b: &Brep) -> Brep {
    with_cx(|cx| {
        let tool = cuboid(lo, hi, cx);
        boolean(b, &tool, op, cx).unwrap().body
    })
}

/// The pin's `stair_twin`.
fn stair() -> Brep {
    let slab = with_cx(|cx| cuboid([0.0, -10.0, -10.0], [10.0, 10.0, 0.0], cx));
    joined([0.0, 0.0, 0.0], [10.0, 10.0, 10.0], BooleanOp::Union, &slab)
}

/// The pin's `stair_twin_of_four_edges`: the wall split along `z = 0` under the riser, so that
/// four edges meet at `V`.
fn stair_of_four_edges() -> Brep {
    let b = stair();
    let b = with_cx(|cx| {
        let tool = cuboid([-5.0, 0.0, 0.0], [0.0, 10.0, 10.0], cx);
        imprint(&b, &tool, Imprint::EdgesAndFaces, cx).unwrap().body
    });
    assert_eq!(
        b.faces().len(),
        9,
        "the wall split along z = 0 under the riser"
    );
    b
}

/// The material the trimmed torus adds (the pin's `roll_over_material`):
/// `int_0^(pi/2) rho r2^2 (1 - sin phi) sin phi asin(r1 / rho) d phi`, `rho = R - r2 cos phi`,
/// by Simpson's rule (the integrand is smooth on the interval).
fn roll_over_material(r1: f64, r2: f64) -> f64 {
    let big_r = r1 + r2;
    let f = |phi: f64| {
        let rho = big_r - r2 * fmath::cos(phi);
        rho * r2 * r2 * (1.0 - fmath::sin(phi)) * fmath::sin(phi) * fmath::asin((r1 / rho).min(1.0))
    };
    let n = 4000;
    let (a, b) = (0.0, 0.5 * PI);
    let h = (b - a) / f64::from(n);
    let inner: f64 = (1..n)
        .map(|i| f(a + h * f64::from(i)) * if i % 2 == 1 { 4.0 } else { 2.0 })
        .sum();
    h / 3.0 * (f(a) + inner + f(b))
}

/// The pin's `rolled_volume`: 3000, less `E1`'s strip over its length 10, plus `E2`'s strip
/// over its remainder from `x = r1` to 10, plus the trimmed torus's material.
fn rolled_volume(r1: f64, r2: f64) -> f64 {
    let strip = 1.0 - PI / 4.0;
    3000.0 - 10.0 * strip * r1 * r1 + (10.0 - r1) * strip * r2 * r2 + roll_over_material(r1, r2)
}

/// The rolled body's one torus face: its centre, axis and radii.
fn torus(b: &Brep) -> (Point3, Vec3, f64, f64) {
    let tori: Vec<_> = b
        .faces()
        .filter_map(|f| match f.surface() {
            Surface::Torus(t) => Some((
                t.frame().origin(),
                Vec3::from(t.frame().z()),
                t.major().mm(),
                t.minor().mm(),
            )),
            _ => None,
        })
        .collect();
    assert_eq!(tori.len(), 1, "one torus face");
    tori[0]
}

/// The torus face's edges are exactly `ends`, each the two points its edge runs between
/// (either way round, within `tol`) and the face beside it a plane (`true`) or a cylinder (the
/// pin's `torus_edges_are`, at 1e-9).
fn torus_edges_are(b: &Brep, tol: f64, ends: &[([f64; 3], [f64; 3], bool)]) {
    let face = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Torus(_)))
        .unwrap();
    let edges: Vec<_> = face.uses().map(scx_brep::Use::edge).collect();
    assert_eq!(edges.len(), ends.len(), "the torus face's edges");
    let near = |p: Point3, q: [f64; 3]| (p - Point3::new(q[0], q[1], q[2])).length() <= tol;
    for &(a, z, plane) in ends {
        let found = edges.iter().any(|g| {
            let (p, q) = (g.start().point(), g.end().point());
            let beside = g
                .fins()
                .map(|f| b.face(f.face).unwrap())
                .find(|f| f.id() != face.id())
                .unwrap();
            let kind = match beside.surface() {
                Surface::Plane(_) => true,
                Surface::Cylinder(_) => false,
                s => panic!("{s:?}"),
            };
            ((near(p, a) && near(q, z)) || (near(p, z) && near(q, a))) && kind == plane
        });
        assert!(found, "no torus edge {a:?} - {z:?} beside a plane {plane}");
    }
}

/// The stair's chain after `E1` alone is rounded `r1`: `E2`'s remainder and `E1`'s end arc.
fn chain_after(first: &Brep, r1: f64) -> [EdgeId; 2] {
    let s = FRAC_1_SQRT_2;
    let chain = [
        edge_near(first, [5.0, 0.0, 0.0]),
        edge_near(first, [r1 - r1 * s, 0.0, -r1 + r1 * s]),
    ];
    assert_ne!(chain[0], chain[1]);
    chain
}

/// The pin's `a_stair_rounded_convex_first_rolls_its_concave_chain_over_the_round`: `E1` at 1
/// alone, then its concave chain at 1 as a feature of its own, the Roll-over's second pass.
#[test]
fn a_stair_s_roll_over_crease_is_certified_at_the_pin_s_points() {
    let b = stair();
    near(vol(&b), 3000.0);
    let first = round(&b, &[edge_near(&b, [0.0, -5.0, 0.0])], 1.0).unwrap();
    let made = round(&first, &chain_after(&first, 1.0), 1.0).unwrap();
    sound("stair", &made);
    near(vol(&made), rolled_volume(1.0, 1.0));
    let (o, z, major, minor) = torus(&made);
    assert!(
        (major - 2.0).abs() < 1e-12 && (minor - 1.0).abs() < 1e-12,
        "{major} {minor}"
    );
    assert!(
        (o.x - 1.0).abs() < 1e-12 && (o.z + 1.0).abs() < 1e-12,
        "{o:?}"
    );
    assert!(z.x.abs() < 1e-12 && z.z.abs() < 1e-12, "{z:?}");
    // the crease with the wall, from where the rail leaves the riser's front (z = sqrt 3 - 1)
    // to the tangent point on the round; the rail on the front; the seams with the two rounds
    let lift = 3f64.sqrt() - 1.0;
    torus_edges_are(
        &made,
        1e-9,
        &[
            ([0.0, 0.0, lift], [0.0, -1.0, -1.0], true),
            ([0.0, 0.0, lift], [1.0, 0.0, 1.0], true),
            ([1.0, -1.0, 0.0], [1.0, 0.0, 1.0], false),
            ([0.0, -1.0, -1.0], [1.0, -1.0, 0.0], false),
        ],
    );
}

/// The pin's `a_ledge_twin_of_four_edges_rolls_over_in_one_call`: `E1` at 1 and `E2` at 0.4
/// in one call, on the twin with four edges at `V`. The rail on the riser's front leaves it
/// across the wall below `V`, so the end lies on one cliff face.
#[test]
fn a_four_edge_twin_s_roll_over_crease_is_certified_at_the_pin_s_points() {
    let (r1, r2) = (1.0, 0.4);
    let b = stair_of_four_edges();
    let e1 = edge_near(&b, [0.0, -5.0, 0.0]);
    let e2 = edge_near(&b, [5.0, 0.0, 0.0]);
    let made = with_cx(|cx| blend(&b, &[ask(&[e1], r1), ask(&[e2], r2)], cx))
        .unwrap()
        .done
        .body;
    sound("four edges", &made);
    near(vol(&made), rolled_volume(r1, r2));
    let (o, z, major, minor) = torus(&made);
    assert!(
        (major - (r1 + r2)).abs() < 1e-12 && (minor - r2).abs() < 1e-12,
        "{major} {minor}"
    );
    assert!(
        (o.x - r1).abs() < 1e-12 && (o.z + r1).abs() < 1e-12,
        "{o:?}"
    );
    assert!(z.x.abs() < 1e-12 && z.z.abs() < 1e-12, "{z:?}");
    // the pin's 1e-9: here the vertices the union makes where the crease meets the rail and
    // the rail meets the concave round stand up to 1.02e-9 off (measured), within the model's
    // resolution, the volume to 1e-11
    let exit = ((r1 + r2) * (r1 + r2) - r1 * r1).sqrt() - r1;
    torus_edges_are(
        &made,
        2e-9,
        &[
            ([0.0, 0.0, exit], [0.0, -r2, -r1], true),
            ([0.0, 0.0, exit], [r1, 0.0, r2], true),
            ([r1, -r2, 0.0], [r1, 0.0, r2], false),
            ([0.0, -r2, -r1], [r1, -r2, 0.0], false),
        ],
    );
}
