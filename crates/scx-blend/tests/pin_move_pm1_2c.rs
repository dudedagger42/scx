// Written for solidcorex. Apache-2.0.
//! The blend regression scenario of the pin move to solidcore 3f041184c1 (research 80
//! `PM1-2c as built`), against a closed form.
//!
//! - #22743 (#21941): one edge of a sphere's rim rounded alone, the sphere centred on a
//!   plate's face square to x or y, as a nub or a socket. Each rim edge's round builds a sound
//!   solid and adds or takes off its share of the whole rim's ring: the ring's closed form
//!   times the edge's turn about the sphere's centre over a whole turn.
//! - #19065: chamfers on a cube's four vertical and four top edges, in either order and with
//!   the top setback before, at and past where the vertical chamfers' short top edges
//!   collapse, against the pin's inclusion-exclusion closed forms.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{PI, TAU};
use scx_brep::op::PlainCx;

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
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
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The sphere of radius `r` about the origin on a plate `5 r` square and `r` thick whose face
/// is the plane square to axis `axis` (0 = x, 1 = y) through the origin, the plate on that
/// axis' `side`; a nub (`Union`) or a socket (`Subtract`).
fn sphere_on_plate(r: f64, axis: usize, side: f64, op: BooleanOp) -> Brep {
    let doc = Document::default();
    let w = 5.0 * r;
    let mut o = [-w / 2.0; 3];
    o[axis] = if side > 0.0 { 0.0 } else { -r };
    let mut size = [w; 3];
    size[axis] = r;
    let plate = scx_make::block(
        &Frame::new(
            Point3::new(o[0], o[1], o[2]),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        size.map(mm),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let ball = scx_make::sphere(&Frame::WORLD, mm(r), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    with_cx(|cx| boolean(&plate, &ball, op, cx)).unwrap().body
}

/// The ring a round of radius `f` fills (or takes off) where a ball of radius `r` meets a
/// plane through its centre: between the plane, the ball and the torus whose tube touches
/// both, its centre circle of radius `rho = sqrt((r + f)² - f²)` at height `f`, touching the
/// ball at height `zt = f r / (r + f)`. Each slice is the annulus from the ball out to the
/// tube's inner side.
fn ring(r: f64, f: f64) -> f64 {
    let rho = ((r + f) * (r + f) - f * f).sqrt();
    let zt = f * r / (r + f);
    let circle = |t: f64| t / 2.0 * (f * f - t * t).sqrt() + f * f / 2.0 * fmath::asin(t / f);
    PI * (2.0 * r * f * zt + f * zt * zt - 2.0 * rho * (circle(zt - f) - circle(-f)))
}

/// The rim's edges, each with its turn about the axis over a whole turn: the edges whose
/// points all lie on the circle of radius `r` in the plane square to `axis`.
fn rim(b: &Brep, r: f64, axis: usize) -> Vec<(EdgeId, f64)> {
    let (u, v) = [(1, 2), (0, 2)][axis];
    let at = |p: Point3| {
        let c = [p.x, p.y, p.z];
        (c[axis], c[u], c[v])
    };
    let mut out = Vec::new();
    for e in b.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let n = 512;
        let pts: Vec<(f64, f64, f64)> = (0..=n)
            .map(|i| {
                at(curve.point(interval.min() + interval.length() * f64::from(i) / f64::from(n)))
            })
            .collect();
        if !pts
            .iter()
            .all(|&(w, a, c)| w.abs() < 1e-9 && (fmath::hypot(a, c) - r).abs() < 1e-9)
        {
            continue;
        }
        let mut turn = 0.0;
        for pair in pts.windows(2) {
            let (a0, a1) = (
                fmath::atan2(pair[0].2, pair[0].1),
                fmath::atan2(pair[1].2, pair[1].1),
            );
            let mut d = a1 - a0;
            if d > PI {
                d -= TAU;
            } else if d < -PI {
                d += TAU;
            }
            turn += d;
        }
        out.push((e.id(), turn.abs() / TAU));
    }
    out
}

/// #22743: each edge of the rim rounded alone builds a sound solid, adding (nub) or taking
/// off (socket) its share of the ring. The shares cover the whole rim. The rim's vertices are
/// the sphere's poles, where collapsed edges end on the sphere beside the rim (row `PF974`):
/// the cap there passes over them, its spoke on the sphere is the plane's cut of it, and the
/// pole's use in the sphere's loop is mended to the spoke's meridian.
#[test]
fn one_edge_of_a_rim_through_a_spheres_poles_rounds_alone() {
    let (r, f) = (0.975, 0.3);
    let whole = ring(r, f);
    for (axis, side, op) in [
        (1, 1.0, BooleanOp::Union),
        (1, -1.0, BooleanOp::Union),
        (0, 1.0, BooleanOp::Union),
        (0, -1.0, BooleanOp::Union),
        (1, 1.0, BooleanOp::Subtract),
        (1, -1.0, BooleanOp::Subtract),
        (0, 1.0, BooleanOp::Subtract),
        (0, -1.0, BooleanOp::Subtract),
    ] {
        let b = sphere_on_plate(r, axis, side, op);
        let edges = rim(&b, r, axis);
        let total: f64 = edges.iter().map(|e| e.1).sum();
        assert!(
            (total - 1.0).abs() < 1e-9,
            "axis {axis}, side {side}, {op:?}: the rim's edges {edges:?}"
        );
        let before = vol(&b);
        for (edge, share) in edges {
            let case = format!("axis {axis}, plate on {side}, {op:?}, rim edge {edge:?} ({share})");
            let ask = BlendAsk {
                edges: vec![edge],
                size: Size::Radius(mm(f)),
                section: Section::Circle,
            };
            let got = with_cx(|cx| blend(&b, &[ask], cx))
                .unwrap_or_else(|e| panic!("{case}: {e:?}"))
                .done
                .body;
            let class = with_cx(|cx| scx_check::check(&got, cx, Scope::Import).unwrap().class);
            assert_eq!(class, Class::Solid, "{case}");
            let sign = if op == BooleanOp::Union { 1.0 } else { -1.0 };
            let want = sign * whole * share;
            let changed = vol(&got) - before;
            assert!(
                (changed - want).abs() <= 1e-9 * before + 1e-12,
                "{case}: the volume changed by {changed}, not {want}"
            );
        }
    }
}

/// The straight edge of `b` through `p`, between its ends (a chamfer shortens its neighbours).
fn edge_through(b: &Brep, p: [f64; 3]) -> EdgeId {
    let p = Point3::new(p[0], p[1], p[2]);
    b.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let (a, z) = (curve.point(interval.min()), curve.point(interval.max()));
                let m = curve.point(interval.min() + 0.5 * interval.length());
                let along = (z - a).normalized();
                along.is_some_and(|u| {
                    (p - a).cross(u.as_vec()).length() < 1e-9
                        && (m - a).cross(u.as_vec()).length() < 1e-9
                        && (p - a).dot(u.as_vec()) > 0.0
                        && (z - p).dot(u.as_vec()) > 0.0
                })
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap_or_else(|| panic!("no edge through {p:?}"))
        .id()
}

fn chamfered(b: &Brep, at: &[[f64; 3]], d: f64) -> Brep {
    let ask = BlendAsk {
        edges: at.iter().map(|&p| edge_through(b, p)).collect(),
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    };
    with_cx(|cx| blend(b, &[ask], cx))
        .unwrap_or_else(|e| panic!("chamfer {d}: {e:?}"))
        .done
        .body
}

const VERTICAL: [[f64; 3]; 4] = [
    [0.0, 0.0, 10.0],
    [20.0, 0.0, 10.0],
    [0.0, 20.0, 10.0],
    [20.0, 20.0, 10.0],
];
const TOP: [[f64; 3]; 4] = [
    [10.0, 0.0, 20.0],
    [10.0, 20.0, 20.0],
    [0.0, 10.0, 20.0],
    [20.0, 10.0, 20.0],
];

/// The 20 mm cube's vertical edges chamfered 2 and its top edges `s`: the four vertical
/// prisms remove 160, and each slice of the top takes four strips from the octagon, so
/// `7840 - 32 s² - 4 s³ / 3` up to `s = 1`, where the vertical chamfers' short top edges
/// collapse; past it the top chamfers meet on the vertical ones and each corner's three-way
/// overlap gives back `8 (s - 1)³ / 3` (the pin's derivation), so 7704 at `s = 2`.
fn chamfered_cube(s: f64) -> f64 {
    let past = (s - 1.0).max(0.0);
    7840.0 - 32.0 * s * s - 4.0 * s * s * s / 3.0 + 8.0 * past * past * past / 3.0
}

/// Builds the cube's chamfer `steps` in order and holds it to `chamfered_cube(s)`.
fn holds_chamfered_cube(first: &str, steps: [([[f64; 3]; 4], f64); 2], s: f64) {
    let doc = Document::default();
    let mut b = scx_make::block(&Frame::WORLD, [mm(20.0); 3], &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    for (at, d) in &steps {
        b = chamfered(&b, at, *d);
    }
    let class = with_cx(|cx| scx_check::check(&b, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid, "{first} first, s {s}");
    let (got, want) = (vol(&b), chamfered_cube(s));
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "{first} first, s {s}: {got} vs {want}"
    );
}

/// #19065: the top and vertical chamfers of a cube build in either order (at 2 and 2), and
/// with the top setback before and at the collapse of the vertical chamfers' short top
/// edges, each a sound solid of the closed form's volume.
#[test]
fn top_and_vertical_chamfers_on_a_cube_build_in_either_order() {
    holds_chamfered_cube("top", [(TOP, 2.0), (VERTICAL, 2.0)], 2.0);
    for s in [0.5, 1.0] {
        holds_chamfered_cube("vertical", [(VERTICAL, 2.0), (TOP, s)], s);
    }
}

/// #19065 past the collapse: the top chamfers meet on the vertical ones. Built in two turns,
/// the meeting top chamfers apart (research 88 `PF7/PF9 as built`); at once, the setback past
/// the short edge is too large (`TooLarge`, fits 1).
#[test]
fn top_chamfers_past_the_vertical_chamfers_short_edges_build() {
    for s in [1.2, 1.5, 2.0] {
        holds_chamfered_cube("vertical", [(VERTICAL, 2.0), (TOP, s)], s);
    }
}
