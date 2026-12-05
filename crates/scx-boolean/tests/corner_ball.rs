// Written for solidcorex. Apache-2.0.
//! The box `[0, 2]^3` against a ball centred on its corner, on an edge's middle and on a
//! face's centre (BO26), each as union, subtraction and intersection, judged against closed
//! forms: volumes and areas by the ball's caps, discs and their segments, and
//! `scx_check::contract` on each result.
//!
//! The ball's poles lie on its frame's z axis. With that axis along z or x, a pole lands on
//! a box edge (the corner case) or on a box face whose plane holds the axis (the edge and
//! face cases), so a section ends at the pole: the pieces either side of it share the
//! pole's collapsed edge and nothing else (the `Defect(Seeds)` BO26 fixes), and the piece
//! round the pole passes it twice, the seam between. A tilted axis keeps the poles off
//! every face, the regular case.
//!
//! The tilted runs are judged like the others (75 §13.72: they were held to building only
//! while their `OnChart` sections had no uv box).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made::{block, sphere};

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

/// The ball's axes: z (poles on z), x (poles on x), and tilted (poles off every face).
const AXES: [([f64; 3], [f64; 3]); 3] = [
    ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
    ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
    ([0.48, 0.6, 0.64], [0.8, -0.6, 0.0]),
];

const OPS: [BooleanOp; 3] = [BooleanOp::Union, BooleanOp::Subtract, BooleanOp::Intersect];

fn cube(doc: Document) -> Brep {
    block(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [Length::from_mm(2.0); 3],
        &doc,
    )
    .unwrap()
    .body
}

fn ball(o: [f64; 3], r: f64, (z, x): ([f64; 3], [f64; 3]), doc: Document) -> Brep {
    sphere(&frame(o, z, x), Length::from_mm(r), &doc)
        .unwrap()
        .body
}

/// The Boolean, checked by `scx_check::contract`; the error as text.
fn try_run(a: &Brep, b: &Brep, op: BooleanOp, doc: Document) -> Result<Brep, String> {
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(a, b, op, &mut cx)
        .map_err(|e| format!("{e:?}"))?
        .body;
    scx_check::contract(&body, &mut cx, Contacts::Refused)
        .map_err(|e| format!("contract {e:?}"))?;
    Ok(body)
}

fn run(a: &Brep, b: &Brep, op: BooleanOp, doc: Document) -> Brep {
    try_run(a, b, op, doc).unwrap_or_else(|e| panic!("{op:?}: {e}"))
}

fn acc() -> RelAccuracy {
    RelAccuracy::new(1e-10).unwrap()
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        acc(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn area(b: &Brep) -> f64 {
    scx_mass::area(
        b,
        acc(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `got` against `want` to 1e-8 relative: a failure's text, if any.
fn near(what: &str, got: f64, want: f64) -> Option<String> {
    ((got - want).abs() > 1e-8 * want.abs().max(1.0))
        .then(|| format!("{what}: {got} against {want}"))
}

/// What the closed forms give for the ball inside the box: its volume, the area of the
/// sphere inside the box, and the area of the box's faces inside the ball.
struct Inside {
    volume: f64,
    sphere: f64,
    faces: f64,
}

/// Checks the three Booleans of the box and the ball against `t`, for each of [`AXES`]:
/// intersection `V` and `S + F`, union `8 + Vb - V` and `(24 - F) + (Sb - S)`, subtraction `8 - V` and `(24 - F) + S`.
#[track_caller]
fn judge(o: [f64; 3], r: f64, t: &Inside) {
    let doc = Document::default();
    let a = cube(doc);
    let (vb, sb) = (4.0 / 3.0 * PI * r * r * r, 4.0 * PI * r * r);
    let mut failed = Vec::new();
    for axes in AXES {
        let b = ball(o, r, axes, doc);
        for op in OPS {
            let what = format!("{o:?} r {r} axes {axes:?} {op:?}");
            let body = match try_run(&a, &b, op, doc) {
                Ok(body) => body,
                Err(e) => {
                    failed.push(format!("{what}: {e}"));
                    continue;
                }
            };
            let (v, s) = match op {
                BooleanOp::Union => (8.0 + vb - t.volume, 24.0 - t.faces + sb - t.sphere),
                BooleanOp::Subtract => (8.0 - t.volume, 24.0 - t.faces + t.sphere),
                BooleanOp::Intersect => (t.volume, t.sphere + t.faces),
            };
            failed.extend(near(&format!("{what} volume"), volume(&body), v));
            failed.extend(near(&format!("{what} area"), area(&body), s));
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// A cap of height `h` on a ball of radius `r`: its volume and its spherical area.
fn cap(r: f64, h: f64) -> (f64, f64) {
    (PI * h * h * (3.0 * r - h) / 3.0, 2.0 * PI * r * h)
}

/// The segment of a disc of radius `r` beyond a chord `d` from its centre.
fn segment(r: f64, d: f64) -> f64 {
    r * r * fmath::acos(d / r) - d * (r * r - d * d).sqrt()
}

/// The defect's case (BO14's probe): the ball of radius 1.2 on the corner (2, 2, 2). An
/// octant of it is inside: `pi r^3 / 6`, an eighth of its sphere, and a quarter disc on
/// each of the three faces at the corner.
#[test]
fn a_ball_on_the_box_s_corner() {
    let r = 1.2;
    judge(
        [2.0, 2.0, 2.0],
        r,
        &Inside {
            volume: PI * r * r * r / 6.0,
            sphere: PI * r * r / 2.0,
            faces: 3.0 * PI * r * r / 4.0,
        },
    );
}

/// A ball of radius 0.9 on the middle of the edge `y = z = 2`: a quarter inside, half a
/// disc on each of the two faces at the edge.
#[test]
fn a_ball_on_an_edge_s_middle() {
    let r = 0.9;
    judge(
        [1.0, 2.0, 2.0],
        r,
        &Inside {
            volume: PI * r * r * r / 3.0,
            sphere: PI * r * r,
            faces: PI * r * r,
        },
    );
}

/// A ball on the middle of the edge `y = z = 2` reaching past the half-width 1 by 0.01:
/// the quarter less a quarter of a cap of height 0.01 at each end (`x = 0`, `x = 2`), the
/// two faces' half discs less half a segment at each end, and a quarter disc of radius
/// `sqrt(r^2 - 1)` on each end face.
#[test]
fn a_ball_on_an_edge_s_middle_past_the_half_width() {
    let r = 1.01;
    let (cv, ca) = cap(r, r - 1.0);
    let seg = segment(r, 1.0);
    judge(
        [1.0, 2.0, 2.0],
        r,
        &Inside {
            volume: PI * r * r * r / 3.0 - cv / 2.0,
            sphere: PI * r * r - ca / 2.0,
            faces: 2.0 * (PI * r * r / 2.0 - seg) + PI * (r * r - 1.0) / 2.0,
        },
    );
}

/// A ball of radius 0.99, just inside the half-width, on the centre of the face `z = 2`:
/// half inside, a whole disc on the face.
#[test]
fn a_ball_on_a_face_s_centre_inside_the_half_width() {
    let r = 0.99;
    judge(
        [1.0, 1.0, 2.0],
        r,
        &Inside {
            volume: 2.0 / 3.0 * PI * r * r * r,
            sphere: 2.0 * PI * r * r,
            faces: PI * r * r,
        },
    );
}

/// A ball of radius 1.01, just past the half-width, on the centre of the face `z = 2`: the
/// half less half a cap at each of the four side faces, the disc less four segments, and a
/// half disc of radius `sqrt(r^2 - 1)` on each side face. Open (75 §13.52): with the axis
/// along x the seam lies on the top face's section and the union's piece wraps.
#[test]
fn a_ball_on_a_face_s_centre_past_the_half_width() {
    let r = 1.01;
    let (cv, ca) = cap(r, r - 1.0);
    let seg = segment(r, 1.0);
    judge(
        [1.0, 1.0, 2.0],
        r,
        &Inside {
            volume: 2.0 / 3.0 * PI * r * r * r - 2.0 * cv,
            sphere: 2.0 * PI * r * r - 2.0 * ca,
            faces: PI * r * r - 4.0 * seg + 2.0 * PI * (r * r - 1.0),
        },
    );
}

/// The corner case twice gives the same body: the same counts, volume and area to the bit.
#[test]
fn the_corner_case_is_deterministic() {
    let doc = Document::default();
    let a = cube(doc);
    let b = ball([2.0; 3], 1.2, AXES[0], doc);
    for op in OPS {
        let (p, q) = (run(&a, &b, op, doc), run(&a, &b, op, doc));
        assert_eq!(
            (p.faces().len(), p.edges().len(), p.vertices().len()),
            (q.faces().len(), q.edges().len(), q.vertices().len())
        );
        assert_eq!(volume(&p).to_bits(), volume(&q).to_bits());
        assert_eq!(area(&p).to_bits(), area(&q).to_bits());
    }
}

/// The ball face of a block joined to a ball (the pin's
/// `an_internal_point_of_a_ball_face_with_a_vertex_lies_on_the_ball`, #19189): its inner
/// point and every scan point lie on the ball, outside the block.
#[test]
fn an_inner_point_of_a_ball_face_with_a_vertex_lies_on_the_ball() {
    let doc = Document::default();
    let block = block(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [Length::from_mm(50.0); 3],
        &doc,
    )
    .unwrap()
    .body;
    let centre = Point3::new(64.0, 25.0, 25.0);
    let b = ball([64.0, 25.0, 25.0], 15.0, AXES[0], doc);
    let body = run(&block, &b, BooleanOp::Union, doc);
    let on_ball = |p: Point3| (p.distance(centre) - 15.0).abs() < 1e-9 && p.x > 50.0;
    let face = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Sphere(_)))
        .unwrap();
    let p = face.inner_point().unwrap();
    assert!(on_ball(p), "{p:?}");
    let uvs = face.record().inner_uvs();
    assert!(!uvs.is_empty());
    for uv in uvs {
        let q = face.surface().point(uv);
        assert!(on_ball(q), "{q:?}");
    }
}

/// A whole ball (the pin's `an_internal_point_of_a_whole_ball_passes_over_the_pole_row`):
/// its inner point lies on it, off both poles.
#[test]
fn an_inner_point_of_a_whole_ball_lies_on_it() {
    let doc = Document::default();
    let centre = Point3::new(64.0, 25.0, 25.0);
    let b = ball([64.0, 25.0, 25.0], 15.0, AXES[0], doc);
    let face = b.faces().next().unwrap();
    let p = face.inner_point().unwrap();
    assert!((p.distance(centre) - 15.0).abs() < 1e-9, "{p:?}");
    assert!((p.z - 25.0).abs() < 15.0 - 1e-6, "{p:?}");
}

/// Each face of a box has an inner point strictly inside it, away from its edges, and no
/// two faces' points lie on one side (the pin's
/// `face_internal_points_lie_inside_each_face_and_honour_cancel`, its box).
#[test]
fn every_face_of_a_box_has_an_inner_point_away_from_its_edges() {
    let doc = Document::default();
    let lo = [1.0, -2.0, 3.0];
    let size = [10.0, 20.0, 30.0];
    let b = block(
        &frame(lo, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        size.map(Length::from_mm),
        &doc,
    )
    .unwrap()
    .body;
    let mut sides = std::collections::BTreeSet::new();
    for face in b.faces() {
        let p = face.inner_point().unwrap();
        let p = [p.x, p.y, p.z];
        let mut on = None;
        for axis in 0..3 {
            let hi = lo[axis] + size[axis];
            if (p[axis] - lo[axis]).abs() < 1e-9 {
                assert!(on.replace((axis, false)).is_none(), "{p:?}");
            } else if (p[axis] - hi).abs() < 1e-9 {
                assert!(on.replace((axis, true)).is_none(), "{p:?}");
            } else {
                assert!(p[axis] > lo[axis] + 1e-6 && p[axis] < hi - 1e-6, "{p:?}");
            }
        }
        assert!(sides.insert(on.unwrap()), "{p:?}");
    }
    assert_eq!(sides.len(), 6);
}
