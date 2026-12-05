// Written for solidcorex. Apache-2.0.
//! The pin's consumed-rib and boss shells (solidcore#2350 tests, the pin's `spurs` repair
//! after `coincident_opposites`), each against its closed form:
//!
//! - #18239, #22783, #25011: a 2 x 2 x 2 square boss on a 20 x 20 x 10 block shelled closed at
//!   half its width, a hair under, and below.
//! - #25011: a 4.8 cube on a 60 x 40 x 25 block, turned about its own vertical axis, shelled
//!   closed at half its width wherever it stands.
//! - #16307: the rib with a radius-2 round, shelled open at the bottom past half its width.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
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
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

fn up(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn block(o: [f64; 3], s: [f64; 3]) -> Brep {
    scx_make::block(
        &up(o),
        s.map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}

fn rel(got: f64, want: f64) -> f64 {
    (got - want).abs() / want.abs()
}

/// `b` turned by `degrees` about the vertical line through `at`.
fn turned(b: &Brep, at: [f64; 3], degrees: f64) -> Brep {
    let at = Point3::new(at[0], at[1], at[2]);
    let map = Affine::rotation(at, Vec3::new(0.0, 0.0, 1.0), degrees.to_radians()).unwrap();
    let mut d = b.clone().into_draft();
    let doc = Document::default();
    d.transform(&map, &doc).unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The body shelled by the wall `t` inward, open at `open`, graded against `want` within the
/// relative error `within`.
fn shelled(
    case: &str,
    body: &Brep,
    open: &[FaceId],
    t: f64,
    want: f64,
    within: f64,
    fails: &mut Vec<String>,
) {
    match with_cx(|cx| shell(body, open, mm(-t), Join::Extend, cx)) {
        Err(e) => fails.push(format!("{case}: {e:?}")),
        Ok(done) => {
            let (got, class) = (vol(&done.body), class(&done.body));
            if class != Class::Solid || rel(got, want) > within {
                fails.push(format!("{case}: {class:?}, {got} vs {want}"));
            }
        }
    }
}

/// #18239, #22783, #25011: a 2 x 2 x 2 square boss on a 20 x 20 x 10 block, shelled closed. At
/// a wall of 1 the boss's opposite sides' offsets meet on one plane (half its width): it holds
/// no cavity and the cavity is the block's alone, 18 x 18 x 8. A wall 5e-8 thinner would
/// leave the boss a cavity 1e-7 wide, within the body's tolerance, so the boss stays solid as
/// at 1: `(20 - 2t)^2 (10 - 2t)`. At 0.9 the boss keeps its 0.2 x 0.2 x 2 cavity.
#[test]
fn a_square_boss_inset_by_half_its_width_stays_solid() {
    let body = op(
        &block([-10.0, -10.0, 0.0], [20.0, 20.0, 10.0]),
        &block([-1.0, -1.0, 10.0], [2.0; 3]),
        BooleanOp::Union,
    );
    let mut fails = Vec::new();
    for t in [1.0, 1.0 - 5e-8] {
        let want = 4008.0 - (20.0 - 2.0 * t) * (20.0 - 2.0 * t) * (10.0 - 2.0 * t);
        shelled(&format!("wall {t}"), &body, &[], t, want, 1e-9, &mut fails);
    }
    let want = 4008.0 - (18.2 * 18.2 * 8.2 + 0.2 * 0.2 * 2.0);
    shelled("wall 0.9", &body, &[], 0.9, want, 1e-9, &mut fails);
    assert!(fails.is_empty(), "{fails:#?}");
}

/// #25011: a 60 x 40 x 25 block with a 4.8 cube on top, turned about its vertical axis through
/// its centre at x = `at`, shelled closed at 2.4, half the cube's width: the cube holds no
/// cavity wherever it stands, so the cavity is the block's alone, 55.2 x 35.2 x 20.2.
#[test]
fn a_turned_square_boss_inset_by_half_its_width_stays_solid_wherever_it_stands() {
    let want = 60_110.592 - 55.2 * 35.2 * 20.2;
    let mut cases: Vec<(f64, f64)> = [0.0, 1.0, 2.0, 3.0, 5.0, 7.5, 10.0, 15.0, 20.0, 25.0]
        .into_iter()
        .map(|at| (at, 45.0))
        .collect();
    cases.extend([10.0, 30.0, 60.0, 90.0].map(|angle| (0.0, angle)));
    let mut fails = Vec::new();
    for (at, angle) in cases {
        let pad = turned(
            &block([at - 2.4, -2.4, 25.0], [4.8; 3]),
            [at, 0.0, 25.0],
            angle,
        );
        let body = op(
            &block([-30.0, -20.0, 0.0], [60.0, 40.0, 25.0]),
            &pad,
            BooleanOp::Union,
        );
        let case = format!("cube at x = {at} turned {angle}");
        shelled(&case, &body, &[], 2.4, want, 1e-8, &mut fails);
    }
    assert!(fails.is_empty(), "{fails:#?}");
}

fn edge_at(body: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    let (d, e) = body
        .edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                Some(((curve.point(interval.mid()) - q).length(), e.id()))
            }
            EdgeShape::Collapsed => None,
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap();
    assert!(d < 1e-6, "no edge at {q:?}");
    e
}

/// The plane face at `z`, facing along z.
fn floor_at(b: &Brep, z: f64) -> FaceId {
    b.faces()
        .find(|f| match f.surface() {
            Surface::Plane(s) => {
                s.frame().z().as_vec().z.abs() > 1.0 - 1e-12
                    && (s.frame().origin().z - z).abs() < 1e-9
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
        .unwrap()
}

/// #16307: a 20 mm cube with its edge at x = 0, z = 20 rounded 2, cut down to z = 14 beyond
/// x = 2, leaving a 2 wide rib with a quarter round on top: 20 (20 * 14 + 2 * 4 + pi). Shelled
/// open at the bottom by 1 or 2, half the rib's width or more, the rib holds no cavity and
/// the cavity is the base's alone, `(20 - 2t)^2 (14 - t)`.
#[test]
fn a_rounded_rib_shelled_past_half_its_width_loses_its_cavity() {
    let cube = block([0.0; 3], [20.0; 3]);
    let edge = edge_at(&cube, [0.0, 10.0, 20.0]);
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Radius(mm(2.0)),
        section: Section::Circle,
    };
    let rounded = with_cx(|cx| blend(&cube, &[ask], cx)).unwrap().done.body;
    let body = op(
        &rounded,
        &block([2.0, -1.0, 14.0], [20.0, 22.0, 8.0]),
        BooleanOp::Subtract,
    );
    let input = 5760.0 + 20.0 * PI;
    assert!(rel(vol(&body), input) < 1e-9, "{}", vol(&body));
    let bottom = floor_at(&body, 0.0);
    let mut fails = Vec::new();
    for t in [1.0, 2.0] {
        let want = input - (20.0 - 2.0 * t) * (20.0 - 2.0 * t) * (14.0 - t);
        shelled(
            &format!("wall {t}"),
            &body,
            &[bottom],
            t,
            want,
            1e-9,
            &mut fails,
        );
    }
    assert!(fails.is_empty(), "{fails:#?}");
}
