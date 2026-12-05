// Written for solidcorex. Apache-2.0.
//! A cone whose apex lies on a cylinder's wall, its axis along a ruling of that wall (a
//! weld wrap's corner cone against its bead, PF1032). The cone's face runs to its apex, so
//! its uv box, a rounded-out enclosure, ends a few ulps past the apex, where the cone has no
//! points and its NURBS image refuses: the pair was refused `Unresolved` at the apex. The
//! window the intersector reads is cut back to the apex ([`scx_surface::one_period`]).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cone, Surface, one_period};
use scx_testkit::bodies::made::{cone, cylinder};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn frame(o: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::Z,
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

/// `op`'s result volume (none of an empty result), the result held to the contract.
fn run(a: &Brep, b: &Brep, op: BooleanOp) -> f64 {
    let doc = Document::default();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(a, b, op, &mut cx)
        .unwrap_or_else(|e| panic!("{op:?}: {e:?}"))
        .body;
    if body.faces().next().is_none() {
        return 0.0;
    }
    scx_check::contract(&body, &mut cx, Contacts::Radial)
        .unwrap_or_else(|e| panic!("{op:?}: contract {e:?}"));
    scx_mass::volume(
        &body,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The window cut: a box a few ulps past a cone's apex is cut back to it, and a box short of
/// it is kept.
#[test]
fn a_cone_box_past_its_apex_is_cut_back_to_it() {
    let c = Cone::new(
        frame([8.0, 0.0, 0.0], [0.0, -1.0, 0.0]),
        mm(5.0),
        -core::f64::consts::FRAC_PI_4,
        Sense::Forward,
    )
    .unwrap();
    let s = Surface::from(c);
    let ParamDomain::AtMost { to: apex, .. } = s.domain().v else {
        panic!("{:?}", s.domain());
    };
    let past = Extent2d::from_bounds(
        -3.469_446_951_953_615e-16,
        0.0,
        0.25,
        apex + 2.0 * f64::EPSILON * apex,
    )
    .unwrap();
    let cut = one_period(&s, past);
    assert_eq!(cut.y_interval().max(), apex);
    assert_eq!(cut.y_interval().min(), 0.0);
    assert!(s.to_nurbs(&cut).is_ok());
    let short = Extent2d::from_bounds(0.0, 0.0, 0.25, 0.5 * apex).unwrap();
    assert_eq!(one_period(&s, short), short);
}

/// A cone touching a cylinder of radius 8 about the z axis at its apex only: its base,
/// radius 5, 5 out along `+x` (or leaning up or round) from the apex `(8, 0, 5)` on the
/// wall, so it opens away from the wall at 45 degrees and the two solids share that one
/// point. Each operation builds a solid, the union is both, the intersection empty and
/// each difference its first operand.
#[test]
fn a_cone_touching_a_cylinders_wall_with_its_apex_is_cut() {
    let doc = Document::default();
    let (va, vb) = (
        core::f64::consts::PI * 64.0 * 10.0,
        core::f64::consts::PI * 25.0 * 5.0 / 3.0,
    );
    let a = cylinder(&frame([0.0; 3], [1.0, 0.0, 0.0]), mm(8.0), mm(10.0), &doc)
        .unwrap()
        .body;
    for axis in [[1.0, 0.0, 0.0], [0.8, 0.0, 0.6], [0.8, 0.6, 0.0]] {
        let base = [8.0 + 5.0 * axis[0], 5.0 * axis[1], 5.0 + 5.0 * axis[2]];
        let f = Frame::new(
            Point3::new(base[0], base[1], base[2]),
            Vec3::new(-axis[0], -axis[1], -axis[2]),
            Vec3::Z.cross(Vec3::new(axis[0], axis[1], axis[2])) + Vec3::new(0.0, 0.0, axis[0]),
        )
        .unwrap();
        let b = cone(&f, [mm(5.0), mm(0.0)], mm(5.0), &doc).unwrap().body;
        for (what, got, want) in [
            ("a + b", run(&a, &b, BooleanOp::Union), va + vb),
            ("a & b", run(&a, &b, BooleanOp::Intersect), 0.0),
            ("a - b", run(&a, &b, BooleanOp::Subtract), va),
            ("b - a", run(&b, &a, BooleanOp::Subtract), vb),
        ] {
            assert!(
                (got - want).abs() <= 1e-9 * va,
                "{axis:?} {what}: {got} against {want}"
            );
        }
    }
}
