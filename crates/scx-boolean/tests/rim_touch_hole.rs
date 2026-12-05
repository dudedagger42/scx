// Written for solidcorex. Apache-2.0.
//! A blind hole whose rim runs 1e-5 inside a frustum's top rim (#18301, solidcraft): the
//! frustum r 25 at z 0 to r 10 at z 50 less a cylinder r 1.2 from z 40 to z 50 whose axis is
//! 8.79999 out. With the hole's seam lined up with the frustum's, the frustum's seam ruling
//! ends 1e-5 from the hole's wall at the wall's top seam vertex, within the coincidence of the
//! wall's point there and a hair past that of the vertex, by their rounding. The hit is no
//! contact, as the vertex tests decide there, and the hole stays blind: the frustum less the
//! cylinder, in place and turned about the axis.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{cone, cylinder};

fn holed(x: f64, turn: f64) -> Brep {
    let doc = Document::default();
    let mm = Length::from_mm;
    let frustum = cone(&Frame::WORLD, [mm(25.0), mm(10.0)], mm(50.0), &doc)
        .unwrap()
        .body;
    let at = Point3::new(x * fmath::cos(turn), x * fmath::sin(turn), 40.0);
    let f = Frame::new(at, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let hole = cylinder(&f, mm(1.2), mm(10.0), &doc).unwrap().body;
    boolean(
        &frustum,
        &hole,
        BooleanOp::Subtract,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

fn vol(b: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-12).unwrap();
    let (scratch, budget) = (&mut Scratch::new(), &mut Budget::unlimited());
    volume(b, accuracy, scratch, budget, &Stop::new())
        .unwrap()
        .value
}

/// A solid that keeps its contract; its face, edge and vertex counts.
fn solid(b: &Brep) -> [usize; 3] {
    let doc = Document::default();
    let class = scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Import)
        .unwrap()
        .class;
    assert_eq!(class, Class::Solid);
    scx_check::contract(b, &mut PlainCx::new().cx(&doc), Contacts::Refused).unwrap();
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

#[test]
fn a_hole_whose_rim_is_a_hair_inside_the_top_rim_stays_blind() {
    // pi h / 3 (R^2 + R r + r^2) less pi r^2 h.
    let want = PI * 50.0 / 3.0 * (625.0 + 250.0 + 100.0) - PI * 1.2 * 1.2 * 10.0;
    let mut counts = Vec::new();
    for x in [8.79999, 8.7999] {
        for turn in [0.0, PI / 6.0] {
            let b = holed(x, turn);
            counts.push(solid(&b));
            let got = vol(&b);
            assert!(
                (got - want).abs() <= 1e-9 * want,
                "{x} {turn}: {got} vs {want}"
            );
        }
    }
    println!("{counts:?}");
    assert!(counts.windows(2).all(|w| w[0] == w[1]), "{counts:?}");
}
