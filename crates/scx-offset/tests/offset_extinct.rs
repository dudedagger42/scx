// Written for solidcorex. Apache-2.0.
//! Branches that an inward offset erodes away whole, on bodies with a curved face (the pin's
//! `extinct_branches`, research 88 "offset port slice 10 as built"): a rib or a stepped pad
//! whose opposite walls cross is taken off with its attachment, the rest offset. Each result
//! is checked against its closed-form volume. Before, refused `TopologyChanges`.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces};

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

fn at(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap()
}

fn block(o: [f64; 3], size: [f64; 3]) -> Brep {
    let doc = Document::default();
    scx_make::block(
        &at(o[0], o[1], o[2]),
        size.map(mm),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}

/// A plate 40 x 30 x 10 with `on` united to its top and a hole of radius 3 through it at
/// (30, 15).
fn plate(on: &[Brep]) -> Brep {
    let doc = Document::default();
    let hole = scx_make::cylinder(
        &at(30.0, 15.0, -5.0),
        mm(3.0),
        mm(20.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let b = on.iter().fold(block([0.0; 3], [40.0, 30.0, 10.0]), |b, x| {
        op(&b, x, BooleanOp::Union)
    });
    op(&b, &hole, BooleanOp::Subtract)
}

/// The plate alone offset by `-e`: the block in by `e`, the hole out by `e`.
fn plate_in(e: f64) -> f64 {
    (40.0 - 2.0 * e) * (30.0 - 2.0 * e) * (10.0 - 2.0 * e)
        - PI * (3.0 + e) * (3.0 + e) * (10.0 - 2.0 * e)
}

fn inset(b: &Brep, d: f64) -> Brep {
    let asks: Vec<_> = b.faces().map(|f| (f.id(), mm(d))).collect();
    with_cx(|cx| offset_faces(b, &asks, Join::Extend, cx))
        .unwrap_or_else(|e| panic!("{d}: {e:?}"))
        .body
}

fn close(what: &str, got: f64, want: f64) {
    assert!((got - want).abs() <= 1e-9 * want, "{what}: {got} != {want}");
}

#[test]
fn a_rib_whose_walls_cross_goes_with_its_attachment() {
    // A rib 2 wide, 20 long and 5 high on the plate's top. Inset by 1 its walls meet on one
    // plane (no volume); by 1.5 they have crossed. Either way the plate is left whole on top:
    // its six faces and the hole.
    let b = plate(&[block([5.0, 5.0, 10.0], [2.0, 20.0, 5.0])]);
    for e in [1.0, 1.5] {
        let m = inset(&b, -e);
        close(&format!("{e}"), vol(&m), plate_in(e));
        assert_eq!(class(&m), Class::Solid, "{e}");
        assert_eq!(m.faces().count(), 7, "{e}");
    }
    // Inset by 0.5 the rib is left, 1 wide and 19 long, its foot raised with the top.
    let m = inset(&b, -0.5);
    close("0.5", vol(&m), plate_in(0.5) + 1.0 * 19.0 * 5.0);
    assert_eq!(m.faces().count(), 12);
}

#[test]
fn a_stepped_pad_whose_outer_walls_cross_goes() {
    // Two pads side by side along x, 2 wide each, 3 and 5 high: not convex, but columns along
    // x (the pin's #25010). Inset by 2.5 every wall facing +x crosses every one facing -x.
    let b = plate(&[
        block([5.0, 5.0, 10.0], [2.0, 20.0, 3.0]),
        block([7.0, 5.0, 10.0], [2.0, 20.0, 5.0]),
    ]);
    let m = inset(&b, -2.5);
    close("2.5", vol(&m), plate_in(2.5));
    assert_eq!(class(&m), Class::Solid);
    assert_eq!(m.faces().count(), 7);
}

#[test]
fn two_ribs_go_and_a_wide_pad_stays() {
    // Two thin ribs go; a pad 8 wide is left 5 wide, its foot raised with the top.
    let b = plate(&[
        block([2.0, 5.0, 10.0], [2.0, 20.0, 4.0]),
        block([8.0, 2.0, 10.0], [1.5, 6.0, 4.0]),
        block([12.0, 12.0, 10.0], [8.0, 8.0, 4.0]),
    ]);
    let m = inset(&b, -1.5);
    close("1.5", vol(&m), plate_in(1.5) + 5.0 * 5.0 * 4.0);
    assert_eq!(class(&m), Class::Solid);
    assert_eq!(m.faces().count(), 12);
}
