// Written for solidcorex. Apache-2.0.
//! The round of a fin's top on a tube with rounded roots (the pin's #19476), where it reaches
//! past the fin's sides (`PF770`). The round is made by two Booleans, and the second meets a
//! curve that touches the fin's top at a corner: the intersector cuts that curve twice there
//! and leaves a scrap of half a micron beside the vertex, which is the vertex and no section.
//! The volume added is Simpson's rule on the torus over the fin's top, to 1e-12.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

const TUBE: f64 = 10.0;
const FIN: f64 = 0.62;
const TOP: f64 = 55.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The edge that passes nearest `q`.
fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            for i in 0..=1000 {
                let t = interval.min() + interval.length() * f64::from(i) / 1000.0;
                let d = (curve.point(t) - q).length();
                if d < best.0 {
                    best = (d, Some(e.id()));
                }
            }
        }
    }
    best.1.unwrap()
}

fn rounded(body: &Brep, at: &[Point3]) -> Brep {
    let ask = BlendAsk {
        edges: at.iter().map(|&q| edge_at(body, q)).collect(),
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    };
    run(|cx| blend(body, &[ask], cx)).unwrap().done.body
}

fn vol(b: &Brep) -> f64 {
    let (mut s, mut budget) = (Scratch::new(), Budget::unlimited());
    let acc = RelAccuracy::new(1e-12).unwrap();
    volume(b, acc, &mut s, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// The fin 6 by [`FIN`] on the tube with its side at `y0`, its roots rounded 1, then its top.
fn tops(y0: f64, adds: f64) {
    let at = Frame::new(
        Point3::new(9.0, y0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let body = run(|cx| {
        let tube = scx_make::cylinder(&Frame::WORLD, mm(TUBE), mm(75.0), cx).unwrap();
        let fin = scx_make::block(&at, [mm(6.0), mm(FIN), mm(TOP)], cx).unwrap();
        boolean(&tube.body, &fin.body, BooleanOp::Union, cx).unwrap()
    })
    .body;
    let on = |y: f64, z: f64| Point3::new((TUBE * TUBE - y * y).sqrt(), y, z);
    let rooted = rounded(&body, &[on(y0 + FIN, 30.0), on(y0, 30.0)]);
    let done = rounded(&rooted, &[on(y0 + 0.2, TOP)]);
    let got = vol(&done) - vol(&rooted);
    assert!((got - adds).abs() < 1e-6, "{got} against {adds}");
    run(|cx| {
        let report = scx_check::check(&done, cx, Scope::Import).unwrap();
        assert_eq!(report.class, Class::Solid, "{report:?}");
        scx_check::contract(&done, cx, Contacts::Refused).unwrap();
    });
    // the union's crease with the torus is certified, as the pin's explicit graphs are
    assert!(scx_brep::op::sampled_warnings(&done).is_empty());
}

#[test]
fn a_fin_top_round_past_the_fins_sides() {
    tops(-0.31, 0.294_011_371_694_618_5);
}

#[test]
fn a_fin_top_round_with_the_tubes_seam_elsewhere() {
    tops(2.0, 0.306_186_766_947_705_9);
}
