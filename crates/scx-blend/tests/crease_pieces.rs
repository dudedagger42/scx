// Written for solidcorex. Apache-2.0.
//! Crease trims the pin needed two piece tests for (its `trim_at_creases`), against closed
//! forms. The pin trims a round's sheet at the creases and classifies each piece by a probe
//! point; it tests a probe for lying too near the piece's own creases (#19696, #23791) and a
//! piece end for stopping short of a shallow crossing of a hole's rim (#23430). Here the round's
//! region is taken away by one Boolean ([`scx_blend`]'s crease trim), which classifies no
//! sheet pieces, so neither test has a twin: these are the pin's cases, built here.
//!
//! - #23288: a 100 cube less a radius 25 hole through its middle, a top edge rounded 25
//!   (the rail touches the rim), 25.1 (it just crosses it) and 26.
//! - #19696: a block hollowed to a closed void, notched through its top wall into the void,
//!   its top outline rounded with mitred turns: the round runs past the slab over the void
//!   and is trimmed there. It builds the same at every scale, and on a long thin plate.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_4, PI};

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn block(lo: [f64; 3], size: [f64; 3], doc: Document) -> Brep {
    let frame = Frame::new(
        Point3::new(lo[0], lo[1], lo[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    made::block(&frame, size.map(Length::from_mm), &doc)
        .unwrap()
        .body
}

fn subtract(a: &Brep, b: &Brep, doc: Document) -> Brep {
    boolean(a, b, BooleanOp::Subtract, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The edge whose curve passes through `q` at its middle.
fn edge_at(body: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}");
    best.1.unwrap()
}

/// `edges` rounded `r`: the result's volume and face count, checked a solid.
fn round(body: &Brep, edges: Vec<EdgeId>, r: f64, doc: Document) -> (f64, usize) {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    let done = blend(body, &[ask], &mut PlainCx::new().cx(&doc))
        .unwrap()
        .done
        .body;
    let report = scx_check::check(&done, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "radius {r}");
    let v = volume(
        &done,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    (v, done.faces().count())
}

fn within(v: f64, want: f64, rel: f64) {
    assert!((v - want).abs() <= rel * want, "{v} vs {want}");
}

/// #23288 (pin `issue_23288_fillet_past_center_hole`): the cube from (-50, -50, 0) to
/// (50, 50, 100) less the hole of radius 25 about the z axis, its top edge at y = 50
/// rounded `r`. The volume is the cube less the hole, less the round's straight section
/// `100 r^2 (1 - pi/4)`, plus the part of that section inside the hole (taken twice
/// otherwise): 0 at 25, where the rail touches the rim; at 26 the integral
/// `int_24^25 2 sqrt(625 - y^2) (26 - sqrt(26^2 - (y - 24)^2)) dy`, and the same at 25.1
/// from 24.9 (the pin's values, by Simpson's rule on 400 000 steps). Faces: the cube's six,
/// the hole and the round.
#[test]
fn a_round_that_crosses_a_hole_through_its_face_is_trimmed_at_the_hole() {
    let doc = Document::default();
    let cube = block([-50.0, -50.0, 0.0], [100.0; 3], doc);
    let frame = Frame::new(
        Point3::new(0.0, 0.0, -1.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let drill = made::cylinder(&frame, Length::from_mm(25.0), Length::from_mm(102.0), &doc)
        .unwrap()
        .body;
    let holed = subtract(&cube, &drill, doc);
    let top = edge_at(&holed, [0.0, 50.0, 100.0]);
    for (r, inside) in [
        (25.0, 0.0),
        (25.1, 0.000_013_570_6),
        (26.0, 0.041_311_116_5),
    ] {
        let (v, faces) = round(&holed, vec![top], r, doc);
        let want = 1e6 - PI * 625.0 * 100.0 - 100.0 * r * r * (1.0 - FRAC_PI_4) + inside;
        within(v, want, 1e-10);
        assert_eq!(faces, 8, "radius {r}");
    }
}

/// The volume a mitred round `r` of a top outline takes off past its faces where the top is
/// a slab `d < r` thick over the void, along a run `a` (the notch's back edge) and its two
/// inner corners (the pin's `past_the_slab`). Over a top point at plan distance t from the
/// outline the round drops the top by `g(t) = r - sqrt(r^2 - (r - t)^2)`, the slab's depth
/// `d` where `g(t) > d`, `t < t0 = r - u0`, `u0 = sqrt(r^2 - c^2)`, `c = r - d`. The level
/// sets there have length `a + 4t`, so the round takes `E = int_0^t0 (g - d)(a + 4t) dt` more
/// than the slab holds: with `A = a + 4r`,
/// `E = c A (r - u0) - 2 c^3 - A (r^2 asin(c / r) - u0 c) / 2 + 4 c^3 / 3`.
fn past_the_slab(r: f64, d: f64, a: f64) -> f64 {
    let c = r - d;
    let u0 = (r * r - c * c).sqrt();
    let big = a + 4.0 * r;
    c * big * (r - u0) - 2.0 * c * c * c - big * (r * r * fmath::asin(c / r) - u0 * c) / 2.0
        + 4.0 * c * c * c / 3.0
}

/// The volume a mitred round `r` takes off a top outline of length `l0` with six convex and
/// two reflex right-angled turns, every wall under it upright and deep: the length at plan
/// distance t is `l0 - 8t`, so `l0 r^2 (1 - pi/4) - 8 r^3 (5/6 - pi/4)`.
fn mitred_outline(r: f64, l0: f64) -> f64 {
    l0 * r * r * (1.0 - FRAC_PI_4) - 8.0 * r * r * r * (5.0 / 6.0 - FRAC_PI_4)
}

/// A box `size` at `lo` hollowed to `wall` thick walls round a closed void, less the box
/// `notch` (its corner and size), its top outline (the edges through `middles`) rounded `r`.
fn notched_hollow(
    lo: [f64; 3],
    size: [f64; 3],
    wall: f64,
    notch: [[f64; 3]; 2],
    middles: &[[f64; 3]; 8],
    r: f64,
) -> (f64, usize) {
    let doc = Document::default();
    let outer = block(lo, size, doc);
    let void = block(lo.map(|x| x + wall), size.map(|x| x - 2.0 * wall), doc);
    let body = subtract(
        &subtract(&outer, &void, doc),
        &block(notch[0], notch[1], doc),
        doc,
    );
    let edges = middles.iter().map(|&m| edge_at(&body, m)).collect();
    round(&body, edges, r, doc)
}

/// #19696 (pin `a_round_past_a_slab_over_a_hollow_builds_at_every_scale`): a 60 x 40 x 25
/// block hollowed to 2.4 walls, a 4.8 x 4.8 notch 12.5 deep centred on its top's +y edge,
/// the top outline rounded 2.8, all scaled by s. The notch's back edge and inner corners lie
/// under a 2.4 slab over the void: the round runs past the slab's underside there and is
/// trimmed. The pin refused at half size and below (a probe of a piece near its own crease).
/// `V0 = 60 40 25 - 55.2 35.2 20.2 - 4.8 2.4 12.5`, less [`mitred_outline`] (`l0 = 204.8`),
/// plus [`past_the_slab`], each by s^3. Faces: bottom, top, five outer sides, the notch's
/// sides and floor, eight rounds and the void's six: 23.
#[test]
fn a_round_past_a_slab_over_a_void_builds_at_every_scale() {
    let v0 = 60.0 * 40.0 * 25.0 - 55.2 * 35.2 * 20.2 - 4.8 * 2.4 * 12.5;
    let want = v0 - mitred_outline(2.8, 204.8) + past_the_slab(2.8, 2.4, 4.8);
    for s in [2.0, 1.0, 0.75, 0.7, 0.5, 0.1] {
        let top = 25.0 * s;
        let middles = [
            [0.0, -20.0 * s, top],
            [30.0 * s, 0.0, top],
            [-30.0 * s, 0.0, top],
            [-16.2 * s, 20.0 * s, top],
            [16.2 * s, 20.0 * s, top],
            [0.0, 17.6 * s, top],
            [-2.4 * s, 18.8 * s, top],
            [2.4 * s, 18.8 * s, top],
        ];
        let (v, faces) = notched_hollow(
            [-30.0 * s, -20.0 * s, 0.0],
            [60.0 * s, 40.0 * s, 25.0 * s],
            2.4 * s,
            [[-2.4 * s, 17.6 * s, 12.5 * s], [4.8 * s, 4.8 * s, 12.5 * s]],
            &middles,
            2.8 * s,
        );
        within(v, want * s * s * s, 1e-12);
        assert_eq!(faces, 23, "scale {s}");
    }
}

/// #19696 (pin `a_round_past_a_slab_over_a_hollow_builds_on_a_long_thin_plate`): the same
/// corner at a tenth of its size on a 1000 x 200 x 1 plate (walls 0.24, notch 0.48 x 0.48
/// 0.5 deep, r 0.28). `V0 = 1000 200 1 - 999.52 199.52 0.52 - 0.48 0.24 0.5`, less the
/// mitred outline (`l0 = 2400.48`), plus [`past_the_slab`]. Faces: 23.
#[test]
fn a_round_past_a_slab_over_a_void_builds_on_a_long_thin_plate() {
    let middles = [
        [0.0, -100.0, 1.0],
        [500.0, 0.0, 1.0],
        [-500.0, 0.0, 1.0],
        [-250.12, 100.0, 1.0],
        [250.12, 100.0, 1.0],
        [0.0, 99.76, 1.0],
        [-0.24, 99.88, 1.0],
        [0.24, 99.88, 1.0],
    ];
    let (v, faces) = notched_hollow(
        [-500.0, -100.0, 0.0],
        [1000.0, 200.0, 1.0],
        0.24,
        [[-0.24, 99.76, 0.5], [0.48, 0.48, 0.5]],
        &middles,
        0.28,
    );
    let v0 = 1000.0 * 200.0 * 1.0 - 999.52 * 199.52 * 0.52 - 0.48 * 0.24 * 0.5;
    within(
        v,
        v0 - mitred_outline(0.28, 2400.48) + past_the_slab(0.28, 0.24, 0.48),
        1e-12,
    );
    assert_eq!(faces, 23);
}
