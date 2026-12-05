// Written for solidcorex. Apache-2.0.
//! Rounds run between two rounds of their own radius (row `PF80`, the pin's #22150
//! `bottom_notch_edges_fillet_at_matching_radius_between_outline_fillets`).
//!
//! A block 36 by 16 by 20 with a notch through it along y in its bottom (x 0 to 16, 6 high,
//! its top corners rounded 2.5). The notch's outline is rounded 1 on the front (y = 0) and the
//! back (y = 16); then the two straight bottom edges of the notch, along y, are rounded 1.
//! Between the outline rounds each new round takes the spandrel `1 - pi/4` per unit length,
//! over 14.
//!
//! Over each outline round's end arc on the bottom face the new round's offset of that round
//! collapses onto its axis, so the true round there is the ball about the one point where its
//! spine meets the axis, tangent to both rounds: an eighth of a ball, `pi/6`, left in each of
//! the four unit corner cubes, `28 (1 - pi/4) + pi/3` taken in all. The pin instead runs the
//! straight rounds' cylinders on to the front and back faces, crossing the outline rounds'
//! cylinders in a sharp groin: each corner keeps their common part, `2/3`, and
//! `24 (1 - pi/4) + 4/3` is taken (the pin's own volume to 2e-10). scx matches the pin here
//! for parity (`bug:equal-radius-round-end-groin`); the ball is row `PF1094`.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment, Sense};
use scx_surface::blend::Section;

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

fn sound(case: &str, b: &Brep) {
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap());
    assert_eq!(report.class, Class::Solid, "{case}: {report:?}");
}

/// The edge of `b` with a curve sample nearest `p`.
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

fn round(b: &Brep, edges: &[EdgeId], r: f64) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(b, &[ask], cx).map(|d| d.done.body))
}

/// The notched block: its profile in x and z, swept from y = 16 to y = 0.
fn notched_block() -> Brep {
    let p = Point2::new;
    let outer = vec![
        Segment::line(p(-10.0, 0.0), p(0.0, 0.0)),
        Segment::line(p(0.0, 0.0), p(0.0, 3.5)),
        Segment::arc(p(2.5, 3.5), p(0.0, 3.5), p(2.5, 6.0), Sense::Reversed),
        Segment::line(p(2.5, 6.0), p(13.5, 6.0)),
        Segment::arc(p(13.5, 3.5), p(13.5, 6.0), p(16.0, 3.5), Sense::Reversed),
        Segment::line(p(16.0, 3.5), p(16.0, 0.0)),
        Segment::line(p(16.0, 0.0), p(26.0, 0.0)),
        Segment::line(p(26.0, 0.0), p(26.0, 20.0)),
        Segment::line(p(26.0, 20.0), p(-10.0, 20.0)),
        Segment::line(p(-10.0, 20.0), p(-10.0, 0.0)),
    ];
    // x along x, the profile's y along z: the frame's normal is -y
    let frame = Frame::new(
        Point3::new(0.0, 16.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    with_cx(|cx| {
        let region = Region::new(outer, Vec::new(), cx.doc.resolution()).unwrap();
        extrude(
            &region,
            &frame,
            Span::new(Length::ZERO, Length::from_mm(16.0)),
            cx,
        )
        .unwrap()
        .body
    })
}

/// #22150: the notch's straight bottom edges rounded 1 between the outline's rounds of 1 build
/// a sound solid, taking the pin's crossing cylinders' volume (the ball's is `PF1094`).
#[test]
fn bottom_notch_edges_round_at_the_outline_rounds_radius() {
    let b = notched_block();
    sound("block", &b);
    let d = 2.5 * (1.0 - core::f64::consts::FRAC_1_SQRT_2);
    let outline = |y: f64| {
        [
            [0.0, y, 1.75],
            [d, y, 6.0 - d],
            [8.0, y, 6.0],
            [16.0 - d, y, 6.0 - d],
            [16.0, y, 1.75],
        ]
    };
    let edges: Vec<EdgeId> = outline(0.0)
        .into_iter()
        .chain(outline(16.0))
        .map(|p| edge_near(&b, p))
        .collect();
    let b = round(&b, &edges, 1.0).unwrap_or_else(|e| panic!("outline: {e:?}"));
    sound("outline", &b);
    let before = vol(&b);
    let bottom = [
        edge_near(&b, [0.0, 8.0, 0.0]),
        edge_near(&b, [16.0, 8.0, 0.0]),
    ];
    let a = round(&b, &bottom, 1.0).unwrap_or_else(|e| panic!("bottom edges: {e:?}"));
    sound("bottom edges", &a);
    let taken = before - vol(&a);
    let want = 24.0 * (1.0 - core::f64::consts::FRAC_PI_4) + 4.0 / 3.0;
    assert!((taken - want).abs() < 1e-8, "taken {taken}, want {want}");
}
