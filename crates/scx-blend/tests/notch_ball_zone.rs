// Written for solidcorex. Apache-2.0.
//! A ball as wide as a face it rolls on, its zone open at an end of the edge (row `PF952`,
//! the pin's `ball_zone_open_at_an_end`, #18190).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, InsertError, PlanError, Size, TraceError, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment, Sense};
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
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The edge of `b` whose curve passes nearest `p` at its middle.
fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let p = Point3::new(p[0], p[1], p[2]);
    let d = |e: &scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => (curve.point(interval.mid()) - p).length(),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    b.edges().min_by(|a, b| d(a).total_cmp(&d(b))).unwrap().id()
}

/// An r 1.85 rod 20 long notched by an r 0.5 disc centred on the rod's surface, at
/// (0, -1.85), from z = 5 to 15.
fn notched_rod() -> Brep {
    let p = Point2::new;
    with_cx(|cx| {
        let res = cx.doc.resolution();
        let circle = |c: Point2, r: f64| {
            Region::new(vec![Segment::circle(c, r, Sense::Forward)], Vec::new(), res).unwrap()
        };
        let rod = extrude(
            &circle(p(0.0, 0.0), 1.85),
            &Frame::WORLD,
            Span::new(mm(0.0), mm(20.0)),
            cx,
        )
        .unwrap()
        .body;
        let disc = extrude(
            &circle(p(0.0, -1.85), 0.5),
            &Frame::WORLD,
            Span::new(mm(5.0), mm(15.0)),
            cx,
        )
        .unwrap()
        .body;
        boolean(&rod, &disc, BooleanOp::Subtract, cx).unwrap().body
    })
}

fn round(b: &Brep, edges: &[EdgeId], r: f64) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(b, &[ask], cx)).map(|d| d.done.body)
}

/// #18190: the notch's floor and roof edges are arcs that end on the rod's side. Rounded at
/// the notch's own radius, the ball's centre stays on the notch's axis and it touches the
/// floor (roof) at the one point below it, which lies on the rod's side: the round's ends in
/// the side run down to that point, so it would take the whole floor. Refused as a collapsed
/// offset before the march, naming a radius below 0.5 (open), at which it builds.
#[test]
fn a_round_at_a_notch_s_radius_ending_on_a_side_through_its_axis_names_the_size_below() {
    let b = notched_rod();
    let before = vol(&b);
    let edges = [
        edge_at(&b, [0.0, -1.35, 5.0]),
        edge_at(&b, [0.0, -1.35, 15.0]),
    ];
    let fits = match round(&b, &edges, 0.5) {
        Err(InsertError::Plan(PlanError::Trace {
            cause: TraceError::OffsetCollapses { fits, .. },
            ..
        })) => fits,
        other => panic!("{other:?}"),
    };
    assert!((0.49..0.5).contains(&fits), "{fits}");
    let made = round(&b, &edges, fits).unwrap_or_else(|e| panic!("{fits}: {e:?}"));
    let class = with_cx(|cx| scx_check::check(&made, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
    assert!(vol(&made) > before);
}
