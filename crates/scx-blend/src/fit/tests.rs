// Written for solidcorex. Apache-2.0.
//! Where the largest size on a blend's faces is bound (#24997).
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use super::{FitKind, largest_size_on_its_faces};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_make::{Span, extrude};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The wall `[0, 30] x [0, 2] x [0, 10]`.
fn wall() -> Brep {
    let doc = Document::default();
    let c = [[0.0, 0.0], [30.0, 0.0], [30.0, 2.0], [0.0, 2.0]];
    let segs = (0..4)
        .map(|i| {
            let (a, b) = (c[i], c[(i + 1) % 4]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    extrude(
        &region,
        &Frame::WORLD,
        Span::new(mm(0.0), mm(10.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    body.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()) - q).length() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id()
}

/// A round 3 on one top edge of the 2-wide wall: its rail on the top runs off at the far top
/// edge (y = 0) at radius 2, and the fit names the top face and a point of that edge.
#[test]
fn the_fit_names_the_face_and_the_boundary_point_its_rail_reaches() {
    let b = wall();
    let e = edge_at(&b, Point3::new(15.0, 2.0, 10.0));
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let (ball, _) = crate::insert::edge_ball(&b, e, 3.0, &mut budget, &stop)
        .unwrap()
        .unwrap();
    let (fit, site) = largest_size_on_its_faces(
        &b,
        e,
        &ball,
        FitKind::Radius,
        3.0,
        [1.0, 1.0],
        &mut budget,
        &stop,
    )
    .unwrap()
    .unwrap();
    assert!((fit - 2.0).abs() < 1e-6, "{fit}");
    let top = b.edge(edge_at(&b, Point3::new(15.0, 0.0, 10.0))).unwrap();
    assert!(top.fins().any(|f| f.face == site.face));
    assert!(b.edge(e).unwrap().fins().any(|f| f.face == site.face));
    let at = site.at.unwrap();
    assert!(at.y.abs() < 1e-9 && (at.z - 10.0).abs() < 1e-9, "{at:?}");
    assert!((0.0..=30.0).contains(&at.x), "{at:?}");
}
