// Written for solidcorex. Apache-2.0.
//! Pin fillets case `16654-fillet-tube-joint-across-a-chamfer-crease-r1`, row `PF994`: a
//! round along a slanted tube's joint on a cylinder's side, where the joint's ends lie on the
//! crease into the cylinder's top chamfer.
//!
//! A cylinder of radius 25 and height 60 on the `z` axis, its seam at 0.6131 radians from
//! `x`, with its top edge chamfered 10; a tube of radius 6 from `(0, 0, 37.5)` along
//! `(2, 0, 1) / sqrt 5` for 40, its seam at 0.6131 radians from `y` about its axis; their
//! union, and the joint rounded 1. Both seams lie away from the joint, but the cylinder's
//! seam ends on the crease where the chamfer cone's seam ends, so the open round's seam turn
//! (pin #24782) lifts it off that vertex onto the crease's arc (`seam::lift`).
//!
//! What the pin's route leaves on the corpus's copy of this part, the open round's seam turn
//! put back and each corner between a side edge and its continuation deleted, is checked by
//! the fillets corpus (`#16`). scx refuses the round on the part as scx builds it here
//! (`RunOut` at the end on the cone, on main too, not looked into here), so here the part
//! serves the join alone.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::collections::BTreeSet;
use std::sync::Arc;

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::Scope;
use scx_curve::Curve;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

/// The seams' angle, radians, from the case.
const SEAM: f64 = 0.6131;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn blended(b: &Brep, edges: Vec<EdgeId>, size: Size, section: Section) -> Brep {
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    with_cx(|cx| blend(b, &[ask], cx))
        .unwrap_or_else(|e| panic!("{e:?}"))
        .done
        .body
}

/// The face on a cylinder of `radius`.
fn cylinder_face(b: &Brep, radius: f64) -> FaceId {
    b.faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - radius).abs() < 1e-9))
        .map(scx_brep::Face::id)
        .unwrap()
}

/// The input: the chamfered cylinder and the tube, united.
fn part() -> Brep {
    let doc = Document::default();
    let (s, c) = fmath::sin_cos(SEAM);
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
    let big = made::cylinder(&frame, mm(25.0), mm(60.0), &doc)
        .unwrap()
        .body;
    let top: Vec<EdgeId> = big
        .edges()
        .filter(|e| {
            e.ends()
                .iter()
                .all(|&v| (big.vertex(v).unwrap().point().z - 60.0).abs() < 1e-9)
        })
        .filter(|e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Circle(_),
                    ..
                }
            )
        })
        .map(scx_brep::Edge::id)
        .collect();
    let big = blended(
        &big,
        top,
        Size::Chamfer(Chamfer::Equal(mm(10.0))),
        Section::Chord,
    );
    let a = Vec3::new(2.0, 0.0, 1.0) * (1.0 / 5.0_f64.sqrt());
    let (y, z) = (Vec3::new(0.0, 1.0, 0.0), Vec3::new(-a.z, 0.0, a.x));
    let frame = Frame::new(Point3::new(0.0, 0.0, 37.5), a, y * c + z * s).unwrap();
    let tube = made::cylinder(&frame, mm(6.0), mm(40.0), &doc)
        .unwrap()
        .body;
    with_cx(|cx| boolean(&big, &tube, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The joint: the edge between the two cylinders.
fn joint(b: &Brep) -> EdgeId {
    let (big, tube) = (cylinder_face(b, 25.0), cylinder_face(b, 6.0));
    let on: Vec<EdgeId> = b
        .edges()
        .filter(|e| {
            let faces: Vec<FaceId> = e.fins().map(|f| f.face).collect();
            faces.contains(&big) && faces.contains(&tube)
        })
        .map(scx_brep::Edge::id)
        .collect();
    let [edge] = on[..] else {
        panic!("one joint, not {on:?}")
    };
    edge
}

/// `Draft::join_curves_at` (row PF994): the joint cut in two, and its second piece's curve
/// replaced by that piece's own trimmed copy (the same points on the same parameters, but
/// another NURBS curve, so `join_edges_at` leaves the pair), joins back into one edge: the
/// vertex gone, the joint's points again, `check` clean, the part's volume.
#[test]
fn a_joint_cut_in_two_on_different_curves_joins_back() {
    let body = part();
    let e = joint(&body);
    let EdgeShape::Curve {
        curve: whole,
        interval,
    } = body.edge(e).unwrap().shape().clone()
    else {
        panic!("the joint has no curve")
    };
    let Curve::Nurbs(n) = &whole else {
        panic!("the joint is not NURBS: {whole:?}")
    };
    let mut d = body.edit();
    let (v, second) = d.split_edge(e, interval.mid()).unwrap();
    let g = d.edge_mut(second).unwrap();
    let EdgeShape::Curve { interval: iv, .. } = g.shape.clone() else {
        panic!("the piece has no curve")
    };
    let copy = Curve::Nurbs(Arc::new(n.trimmed(iv).unwrap()));
    assert_ne!(copy, whole);
    g.shape = EdgeShape::Curve {
        curve: copy,
        interval: iv,
    };
    assert!(d.join_edges_at(v, &BTreeSet::new()).is_err());
    let join = d.join_curves_at(v, &Document::default()).unwrap();
    assert_eq!((join.survivor, join.absorbed, join.vertex), (e, second, v));
    let b = d.finish(&Document::default()).unwrap().0;
    let report = with_cx(|cx| scx_check::check(&b, cx, Scope::Full)).unwrap();
    assert!(report.list.is_empty(), "{report:?}");
    let counts = |b: &Brep| [b.faces().count(), b.edges().count(), b.vertices().count()];
    assert_eq!(counts(&b), counts(&body));
    let EdgeShape::Curve {
        curve: joined,
        interval: over,
    } = b.edge(e).unwrap().shape()
    else {
        panic!("the joined edge has no curve")
    };
    assert_eq!(over, &interval);
    for i in 0..=16 {
        let t = interval.min() + interval.length() * f64::from(i) / 16.0;
        let gap = (joined.point(t) - whole.point(t)).length();
        assert!(gap <= 1e-12, "{t}: {gap}");
    }
    let (before, after) = (vol(&body), vol(&b));
    assert!(
        (before - after).abs() <= 1e-9 * before,
        "{before} vs {after}"
    );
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
