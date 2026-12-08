// Written for solidcorex. Apache-2.0.
//! A round whose support or end face is a NURBS surface, made by `blend` and taken off by
//! `scx_local::blend::remove`, back to the body before blending: the pin's fillet removal
//! takes a fillet off any four neighbours, continuing a NURBS one past its domain
//! (`blend/fillet_removal.rs`, `intersect_tangent_surfaces`, `grow_face`). Each NURBS face is
//! the exact image of a plane or cylinder, so the volume before blending is the truth.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::sync::Arc;

use scx_blend::{BlendAsk, Blended, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_local::blend::{Identified, NotAFillet, Recognised, RoundKind, identify, remove};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn block() -> Brep {
    let f = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    made::block(&f, [mm(10.0); 3], &Document::default())
        .unwrap()
        .body
}

/// A wall along `y = 0` running on into a quarter cylinder of radius 5 about `(10, 5)`,
/// closed by two lines, `h` high.
fn line_and_arc(h: f64) -> Brep {
    let doc = Document::default();
    let segs = vec![
        Segment::line(Point2::new(0.0, 0.0), Point2::new(10.0, 0.0)),
        Segment::arc(
            Point2::new(10.0, 5.0),
            Point2::new(10.0, 0.0),
            Point2::new(15.0, 5.0),
            Sense::Forward,
        ),
        Segment::line(Point2::new(15.0, 5.0), Point2::new(0.0, 5.0)),
        Segment::line(Point2::new(0.0, 5.0), Point2::new(0.0, 0.0)),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(h)), &doc)
        .unwrap()
        .body
}

/// The edge whose curve passes nearest `q` at its middle.
fn edge_at(body: &Brep, q: Point3) -> EdgeId {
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

/// The face whose surface passes through `q`.
fn face_on(body: &Brep, q: Point3) -> FaceId {
    let mut on = body.faces().filter(|f| {
        f.surface()
            .invert(q, None, None, &mut Budget::unlimited(), &Stop::new())
            .is_ok_and(|i| i.foot().distance < 1e-9)
    });
    let f = on.next().unwrap().id();
    assert!(on.next().is_none(), "two faces through {q:?}");
    f
}

/// The body with face `f`'s surface replaced by its NURBS image over the face's box.
fn as_nurbs(body: &Brep, f: FaceId) -> Brep {
    let face = body.face(f).unwrap();
    // A whole turn's box may pass its period by rounding: held to one turn.
    let b = face.uv_box().unwrap();
    let d = face.surface().domain();
    let held = |dom: &scx_num::domain::ParamDomain, e: scx_num::extent1d::Extent1d| match *dom {
        scx_num::domain::ParamDomain::Periodic { period, .. } if e.length() > period => {
            scx_num::extent1d::Extent1d::new(e.min(), e.min() + period).unwrap()
        }
        _ => e,
    };
    let over = scx_num::extent2d::Extent2d::from_intervals(
        held(&d.u, b.x_interval()),
        held(&d.v, b.y_interval()),
    );
    let image = face.surface().to_nurbs(&over).unwrap();
    let mut draft = body.clone().into_draft();
    draft.face_mut(f).unwrap().surface = Surface::Nurbs(Arc::new(image));
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

fn rounded(body: &Brep, edge: EdgeId, r: f64) -> Blended {
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(body, &[ask], cx)).unwrap()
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

/// `edge` of `body` rounded at `r` and the round taken off: the body's volume and face
/// count again, a solid, the same bytes on a second run.
fn round_trip(body: &Brep, edge: EdgeId, r: f64) {
    let got = rounded(body, edge, r);
    let out = &got.done.body;
    let f = got.made[0].face();
    let chain = match with_cx(|cx| identify(out, f, cx)).unwrap() {
        Recognised::Found(c) => c,
        Recognised::NotRecognised { why } => panic!("{why:?}"),
    };
    assert_eq!(chain.faces(), &[f]);
    let done = with_cx(|cx| remove(out, std::slice::from_ref(&chain), cx)).unwrap();
    let want = vol(body);
    let v = vol(&done.body);
    assert!((v - want).abs() <= 1e-9 * want, "{v} != {want}");
    assert_eq!(done.body.faces().len(), body.faces().len());
    let report = with_cx(|cx| scx_check::check(&done.body, cx, Scope::Import)).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    let again = with_cx(|cx| remove(out, &[chain], cx)).unwrap();
    assert_eq!(
        scx_record::encode(&done.body).unwrap(),
        scx_record::encode(&again.body).unwrap()
    );
}

#[test]
fn a_round_on_a_nurbs_top_comes_off_to_the_block() {
    let b = block();
    let b = as_nurbs(&b, face_on(&b, p(5.0, 5.0, 10.0)));
    round_trip(&b, edge_at(&b, p(5.0, 0.0, 10.0)), 2.0);
}

#[test]
fn a_round_ending_on_a_nurbs_face_comes_off_to_the_block() {
    let b = block();
    let b = as_nurbs(&b, face_on(&b, p(0.0, 5.0, 5.0)));
    round_trip(&b, edge_at(&b, p(5.0, 0.0, 10.0)), 2.0);
}

#[test]
fn a_round_on_a_nurbs_cylinder_comes_off_to_the_sharp_upright() {
    let b = line_and_arc(4.0);
    let wall = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    let b = as_nurbs(&b, wall);
    round_trip(&b, edge_at(&b, p(15.0, 5.0, 2.0)), 1.0);
}

/// The round of `edge` of `body` at `r`, its face put as its NURBS image: read by the pin's
/// sampled test (`identify_fillet`) and taken off, back to `body`.
fn nurbs_round_comes_off(body: &Brep, edge: EdgeId, r: f64) -> scx_local::blend::FilletChain {
    let got = rounded(body, edge, r);
    let f = got.made[0].face();
    let out = as_nurbs(&got.done.body, f);
    let chain = match with_cx(|cx| identify(&out, f, cx)).unwrap() {
        Recognised::Found(c) => c,
        Recognised::NotRecognised { why } => panic!("{why:?}"),
    };
    assert_eq!(chain.faces(), &[f]);
    assert_eq!(chain.kinds(), &[RoundKind::Nurbs]);
    assert_eq!(chain.how(), Identified::Sampled);
    assert_eq!(chain.owed(), Some(Owed::FilletRibs));
    let done = with_cx(|cx| remove(&out, std::slice::from_ref(&chain), cx)).unwrap();
    let want = vol(body);
    let v = vol(&done.body);
    assert!((v - want).abs() <= 1e-9 * want, "{v} != {want}");
    assert_eq!(done.body.faces().len(), body.faces().len());
    let report = with_cx(|cx| scx_check::check(&done.body, cx, Scope::Import)).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    chain
}

#[test]
fn a_nurbs_round_on_a_block_is_read_and_comes_off() {
    let b = block();
    nurbs_round_comes_off(&b, edge_at(&b, p(5.0, 0.0, 10.0)), 2.0);
}

#[test]
fn a_nurbs_round_on_a_cylinder_s_rim_is_read_and_comes_off() {
    let b = line_and_arc(4.0);
    nurbs_round_comes_off(&b, edge_at(&b, p(15.0, 5.0, 2.0)), 1.0);
}

/// A NURBS face whose edges meet its neighbours at an angle has no rails: not a round.
#[test]
fn a_nurbs_top_is_no_round() {
    let b = block();
    let top = face_on(&b, p(5.0, 5.0, 10.0));
    let b = as_nurbs(&b, top);
    match with_cx(|cx| identify(&b, top, cx)).unwrap() {
        Recognised::NotRecognised { why } => assert_eq!(why, NotAFillet::NoRails),
        Recognised::Found(c) => panic!("{c:?}"),
    }
}

/// An upright cylinder, radius 5 and 4 high, its top rim rounded at 1 (a torus ring), then
/// the face on `q` put as its NURBS image: the ring comes off to the sharp cylinder.
fn ring_with_nurbs_side(q: Point3) {
    let body = made::cylinder(&Frame::WORLD, mm(5.0), mm(4.0), &Document::default())
        .unwrap()
        .body;
    let got = rounded(&body, edge_at(&body, p(-5.0, 0.0, 4.0)), 1.0);
    let ring = got.made[0].face();
    let out = as_nurbs(&got.done.body, face_on(&got.done.body, q));
    let chain = match with_cx(|cx| identify(&out, ring, cx)).unwrap() {
        Recognised::Found(c) => c,
        Recognised::NotRecognised { why } => panic!("{why:?}"),
    };
    assert!(chain.closed());
    let done = with_cx(|cx| remove(&out, std::slice::from_ref(&chain), cx)).unwrap();
    let want = core::f64::consts::PI * 25.0 * 4.0;
    let v = vol(&done.body);
    assert!((v - want).abs() <= 1e-9 * want, "{v} != {want}");
    assert_eq!(done.body.faces().len(), body.faces().len());
    let report = with_cx(|cx| scx_check::check(&done.body, cx, Scope::Import)).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
}

#[test]
fn a_ring_on_a_nurbs_top_comes_off_to_the_sharp_cylinder() {
    ring_with_nurbs_side(p(0.0, 0.0, 4.0));
}

// ---- A tube's rim round, circular and G2, taken off (SolidCraft 0.58.0 report) ------------
//
// Stand-in from a SolidCraft 0.58.0 report: Delete Face on a G2 round around the inner top
// rim of a threaded tube was refused (`removal_not_exact: TangentSurfacesDoNotMeet`). The
// tube is OD 30, ID 22, 20 high; the sharp tube's volume, `pi (15^2 - 11^2) 20 = 2080 pi`,
// is the truth for every row. The bore's rim and the outer rim, each with a circular and a
// G2 round of 2. At this branch's base all three rows are refused by `remove` (the bore rows
// `MeetsOtherFaces`, the outer G2 row `PatchIntersectsFace`), so they are ignored as open.

/// The tube: radius 15 less a through bore of radius 11, 20 high.
fn tube() -> Brep {
    use crate::suite::bodies::{combine, cylinder_at};
    let outer = cylinder_at([0.0; 3], 15.0, 20.0).unwrap();
    let bore = cylinder_at([0.0, 0.0, -1.0], 11.0, 22.0).unwrap();
    combine(&outer, &bore, scx_boolean::BooleanOp::Subtract).unwrap()
}

/// The closed edge of `body` on the circle of radius `rho` about the z axis at height `z`.
fn rim(body: &Brep, rho: f64, z: f64) -> EdgeId {
    let on =
        |q: Point3| (q.z - z).abs() < 1e-6 && (scx_num::fmath::hypot(q.x, q.y) - rho).abs() < 1e-6;
    let mut found = body.edges().filter(|e| match e.shape() {
        EdgeShape::Curve { curve, interval } => {
            on(curve.point(interval.min())) && on(curve.point(interval.mid()))
        }
        EdgeShape::Collapsed => false,
    });
    let edge = found
        .next()
        .unwrap_or_else(|| panic!("no rim at r {rho}, z {z}"))
        .id();
    assert!(found.next().is_none(), "two rims at r {rho}, z {z}");
    edge
}

/// The tube's rim at radius `rho` rounded 2 with `section`, the round taken off: the sharp
/// tube's volume and face count again, a solid.
fn tube_rim_comes_off(rho: f64, section: Section) {
    let body = tube();
    let want = core::f64::consts::PI * (225.0 - 121.0) * 20.0;
    let v0 = vol(&body);
    assert!(
        (v0 - want).abs() <= 1e-9 * want,
        "the tube measures {v0}, not {want}"
    );
    let ask = BlendAsk {
        edges: vec![rim(&body, rho, 20.0)],
        size: Size::Radius(mm(2.0)),
        section,
    };
    let got = with_cx(|cx| blend(&body, &[ask], cx)).unwrap();
    let out = &got.done.body;
    let f = got.made[0].face();
    let chain = match with_cx(|cx| identify(out, f, cx)).unwrap() {
        Recognised::Found(c) => c,
        Recognised::NotRecognised { why } => panic!("{why:?}"),
    };
    assert!(chain.closed());
    let done = with_cx(|cx| remove(out, std::slice::from_ref(&chain), cx)).unwrap();
    let v = vol(&done.body);
    assert!((v - want).abs() <= 1e-9 * want, "{v} != {want}");
    assert_eq!(done.body.faces().len(), body.faces().len());
    let report = with_cx(|cx| scx_check::check(&done.body, cx, Scope::Import)).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
}

fn g2() -> Section {
    Section::Smooth {
        order: scx_surface::blend::SmoothOrder::G2,
        fullness: scx_surface::blend::Fullness::EqualArea,
    }
}

#[test]
#[ignore = "Open: remove refuses Unsupported(Delete(MeetsOtherFaces { faces: [FaceId(0)] }))"]
fn a_g2_round_on_a_tube_s_bore_rim_comes_off_to_the_sharp_tube() {
    tube_rim_comes_off(11.0, g2());
}

#[test]
#[ignore = "Open: remove refuses Unsupported(Delete(MeetsOtherFaces { faces: [FaceId(0)] }))"]
fn a_round_on_a_tube_s_bore_rim_comes_off_to_the_sharp_tube() {
    tube_rim_comes_off(11.0, Section::Circle);
}

#[test]
#[ignore = "Open: remove refuses Refused(Delete(PatchIntersectsFace { face: FaceId(6) }))"]
fn a_g2_round_on_a_tube_s_outer_rim_comes_off_to_the_sharp_tube() {
    tube_rim_comes_off(15.0, g2());
}
