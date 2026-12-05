// Written for solidcorex. Apache-2.0.
//! The pin's `wr_656_defeature_open_base.rs`, `wr605_ring_fillet_fixtures.rs` (its
//! `defillet_face8` case) and `defeature_imprint_without_vertex_sector.rs`: a face whose neighbours, run on, do not close its gap is refused
//! and the body left as it was; features whose gap closes come off with their closed-form
//! volumes; the ring round at a boss's root comes off back to the cube and the boss.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Blended, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_local::blend::{Recognised, identify, remove};
use scx_local::{
    DeleteRefusal, DeleteUnsupported, Feature, LocalCause, LocalError, LocalRefusal, defeature,
};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::hypot;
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

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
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

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

fn solid(b: &Brep) {
    let class = with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
}

fn frame_at(o: Point3) -> Frame {
    Frame::new(o, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap()
}

/// The pin's `box_30_20_10`.
fn box_30_20_10() -> Brep {
    made::block(
        &Frame::WORLD,
        [mm(30.0), mm(20.0), mm(10.0)],
        &Document::default(),
    )
    .unwrap()
    .body
}

fn rounded(body: &Brep, edges: Vec<EdgeId>, r: f64) -> Blended {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(body, &[ask], cx)).unwrap()
}

fn faces_on(b: &Brep, keep: impl Fn(&Surface) -> bool) -> Vec<FaceId> {
    b.faces()
        .filter(|f| keep(f.surface()))
        .map(scx_brep::Face::id)
        .collect()
}

/// The closed edge whose midpoint is `r` from the vertical axis through `(x, y)` at height `z`.
fn rim_at(b: &Brep, x: f64, y: f64, z: f64, r: f64) -> EdgeId {
    let found: Vec<EdgeId> = b
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let q = curve.point(interval.mid());
            (q.z - z).abs() < 1e-9 && (hypot(q.x - x, q.y - y) - r).abs() < 1e-9
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(found.len(), 1, "rim at z {z}: {found:?}");
    found[0]
}

fn extended(b: &Brep, f: FaceId) -> Result<Brep, LocalError> {
    with_cx(|cx| defeature(b, &[Feature::extended(vec![f])], cx)).map(|d| {
        assert!(d.report.skipped.is_empty());
        d.body
    })
}

/// Each face of a box: its four neighbours run on past it and never close its gap, so the
/// call is refused naming the face, and the box is as it was (the pin refuses at a loop edge
/// with `NotEnclosed` and puts the box back, WR-656; scx never edits its input).
#[test]
fn a_box_face_is_refused_and_the_box_kept() {
    let b = box_30_20_10();
    let faces: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    assert_eq!(faces.len(), 6);
    for f in faces {
        match extended(&b, f) {
            Err(LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::GapDoesNotClose {
                faces,
                ..
            }))) => assert_eq!(faces, vec![f]),
            other => panic!("{f:?}: {other:?}"),
        }
    }
    solid(&b);
    close(vol(&b), 6000.0);
}

/// The pin's `plate_hole`: the hole's wall off fills the plate in.
#[test]
fn a_plate_s_hole_wall_comes_off_to_the_plate() {
    let hole = vec![Segment::circle(
        Point2::new(20.0, 15.0),
        5.0,
        Sense::Reversed,
    )];
    let p = Point2::new;
    let outer = vec![
        Segment::line(p(0.0, 0.0), p(40.0, 0.0)),
        Segment::line(p(40.0, 0.0), p(40.0, 30.0)),
        Segment::line(p(40.0, 30.0), p(0.0, 30.0)),
        Segment::line(p(0.0, 30.0), p(0.0, 0.0)),
    ];
    let doc = Document::default();
    let region = Region::new(outer, vec![hole], doc.resolution()).unwrap();
    let m = made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(5.0)), &doc).unwrap();
    let wall = m.faces.walls[1][0];
    let out = extended(&m.body, wall).unwrap();
    solid(&out);
    close(vol(&out), 6000.0);
    assert_eq!(out.faces().len(), 6);
}

/// The pin's `box_fillet3`, a corner ball off: the three edge rounds at that corner run on
/// to meet. The rounded box is the box less its edge gaps, `4 r^2 (1 - pi/4)` per unit of the
/// straight rounds' length, and its eight corner gaps, `r^3 (1 - pi/6)` each; the bare corner's
/// gap is the cube of side `r` less the three cylinders' common part there, an eighth of the
/// tricylinder, `(2 - sqrt 2) r^3` (the pin's matrix measured 5574.29843).
#[test]
fn a_rounded_box_s_corner_ball_comes_off_to_the_rounds_meeting() {
    let b = box_30_20_10();
    let edges: Vec<EdgeId> = b.edges().map(scx_brep::Edge::id).collect();
    let got = rounded(&b, edges, 3.0);
    let out = &got.done.body;
    let balls = faces_on(out, |s| matches!(s, Surface::Sphere(_)));
    assert_eq!(balls.len(), 8);
    let r: f64 = 3.0;
    let straight = (30.0 - 2.0 * r) + (20.0 - 2.0 * r) + (10.0 - 2.0 * r);
    let edge_gaps = 4.0 * r * r * (1.0 - PI / 4.0) * straight;
    let corner = r * r * r * (1.0 - PI / 6.0);
    let bare = r * r * r * (1.0 - (2.0 - 2.0_f64.sqrt()));
    close(vol(out), 6000.0 - edge_gaps - 8.0 * corner);
    let off = extended(out, balls[0]).unwrap();
    solid(&off);
    close(vol(&off), 6000.0 - edge_gaps - 7.0 * corner - bare);
    assert_eq!(off.faces().len(), out.faces().len() - 1);
}

/// The pin's `cyl_rim_fillet2`, one rim round off: `2000 pi` less the other rim's round, the
/// corner's `4 - pi` turned at 10 less its centroid `(20/3 - 2 pi) / (4 - pi)`.
#[test]
fn a_cylinder_s_rim_round_comes_off_to_its_sharp_rim() {
    let doc = Document::default();
    let b = made::cylinder(&Frame::WORLD, mm(10.0), mm(20.0), &doc)
        .unwrap()
        .body;
    let rims = vec![
        rim_at(&b, 0.0, 0.0, 0.0, 10.0),
        rim_at(&b, 0.0, 0.0, 20.0, 10.0),
    ];
    let got = rounded(&b, rims, 2.0);
    let out = &got.done.body;
    let tori = faces_on(out, |s| matches!(s, Surface::Torus(_)));
    assert_eq!(tori.len(), 2);
    let ring = 2.0 * PI * (10.0 - (20.0 / 3.0 - 2.0 * PI) / (4.0 - PI)) * (4.0 - PI);
    let off = extended(out, tori[0]).unwrap();
    solid(&off);
    close(vol(&off), 2000.0 * PI - ring);
}

/// The pin's `defillet_face8` (`defillet.smb`): the cube `[0, 2]^3` with a boss of radius
/// `1/2` on its top (axis through `(1, 1)`, up to `z = 3`) and a concave ring round of radius
/// `1/5` at the boss's root. The round off leaves the cube and the boss, `8 + pi/4`; with it
/// the body has the ring the round fills, the square of side `r` less its quarter disc turned
/// at its centroid, `r (10 - 3 pi) / (12 - 3 pi)` out from the wall (Pappus).
#[test]
fn a_boss_root_ring_round_comes_off_to_the_cube_and_boss() {
    let doc = Document::default();
    let cube = made::block(&Frame::WORLD, [mm(2.0); 3], &doc).unwrap().body;
    let boss = made::cylinder(
        &frame_at(Point3::new(1.0, 1.0, 1.5)),
        mm(0.5),
        mm(1.5),
        &doc,
    )
    .unwrap()
    .body;
    let body = with_cx(|cx| boolean(&cube, &boss, BooleanOp::Union, cx))
        .unwrap()
        .body;
    close(vol(&body), 8.0 + PI / 4.0);
    let (big_r, r) = (0.5, 0.2);
    let got = rounded(&body, vec![rim_at(&body, 1.0, 1.0, 2.0, big_r)], r);
    let out = &got.done.body;
    let area = r * r * (1.0 - PI / 4.0);
    let d = r * (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI);
    close(vol(out), 8.0 + PI / 4.0 + 2.0 * PI * (big_r + d) * area);
    let tori = faces_on(out, |s| matches!(s, Surface::Torus(_)));
    assert_eq!(tori.len(), 1);
    let chain = match with_cx(|cx| identify(out, tori[0], cx)).unwrap() {
        Recognised::Found(c) => c,
        Recognised::NotRecognised { why } => panic!("{why:?}"),
    };
    assert!(chain.closed());
    let back = with_cx(|cx| remove(out, &[chain], cx)).unwrap().body;
    solid(&back);
    close(vol(&back), 8.0 + PI / 4.0);
    assert_eq!(back.faces().len(), body.faces().len());
    // the same by the feature executive
    let off = extended(out, tori[0]).unwrap();
    solid(&off);
    close(vol(&off), 8.0 + PI / 4.0);
    // The pin's `defeature_imprint_without_vertex_sector.rs` (`single_face_defillet_2`): the
    // cube's top, bounded by its square and the round's outer rail (the circle of radius 0.7
    // at `z = 2`). Its walls run on past it and never close its gap; the pin's joined patch
    // leaves the hole open and it refuses (`NotEnclosed`, WR-656). scx builds nothing either:
    // a gap of two cycles that no band closes is not taken (`MixedLoops`).
    let top = faces_on(out, |s| match s {
        Surface::Plane(pl) => (pl.frame().origin().z - 2.0).abs() < 1e-9,
        _ => false,
    });
    assert_eq!(top.len(), 1);
    match extended(out, top[0]) {
        Err(LocalError::Unsupported(LocalCause::Delete(DeleteUnsupported::MixedLoops {
            faces,
        }))) => assert_eq!(faces, top),
        other => panic!("{other:?}"),
    }
}
