// Written for solidcorex. Apache-2.0.
//! `delete_faces` (research 78 LO5): a boss, a pocket, a through hole, a chamfer and a
//! frustum's top deleted, each held to its closed-form volume and to the check, run twice
//! for the same record bytes; and the gaps that cannot close refused by name.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::common;

use std::collections::BTreeSet;

use common::{class, doc, mm, plain, with_cx};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::Done;
use scx_brep::op::PlainCx;
use scx_brep::{Brep, FaceId};
use scx_check::Class;
use scx_local::{
    DeleteRefusal, Deleted, LocalError, LocalRefusal, NoClosure, delete_faces, delete_faces_within,
    replace_faces,
};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::{Plane, Surface};

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

fn delete(b: &Brep, faces: &[FaceId]) -> Result<Done<Deleted>, LocalError> {
    with_cx(|cx| delete_faces(b, faces, cx))
}

/// Deletes, then holds the result to the check, its volume and a second run's bytes.
fn healed(b: &Brep, faces: &[FaceId], want: f64) -> Done<Deleted> {
    let done = delete(b, faces).unwrap();
    close(vol(&done.body), want);
    assert_eq!(class(&done.body), Class::Solid);
    let again = delete(b, faces).unwrap();
    assert_eq!(
        scx_record::encode(&done.body).unwrap(),
        scx_record::encode(&again.body).unwrap()
    );
    done
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().len(), b.edges().len(), b.vertices().len()]
}

fn block_at(lo: [f64; 3], size: [f64; 3]) -> Brep {
    let f = Frame::new(
        Point3::new(lo[0], lo[1], lo[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    scx_make::block(&f, size.map(mm), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn combine(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, op, cx)).unwrap().body
}

/// The faces whose boxes lie inside `within`.
fn faces_in(b: &Brep, within: Extent3d) -> Vec<FaceId> {
    b.faces()
        .filter(|f| f.bounding_box().unwrap().is_contained_by(&within, 1e-3))
        .map(scx_brep::Face::id)
        .collect()
}

fn ext(lo: [f64; 3], hi: [f64; 3]) -> Extent3d {
    Extent3d::hull([
        Point3::new(lo[0], lo[1], lo[2]),
        Point3::new(hi[0], hi[1], hi[2]),
    ])
    .unwrap()
}

fn polygon(pts: &[[f64; 2]]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect()
}

fn extrude(
    outer: Vec<Segment>,
    holes: Vec<Vec<Segment>>,
    h: f64,
) -> scx_make::Made<scx_make::ExtrudeFaces> {
    let region = Region::new(outer, holes, doc().resolution()).unwrap();
    scx_make::extrude(
        &region,
        &plain(),
        Span::new(mm(0.0), mm(h)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
}

#[test]
fn a_boss_deleted_gives_the_block_back() {
    let block = block_at([0.0; 3], [10.0; 3]);
    let boss = block_at([3.0, 3.0, 5.0], [4.0, 4.0, 8.0]);
    let body = combine(&block, &boss, BooleanOp::Union);
    close(vol(&body), 1000.0 + 16.0 * 3.0);
    let gone = faces_in(&body, ext([3.0, 3.0, 10.0], [7.0, 7.0, 13.0]));
    assert_eq!(gone.len(), 5);
    let done = healed(&body, &gone, 1000.0);
    assert_eq!(counts(&done.body), [6, 12, 8]);
    // A loop drop computes nothing.
    assert_eq!(done.report.work, 0);
}

#[test]
fn a_pocket_deleted_closes() {
    let block = block_at([0.0; 3], [10.0; 3]);
    let cut = block_at([3.0, 3.0, 6.0], [4.0, 4.0, 9.0]);
    let body = combine(&block, &cut, BooleanOp::Subtract);
    close(vol(&body), 1000.0 - 16.0 * 4.0);
    let gone = faces_in(&body, ext([3.0, 3.0, 6.0], [7.0, 7.0, 10.0]));
    assert_eq!(gone.len(), 5);
    let done = healed(&body, &gone, 1000.0);
    assert_eq!(counts(&done.body), [6, 12, 8]);
    assert_eq!(done.report.work, 0);
}

#[test]
fn a_through_hole_deleted_closes() {
    let hole = vec![Segment::circle(Point2::new(5.0, 5.0), 2.0, Sense::Reversed)];
    let m = extrude(
        polygon(&[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]]),
        vec![hole],
        10.0,
    );
    let s = &m.faces;
    close(vol(&m.body), 1000.0 - core::f64::consts::PI * 40.0);
    let done = healed(&m.body, &s.walls[1], 1000.0);
    assert_eq!(counts(&done.body), [6, 12, 8]);
}

#[test]
fn a_chamfer_deleted_meets_at_the_corner_edge() {
    let m = extrude(
        polygon(&[
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 8.0],
            [8.0, 10.0],
            [0.0, 10.0],
        ]),
        vec![],
        10.0,
    );
    close(vol(&m.body), 1000.0 - 2.0 * 10.0);
    let chamfer = m.faces.walls[0][2];
    let done = healed(&m.body, &[chamfer], 1000.0);
    assert_eq!(counts(&done.body), [6, 12, 8]);
    // The new edge: x = 10, y = 10, from z = 0 to z = 10.
    let corner = done.body.edges().any(|e| {
        let [a, b] = e.ends().map(|v| done.body.vertex(v).unwrap().point());
        let on = |p: Point3| (p.x - 10.0).abs() < 1e-12 && (p.y - 10.0).abs() < 1e-12;
        on(a) && on(b) && (a.z - b.z).abs() > 10.0 - 1e-12
    });
    assert!(corner);
    // The pair of walls: two spoke hits and their section; the caps: one spoke hit misses.
    assert_eq!(done.report.work, 4);
}

/// A triangular prism with its walls tilted to meet at `apex`, so its top is a frustum's.
fn frustum(apex: Point3) -> (Brep, FaceId) {
    let base = [[0.0, 0.0], [10.0, 0.0], [0.0, 10.0]];
    let m = extrude(polygon(&base), vec![], 2.0);
    let mut with = Vec::new();
    for (i, &w) in m.faces.walls[0].iter().enumerate() {
        let (a, b) = (base[i], base[(i + 1) % 3]);
        let a = Point3::new(a[0], a[1], 0.0);
        let b = Point3::new(b[0], b[1], 0.0);
        let n = (b - a).cross(apex - a);
        let f = Frame::new(a, n, b - a).unwrap();
        with.push((w, Surface::Plane(Plane::new(f))));
    }
    let tilted = with_cx(|cx| replace_faces(&m.body, &with, cx))
        .unwrap()
        .body;
    (tilted, m.faces.end)
}

#[test]
fn a_frustum_top_deleted_closes_at_the_apex() {
    let (body, top) = frustum(Point3::new(2.0, 2.0, 6.0));
    let done = healed(&body, &[top], 50.0 * 6.0 / 3.0);
    assert_eq!(counts(&done.body), [4, 6, 4]);
    let apex = done
        .body
        .vertices()
        .any(|v| v.point().distance(Point3::new(2.0, 2.0, 6.0)) < 1e-12);
    assert!(apex);
    // One spoke's hit with the third wall.
    assert_eq!(done.report.work, 1);
}

#[test]
fn a_box_top_is_refused_as_its_walls_never_meet() {
    let block = block_at([0.0; 3], [10.0; 3]);
    let top = faces_in(&block, ext([0.0, 0.0, 10.0], [10.0, 10.0, 10.0]));
    let err = delete(&block, &top).unwrap_err();
    assert_eq!(
        err,
        LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::GapDoesNotClose {
            faces: top,
            why: NoClosure::NoMeet,
        }))
    );
}

#[test]
fn a_prism_top_over_three_parallel_walls_is_refused() {
    let m = extrude(
        polygon(&[[0.0, 0.0], [10.0, 0.0], [0.0, 10.0]]),
        vec![],
        2.0,
    );
    let err = delete(&m.body, &[m.faces.end]).unwrap_err();
    assert!(matches!(
        err,
        LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::GapDoesNotClose {
            why: NoClosure::NoMeet,
            ..
        }))
    ));
}

#[test]
fn bad_input_is_refused() {
    let block = block_at([0.0; 3], [10.0; 3]);
    assert_eq!(
        delete(&block, &[]).unwrap_err(),
        LocalError::Refused(LocalRefusal::NoFaces)
    );
    let all: Vec<FaceId> = block.faces().map(scx_brep::Face::id).collect();
    assert_eq!(
        delete(&block, &all).unwrap_err(),
        LocalError::Refused(LocalRefusal::EveryFace)
    );
}

/// The rounded rectangle `l x h` with corners of radius `r`, counter-clockwise.
fn rounded(l: f64, h: f64, r: f64) -> Vec<Segment> {
    let p = Point2::new;
    let ccw = Sense::Forward;
    vec![
        Segment::line(p(r, 0.0), p(l - r, 0.0)),
        Segment::arc(p(l - r, r), p(l - r, 0.0), p(l, r), ccw),
        Segment::line(p(l, r), p(l, h - r)),
        Segment::arc(p(l - r, h - r), p(l, h - r), p(l - r, h), ccw),
        Segment::line(p(l - r, h), p(r, h)),
        Segment::arc(p(r, h - r), p(r, h), p(0.0, h - r), ccw),
        Segment::line(p(0.0, h - r), p(0.0, r)),
        Segment::arc(p(r, r), p(0.0, r), p(r, 0.0), ccw),
    ]
}

#[test]
fn every_corner_round_deleted_gives_the_box() {
    // Research 74 §93 (CO14): each side is a spoke of the two gaps at its ends, each claimed
    // at its other end; the four corners close to the 20 x 14 x 10 box.
    let m = extrude(rounded(20.0, 14.0, 2.0), vec![], 10.0);
    let rounds: Vec<FaceId> = m.faces.walls[0]
        .iter()
        .copied()
        .skip(1)
        .step_by(2)
        .collect();
    assert_eq!(rounds.len(), 4);
    let done = healed(&m.body, &rounds, 2800.0);
    assert_eq!(counts(&done.body), [6, 12, 8]);
    // One round alone still closes, as before.
    healed(&m.body, &rounds[..1], 2680.0 + 30.0 * std::f64::consts::PI);
}

/// A 40 x 20 x 10 block with a V notch (`tip` deep, its far side at `y = shift`) cut through
/// its front, and the notch's two walls.
fn notched(tip: f64, shift: f64) -> (Brep, Vec<FaceId>) {
    let m = extrude(
        polygon(&[
            [0.0, 0.0],
            [14.0, 0.0],
            [20.0, tip],
            [26.0, shift],
            [40.0, shift],
            [40.0, 20.0],
            [0.0, 20.0],
        ]),
        vec![],
        10.0,
    );
    let walls = vec![m.faces.walls[0][1], m.faces.walls[0][2]];
    (m.body, walls)
}

#[test]
fn a_v_notch_deleted_fuses_the_front_into_one_face() {
    // The front's two pieces are one plane (LO12): the top and the bottom run straight on
    // across the notch and the two pieces become one face.
    let (body, walls) = notched(6.0, 0.0);
    close(vol(&body), 8000.0 - 0.5 * 12.0 * 6.0 * 10.0);
    let done = healed(&body, &walls, 8000.0);
    assert_eq!(done.body.faces().len(), 6);
}

#[test]
fn a_v_notch_between_two_planes_is_refused() {
    // The front's pieces are parallel but half a unit apart: not one surface, so no closure.
    let (body, walls) = notched(6.0, 0.5);
    let err = delete(&body, &walls).unwrap_err();
    assert!(matches!(
        err,
        LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::GapDoesNotClose {
            why: NoClosure::NoMeet,
            ..
        }))
    ));
}

#[test]
fn a_ring_groove_deleted_fuses_the_shaft_into_one_face() {
    // A shaft of radius 5 and length 12 with a groove to radius 3 between z = 4 and 8: the
    // shaft's two pieces are one cylinder (LO12) and become one face.
    let p = |x: f64, y: f64| Point2::new(x, y);
    let pts = [
        p(0.0, 0.0),
        p(5.0, 0.0),
        p(5.0, 4.0),
        p(3.0, 4.0),
        p(3.0, 8.0),
        p(5.0, 8.0),
        p(5.0, 12.0),
        p(0.0, 12.0),
    ];
    let segs = (0..pts.len())
        .map(|i| Segment::line(pts[i], pts[(i + 1) % pts.len()]))
        .collect();
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    let up = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let m = scx_make::revolve(
        &region,
        &up,
        scx_make::Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let pi = core::f64::consts::PI;
    close(vol(&m.body), pi * (25.0 * 8.0 + 9.0 * 4.0));
    let groove = faces_in(&m.body, ext([-5.0, -5.0, 4.0], [5.0, 5.0, 8.0]));
    assert_eq!(groove.len(), 3);
    let done = healed(&m.body, &groove, pi * 25.0 * 12.0);
    assert_eq!(done.body.faces().len(), 3);
}

/// A shaft of radius 5 and length 12 with a groove to radius 3 between z = 4 and 8, and its
/// groove's three faces.
fn grooved_shaft() -> (Brep, Vec<FaceId>) {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let pts = [
        p(0.0, 0.0),
        p(5.0, 0.0),
        p(5.0, 4.0),
        p(3.0, 4.0),
        p(3.0, 8.0),
        p(5.0, 8.0),
        p(5.0, 12.0),
        p(0.0, 12.0),
    ];
    let segs = (0..pts.len())
        .map(|i| Segment::line(pts[i], pts[(i + 1) % pts.len()]))
        .collect();
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    let up = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let m = scx_make::revolve(
        &region,
        &up,
        scx_make::Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let groove = faces_in(&m.body, ext([-5.0, -5.0, 4.0], [5.0, 5.0, 8.0]));
    assert_eq!(groove.len(), 3);
    (m.body, groove)
}

/// `body` with a ball of radius `r` about `at` as a second shell, its poles on the x axis,
/// and the ball's face.
fn with_ball(body: &Brep, at: [f64; 3], r: f64) -> (Brep, FaceId) {
    let f = Frame::new(
        Point3::new(at[0], at[1], at[2]),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let ball = scx_make::sphere(&f, mm(r), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let b = combine(body, &ball, BooleanOp::Union);
    let at = Point3::new(at[0], at[1], at[2]);
    let face = b
        .faces()
        .find(|f| {
            f.bounding_box().unwrap().is_contained_by(
                &ext(
                    [at.x - r, at.y - r, at.z - r],
                    [at.x + r, at.y + r, at.z + r],
                ),
                1e-3,
            )
        })
        .map(scx_brep::Face::id)
        .unwrap();
    (b, face)
}

fn refusal(b: &Brep, faces: &[FaceId]) -> DeleteRefusal {
    match delete(b, faces).unwrap_err() {
        LocalError::Refused(LocalRefusal::Delete(r)) => r,
        e => panic!("expected a named refusal, got {e:?}"),
    }
}

#[test]
fn a_ball_touching_the_healing_cylinder_at_one_point_is_refused_by_name() {
    // The ball (radius 0.5, pole on the x axis) reaches r = 5 at one point of the cylinder
    // the groove would heal to: the healed body would pinch there, so no solid is built.
    let (body, groove) = grooved_shaft();
    let (b, ball) = with_ball(&body, [4.5, 0.0, 6.0], 0.5);
    assert_eq!(
        refusal(&b, &groove),
        DeleteRefusal::PatchIntersectsFace { face: ball }
    );
}

#[test]
fn a_ball_through_the_healing_cylinder_is_refused_by_name() {
    let (body, groove) = grooved_shaft();
    let (b, ball) = with_ball(&body, [5.0, 0.0, 6.0], 0.5);
    assert_eq!(
        refusal(&b, &groove),
        DeleteRefusal::PatchIntersectsFace { face: ball }
    );
}

#[test]
fn a_ball_wholly_inside_the_missing_material_is_refused_as_swallowed() {
    let (body, groove) = grooved_shaft();
    let (b, ball) = with_ball(&body, [4.0, 0.0, 6.0], 0.5);
    assert_eq!(
        refusal(&b, &groove),
        DeleteRefusal::PatchEnclosesFace { face: ball }
    );
}

#[test]
fn a_ball_clear_of_the_healing_cylinder_does_not_stop_the_heal() {
    // Beyond the shaft's end: not near the patch.
    let (body, groove) = grooved_shaft();
    let (b, _) = with_ball(&body, [4.0, 0.0, 20.0], 0.5);
    let pi = core::f64::consts::PI;
    let done = delete(&b, &groove).unwrap();
    close(vol(&done.body), pi * 25.0 * 12.0 + 4.0 / 3.0 * pi * 0.125);
}

/// A 20 x 14 x 10 prism with corners rounded 2, a step 1 in and 2 down cut round its top
/// (the step's inner walls a plain 18 x 12 rectangle), and the step's faces.
fn stepped(half: bool) -> (Brep, Vec<FaceId>) {
    let prism = extrude(rounded(20.0, 14.0, 2.0), vec![], 10.0).body;
    let ring = combine(
        &block_at([-1.0, -1.0, 8.0], [22.0, 16.0, 3.0]),
        &block_at([1.0, 1.0, 7.0], [18.0, 12.0, 5.0]),
        BooleanOp::Subtract,
    );
    let mut body = combine(&prism, &ring, BooleanOp::Subtract);
    if half {
        let keep = block_at([-1.0, -1.0, -1.0], [22.0, 8.0, 12.0]);
        body = combine(&body, &keep, BooleanOp::Intersect);
    }
    // The step's floor and inner walls: within z 8..10 and reaching below the top.
    let gone = faces_in(&body, ext([-1.0, -1.0, 7.9], [21.0, 15.0, 10.0]))
        .into_iter()
        .filter(|&f| body.face(f).unwrap().bounding_box().unwrap().min().z < 9.0)
        .collect();
    (body, gone)
}

#[test]
fn a_step_round_the_top_deleted_gives_the_prism_back() {
    // LO14's closed band: the top's whole loop and the walls' cycle of eight runs; each
    // wall's spoke runs up to the top's plane and each wall meets it on a line or an arc.
    let (body, gone) = stepped(false);
    assert_eq!(gone.len(), 5);
    let done = healed(&body, &gone, 2640.0 + 40.0 * std::f64::consts::PI);
    assert_eq!(counts(&done.body), [10, 24, 16]);
}

#[test]
fn a_step_s_band_grows_within_its_reach() {
    // The closed band of the step: the top grows 1 out from the step's rim to the prism's
    // (its corners less), each wall 2 up from the step's floor to the top.
    let (body, gone) = stepped(false);
    let top = faces_in(&body, ext([-1.0, -1.0, 9.9], [21.0, 15.0, 10.1]))[0];
    let wall = body
        .faces()
        .find(|f| {
            let b = f.bounding_box().unwrap();
            matches!(f.surface(), Surface::Plane(_))
                && b.max().z > 7.9
                && b.max().z < 8.1
                && b.min().z < 0.1
        })
        .unwrap()
        .id();
    let within = |reach: &[(FaceId, f64)]| {
        let reach: std::collections::BTreeMap<FaceId, scx_num::units::Length> =
            reach.iter().map(|&(f, l)| (f, mm(l))).collect();
        with_cx(|cx| delete_faces_within(&body, &gone, &reach, cx))
    };
    let done = within(&[(top, 1.5), (wall, 2.5)]).unwrap();
    close(vol(&done.body), 2640.0 + 40.0 * std::f64::consts::PI);
    for (face, given, need) in [(top, 0.5, 1.0), (wall, 1.5, 2.0)] {
        let err = within(&[(face, given)]).unwrap_err();
        let LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::InsufficientReach {
            supports,
            ..
        })) = err
        else {
            panic!("{err:?}");
        };
        let [s] = supports.as_slice() else {
            panic!("{supports:?}")
        };
        assert_eq!((s.face, s.available), (face, Some(mm(given))));
        let got = s.sufficient.mm();
        assert!((need..=need + 1e-4).contains(&got), "{got}");
    }
}

#[test]
fn half_a_step_deleted_closes_at_the_section_at_both_ends() {
    // LO14's open band: the section face ends the band at both ends, where its two
    // junctions merge on the corner of the top, the section and the end wall.
    let (body, gone) = stepped(true);
    assert_eq!(gone.len(), 4);
    let done = healed(&body, &gone, 1320.0 + 20.0 * std::f64::consts::PI);
    assert_eq!(done.body.faces().len(), 8);
}

#[test]
fn a_cylinder_cap_deleted_is_refused_as_unbounded() {
    let m =
        scx_make::cylinder(&plain(), mm(10.0), mm(20.0), &mut PlainCx::new().cx(&doc())).unwrap();
    let why = refusal(&m.body, &[m.faces.top]);
    assert!(matches!(
        why,
        DeleteRefusal::GapDoesNotClose {
            why: NoClosure::Unbounded,
            ..
        }
    ));
}

#[test]
fn a_face_listed_twice_is_refused() {
    let (body, gone) = stepped(false);
    let mut twice = gone.clone();
    twice.push(gone[0]);
    assert_eq!(
        refusal(&body, &twice),
        DeleteRefusal::RepeatedFace { face: gone[0] }
    );
}

/// `region` extruded `h` along the normal of a frame at `origin` with normal `n` and x
/// direction `x`.
fn extrude_on(outer: Vec<Segment>, origin: [f64; 3], n: [f64; 3], x: [f64; 3], h: f64) -> Brep {
    let f = Frame::new(
        Point3::new(origin[0], origin[1], origin[2]),
        Vec3::new(n[0], n[1], n[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap();
    let region = Region::new(outer, vec![], doc().resolution()).unwrap();
    scx_make::extrude(
        &region,
        &f,
        Span::new(mm(0.0), mm(h)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

#[test]
fn a_round_ending_on_a_ridge_slides_its_corner_along_the_ridge() {
    // PT14 (the pin's ridge rule): a wedge (x <= 0, under the slope from (0, 0, 26) to
    // (-37, 0, 0), y -40..10) with a rib x 0..20, y -22.5..-17.5, z 0..26, the concave edge
    // between the wedge's x = 0 wall and the rib rounded at 2. The round's top corner sits
    // on the ridge (x = 0, z = 26), where the wall, the slope and the rib's top meet: deleted,
    // the corner slides along the ridge to the rib, and the wedge and rib come back sharp.
    let p = Point2::new;
    let wedge = extrude_on(
        polygon(&[[0.0, 0.0], [-37.0, 0.0], [0.0, -26.0]]),
        [0.0, -40.0, 0.0],
        [0.0, 1.0, 0.0],
        [1.0, 0.0, 0.0],
        50.0,
    );
    let rib = extrude_on(
        vec![
            Segment::arc(p(2.0, -24.5), p(0.0, -24.5), p(2.0, -22.5), Sense::Reversed),
            Segment::line(p(2.0, -22.5), p(20.0, -22.5)),
            Segment::line(p(20.0, -22.5), p(20.0, -17.5)),
            Segment::line(p(20.0, -17.5), p(0.0, -17.5)),
            Segment::line(p(0.0, -17.5), p(0.0, -24.5)),
        ],
        [0.0; 3],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
        26.0,
    );
    let body = combine(&wedge, &rib, BooleanOp::Union);
    let round = faces_in(&body, ext([-0.1, -24.6, -0.1], [2.1, -22.4, 26.1]));
    assert_eq!(round.len(), 1);
    healed(&body, &round, 37.0 * 26.0 / 2.0 * 50.0 + 20.0 * 5.0 * 26.0);
}

/// The ball face of a cavity of radius 0.1 about `at`.
fn cavity_face(b: &Brep, at: [f64; 3]) -> FaceId {
    let r = 0.11;
    let ball = faces_in(
        b,
        ext(
            [at[0] - r, at[1] - r, at[2] - r],
            [at[0] + r, at[1] + r, at[2] + r],
        ),
    );
    assert_eq!(ball.len(), 1);
    ball[0]
}

#[test]
fn a_cavity_in_the_material_a_removal_takes_off_is_refused_as_enclosed() {
    // PT14: deleting the bevel takes material off (the ball comes down to the plate); a
    // cavity ball of radius 0.1 about (3.4, 0, 0.25) lies wholly in that material and would
    // be left floating, so the delete is refused naming it.
    let at = [3.4, 0.0, 0.25];
    let (b, cone) = common::beveled_ball_on_plate(Some((at, 0.1, Vec3::new(1.0, 0.0, 0.0))));
    assert_eq!(
        refusal(&b, &[cone]),
        DeleteRefusal::PatchEnclosesFace {
            face: cavity_face(&b, at)
        }
    );
}

#[test]
fn a_bevel_between_a_ball_and_a_plate_deleted_leaves_one_sharp_circle() {
    use core::f64::consts::PI;
    // The pin's the_bevel_between_a_ball_and_a_plate_leaves_one_sharp_circle (#20656), which
    // its feature executive builds by joining the two rims' crossing patches (join_patches,
    // closed_patches_cross): here the ring closure takes both rims at once, the plate's top
    // and the ball meeting on their circle x^2 + y^2 = 8 at z = 0. The body is the plate and
    // the ball's cap of height 4, less the cavity: below the new top, the nearer clearing it
    // by 0.005.
    for cavity in [
        None,
        Some(([3.4, 0.0, -1.0], 0.1)),
        Some(([3.4, 0.0, -0.105], 0.1)),
    ] {
        let r = cavity.map_or(0.0, |(_, r)| r);
        let (b, cone) =
            common::beveled_ball_on_plate(cavity.map(|(at, r)| (at, r, Vec3::new(0.0, 0.0, 1.0))));
        let done = healed(&b, &[cone], (464.0 - 4.0 * r * r * r) * PI / 3.0);
        assert_eq!(done.body.faces().count(), 4 + usize::from(cavity.is_some()));
        close(common::total_area(&done.body), (176.0 + 4.0 * r * r) * PI);
        // One edge, the plate's top and the ball on its two sides, through points of the
        // circle away from the seams.
        for p in [[2.0, 2.0, 0.0], [-2.0, -2.0, 0.0]] {
            let e = common::edge_through(&done.body, p);
            let kinds: BTreeSet<&str> = done
                .body
                .edge(e)
                .unwrap()
                .fins()
                .map(|f| match done.body.face(f.face).unwrap().surface() {
                    Surface::Plane(_) => "plane",
                    Surface::Sphere(_) => "sphere",
                    s => panic!("{s:?}"),
                })
                .collect();
            assert_eq!(kinds, BTreeSet::from(["plane", "sphere"]));
        }
    }
}

#[test]
fn a_cavity_the_bevel_s_closure_touches_or_crosses_is_refused_by_name() {
    // The pin's a_cavity_in_the_removed_bevel_keeps_the_original_body (#20656): a cavity of
    // radius 0.1 about (3.4, 0, z) touches the new plate top at one point for z = -0.1 (at a
    // pole, and with its poles turned so the touch is inside its face: PF1113) and crosses it
    // for z = 0. The input is read only, so the body is as it was.
    for (z, poles) in [
        (-0.1, Vec3::new(0.0, 0.0, 1.0)),
        (-0.1, Vec3::new(0.0, 1.0, 0.0)),
        (0.0, Vec3::new(0.0, 0.0, 1.0)),
    ] {
        let at = [3.4, 0.0, z];
        let (b, cone) = common::beveled_ball_on_plate(Some((at, 0.1, poles)));
        assert_eq!(
            refusal(&b, &[cone]),
            DeleteRefusal::PatchIntersectsFace {
                face: cavity_face(&b, at)
            },
            "z = {z}, poles {poles:?}"
        );
    }
}

/// Pin #23071 (T-2531): a plate 40 x 20 x 4 with its corner at (0, 20) rounded r5 (centre
/// (5, 15)), less a pocket x 1..30, y 1..19, 1 deep from the top, its corners rounded r2.
fn plate_with_a_pocket() -> Brep {
    let p = Point2::new;
    let ccw = Sense::Forward;
    let plate = vec![
        Segment::line(p(0.0, 0.0), p(40.0, 0.0)),
        Segment::line(p(40.0, 0.0), p(40.0, 20.0)),
        Segment::line(p(40.0, 20.0), p(5.0, 20.0)),
        Segment::arc(p(5.0, 15.0), p(5.0, 20.0), p(0.0, 15.0), ccw),
        Segment::line(p(0.0, 15.0), p(0.0, 0.0)),
    ];
    let plate = extrude(plate, vec![], 4.0).body;
    let (x0, y0, x1, y1, r) = (1.0, 1.0, 30.0, 19.0, 2.0);
    let pocket = vec![
        Segment::line(p(x0 + r, y0), p(x1 - r, y0)),
        Segment::arc(p(x1 - r, y0 + r), p(x1 - r, y0), p(x1, y0 + r), ccw),
        Segment::line(p(x1, y0 + r), p(x1, y1 - r)),
        Segment::arc(p(x1 - r, y1 - r), p(x1, y1 - r), p(x1 - r, y1), ccw),
        Segment::line(p(x1 - r, y1), p(x0 + r, y1)),
        Segment::arc(p(x0 + r, y1 - r), p(x0 + r, y1), p(x0, y1 - r), ccw),
        Segment::line(p(x0, y1 - r), p(x0, y0 + r)),
        Segment::arc(p(x0 + r, y0 + r), p(x0, y0 + r), p(x0 + r, y0), ccw),
    ];
    let region = Region::new(pocket, vec![], doc().resolution()).unwrap();
    let pocket = scx_make::extrude(
        &region,
        &plain(),
        Span::new(mm(3.0), mm(5.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    combine(&plate, &pocket, BooleanOp::Subtract)
}

/// The plate of [`plate_with_a_pocket`] in closed form: the block, less the round's corner
/// (5^2 - pi 5^2 / 4 over 4 high) and the pocket 29 x 18 x 1, its four rounds giving back
/// 2^2 - pi 2^2 / 4 each over 1 high.
fn pocket_plate_volume() -> f64 {
    use std::f64::consts::PI;
    3200.0 - (25.0 - 25.0 * PI / 4.0) * 4.0 - 29.0 * 18.0 + 4.0 * (4.0 - PI)
}

/// The pocket's r2 round about the vertical axis at (`cx`, `cy`).
fn pocket_round(b: &Brep, cx: f64, cy: f64) -> FaceId {
    let round = faces_in(b, ext([cx - 2.0, cy - 2.0, 3.0], [cx + 2.0, cy + 2.0, 4.0]));
    let round: Vec<FaceId> = round
        .into_iter()
        .filter(|f| !matches!(b.face(*f).unwrap().surface(), Surface::Plane(_)))
        .collect();
    assert_eq!(round.len(), 1, "{round:?}");
    round[0]
}

/// Pin #23071 (`heal_by_wedge`): the pocket's corner at (1, 19) made sharp lies outside the
/// plate, past its r5 round, so growing the walls to it would run them through the round.
/// The heal takes the corner's wedge away where the plate has material and keeps the rest of
/// the plate's side. Closed form: at each x in 1..3 the wedge runs in y from the round,
/// 17 + sqrt(4 - (x-3)^2), up to the lower of the wall y = 19 and the plate's round,
/// 15 + sqrt(25 - (x-5)^2), 1 deep: Simpson's rule over a million steps.
#[test]
fn deleting_a_pocket_round_whose_sharp_corner_breaks_through_the_side() {
    let pocketed = plate_with_a_pocket();
    close(vol(&pocketed), pocket_plate_volume());
    let round = pocket_round(&pocketed, 3.0, 17.0);
    let width = |x: f64| {
        let top = (15.0 + (25.0 - (x - 5.0) * (x - 5.0)).max(0.0).sqrt()).min(19.0);
        (top - 17.0 - (4.0 - (x - 3.0) * (x - 3.0)).max(0.0).sqrt()).max(0.0)
    };
    let n = 1_000_000;
    let h = 2.0 / f64::from(n);
    let lost: f64 = (0..=n)
        .map(|i| {
            let w = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            w * width(1.0 + f64::from(i) * h)
        })
        .sum::<f64>()
        * h
        / 3.0;
    let done = delete(&pocketed, &[round]).unwrap();
    assert_eq!(class(&done.body), Class::Solid);
    let want = pocket_plate_volume() - lost;
    assert!(
        (vol(&done.body) - want).abs() < 1e-6,
        "{} against {want}",
        vol(&done.body)
    );
}

/// Pin #23071: the pocket's corner at (1, 1) made sharp stays inside the plate: the walls
/// extend to it, and the plate loses the wedge, 2^2 - pi 2^2 / 4 over 1 deep.
#[test]
fn deleting_a_pocket_round_inside_the_plate_extends_its_walls() {
    let pocketed = plate_with_a_pocket();
    let round = pocket_round(&pocketed, 3.0, 3.0);
    let done = healed(
        &pocketed,
        &[round],
        pocket_plate_volume() - (4.0 - std::f64::consts::PI),
    );
    assert_eq!(done.body.faces().len() + 1, pocketed.faces().len());
}

/// Pin #23071: both rounds at the pocket's end x = 1 at once: the result is never a body
/// whose faces cross: a valid solid or a refusal.
#[test]
fn deleting_two_pocket_rounds_when_one_breaks_through_is_never_a_crossed_body() {
    let pocketed = plate_with_a_pocket();
    let rounds = [
        pocket_round(&pocketed, 3.0, 17.0),
        pocket_round(&pocketed, 3.0, 3.0),
    ];
    if let Ok(done) = delete(&pocketed, &rounds) {
        assert_eq!(class(&done.body), Class::Solid);
    }
}

/// PM1-3b-b (the pin's #23121, `remove_cap_rims`): a round boss whose footprint touches the
/// block top's rim at one point. Its rim is a closed run of the top's outer loop, not a loop
/// of its own; taken out, the loop closes through the touching vertex and the top runs on
/// across the footprint. The block comes back, the side through that vertex left alone.
#[test]
fn a_boss_touching_the_rim_deleted_gives_the_block_back() {
    let block = block_at([0.0; 3], [10.0; 3]);
    for (r, at) in [(2.0, [8.0, 5.0]), (1.5, [5.0, 1.5])] {
        let f = Frame::new(
            Point3::new(at[0], at[1], 10.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let boss = scx_make::cylinder(&f, mm(r), mm(3.0), &mut PlainCx::new().cx(&doc()))
            .unwrap()
            .body;
        let body = combine(&block, &boss, BooleanOp::Union);
        close(vol(&body), 1000.0 + std::f64::consts::PI * r * r * 3.0);
        let gone = faces_in(
            &body,
            ext([at[0] - r, at[1] - r, 10.0], [at[0] + r, at[1] + r, 13.0]),
        );
        assert_eq!(gone.len(), 2, "{gone:?}");
        healed(&body, &gone, 1000.0);
    }
}

/// The solid of revolution of `segs` (x the radius, y the height) about the z direction
/// through `(at, 0)`.
fn turned(segs: Vec<Segment>, at: f64) -> Brep {
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    let up = Frame::new(
        Point3::new(at, 0.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    scx_make::revolve(
        &region,
        &up,
        scx_make::Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// A cylinder of radius 20 and height 60, its top rim rounded by `r` (#23106).
fn rim_rounded(r: f64) -> Brep {
    let p = |x: f64, y: f64| Point2::new(x, y);
    turned(
        vec![
            Segment::line(p(0.0, 0.0), p(20.0, 0.0)),
            Segment::line(p(20.0, 0.0), p(20.0, 60.0 - r)),
            Segment::arc(
                p(20.0 - r, 60.0 - r),
                p(20.0, 60.0 - r),
                p(20.0 - r, 60.0),
                Sense::Forward,
            ),
            Segment::line(p(20.0 - r, 60.0), p(0.0, 60.0)),
            Segment::line(p(0.0, 60.0), p(0.0, 0.0)),
        ],
        0.0,
    )
}

/// The body's torus faces.
fn tori(b: &Brep) -> Vec<FaceId> {
    b.faces()
        .filter(|f| matches!(f.surface(), Surface::Torus(_)))
        .map(scx_brep::Face::id)
        .collect()
}

const SHARP: f64 = std::f64::consts::PI * 400.0 * 60.0;

#[test]
fn a_rim_round_bitten_by_a_hole_deleted_gives_the_sharp_rim_and_the_whole_mouth() {
    // #23106: the hole's own seam (its x direction) falls on the bite, beside it, or on the
    // top: carried up to the plane, or left where it is.
    let part = rim_rounded(2.0);
    for (k, (hx, hy)) in [(1.0, 0.0), (-1.0, 0.0), (0.0, 1.0), (0.6, -0.8), (0.8, 0.6)]
        .into_iter()
        .enumerate()
    {
        // The hole about the part, then the seam about the hole.
        for (cx, cy) in [(17.0, 0.0), (0.0, 17.0), (-10.2, 13.6)] {
            let f = Frame::new(
                Point3::new(cx, cy, 50.0),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(hx, hy, 0.0),
            )
            .unwrap();
            let hole = scx_make::cylinder(&f, mm(2.0), mm(11.0), &mut PlainCx::new().cx(&doc()))
                .unwrap()
                .body;
            let body = combine(&part, &hole, BooleanOp::Subtract);
            let round = tori(&body);
            assert_eq!(round.len(), 1, "{k} at {cx}, {cy}");
            let done = healed(&body, &round, SHARP - std::f64::consts::PI * 40.0);
            // Bottom, side, top, the hole's wall and floor; a circle at each end of the two
            // walls and a seam on each.
            assert_eq!(counts(&done.body), [5, 6, 4], "{k} at {cx}, {cy}");
        }
    }
}

#[test]
fn a_bitten_rim_round_s_faces_grow_within_their_reach() {
    // The rim round bitten by a hole: the side grows 2 up to the sharp rim, the top 2 out to
    // it, and the hole's wall up to its new mouth there.
    let part = rim_rounded(2.0);
    let f = Frame::new(
        Point3::new(17.0, 0.0, 50.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let hole = scx_make::cylinder(&f, mm(2.0), mm(11.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let body = combine(&part, &hole, BooleanOp::Subtract);
    let round = tori(&body);
    let find = |want: &dyn Fn(&scx_brep::Face<'_>, Extent3d) -> bool| {
        body.faces()
            .find(|f| want(f, f.bounding_box().unwrap()))
            .unwrap()
            .id()
    };
    let side = find(&|f, b| matches!(f.surface(), Surface::Cylinder(_)) && b.min().z < 1.0);
    let top = find(&|f, b| matches!(f.surface(), Surface::Plane(_)) && b.min().z > 59.9);
    let within = |reach: &[(FaceId, f64)]| {
        let reach: std::collections::BTreeMap<FaceId, scx_num::units::Length> =
            reach.iter().map(|&(f, l)| (f, mm(l))).collect();
        with_cx(|cx| delete_faces_within(&body, &round, &reach, cx))
    };
    let done = within(&[(side, 2.5), (top, 2.5)]).unwrap();
    close(vol(&done.body), SHARP - std::f64::consts::PI * 40.0);
    for face in [side, top] {
        let err = within(&[(face, 1.5)]).unwrap_err();
        let LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::InsufficientReach {
            supports,
            ..
        })) = err
        else {
            panic!("{err:?}");
        };
        let [s] = supports.as_slice() else {
            panic!("{supports:?}")
        };
        assert_eq!((s.face, s.available), (face, Some(mm(1.5))));
        let got = s.sufficient.mm();
        assert!((2.0..=2.0 + 1e-4).contains(&got), "{got}");
    }
}

#[test]
fn a_rim_round_bitten_by_a_notch_deleted_gives_the_sharp_notched_rim() {
    // #23106: the back wall of the notch lies in the round's box (the whole rim's) and meets
    // the top in an edge of its own, off the gap.
    let part = rim_rounded(2.0);
    for (at, size) in [
        ([-2.0, 16.0, 50.0], [4.0, 6.0, 11.0]),
        ([16.0, -2.0, 50.0], [6.0, 4.0, 11.0]),
        ([-22.0, -2.0, 50.0], [6.0, 4.0, 11.0]),
    ] {
        let body = combine(&part, &block_at(at, size), BooleanOp::Subtract);
        let footprint = 2.0 * 396f64.sqrt() + 400.0 * scx_num::fmath::asin(0.1) - 64.0;
        let done = healed(&body, &tori(&body), SHARP - 10.0 * footprint);
        assert!(tori(&done.body).is_empty());
    }
}

#[test]
fn a_block_in_a_rim_rounds_missing_corner_is_never_healed_over() {
    // A block of its own in the corner the heal fills (its hull's far side is far off):
    // inside it, through the top plane, hung under that plane, stood on it, and through the
    // side.
    let part = rim_rounded(6.0);
    for (at, size) in [
        ([18.6, -0.2, 59.0], [0.6, 0.4, 0.5]),
        ([18.6, -0.2, 59.0], [0.6, 0.4, 2.0]),
        ([18.6, -0.2, 59.0], [0.6, 0.4, 1.0]),
        ([18.6, -0.2, 60.0], [0.6, 0.4, 2.0]),
        ([18.6, -0.2, 59.0], [3.0, 0.4, 0.5]),
    ] {
        let body = combine(&part, &block_at(at, size), BooleanOp::Union);
        let got = delete(&body, &tori(&body));
        assert!(got.is_err(), "{at:?} {size:?}");
    }
}

#[test]
fn a_countersink_wider_than_the_sharp_rim_is_refused() {
    // The hole widens upwards: where it cuts the round it stays inside radius 20, but on the
    // top plane its mouth (radius 3.5 about x = 17) would cross the sharp rim.
    let p = |x: f64, y: f64| Point2::new(x, y);
    let sink = |top: f64| {
        turned(
            vec![
                Segment::line(p(0.0, 55.0), p(0.5, 55.0)),
                Segment::line(p(0.5, 55.0), p(top, 60.0)),
                Segment::line(p(top, 60.0), p(top, 61.0)),
                Segment::line(p(top, 61.0), p(0.0, 61.0)),
                Segment::line(p(0.0, 61.0), p(0.0, 55.0)),
            ],
            17.0,
        )
    };
    let part = rim_rounded(2.0);
    let body = combine(&part, &sink(3.5), BooleanOp::Subtract);
    let round = tori(&body);
    assert!(matches!(
        delete(&body, &round),
        Err(LocalError::Unsupported(_))
    ));
    // The same with a mouth of radius 2 closes.
    let body = combine(&part, &sink(2.0), BooleanOp::Subtract);
    let cone = std::f64::consts::PI * 5.0 * (4.0 + 1.0 + 0.25) / 3.0;
    healed(&body, &tori(&body), SHARP - cone);
}
