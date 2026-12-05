// Written for solidcorex. Apache-2.0.
//! `defeature` (row `PT1700`): features taken off in turn, the gap closed by the neighbours or
//! capped by its plane, and the features that do not come off kept, as the pin's feature
//! executive does (`blend/feature_executive.rs`; its tests `issue_3218_defeature_limits.rs`
//! and `issue_3093_extrusion_defeature.rs`).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::common;

use common::{class, doc, mm, plain, with_cx};
use scx_brep::op::{Cx, Done, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, FaceId};
use scx_check::Class;
use scx_local::{
    DeleteRefusal, Feature, LocalError, LocalRefusal, NoClosure, Rebuild, defeature, separate,
};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};

const PI: f64 = core::f64::consts::PI;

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

fn run(b: &Brep, fs: &[Feature]) -> Result<Done<LocalRefusal>, LocalError> {
    with_cx(|cx| defeature(b, fs, cx))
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

fn square(l: f64) -> Vec<Segment> {
    let p = Point2::new;
    vec![
        Segment::line(p(0.0, 0.0), p(l, 0.0)),
        Segment::line(p(l, 0.0), p(l, l)),
        Segment::line(p(l, l), p(0.0, l)),
        Segment::line(p(0.0, l), p(0.0, 0.0)),
    ]
}

/// A 20 x 10 x 10 plate with two through holes of radius 2, and the holes' walls.
fn two_holes() -> (Brep, FaceId, FaceId) {
    let p = Point2::new;
    let outer = vec![
        Segment::line(p(0.0, 0.0), p(20.0, 0.0)),
        Segment::line(p(20.0, 0.0), p(20.0, 10.0)),
        Segment::line(p(20.0, 10.0), p(0.0, 10.0)),
        Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
    ];
    let holes = vec![
        vec![Segment::circle(p(5.0, 5.0), 2.0, Sense::Reversed)],
        vec![Segment::circle(p(15.0, 5.0), 2.0, Sense::Reversed)],
    ];
    let m = extrude(outer, holes, 10.0);
    close(vol(&m.body), 2000.0 - 2.0 * PI * 40.0);
    (m.body.clone(), m.faces.walls[1][0], m.faces.walls[2][0])
}

#[test]
fn two_holes_capped_by_their_planes_both_come_off() {
    let (b, h0, h1) = two_holes();
    let done = run(&b, &[Feature::capped(vec![h0]), Feature::capped(vec![h1])]).unwrap();
    close(vol(&done.body), 2000.0);
    assert_eq!(class(&done.body), Class::Solid);
    assert_eq!(done.body.faces().len(), 6);
    assert!(done.report.skipped.is_empty());
    // The same by the neighbours running on: one hole and then the other.
    let done = run(
        &b,
        &[Feature::extended(vec![h1]), Feature::extended(vec![h0])],
    )
    .unwrap();
    close(vol(&done.body), 2000.0);
}

#[test]
fn a_feature_whose_gap_does_not_close_is_kept_and_the_others_come_off() {
    let m = extrude(
        square(10.0),
        vec![vec![Segment::circle(
            Point2::new(5.0, 5.0),
            2.0,
            Sense::Reversed,
        )]],
        10.0,
    );
    // a side wall: its neighbours come in parallel pairs and never meet
    let (hole, side) = (m.faces.walls[1][0], m.faces.walls[0][0]);
    let done = run(
        &m.body,
        &[Feature::extended(vec![side]), Feature::extended(vec![hole])],
    )
    .unwrap();
    close(vol(&done.body), 1000.0);
    assert_eq!(done.report.skipped.len(), 1);
    let kept = &done.report.skipped[0];
    assert_eq!((kept.item, kept.round), (0, 0));
    assert_eq!(
        kept.cause,
        LocalRefusal::Delete(DeleteRefusal::GapDoesNotClose {
            faces: vec![side],
            why: NoClosure::NoMeet,
        })
    );
    // the kept face is still the body's
    assert!(done.body.face(side).is_some());
}

#[test]
fn when_no_feature_comes_off_the_first_kept_one_refuses_the_call() {
    let m = extrude(square(10.0), vec![], 10.0);
    let (top, bottom) = (m.faces.end, m.faces.start);
    let err = run(
        &m.body,
        &[
            Feature::extended(vec![top]),
            Feature::extended(vec![bottom]),
        ],
    )
    .unwrap_err();
    assert_eq!(
        err,
        LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::GapDoesNotClose {
            faces: vec![top],
            why: NoClosure::NoMeet,
        }))
    );
    assert_eq!(
        run(&m.body, &[]).unwrap_err(),
        LocalError::Refused(LocalRefusal::NoFaces)
    );
}

#[test]
fn a_set_stop_flag_stops_the_call() {
    let (b, h0, h1) = two_holes();
    let d = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    stop.set();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let fs = [Feature::extended(vec![h0]), Feature::extended(vec![h1])];
    assert_eq!(
        defeature(&b, &fs, &mut cx).unwrap_err(),
        LocalError::Stopped
    );
}

#[test]
fn a_planar_cap_on_a_corner_round_is_refused_as_not_planar() {
    // The round's cycle runs over both ends' arcs and the two sides' lines: off every plane.
    let p = Point2::new;
    let outer = vec![
        Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
        Segment::line(p(10.0, 0.0), p(10.0, 8.0)),
        Segment::arc(p(8.0, 8.0), p(10.0, 8.0), p(8.0, 10.0), Sense::Forward),
        Segment::line(p(8.0, 10.0), p(0.0, 10.0)),
        Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
    ];
    let m = extrude(outer, vec![], 10.0);
    let round = m.faces.walls[0][2];
    let err = run(&m.body, &[Feature::capped(vec![round])]).unwrap_err();
    assert_eq!(
        err,
        LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::LoopNotPlanar {
            faces: vec![round],
        }))
    );
    // By the neighbours running on, it comes off to the sharp corner.
    let done = run(&m.body, &[Feature::extended(vec![round])]).unwrap();
    close(vol(&done.body), 1000.0);
}

#[test]
fn a_planar_cap_off_the_neighbours_planes_is_a_face_of_its_own() {
    // The chamfer's cycle lies in the chamfer's own plane, over four neighbours: the cap is a
    // new face on that plane, and the body is as it was.
    let p = Point2::new;
    let outer = vec![
        Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
        Segment::line(p(10.0, 0.0), p(10.0, 8.0)),
        Segment::line(p(10.0, 8.0), p(8.0, 10.0)),
        Segment::line(p(8.0, 10.0), p(0.0, 10.0)),
        Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
    ];
    let m = extrude(outer, vec![], 10.0);
    let chamfer = m.faces.walls[0][2];
    let done = run(&m.body, &[Feature::capped(vec![chamfer])]).unwrap();
    close(vol(&done.body), 980.0);
    assert_eq!(class(&done.body), Class::Solid);
    assert_eq!(done.body.faces().len(), 7);
    assert!(done.report.skipped.is_empty());
}

#[test]
fn a_planar_cap_on_a_curved_neighbour_s_loop_is_a_face_of_its_own() {
    // A shaft of radius 5, 20 long, turned about `z`, with a cone and a disc on top: their
    // cycle is the circle round the cylinder's top, a whole loop of no plane. The cap is a
    // new disc, its material below.
    let pts = [
        (0.0, 0.0),
        (5.0, 0.0),
        (5.0, 20.0),
        (2.0, 23.0),
        (0.0, 23.0),
    ];
    let p: Vec<Point2> = pts.iter().map(|&(x, y)| Point2::new(x, y)).collect();
    let segs = (0..p.len())
        .map(|i| Segment::line(p[i], p[(i + 1) % p.len()]))
        .collect();
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    let up = scx_num::frame::Frame::new(
        scx_num::vector3d::Point3::ORIGIN,
        scx_num::vector3d::Vec3::new(0.0, -1.0, 0.0),
        scx_num::vector3d::Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let b = scx_make::revolve(
        &region,
        &up,
        scx_make::Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let tip: Vec<FaceId> = b
        .faces()
        .filter(|f| f.bounding_box().unwrap().min().z > 19.5)
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(tip.len(), 2);
    let done = run(&b, &[Feature::capped(tip)]).unwrap();
    close(vol(&done.body), PI * 25.0 * 20.0);
    assert_eq!(class(&done.body), Class::Solid);
    assert_eq!(done.body.faces().len(), 3);
}

/// The edges of `faces` that each share with a face not among them.
fn rim(b: &Brep, faces: &[FaceId]) -> Vec<scx_brep::EdgeId> {
    let mut out: Vec<scx_brep::EdgeId> = b
        .edges()
        .filter(|e| {
            let fs: Vec<FaceId> = e.fins().map(|f| f.face).collect();
            fs.iter().filter(|f| faces.contains(f)).count() == 1
        })
        .map(scx_brep::Edge::id)
        .collect();
    out.sort_unstable();
    out
}

#[test]
fn a_feature_cut_by_its_loop_edges_is_the_faces_on_the_seed_s_side() {
    // The pocket of a 10 cube, 4 x 4 x 4 deep from the top: its floor seeds it and its rim
    // on the top cuts it off; the feature is the floor and the four walls.
    let p = Point2::new;
    let pocket = vec![
        Segment::line(p(3.0, 3.0), p(3.0, 7.0)),
        Segment::line(p(3.0, 7.0), p(7.0, 7.0)),
        Segment::line(p(7.0, 7.0), p(7.0, 3.0)),
        Segment::line(p(7.0, 3.0), p(3.0, 3.0)),
    ];
    let block = extrude(square(10.0), vec![], 10.0).body;
    let cut = scx_make::extrude(
        &Region::new(pocket, vec![], doc().resolution()).unwrap(),
        &plain(),
        Span::new(mm(6.0), mm(11.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let b = with_cx(|cx| scx_boolean::boolean(&block, &cut, scx_boolean::BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    close(vol(&b), 1000.0 - 64.0);
    let inside = |f: FaceId| {
        let bx = b.face(f).unwrap().bounding_box().unwrap();
        bx.min().x > 2.9
            && bx.max().x < 7.1
            && bx.min().y > 2.9
            && bx.max().y < 7.1
            && bx.min().z > 5.9
    };
    let mut walls: Vec<FaceId> = b
        .faces()
        .map(scx_brep::Face::id)
        .filter(|&f| inside(f))
        .collect();
    walls.sort_unstable();
    assert_eq!(walls.len(), 5);
    let floor = *walls
        .iter()
        .find(|&&f| b.face(f).unwrap().bounding_box().unwrap().max().z < 6.1)
        .unwrap();
    let edges = rim(&b, &walls);
    assert_eq!(edges.len(), 4);
    let f = Feature::bounded_by(&b, floor, &edges, Rebuild::PlanarCap).unwrap();
    assert_eq!(f.faces, walls);
    let done = run(&b, &[f]).unwrap();
    close(vol(&done.body), 1000.0);
    // Without one rim edge the loop does not cut the pocket off: the faces reached run round
    // the gap, and the edge's two faces are both reached.
    let open = Feature::bounded_by(&b, floor, &edges[1..], Rebuild::Extend).unwrap_err();
    assert_eq!(
        open,
        LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::LoopDoesNotSplit {
            edge: edges[1],
        }))
    );
    // A face or an edge not in the body.
    let other = extrude(square(1.0), vec![], 1.0).body;
    assert!(Feature::bounded_by(&other, floor, &edges, Rebuild::Extend).is_err());
}

/// The pin's square groove (`issue_3218_defeature_limits.rs`): a shaft of radius 5, 20 long,
/// turned about `z`, with a groove to radius 4 from `z = 8` to `z = 12`; and its three faces.
fn grooved() -> (Brep, Vec<FaceId>) {
    let pts = [
        (0.0, 0.0),
        (5.0, 0.0),
        (5.0, 8.0),
        (4.0, 8.0),
        (4.0, 12.0),
        (5.0, 12.0),
        (5.0, 20.0),
        (0.0, 20.0),
    ];
    let p: Vec<Point2> = pts.iter().map(|&(x, y)| Point2::new(x, y)).collect();
    let segs = (0..p.len())
        .map(|i| Segment::line(p[i], p[(i + 1) % p.len()]))
        .collect();
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    let up = scx_num::frame::Frame::new(
        scx_num::vector3d::Point3::ORIGIN,
        scx_num::vector3d::Vec3::new(0.0, -1.0, 0.0),
        scx_num::vector3d::Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let b = scx_make::revolve(
        &region,
        &up,
        scx_make::Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let groove: Vec<FaceId> = b
        .faces()
        .filter(|f| {
            let bx = f.bounding_box().unwrap();
            bx.min().z > 7.5 && bx.max().z < 12.5
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(groove.len(), 3);
    (b, groove)
}

#[test]
fn a_feature_s_reach_bounds_how_far_its_neighbours_grow() {
    // The rims are 4 apart: a quarter each way does not close the gap, two each way does.
    let (b, groove) = grooved();
    let short = Feature::extended(groove.clone()).within(mm(0.25));
    let err = run(&b, &[short]).unwrap_err();
    assert!(
        matches!(
            err,
            LocalError::Refused(LocalRefusal::Delete(
                DeleteRefusal::InsufficientReach { .. }
            ))
        ),
        "{err:?}"
    );
    let done = run(&b, &[Feature::extended(groove).within(mm(2.0))]).unwrap();
    close(vol(&done.body), PI * 25.0 * 20.0);
}

#[test]
fn a_hole_separated_is_its_bore_filled() {
    // The hole comes off capped; its own body is the bore the caps closed, nothing stood out.
    let (b, h0, _) = two_holes();
    let s = with_cx(|cx| separate(&b, &Feature::capped(vec![h0]), cx)).unwrap();
    close(vol(&s.base.body), 2000.0 - PI * 40.0);
    close(vol(&s.filled), PI * 40.0);
    assert_eq!(class(&s.filled), Class::Solid);
    assert_eq!(s.stood.faces().len(), 0);
}

#[test]
fn a_groove_separated_is_the_ring_its_neighbours_filled() {
    let (b, groove) = grooved();
    let s = with_cx(|cx| separate(&b, &Feature::extended(groove), cx)).unwrap();
    close(vol(&s.filled), PI * (25.0 - 16.0) * 4.0);
    assert_eq!(s.stood.faces().len(), 0);
}

#[test]
fn a_tip_separated_is_the_frustum_it_stood_out_with() {
    // The shaft's cone and disc tip, capped: its own body is the frustum from radius 5 to 2
    // over 3, and nothing was filled.
    let pts = [
        (0.0, 0.0),
        (5.0, 0.0),
        (5.0, 20.0),
        (2.0, 23.0),
        (0.0, 23.0),
    ];
    let p: Vec<Point2> = pts.iter().map(|&(x, y)| Point2::new(x, y)).collect();
    let segs = (0..p.len())
        .map(|i| Segment::line(p[i], p[(i + 1) % p.len()]))
        .collect();
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    let up = scx_num::frame::Frame::new(
        scx_num::vector3d::Point3::ORIGIN,
        scx_num::vector3d::Vec3::new(0.0, -1.0, 0.0),
        scx_num::vector3d::Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let b = scx_make::revolve(
        &region,
        &up,
        scx_make::Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let tip: Vec<FaceId> = b
        .faces()
        .filter(|f| f.bounding_box().unwrap().min().z > 19.5)
        .map(scx_brep::Face::id)
        .collect();
    let s = with_cx(|cx| separate(&b, &Feature::capped(tip), cx)).unwrap();
    close(vol(&s.stood), PI * (25.0 + 10.0 + 4.0));
    assert_eq!(class(&s.stood), Class::Solid);
    assert_eq!(s.filled.faces().len(), 0);
}

#[test]
fn a_bevel_separated_is_the_ring_it_stood_out_with() {
    // The pin's the_bevel_between_a_ball_and_a_plate_leaves_one_sharp_circle (#20656), its
    // removed feature: the bevel's frustum less the ball's zone between z = 0 and z = 1, its
    // volume 11 pi / 3 and its area (14 + 7 sqrt 2) pi; nothing was filled.
    let (b, cone) = common::beveled_ball_on_plate(None);
    let s = with_cx(|cx| separate(&b, &Feature::extended(vec![cone]), cx)).unwrap();
    close(vol(&s.base.body), 464.0 * PI / 3.0);
    close(vol(&s.stood), 11.0 * PI / 3.0);
    close(
        common::total_area(&s.stood),
        (14.0 + 7.0 * 2.0_f64.sqrt()) * PI,
    );
    assert_eq!(class(&s.stood), Class::Solid);
    assert_eq!(s.filled.faces().len(), 0);
}
