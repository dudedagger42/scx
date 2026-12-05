// Written for solidcorex. Apache-2.0.
//! `offset_faces` where the topology changes (research 80 `OF3b`): bodies of planes whose
//! offset faces cross, vanish or part from a coplanar neighbour, held to closed-form
//! volumes, the check and equal record bytes on a second run; a body that is not convex and
//! is offset past its last solid is `NoSolid`.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, Offset, OffsetError, offset_faces};
use scx_planar::{Region, Segment};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn doc() -> Document {
    Document::default()
}

fn plain() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = doc();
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

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

fn off(b: &Brep, asks: &[(FaceId, f64)]) -> Result<Done<Offset>, OffsetError> {
    let asks: Vec<(FaceId, Length)> = asks.iter().map(|&(f, d)| (f, mm(d))).collect();
    with_cx(|cx| offset_faces(b, &asks, Join::Extend, cx))
}

/// Offsets, then holds the result to its volume, the check and a second run's bytes.
fn offset(b: &Brep, asks: &[(FaceId, f64)], want: f64) -> Brep {
    let done = off(b, asks).unwrap();
    close(vol(&done.body), want);
    assert_eq!(class(&done.body), Class::Solid);
    let again = off(b, asks).unwrap();
    assert_eq!(
        scx_record::encode(&done.body).unwrap(),
        scx_record::encode(&again.body).unwrap()
    );
    done.body
}

fn all(faces: &[FaceId], d: f64) -> Vec<(FaceId, f64)> {
    faces.iter().map(|&f| (f, d)).collect()
}

/// A profile region from its corners, in the frame's (x, y).
fn region(pts: &[[f64; 2]]) -> Region {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let segs = (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(p(a[0], a[1]), p(b[0], b[1]))
        })
        .collect();
    Region::new(segs, vec![], doc().resolution()).unwrap()
}

/// The profile (x, z) extruded 20 along y: the body, its two caps, and its walls in the
/// profile's order.
fn side_profile(pts: &[[f64; 2]]) -> (Brep, Vec<FaceId>, Vec<FaceId>) {
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let made = scx_make::extrude(
        &region(pts),
        &frame,
        Span::new(mm(0.0), mm(20.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let caps = vec![made.faces.start, made.faces.end];
    (made.body, caps, made.faces.walls[0].clone())
}

#[test]
fn a_split_top_moves_one_half_out_and_in() {
    // 30 x 10 in (x, z), the top split at x = 15; 20 deep.
    let (b, _, w) = side_profile(&[
        [0.0, 0.0],
        [30.0, 0.0],
        [30.0, 10.0],
        [15.0, 10.0],
        [0.0, 10.0],
    ]);
    offset(&b, &[(w[2], 2.0)], 6000.0 + 15.0 * 2.0 * 20.0);
    offset(&b, &[(w[2], -2.0)], 6000.0 - 15.0 * 2.0 * 20.0);
    offset(&b, &[(w[2], 2.0), (w[3], 2.0)], 6000.0 + 30.0 * 2.0 * 20.0);
    // One half up, the other down: a step face 4 high joins them.
    offset(&b, &[(w[2], 2.0), (w[3], -2.0)], 6000.0);
}

#[test]
fn a_tread_moved_past_its_riser_turns_the_riser_over() {
    // A step: 30 wide, 8 high on the right, 10 high on the left of x = 15; 20 deep.
    let (b, _, w) = side_profile(&[
        [0.0, 0.0],
        [30.0, 0.0],
        [30.0, 8.0],
        [15.0, 8.0],
        [15.0, 10.0],
        [0.0, 10.0],
    ]);
    // The tread up 3 passes the top by 1: the riser now faces the other way, 1 high.
    offset(&b, &[(w[2], 3.0)], (15.0 * 10.0 + 15.0 * 11.0) * 20.0);
    // Up 2 it meets the top: the riser vanishes and the two faces are one.
    let flush = offset(&b, &[(w[2], 2.0)], 30.0 * 10.0 * 20.0);
    assert_eq!(flush.faces().len(), 6);
}

#[test]
fn a_slot_narrower_than_twice_the_offset_closes() {
    // 30 x 10 in (x, z) with a slot 4 wide and 3 deep at x = 13..17; 20 deep.
    let (b, caps, w) = side_profile(&[
        [0.0, 0.0],
        [30.0, 0.0],
        [30.0, 10.0],
        [17.0, 10.0],
        [17.0, 7.0],
        [13.0, 7.0],
        [13.0, 10.0],
        [0.0, 10.0],
    ]);
    let mut faces = caps;
    faces.extend(w);
    let closed = offset(&b, &all(&faces, 3.0), 36.0 * 16.0 * 26.0);
    assert_eq!(closed.faces().len(), 6);
    // Out 1 the slot stays open, 2 wide and 3 deep (no change of topology).
    offset(&b, &all(&faces, 1.0), 32.0 * 12.0 * 22.0 - 2.0 * 3.0 * 22.0);
}

#[test]
fn an_l_offset_inward_past_its_short_arm_keeps_the_long_one() {
    // The L of 30 x 20, arms 4 and 10 wide, 8 high: inward past 2 the short arm is gone.
    let made = scx_make::extrude(
        &region(&[
            [0.0, 0.0],
            [30.0, 0.0],
            [30.0, 4.0],
            [10.0, 4.0],
            [10.0, 20.0],
            [0.0, 20.0],
        ]),
        &plain(),
        Span::new(mm(0.0), mm(8.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let mut faces = vec![made.faces.start, made.faces.end];
    faces.extend(made.faces.walls[0].iter().copied());
    let left = offset(&made.body, &all(&faces, -3.0), 4.0 * 14.0 * 2.0);
    assert_eq!(left.faces().len(), 6);
    offset(&made.body, &all(&faces, -2.5), 5.0 * 15.0 * 3.0);
    // Past 4 nothing is left, and the L is not convex: no overshoot is measured.
    assert!(matches!(
        off(&made.body, &all(&faces, -5.0)),
        Err(OffsetError::NoSolid)
    ));
}

/// A block 40 x 30 x 10 less a pocket 4 x 10 x 5 deep from its top, `wall` from its side
/// `x = 40`, and the block's top: a Boolean's body, whose pocket faces have their material on
/// their surfaces' normal side.
fn pocketed(wall: f64) -> (Brep, FaceId) {
    let block = |o: [f64; 3], s: [f64; 3]| {
        let frame = Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap();
        scx_make::block(&frame, s.map(mm), &mut PlainCx::new().cx(&doc()))
            .unwrap()
            .body
    };
    let right = 40.0 - wall;
    let b = with_cx(|cx| {
        scx_boolean::boolean(
            &block([0.0; 3], [40.0, 30.0, 10.0]),
            &block([right - 4.0, 10.0, 5.0], [4.0, 10.0, 10.0]),
            scx_boolean::BooleanOp::Subtract,
            cx,
        )
    })
    .unwrap()
    .body;
    let top = b
        .faces()
        .find(|f| {
            matches!(f.surface(), scx_surface::Surface::Plane(p)
                if (p.frame().origin().z - 10.0).abs() < 1e-9 && p.frame().z().as_vec().z.abs() > 0.5)
        })
        .unwrap()
        .id();
    (b, top)
}

/// The pocketed block's faces but its top moved in by 1.5: the pocket grows to 7 x 13, its
/// side meeting the block's side moved in (a wall of 3, twice the distance) or passing it (a
/// wall of 2). The winding route reads each turned pocket face round its outward normal;
/// before, its polygons ran the wrong way round and the raw offset did not close
/// (`TopologyChanges`). The volume is the moved block's less the grown pocket's within it.
#[test]
fn a_pocket_grown_to_and_past_the_moved_side_of_a_boolean_body() {
    for (wall, grown) in [(3.0, 7.0), (2.0, 6.0)] {
        let (b, top) = pocketed(wall);
        let asks: Vec<(FaceId, f64)> = b
            .faces()
            .map(scx_brep::Face::id)
            .filter(|&f| f != top)
            .map(|f| (f, -1.5))
            .collect();
        offset(&b, &asks, 37.0 * 27.0 * 8.5 - grown * 13.0 * 6.5);
        let shell =
            with_cx(|cx| scx_offset::shell(&b, &[top], mm(-1.5), Join::Extend, cx)).unwrap();
        close(
            vol(&shell.body),
            11800.0 - (37.0 * 27.0 * 8.5 - grown * 13.0 * 6.5),
        );
        assert_eq!(class(&shell.body), Class::Solid);
    }
}

/// A cylinder of radius 10 and height 20 whose top rim is cut by the plane `z ∓ x = 29`
/// (`side` the sign of `x` at the cut): a lens face of a line on the top and an ellipse arc
/// on the cylinder, which at `+x` the cylinder's seam splits.
fn rim_cut_at(side: f64) -> Brep {
    let cylinder = scx_make::cylinder(&plain(), mm(10.0), mm(20.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let n = Vec3::new(side, 0.0, 1.0) * core::f64::consts::FRAC_1_SQRT_2;
    let u = Vec3::new(1.0, 0.0, -side) * core::f64::consts::FRAC_1_SQRT_2;
    let corner = Point3::new(14.5 * side, 0.0, 14.5) - u * 50.0 - Vec3::Y * 50.0;
    let cutter = scx_make::block(
        &Frame::new(corner, n, u).unwrap(),
        [mm(100.0), mm(100.0), mm(50.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    with_cx(|cx| scx_boolean::boolean(&cylinder, &cutter, scx_boolean::BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// [`rim_cut_at`] away from the cylinder's seam.
fn rim_cut() -> Brep {
    rim_cut_at(-1.0)
}

/// The rim-cut cylinder moved in by `d` past `1 / (2 - √2)`: the lens's offset plane
/// `z - x = 29 - √2 d` misses the moved cylinder and top, whose corner reaches only
/// `z - x = 30 - 2d`, so the lens is gone and the offset is the cylinder of radius `10 - d`
/// and height `20 - 2d`, three faces. Before, refused `TopologyChanges`.
#[test]
fn a_rim_cut_lens_moved_in_past_its_offset_goes() {
    let b = rim_cut();
    let faces: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    assert_eq!(faces.len(), 4);
    // At `1 / (2 - √2)` the lens's offset is a point, gone too (the pin's
    // `empty::collapsed`).
    for d in [1.0 / (2.0 - core::f64::consts::SQRT_2), 1.8, 2.0, 3.0] {
        let want = core::f64::consts::PI * (10.0 - d) * (10.0 - d) * (20.0 - 2.0 * d);
        let done = offset(&b, &all(&faces, -d), want);
        assert_eq!(done.faces().len(), 3);
    }
}

/// The lens across the cylinder's seam (three edges, the seam's vertex inside its run on
/// the cylinder) goes the same way.
#[test]
fn a_rim_cut_lens_across_the_seam_moved_in_past_its_offset_goes() {
    let b = rim_cut_at(1.0);
    let faces: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    assert_eq!(faces.len(), 4);
    for d in [1.8, 2.0, 3.0] {
        let want = core::f64::consts::PI * (10.0 - d) * (10.0 - d) * (20.0 - 2.0 * d);
        let done = offset(&b, &all(&faces, -d), want);
        assert_eq!(done.faces().len(), 3);
    }
}

/// The cylinder with its top rim cut at both `-x` and `+x` ([`rim_cut_at`]), two lenses, the
/// one at `+x` across the seam.
fn rim_cut_twice() -> Brep {
    let once = rim_cut_at(-1.0);
    let other = rim_cut_at(1.0);
    let cylinder = scx_make::cylinder(&plain(), mm(10.0), mm(20.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    // The `+x` cut is the cylinder less `rim_cut_at(1.0)`, taken off the `-x` one.
    let cut =
        with_cx(|cx| scx_boolean::boolean(&cylinder, &other, scx_boolean::BooleanOp::Subtract, cx))
            .unwrap()
            .body;
    with_cx(|cx| scx_boolean::boolean(&once, &cut, scx_boolean::BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// Both lenses go at once: each moved in past `1 / (2 - √2)`, the offset is the cylinder of
/// radius `10 - d` and height `20 - 2d`, three faces. Short of it both stay, five faces.
#[test]
fn two_rim_cut_lenses_moved_in_past_their_offsets_go() {
    let b = rim_cut_twice();
    let faces: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    assert_eq!(faces.len(), 5);
    for d in [1.8, 3.0] {
        let want = core::f64::consts::PI * (10.0 - d) * (10.0 - d) * (20.0 - 2.0 * d);
        let done = offset(&b, &all(&faces, -d), want);
        assert_eq!(done.faces().len(), 3);
    }
    let done = off(&b, &all(&faces, -1.0)).unwrap();
    assert_eq!(done.body.faces().len(), 5);
    assert_eq!(class(&done.body), Class::Solid);
}

/// Short of that the lens's offset is a face of the result, by the face-by-face offset, as
/// before.
#[test]
fn a_rim_cut_lens_moved_in_short_of_its_offset_stays() {
    let b = rim_cut();
    let faces: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    let done = off(&b, &all(&faces, -1.0)).unwrap();
    assert_eq!(done.body.faces().len(), 4);
    assert_eq!(class(&done.body), Class::Solid);
}

/// A block 40 x 30 x 10 with its top edge at `y = 30` chamfered by the plane `y + z = 39` and
/// a hole of radius 5 through it at (20, 15) (a curved face, so the winding route does not
/// take it).
fn chamfered() -> Brep {
    let block = scx_make::block(
        &plain(),
        [mm(40.0), mm(30.0), mm(10.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let n = Vec3::new(0.0, 1.0, 1.0) * core::f64::consts::FRAC_1_SQRT_2;
    let v = Vec3::new(0.0, 1.0, -1.0) * core::f64::consts::FRAC_1_SQRT_2;
    let corner = Point3::new(-10.0, 19.5, 19.5) - v * 50.0;
    let cutter = scx_make::block(
        &Frame::new(corner, n, Vec3::X).unwrap(),
        [mm(60.0), mm(100.0), mm(50.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let hole = scx_make::cylinder(
        &Frame::new(Point3::new(20.0, 15.0, -1.0), Vec3::Z, Vec3::X).unwrap(),
        mm(5.0),
        mm(12.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let minus = |a: &Brep, b: &Brep| {
        with_cx(|cx| scx_boolean::boolean(a, b, scx_boolean::BooleanOp::Subtract, cx))
            .unwrap()
            .body
    };
    minus(&minus(&block, &cutter), &hole)
}

/// The chamfered block moved in by `d` to or past `1 / (2 - √2)`: the chamfer's offset plane
/// `y + z = 39 - √2 d` misses the moved side and top, whose edge reaches only
/// `y + z = 40 - 2d`, so the chamfer is gone and the offset is the block shrunk by `d` less
/// the hole grown by `d`, nine faces. Before, refused.
#[test]
fn a_chamfer_moved_in_past_its_offset_goes() {
    let b = chamfered();
    let faces: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    assert_eq!(faces.len(), 8);
    // At `1 / (2 - √2)` the chamfer's offset is a line, gone too (the pin's
    // `empty::collapsed`).
    for d in [1.0 / (2.0 - core::f64::consts::SQRT_2), 1.8, 2.0, 3.0] {
        let h = 10.0 - 2.0 * d;
        let want = (40.0 - 2.0 * d) * (30.0 - 2.0 * d) * h
            - core::f64::consts::PI * (5.0 + d) * (5.0 + d) * h;
        let done = offset(&b, &all(&faces, -d), want);
        assert_eq!(done.faces().len(), 7);
    }
}

/// Short of that the chamfer's offset is a face of the result, as before.
#[test]
fn a_chamfer_moved_in_short_of_its_offset_stays() {
    let b = chamfered();
    let faces: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    let done = off(&b, &all(&faces, -1.0)).unwrap();
    assert_eq!(done.body.faces().len(), 8);
    assert_eq!(class(&done.body), Class::Solid);
}

fn subtract(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| scx_boolean::boolean(a, b, scx_boolean::BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// A block whose bottom face lies in the plane through `p` with normal `n`, beyond which it
/// takes everything within 50 of `p`.
fn beyond(p: Point3, n: Vec3, u: Vec3) -> Brep {
    let v = n.cross(u);
    scx_make::block(
        &Frame::new(p - u * 50.0 - v * 50.0, n, u).unwrap(),
        [mm(100.0), mm(100.0), mm(50.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// A cylinder of radius 10 mitred by the plane `z = 20 + x / 2`, its rim at the low side cut
/// by the plane `z - x = 24.5`: a lens of a line on the mitre and an ellipse arc on the
/// cylinder, whose neighbours meet in an ellipse.
fn mitred_cut() -> Brep {
    let tall = scx_make::cylinder(&plain(), mm(10.0), mm(30.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let m = Vec3::new(-0.5, 0.0, 1.0) * (1.0 / 1.25_f64.sqrt());
    let mu = Vec3::new(1.0, 0.0, 0.5) * (1.0 / 1.25_f64.sqrt());
    let mitred = subtract(&tall, &beyond(Point3::new(0.0, 0.0, 20.0), m, mu));
    let n = Vec3::new(-1.0, 0.0, 1.0) * core::f64::consts::FRAC_1_SQRT_2;
    let u = Vec3::new(1.0, 0.0, 1.0) * core::f64::consts::FRAC_1_SQRT_2;
    subtract(&mitred, &beyond(Point3::new(-12.25, 0.0, 12.25), n, u))
}

/// The mitred cylinder moved in by `d`: the moved cylinder (radius `10 - d`) meets the moved
/// mitre `z = 20 + x / 2 - d √1.25` in an ellipse whose greatest `z - x` is
/// `25 - (1/2 + √1.25) d`, at or below the moved lens's `24.5 - √2 d` from `d ≈ 2.45`. Past
/// it the lens goes, and the offset is the cylinder of radius `10 - d` from `z = d` to the
/// moved mitre, `π (10 - d)² (20 - √1.25 d - d)`, three faces. Short of it, at `d = 1`, the
/// lens stays (four faces). Before, the ellipse had no closed form and the offset was
/// refused.
#[test]
fn a_mitred_rim_cut_lens_moved_in_past_its_offset_goes() {
    let b = mitred_cut();
    let faces: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    assert_eq!(faces.len(), 4);
    for d in [3.0, 4.0] {
        let want =
            core::f64::consts::PI * (10.0 - d) * (10.0 - d) * (20.0 - 1.25_f64.sqrt() * d - d);
        let done = offset(&b, &all(&faces, -d), want);
        assert_eq!(done.faces().len(), 3);
    }
    let done = off(&b, &all(&faces, -1.0)).unwrap();
    assert_eq!(done.body.faces().len(), 4);
    assert_eq!(class(&done.body), Class::Solid);
}

/// A frustum from radius 10 at `z = 0` to 6 at `z = 20`, mitred by the plane
/// `z = 14 + x / 4`, its rim at the low side cut by the plane `z - x = 19.4`: a lens of a line
/// on the mitre and an arc on the cone, whose neighbours meet in an ellipse.
fn mitred_frustum_cut() -> Brep {
    let frustum = scx_make::cone(
        &plain(),
        [mm(10.0), mm(6.0)],
        mm(20.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let m = Vec3::new(-0.25, 0.0, 1.0) * (1.0 / 1.0625_f64.sqrt());
    let mu = Vec3::new(1.0, 0.0, 0.25) * (1.0 / 1.0625_f64.sqrt());
    let mitred = subtract(&frustum, &beyond(Point3::new(0.0, 0.0, 14.0), m, mu));
    let n = Vec3::new(-1.0, 0.0, 1.0) * core::f64::consts::FRAC_1_SQRT_2;
    let u = Vec3::new(1.0, 0.0, 1.0) * core::f64::consts::FRAC_1_SQRT_2;
    subtract(&mitred, &beyond(Point3::new(-9.7, 0.0, 9.7), n, u))
}

/// The volume of a right circular cone of half-angle `atan t`, from its apex to a plane
/// whose height over the apex along the axis is `c + s x` (`x` across the axis):
/// `π t² c³ / (3 (1 - t² s²)^(3/2))`, the ellipse's area times a third of the apex's
/// distance from the plane.
fn cone_to_plane(t: f64, c: f64, s: f64) -> f64 {
    let g = 1.0 - t * t * s * s;
    core::f64::consts::PI * t * t * c * c * c / (3.0 * g * g.sqrt())
}

/// The mitred frustum moved in by `d`. The cone moves to radius `10 - 0.2 z - √1.04 d`, its
/// apex at `H = (10 - √1.04 d) / 0.2`, and the mitre to `z = 14 + x / 4 - √1.0625 d`. Their
/// ellipse's greatest `z - x` falls below the moved lens's `19.4 - √2 d` between `d = 1` and
/// `1.5` (the lens's neighbours reach 18.01 against 17.99 at `d = 1`). Past it the lens goes,
/// and the offset is the cone from its apex down to `z = d` less the cone from its apex down
/// to the moved mitre, three faces. Short of it, at `d = 0.5`, the lens stays (four faces).
/// Before, the cone's ellipse had no closed form and the offset was refused.
#[test]
fn a_mitred_frustum_rim_cut_lens_moved_in_past_its_offset_goes() {
    let b = mitred_frustum_cut();
    let faces: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    assert_eq!(faces.len(), 4);
    for d in [2.0, 3.0] {
        let apex = (10.0 - 1.04_f64.sqrt() * d) / 0.2;
        let want = cone_to_plane(0.2, apex - d, 0.0)
            - cone_to_plane(0.2, apex - 14.0 + 1.0625_f64.sqrt() * d, 0.25);
        let done = offset(&b, &all(&faces, -d), want);
        assert_eq!(done.faces().len(), 3);
    }
    let done = off(&b, &all(&faces, -0.5)).unwrap();
    assert_eq!(done.body.faces().len(), 4);
    assert_eq!(class(&done.body), Class::Solid);
}

/// A frustum from radius 10 at `z = 0` to 6 at `z = 20` whose top rim is cut by the plane
/// `z - x = 25`: a lens of a line on the top and an arc on the cone.
fn frustum_cut() -> Brep {
    let frustum = scx_make::cone(
        &plain(),
        [mm(10.0), mm(6.0)],
        mm(20.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let n = Vec3::new(-1.0, 0.0, 1.0) * core::f64::consts::FRAC_1_SQRT_2;
    let u = Vec3::new(1.0, 0.0, 1.0) * core::f64::consts::FRAC_1_SQRT_2;
    subtract(&frustum, &beyond(Point3::new(-12.5, 0.0, 12.5), n, u))
}

/// The frustum moved in by `d`: its side, slope `k = -1/5`, moves in by `d √(1 + k²)` in
/// radius, so the moved top rim at `z = 20 - d` has radius `ρ = 6 + d/5 - d √1.04`. The lens's
/// moved plane `z - x = 25 - √2 d` lies above that rim's top `20 - d + ρ` from
/// `d = 1 / (2 + √2 - 1/5 - √1.04 - 1) ≈ 2.47` on, the lens goes, and the offset is the
/// frustum from `10 - d/5 - d √1.04` at `z = d` to `ρ` at `z = 20 - d`, three faces.
#[test]
fn a_frustum_rim_cut_lens_moved_in_past_its_offset_goes() {
    let b = frustum_cut();
    let faces: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    assert_eq!(faces.len(), 4);
    for d in [3.0, 4.0] {
        let grow = d * 1.04_f64.sqrt();
        let (r0, r1) = (10.0 - d / 5.0 - grow, 6.0 + d / 5.0 - grow);
        let h = 20.0 - 2.0 * d;
        let want = core::f64::consts::PI * h / 3.0 * (r0 * r0 + r0 * r1 + r1 * r1);
        let done = offset(&b, &all(&faces, -d), want);
        assert_eq!(done.faces().len(), 3);
    }
    // Short of it the lens's offset stays a face.
    let done = off(&b, &all(&faces, -1.0)).unwrap();
    assert_eq!(done.body.faces().len(), 4);
    assert_eq!(class(&done.body), Class::Solid);
}

/// A dome, the half ball of radius 10 above `z = 0`, its rim cut by the plane `z - 2x = 19`:
/// a lens from `x = -9.5` on the base, clear of the ball's seam (on `y = 0, x > 0`).
fn dome_cut() -> (Brep, FaceId) {
    let ball = scx_make::sphere(&plain(), mm(10.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let dome = subtract(&ball, &beyond(Point3::ORIGIN, -Vec3::Z, Vec3::X));
    let n = Vec3::new(-2.0, 0.0, 1.0) * (1.0 / 5.0_f64.sqrt());
    let u = Vec3::new(1.0, 0.0, 2.0) * (1.0 / 5.0_f64.sqrt());
    let b = subtract(&dome, &beyond(Point3::new(-7.6, 0.0, 3.8), n, u));
    // The lens: the plane face off the base.
    let lens = b
        .faces()
        .find(|f| {
            matches!(f.surface(), scx_surface::Surface::Plane(_))
                && f.bounding_box().unwrap().max().z > 1.0
        })
        .unwrap()
        .id();
    (b, lens)
}

/// The dome with its ball and base moved in by `d` and the lens kept: the moved ball (radius
/// `10 - d`) meets the moved base `z = d` in the circle of radius `√(100 - 20d)`, whose top
/// along the lens's normal, `(d + 2√(100 - 20d)) / √5`, is below the lens's `19 / √5` from
/// `d ≈ 0.95` on. The lens goes and the offset is the cap of the ball of radius `10 - d`
/// above `z = d`, of height `h = 10 - 2d`: `π h² (3(10 - d) - h) / 3`, two faces. (The
/// moved ball reaches `10 - d` along the normal, below `19 / √5` too.)
#[test]
fn a_dome_rim_cut_lens_its_neighbours_move_past_goes() {
    let (b, lens) = dome_cut();
    let faces: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    assert_eq!(faces.len(), 3);
    let others: Vec<FaceId> = faces.iter().copied().filter(|&f| f != lens).collect();
    for d in [2.0, 4.0] {
        let h = 10.0 - 2.0 * d;
        let want = core::f64::consts::PI * h * h * (3.0 * (10.0 - d) - h) / 3.0;
        let done = offset(&b, &all(&others, -d), want);
        assert_eq!(done.faces().len(), 2);
    }
}
