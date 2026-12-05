// Written for solidcorex. Apache-2.0.
//! `delete_faces` where the neighbours on both sides of the gap lie on one surface (research 74
//! CO28): ring, V and round grooves on a shaft, a bore and a frustum, a countersink, a side
//! notch, an open slot, one and two flats and a half ring's rim rounds, each healed and held to the closed-form volume of the
//! solid without the feature, to the check and to a second run's bytes. Also a lens cut off a
//! shaft's rim, whose two neighbours meet along the rim's own circle.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::common;

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use common::{class, doc, mm, with_cx};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::Done;
use scx_brep::{Brep, FaceId};
use scx_check::Class;
use scx_local::{Deleted, LocalError, delete_faces};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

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
    let done = match delete(b, faces) {
        Ok(d) => d,
        Err(e) => panic!("{e:?}"),
    };
    close(vol(&done.body), want);
    assert_eq!(class(&done.body), Class::Solid);
    let again = delete(b, faces).unwrap();
    assert_eq!(
        scx_record::encode(&done.body).unwrap(),
        scx_record::encode(&again.body).unwrap()
    );
    done
}

fn faces_in(b: &Brep, lo: [f64; 3], hi: [f64; 3]) -> Vec<FaceId> {
    let within = Extent3d::hull([
        Point3::new(lo[0], lo[1], lo[2]),
        Point3::new(hi[0], hi[1], hi[2]),
    ])
    .unwrap();
    b.faces()
        .filter(|f| f.bounding_box().unwrap().is_contained_by(&within, 1e-3))
        .map(scx_brep::Face::id)
        .collect()
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// The closed (rho, z) profile turned a full turn about the z axis.
fn turned(segs: Vec<Segment>) -> Brep {
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    let up = Frame::new(
        Point3::ORIGIN,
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

fn polygon(pts: &[[f64; 2]]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(p(a[0], a[1]), p(b[0], b[1]))
        })
        .collect()
}

fn frame_at(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn block_at(lo: [f64; 3], size: [f64; 3]) -> Brep {
    scx_make::block(&frame_at(lo), size.map(mm), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn cylinder_at(o: [f64; 3], r: f64, h: f64) -> Brep {
    scx_make::cylinder(&frame_at(o), mm(r), mm(h), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn minus(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| boolean(a, b, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

#[test]
fn a_shaft_ring_groove_deleted_gives_the_shaft() {
    let b = turned(polygon(&[
        [0.0, 0.0],
        [5.0, 0.0],
        [5.0, 8.0],
        [4.0, 8.0],
        [4.0, 12.0],
        [5.0, 12.0],
        [5.0, 20.0],
        [0.0, 20.0],
    ]));
    let g = faces_in(&b, [-5.0, -5.0, 8.0], [5.0, 5.0, 12.0]);
    assert_eq!(g.len(), 3);
    healed(&b, &g, PI * 25.0 * 20.0);
}

#[test]
fn a_shaft_v_groove_deleted_gives_the_shaft() {
    let b = turned(polygon(&[
        [0.0, 0.0],
        [5.0, 0.0],
        [5.0, 8.0],
        [3.0, 10.0],
        [5.0, 12.0],
        [5.0, 20.0],
        [0.0, 20.0],
    ]));
    let g = faces_in(&b, [-5.0, -5.0, 8.0], [5.0, 5.0, 12.0]);
    assert_eq!(g.len(), 2);
    healed(&b, &g, PI * 25.0 * 20.0);
}

#[test]
fn a_shaft_round_groove_deleted_gives_the_shaft() {
    let b = turned(vec![
        Segment::line(p(0.0, 0.0), p(5.0, 0.0)),
        Segment::line(p(5.0, 0.0), p(5.0, 8.5)),
        Segment::arc(p(5.0, 10.0), p(5.0, 8.5), p(5.0, 11.5), Sense::Reversed),
        Segment::line(p(5.0, 11.5), p(5.0, 20.0)),
        Segment::line(p(5.0, 20.0), p(0.0, 20.0)),
        Segment::line(p(0.0, 20.0), p(0.0, 0.0)),
    ]);
    let g = faces_in(&b, [-5.0, -5.0, 8.5], [5.0, 5.0, 11.5]);
    assert_eq!(g.len(), 1);
    healed(&b, &g, PI * 25.0 * 20.0);
}

#[test]
fn a_bore_ring_groove_deleted_gives_the_tube() {
    let b = turned(polygon(&[
        [4.0, 0.0],
        [10.0, 0.0],
        [10.0, 20.0],
        [4.0, 20.0],
        [4.0, 12.0],
        [6.0, 12.0],
        [6.0, 8.0],
        [4.0, 8.0],
    ]));
    let g = faces_in(&b, [-6.0, -6.0, 8.0], [6.0, 6.0, 12.0]);
    assert_eq!(g.len(), 3);
    healed(&b, &g, PI * (100.0 - 16.0) * 20.0);
}

#[test]
fn a_frustum_ring_groove_deleted_gives_the_frustum() {
    let b = turned(polygon(&[
        [0.0, 0.0],
        [6.0, 0.0],
        [4.8, 8.0],
        [4.0, 8.0],
        [4.0, 12.0],
        [4.2, 12.0],
        [3.0, 20.0],
        [0.0, 20.0],
    ]));
    let g = faces_in(&b, [-4.8, -4.8, 8.0], [4.8, 4.8, 12.0]);
    assert_eq!(g.len(), 3);
    healed(&b, &g, PI * 20.0 / 3.0 * (36.0 + 18.0 + 9.0));
}

#[test]
fn a_countersink_deleted_gives_the_plain_hole() {
    let hole = turned(polygon(&[
        [0.0, -1.0],
        [2.0, -1.0],
        [2.0, 8.0],
        [5.0, 11.0],
        [0.0, 11.0],
    ]));
    let b = minus(&block_at([-10.0, -5.0, 0.0], [20.0, 10.0, 10.0]), &hole);
    let g = faces_in(&b, [-5.0, -5.0, 8.0], [5.0, 5.0, 10.0]);
    assert_eq!(g.len(), 1);
    healed(&b, &g, 2000.0 - PI * 4.0 * 10.0);
}

#[test]
fn a_side_notch_deleted_gives_the_block() {
    let b = minus(
        &block_at([0.0; 3], [20.0, 10.0, 10.0]),
        &cylinder_at([10.0, 0.0, -1.0], 3.0, 12.0),
    );
    let g = faces_in(&b, [7.0, 0.0, 0.0], [13.0, 3.0, 10.0]);
    assert!(!g.is_empty());
    healed(&b, &g, 2000.0);
}

#[test]
fn an_open_slot_deleted_gives_the_block() {
    let outline = vec![
        Segment::line(p(8.0, -1.0), p(12.0, -1.0)),
        Segment::line(p(12.0, -1.0), p(12.0, 5.0)),
        Segment::arc(p(10.0, 5.0), p(12.0, 5.0), p(8.0, 5.0), Sense::Forward),
        Segment::line(p(8.0, 5.0), p(8.0, -1.0)),
    ];
    let region = Region::new(outline, vec![], doc().resolution()).unwrap();
    let tool = scx_make::extrude(
        &region,
        &frame_at([0.0; 3]),
        scx_make::Span::new(mm(-1.0), mm(11.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let b = minus(&block_at([0.0; 3], [20.0, 10.0, 10.0]), &tool);
    let g = faces_in(&b, [8.0, 0.0, 0.0], [12.0, 7.0, 10.0]);
    assert_eq!(g.len(), 3);
    healed(&b, &g, 2000.0);
}

#[test]
fn two_flats_deleted_give_the_shaft() {
    let shaft = cylinder_at([0.0; 3], 5.0, 20.0);
    let a = minus(&shaft, &block_at([4.0, -6.0, -1.0], [2.0, 12.0, 22.0]));
    let b = minus(&a, &block_at([-6.0, -6.0, -1.0], [2.0, 12.0, 22.0]));
    let mut g = faces_in(&b, [4.0, -5.0, 0.0], [4.0, 5.0, 20.0]);
    g.extend(faces_in(&b, [-4.0, -5.0, 0.0], [-4.0, 5.0, 20.0]));
    assert_eq!(g.len(), 2);
    healed(&b, &g, PI * 25.0 * 20.0);
}

/// The faces on a torus: the rounds of a turned profile.
fn tori(b: &Brep) -> Vec<FaceId> {
    b.faces()
        .filter(|f| matches!(f.surface(), scx_surface::Surface::Torus(_)))
        .map(scx_brep::Face::id)
        .collect()
}

/// Half a ring of tube radius 2 about a centre circle of radius 6, cut flat at `z = 0`, its
/// outer rim (or both rims) rounded at 0.5: deleting the rounds gives the half ring,
/// `pi^2 R r^2`.
fn half_ring(both: bool) -> Brep {
    let s2 = 2.0_f64.sqrt();
    let o = p(6.0 + s2, 0.5);
    let i = p(6.0 - s2, 0.5);
    let to = p(6.0 + s2 * 4.0 / 3.0, 2.0 / 3.0);
    let ti = p(6.0 - s2 * 4.0 / 3.0, 2.0 / 3.0);
    let segs = if both {
        vec![
            Segment::line(p(6.0 - s2, 0.0), p(6.0 + s2, 0.0)),
            Segment::arc(o, p(6.0 + s2, 0.0), to, Sense::Forward),
            Segment::arc(p(6.0, 0.0), to, ti, Sense::Forward),
            Segment::arc(i, ti, p(6.0 - s2, 0.0), Sense::Forward),
        ]
    } else {
        vec![
            Segment::line(p(4.0, 0.0), p(6.0 + s2, 0.0)),
            Segment::arc(o, p(6.0 + s2, 0.0), to, Sense::Forward),
            Segment::arc(p(6.0, 0.0), to, p(4.0, 0.0), Sense::Forward),
        ]
    };
    turned(segs)
}

#[test]
fn a_half_rings_outer_rim_round_deleted_gives_the_half_ring() {
    let b = half_ring(false);
    let big = 2.0 * 2.0;
    let mut g: Vec<FaceId> = tori(&b);
    // The round: the torus face below the tube's top.
    g.retain(|&f| b.face(f).unwrap().bounding_box().unwrap().max().z < 1.0);
    assert_eq!(g.len(), 1);
    healed(&b, &g, PI * PI * 6.0 * big);
}

#[test]
fn a_half_rings_rim_rounds_deleted_give_the_half_ring() {
    let b = half_ring(true);
    let mut g: Vec<FaceId> = tori(&b);
    g.retain(|&f| b.face(f).unwrap().bounding_box().unwrap().max().z < 1.0);
    assert_eq!(g.len(), 2);
    healed(&b, &g, PI * PI * 6.0 * 4.0);
}

#[test]
fn a_shaft_flat_deleted_gives_the_shaft() {
    let shaft = cylinder_at([0.0; 3], 5.0, 20.0);
    let b = minus(&shaft, &block_at([4.0, -6.0, -1.0], [2.0, 12.0, 22.0]));
    let g = faces_in(&b, [4.0, -5.0, 0.0], [4.0, 5.0, 20.0]);
    assert_eq!(g.len(), 1);
    healed(&b, &g, PI * 25.0 * 20.0);
}

/// The bore on both sides of the keyway is one face, and the boolean leaves the gap's uses
/// meeting at a vertex; read the way out of the material they chain, and the gap closes on
/// the bore: the block less the bore, `20 * 20 * 10 - pi 4^2 10`.
#[test]
fn a_hub_keyway_deleted_gives_the_hub() {
    let hub = minus(
        &block_at([-10.0, -10.0, 0.0], [20.0, 20.0, 10.0]),
        &cylinder_at([0.0, 0.0, -1.0], 4.0, 12.0),
    );
    let b = minus(&hub, &block_at([-1.0, 0.0, -1.0], [2.0, 5.5, 12.0]));
    let g = faces_in(&b, [-1.0, 3.0, 0.0], [1.0, 5.5, 10.0]);
    assert_eq!(g.len(), 3);
    healed(&b, &g, 4000.0 - PI * 160.0);
}

/// A shaft of radius 10 and height 20 whose top rim is cut by a plane at 45°, `±x + z = 29`
/// (`side` the sign): a lens of a line on the top and an ellipse arc on the side.
fn rim_cut(side: f64) -> (Brep, Vec<FaceId>) {
    let shaft = cylinder_at([0.0; 3], 10.0, 20.0);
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
    let b = minus(&shaft, &cutter);
    let g = lens_at(&b, side);
    (b, g)
}

/// The rim cut's lens face at `side` of `b`.
fn lens_at(b: &Brep, side: f64) -> Vec<FaceId> {
    let (lo, hi) = if side > 0.0 {
        (9.0, 10.0)
    } else {
        (-10.0, -9.0)
    };
    let g = faces_in(b, [lo, -5.0, 19.0], [hi, 5.0, 20.0]);
    assert_eq!(g.len(), 1);
    g
}

/// A lens away from the shaft's seam: its two neighbours' spokes are the two arcs of the
/// rim, split at the seam's vertex; one runs on to the other's junction and the shaft's
/// sharp rim is back, `pi 10^2 20`, three faces.
#[test]
fn a_rim_cut_lens_deleted_gives_the_shaft() {
    let (b, g) = rim_cut(-1.0);
    let done = healed(&b, &g, PI * 100.0 * 20.0);
    assert_eq!(done.body.faces().count(), 3);
}

/// A lens across the shaft's seam holds the seam's top vertex inside its side run, and both
/// junctions take the one rim arc left: the seam runs up to the top and the arc on round the
/// whole turn from there, the shaft again, three faces.
#[test]
fn a_rim_cut_lens_across_the_seam_deleted_gives_the_shaft() {
    let (b, g) = rim_cut(1.0);
    let done = healed(&b, &g, PI * 100.0 * 20.0);
    assert_eq!(done.body.faces().count(), 3);
}

/// The shaft with its rim cut at both `-x` and `+x`: each lens deleted in turn, in either
/// order, gives the shaft back, `pi 10^2 20`, three faces.
#[test]
fn two_rim_cut_lenses_deleted_in_turn_give_the_shaft() {
    let shaft = cylinder_at([0.0; 3], 10.0, 20.0);
    let (minus_x, _) = rim_cut(-1.0);
    let (plus_x, _) = rim_cut(1.0);
    let b = minus(&minus_x, &minus(&shaft, &plus_x));
    assert_eq!(b.faces().count(), 5);
    for first in [-1.0, 1.0] {
        let once = delete(&b, &lens_at(&b, first)).unwrap_or_else(|e| panic!("{first}: {e:?}"));
        assert_eq!(once.body.faces().count(), 4);
        let done = healed(&once.body, &lens_at(&once.body, -first), PI * 100.0 * 20.0);
        assert_eq!(done.body.faces().count(), 3);
    }
}
