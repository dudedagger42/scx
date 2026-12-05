// Written for solidcorex. Apache-2.0.
//! The pin's merge, classify and intersection fixes of research 80 PM1-5-d, rows PF48 and
//! PF49, as truth cases of scx's Boolean (research 88 "PF48/PF49 as built"):
//!
//! - #24077: a box joined flush onto one piece of a two-piece body keeps the
//!   other piece solid.
//! - #24065: a face lying on the other body's face is kept when one of its edge points sits on
//!   that body's edge (a box filling a trough that touches the bottom).
//! - #22459: a coincident face pair classifies each face's own edge only against that edge and
//!   its ends (a pocket whose two parallel edges are 1.3e-5 apart, across a record round trip).
//! - #22458: planar faces sharing coincident line edges read coincidence at one tolerance (a
//!   shelf shifted `d` inside a pocket, across the coincidence window).
//! - #24029: a vertex near an edge's end, inside that end's wider accuracy, does not stop the
//!   union at the edge split.
//! - PF730 (no pin PR): a section as short as the coincidence window, from a rim of one body to
//!   a rim of the other, runs along neither edge and is kept.
//!
//! Each result is judged by the contract (`scx_check::contract`), its solid regions and its
//! volume against the closed form; nothing is read from the pin.
#![allow(
    clippy::disallowed_methods, // the closed forms are the tests' own reference, not kernel arithmetic
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Contacts, ContractError};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Recorded};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn at(o: [f64; 3]) -> Frame {
    frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

/// The block with corner `o` and edges `size`.
fn blk(o: [f64; 3], size: [f64; 3]) -> Brep {
    block(&at(o), size.map(mm), &Document::default())
        .unwrap()
        .body
}

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Result<Brep, BooleanError> {
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx).map(|d| d.body)
}

fn go(a: &Brep, b: &Brep, op: BooleanOp, what: &str) -> Brep {
    run(a, b, op).unwrap_or_else(|e| panic!("{what} {op:?}: {e:?}"))
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The solid regions of `body`.
fn solids(body: &Brep) -> usize {
    body.regions().filter(|r| r.is_solid()).count()
}

/// The faces, edges and vertices of `body`.
fn counts(body: &Brep) -> [usize; 3] {
    [
        body.faces().len(),
        body.edges().len(),
        body.vertices().len(),
    ]
}

/// `body` keeps the contract: closed, manifold up to radial contacts, outward.
fn proved(body: &Brep, what: &str) {
    let doc = Document::with_resolution(body.resolution());
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    match scx_check::contract(body, &mut cx, Contacts::Radial) {
        Ok(_) | Err(ContractError::Mass(_)) => {}
        Err(e) => panic!("{what}: {e:?}"),
    }
}

/// `body` moved by `map`.
fn moved(body: &Brep, map: &Affine) -> Brep {
    let doc = Document::with_resolution(body.resolution());
    let mut d = body.edit();
    d.transform(map, &doc).unwrap();
    d.finish(&doc).unwrap().0
}

// ---------------------------------------------------------------------------------------
// #24077

/// #24077: a bar 180 x 24 x 7 that already carries a separate cylinder (r 6,
/// 5 high, beside it) is joined with a box 12 x 24 x 8 flush on its sides, standing 2 above
/// it. Joining the box splits the space around the bar; the pin then nested the cylinder's
/// shell by a ray that crossed the bar and met the box's cap from inside, took the bar's region
/// for the cylinder's, and made the cylinder a void in the bar. Here the cylinder's seam is at
/// 0.6131 rad (the pin's extruded circle) and at 0 (its primitive). The answer is exact: two
/// solids, the bar, the cylinder and the box's 12 x 24 x 2 above the bar.
#[test]
fn a_flush_box_join_keeps_a_separate_cylinder_solid() {
    let bar = blk([-90.0, -12.0, 125.0], [180.0, 24.0, 7.0]);
    let cap = blk([-76.0, -12.0, 126.0], [12.0, 24.0, 8.0]);
    let want = 180.0 * 24.0 * 7.0 + PI * 36.0 * 5.0 + 12.0 * 24.0 * 2.0;
    for seam in [0.6131_f64, 0.0] {
        let (s, c) = seam.sin_cos();
        let cylinder = cylinder(
            &frame([-80.0, -25.0, 120.0], [0.0, 0.0, 1.0], [c, s, 0.0]),
            mm(6.0),
            mm(5.0),
            &Document::default(),
        )
        .unwrap()
        .body;
        let what = format!("seam {seam}");
        let two = go(&bar, &cylinder, BooleanOp::Union, &what);
        assert_eq!(solids(&two), 2, "{what}: bar and cylinder");
        let joined = go(&two, &cap, BooleanOp::Union, &what);
        proved(&joined, &what);
        assert_eq!(solids(&joined), 2, "{what}");
        for r in joined.regions().filter(|r| r.is_solid()) {
            assert_eq!(r.shells().count(), 1, "{what}: a solid with a void");
        }
        let v = volume(&joined);
        assert!(
            (v - want).abs() <= 1e-9 * want,
            "{what}: {v} against {want}"
        );
        // the box's other order
        let other = go(&cap, &two, BooleanOp::Union, &what);
        proved(&other, &what);
        assert_eq!(solids(&other), 2, "{what}, swapped");
        let v = volume(&other);
        assert!((v - want).abs() <= 1e-9 * want, "{what}, swapped: {v}");
    }
}

// ---------------------------------------------------------------------------------------
// #24065

/// #24065: a cradle, the block [0, 218] x [0, 90] x [0, 60] less the trough, a
/// cylinder of radius 100 along y with its axis at x = 109, z = 100, which touches the bottom
/// along x = 109, joined with the box [20, 198] x [20, 70] x [0, 25] that fills the trough.
/// The cradle's bottom inside the box lies on the box's bottom, and the line x = 109 where the
/// trough touches it lies on the box's bottom face. The pin fired a ray from a point of that
/// line, along the box's edge, and deleted the face. The join adds the trough's 50 between
/// y = 20 and 70: its section is the circle's segment below z = 25, 75 from the axis,
/// S = 100² acos(0.75) - 75 sqrt(100² - 75²).
#[test]
fn a_box_filling_a_trough_that_touches_the_bottom_joins() {
    let trough = cylinder(
        &frame([109.0, -1.0, 100.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
        mm(100.0),
        mm(92.0),
        &Document::default(),
    )
    .unwrap()
    .body;
    let cradle = go(
        &blk([0.0; 3], [218.0, 90.0, 60.0]),
        &trough,
        BooleanOp::Subtract,
        "cradle",
    );
    proved(&cradle, "cradle");
    let fill = blk([20.0, 20.0, 0.0], [178.0, 50.0, 25.0]);
    let segment =
        100.0_f64.powi(2) * 0.75_f64.acos() - 75.0 * (100.0_f64.powi(2) - 75.0_f64.powi(2)).sqrt();
    let want = volume(&cradle) + 50.0 * segment;
    for (what, a, b) in [
        ("cradle, box", &cradle, &fill),
        ("box, cradle", &fill, &cradle),
    ] {
        let joined = go(a, b, BooleanOp::Union, what);
        proved(&joined, what);
        let v = volume(&joined);
        assert!(
            (v - want).abs() <= 1e-9 * want,
            "{what}: {v} against {want}"
        );
    }
}

/// #24261 (#24090, PF71): the same cradle and box, cut and intersected, either way round. The
/// cradle has two edges on the line x = 109, z = 0: the one between the trough's two faces and
/// the one between the bottom's two faces, and the box's bottom lies on the cradle's. The pin
/// related the box's split edge to the trough's edge rather than to the bottom faces' shared
/// edge, left the bottom pair unmatched, and kept both bottoms (or two copies of one).
/// With B = 178 x 50 x 25 and S as above: the box less the trough's part is B - 50 S; the
/// cradle less the box leaves two pieces, y < 20 and y > 70; the box less the cradle is the
/// trough's part, 50 S.
#[test]
fn a_box_filling_a_trough_that_touches_the_bottom_cuts_and_intersects_either_way() {
    let trough = cylinder(
        &frame([109.0, -1.0, 100.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
        mm(100.0),
        mm(92.0),
        &Document::default(),
    )
    .unwrap()
    .body;
    let cradle = go(
        &blk([0.0; 3], [218.0, 90.0, 60.0]),
        &trough,
        BooleanOp::Subtract,
        "cradle",
    );
    let fill = blk([20.0, 20.0, 0.0], [178.0, 50.0, 25.0]);
    let segment =
        100.0_f64.powi(2) * 0.75_f64.acos() - 75.0 * (100.0_f64.powi(2) - 75.0_f64.powi(2)).sqrt();
    let boxed = 178.0 * 50.0 * 25.0;
    let filled = boxed - 50.0 * segment;
    let c = volume(&cradle);
    for (what, a, b, op, want, pieces) in [
        (
            "cradle less box",
            &cradle,
            &fill,
            BooleanOp::Subtract,
            c - filled,
            2,
        ),
        (
            "box less cradle",
            &fill,
            &cradle,
            BooleanOp::Subtract,
            50.0 * segment,
            1,
        ),
        (
            "cradle and box",
            &cradle,
            &fill,
            BooleanOp::Intersect,
            filled,
            2,
        ),
        (
            "box and cradle",
            &fill,
            &cradle,
            BooleanOp::Intersect,
            filled,
            2,
        ),
    ] {
        let got = go(a, b, op, what);
        proved(&got, what);
        let v = volume(&got);
        assert!(
            (v - want).abs() <= 1e-9 * want,
            "{what}: {v} against {want}"
        );
        assert_eq!(solids(&got), pieces, "{what}");
    }
}

// ---------------------------------------------------------------------------------------
// #22459

/// #22459: a block less a C-shaped pocket whose top face is coplanar with the block's and
/// whose two parallel edges on it are `d` = 1.3169768e-5 apart (past the resolution, under
/// twice it). The pin split the pocket's own edge at the vertices across the gap when it
/// classified the coincident face pair, after a record round trip put the coplanar face first.
/// Each pairing of the operands as made and read back from their record cuts to one valid
/// solid of 15 faces, 36 edges and 24 vertices: the block less the pocket, 59662.03125 - 201 d.
#[test]
fn a_coplanar_pocket_with_a_narrow_gap_cuts_across_a_record_round_trip() {
    let d = 1.316_976_8e-5;
    let s = 10.0;
    let outer = blk(
        [-14.625 * s, -45.375 * s, -100.5 * s],
        [29.25 * s, 90.75 * s, 100.5 * s],
    );
    let notch = blk(
        [-20.0 * s, 37.875 * s, -101.0 * s],
        [(34.625 - d) * s, 2.0 * s, 102.0 * s],
    );
    let pocket = moved(
        &go(&outer, &notch, BooleanOp::Subtract, "pocket"),
        &Affine::uniform_scaling(Point3::new(0.0, 0.0, 0.0), 1.0 / s).unwrap(),
    );
    assert_eq!(
        counts(&pocket),
        [10, 24, 16],
        "the pocket keeps its narrow wall"
    );
    let target = blk([-16.5, -47.5, -102.25], [33.0, 95.0, 102.25]);
    let want = 59_662.031_25 - 201.0 * d;
    let doc = Document::default();
    let round = |b: &Brep| {
        let bytes = scx_record::encode(b).unwrap();
        scx_record::decode(&bytes, &doc, scx_record::Limits::default()).unwrap()
    };
    let (target_rt, pocket_rt) = (round(&target), round(&pocket));
    for (what, a, b) in [
        ("made, made", &target, &pocket),
        ("read, made", &target_rt, &pocket),
        ("made, read", &target, &pocket_rt),
        ("read, read", &target_rt, &pocket_rt),
    ] {
        let cut = go(a, b, BooleanOp::Subtract, what);
        proved(&cut, what);
        assert_eq!(solids(&cut), 1, "{what}");
        let v = volume(&cut);
        assert!((v - want).abs() < 1e-6, "{what}: {v} against {want}");
        assert_eq!(counts(&cut), [15, 36, 24], "{what}");
    }
}

// ---------------------------------------------------------------------------------------
// #22458

/// #22458: the block 20³ less the pocket [2, 18] x [2, 18] x [2, 20], joined with a shelf 16
/// x 2 x 18 at x = 2 - d: it overhangs the pocket's left wall by `d` and stops `d` short of its
/// right wall. The pin mated the shelf's edges with the wall's at twice the resolution while
/// its plane test read the resolution, and refused `[5e-6, 2e-5)`. Here the shelf's end and the
/// wall are one plane within the resolution (`d < 1e-5`, two pockets: 16 faces, the block's
/// 3968 less nothing, the shelf's end taken as the wall), and apart past it (one C-shaped
/// pocket: 15 faces, 3968 - 36 d). Past the resolution the shelf's top edge keeps a stub
/// `d` long outside the pocket, which the face-face stage once took as running along the
/// wall's rim (its samples stop short of the stub's far end) up to 8/7 of the resolution.
/// The pin still mates the shelf at every `d` probed from 1.01e-5 to 2e-5 (volume 3968) and
/// keeps the gap at 2.01e-5; the exact volume over all of it is `3968 - 36 d`, held here.
/// `d = 1e-5` itself, the overhang a rounding past the resolution, is left out (PF605).
#[test]
fn a_shifted_shelf_joins_across_the_coincidence_window() {
    let body = go(
        &blk([0.0; 3], [20.0; 3]),
        &blk([2.0; 3], [16.0, 16.0, 18.0]),
        BooleanOp::Subtract,
        "pocketed",
    );
    let within = [0.0, 4.9e-6, 5.0e-6, 7.0e-6, 9.9e-6];
    let apart = [
        1.000_001e-5,
        1.01e-5,
        1.1e-5,
        1.316_976_8e-5,
        1.9e-5,
        1.99e-5,
        2.0e-5,
        2.01e-5,
    ];
    for (d, one) in within
        .map(|d| (d, true))
        .into_iter()
        .chain(apart.map(|d| (d, false)))
    {
        let what = format!("d {d:e}");
        let shelf = blk([2.0 - d, 8.0, 2.0], [16.0, 2.0, 18.0]);
        let joined = go(&body, &shelf, BooleanOp::Union, &what);
        proved(&joined, &what);
        assert_eq!(solids(&joined), 1, "{what}");
        let (want, faces) = if one {
            (3968.0, 16)
        } else {
            (3968.0 - 36.0 * d, 15)
        };
        let v = volume(&joined);
        assert!((v - want).abs() <= 1e-9, "{what}: {v} against {want}");
        assert_eq!(counts(&joined), [faces, 36, 24], "{what}");
    }
}

// ---------------------------------------------------------------------------------------
// #24029

fn recorded(mm: f64) -> Arc<Recorded> {
    Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
        basis: Basis::Measured,
    })
}

/// #24029: the unit block at the origin with its edges and vertices at the accuracy
/// 0.005 and its corner at the origin at 0.01 (a vertex grown to cover vertices it absorbed,
/// past its edges), joined with a 0.2 block turned so that none of its edges or faces runs
/// along the unit block's, its corner at (0.008, -0.0015, -0.0015): 0.0021 off the unit
/// block's edge along x and 0.0083 from its corner, farther than the edge's 0.005 and inside
/// the corner's 0.01. The pin paired the corner with a point inside the edge, its split took
/// that point for the end and split nothing, and the union refused. scx splits at the merged
/// points, and the small block's edge along the unit block's face, off it by the corner's
/// 0.0015, has that gap recorded as its accuracy (PF606).
///
/// The part of the small block inside the unit one, by hand: its face `x - 0.0155 = 3y + 2z`
/// and its face `3x + y = 0.2 sqrt 10 + 0.0225` cut the unit block's faces `y = 0` and
/// `z = 0` in the tetrahedron `(x1, 0, 0)`, `(x2, 0, 0)`, `(x2, 0, d/2)`,
/// `(x1 + 0.9d, 0.3d, 0)` with `d = x2 - x1`, of volume `d^3/40` (2.086e-4). Another corner
/// of the small block stands for the fourth point.
///
/// Where the pin keeps three vertices at that end (the unit block's corner, the small one's
/// and the first point; 29 edges and 19 vertices), scx has one, at the first operand's
/// corner: the small block's is within the accuracy of the unit block's, and the edge along x
/// up to the first point lies within its own of the small block's face. So there are two
/// edges and two vertices fewer, and the part left out is held to 1% of the tetrahedron,
/// where the pin's test asks 0.5%: the volume is off by 1.1e-6 with the unit block first, by
/// 1.2e-7 with the small one.
#[test]
fn a_vertex_near_an_edge_end_inside_the_end_vertex_accuracy_unions() {
    let doc = Document::default();
    let unit = blk([0.0; 3], [1.0; 3]);
    let mut d = unit.edit();
    let edges: Vec<_> = unit.edges().map(scx_brep::Edge::id).collect();
    for e in edges {
        d.edge_mut(e).unwrap().accuracy = Some(recorded(0.005));
    }
    let vertices: Vec<_> = unit.vertices().map(|v| (v.id(), v.point())).collect();
    for (v, p) in vertices {
        let acc = if p.to_vec().length() < 1e-12 {
            0.01
        } else {
            0.005
        };
        d.vertex_mut(v).unwrap().accuracy = Some(recorded(acc));
    }
    let unit = d.finish(&doc).unwrap().0;
    let small = block(
        &frame(
            [0.008, -0.0015, -0.0015],
            [1.0, -3.0, -2.0],
            [3.0, 1.0, 0.0],
        ),
        [mm(0.2); 3],
        &doc,
    )
    .unwrap()
    .body;
    for (what, a, b, corner) in [
        ("unit, small", &unit, &small, [0.0; 3]),
        ("small, unit", &small, &unit, [0.008, -0.0015, -0.0015]),
    ] {
        let u = run(a, b, BooleanOp::Union).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        proved(&u, what);
        assert_eq!(solids(&u), 1, "{what}");
        let x1 = 0.0155;
        let x2 = (0.2 * 10f64.sqrt() + 0.0225) / 3.0;
        let d = x2 - x1;
        let want = 1.0 + 0.2 * 0.2 * 0.2 - d * d * d / 40.0;
        let v = volume(&u);
        assert!((v - want).abs() < 2e-6, "{what}: {v} vs {want}");
        let counts = [u.faces().count(), u.edges().count(), u.vertices().count()];
        assert_eq!(counts, [12, 27, 17], "{what}");
        let near = |q: [f64; 3]| {
            u.vertices()
                .map(|v| (v.point() - Point3::new(q[0], q[1], q[2])).length())
                .fold(f64::INFINITY, f64::min)
        };
        assert!(near([x2, 0.0, 0.0]) < 1e-9, "{what}");
        assert!(near([x2, 0.0, d / 2.0]) < 1e-9, "{what}");
        assert!(near(corner) < 1e-9, "{what}");
        assert!(near([x1 + 0.9 * d, 0.3 * d, 0.0]) < 0.005, "{what}");
    }
}

// ---------------------------------------------------------------------------------------
// PF730

/// Two blocks overlapping by `d`, a little over the coincidence. The wall `x = 10` of one
/// crosses the floor `z = 2` of the other in a section `d` long, from a rim of the first
/// block to a rim of the second, with every point of it within coincidence of one of the
/// two. It runs along neither, so it stays. With the second block's top at `z = 10` as well,
/// the section there lies on the first block's own edge, and is still dropped. Each result
/// is the closed form's, every edge longer than the coincidence.
#[test]
fn a_sliver_from_rim_to_rim_is_kept_and_one_along_an_edge_is_not() {
    let a = blk([0.0; 3], [10.0; 3]);
    let coincidence = 1e-5;
    for d in [1.2e-5, 1.43e-5, 1.9e-5, 4e-5] {
        for top in [8.0, 10.0] {
            let b = blk([5.0, 10.0 - d, 2.0], [10.0, 10.0, top - 2.0]);
            let (va, vb, common) = (1000.0, 100.0 * (top - 2.0), 5.0 * d * (top - 2.0));
            // The tops in one plane are one face of the union, and one corner of the notch.
            let (union, notch) = if top > 9.0 {
                ([11, 27, 18], [9, 21, 14])
            } else {
                ([12, 30, 20], [10, 24, 16])
            };
            for (op, want, fev) in [
                (BooleanOp::Union, va + vb - common, union),
                (BooleanOp::Subtract, va - common, notch),
                (BooleanOp::Intersect, common, [6, 12, 8]),
            ] {
                let what = format!("d {d:e} top {top}");
                let body = go(&a, &b, op, &what);
                proved(&body, &what);
                let got = volume(&body);
                assert!(
                    (got - want).abs() <= 1e-9 * want.max(1.0),
                    "{what} {op:?}: {got}"
                );
                assert_eq!(solids(&body), 1, "{what} {op:?}");
                assert_eq!(counts(&body), fev, "{what} {op:?}");
                for e in body.edges() {
                    let [p, q] = [e.start(), e.end()].map(scx_brep::Vertex::point);
                    assert!(
                        (q - p).length() > coincidence,
                        "{what} {op:?}: a short edge"
                    );
                }
            }
        }
    }
}
