// Written for solidcorex. Apache-2.0.
//! Faces whose own boundary crosses itself or runs along itself (PF776), as sheets of one
//! plane or cylinder face with the truth by construction.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::expect_used
)]

use std::f64::consts::TAU;
use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, FaceRecord, RegionId, ShellRecord,
    VertexId, VertexRecord,
};
use scx_check::{CheckError, Finding, Findings, Scope, Undecided, Why, check, loops_cross};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{Cylinder, Plane, Surface};

fn recorded(mm: f64) -> Option<Arc<Recorded>> {
    Some(Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
        basis: Basis::Measured,
    }))
}

/// A sheet of one face, built edge by edge.
struct Sheet {
    d: Draft,
    v: Vec<VertexId>,
    /// Every edge gets this recorded accuracy.
    acc: Option<f64>,
}

type Use = (EdgeId, Sense);

impl Sheet {
    fn new(points: &[[f64; 3]]) -> Self {
        let mut d = Draft::new();
        let v = points
            .iter()
            .map(|&[x, y, z]| {
                d.add_vertex(VertexRecord::new(Point3::new(x, y, z)))
                    .unwrap()
            })
            .collect();
        Self { d, v, acc: None }
    }

    fn edge(&mut self, curve: Curve, lo: f64, hi: f64, a: usize, b: usize) -> EdgeId {
        let interval = Extent1d::new(lo, hi).unwrap();
        let mut e = EdgeGeom::new(EdgeShape::Curve { curve, interval }, [self.v[a], self.v[b]]);
        e.accuracy = self.acc.and_then(recorded);
        self.d.add_edge(e).unwrap()
    }

    fn line(&mut self, a: usize, b: usize) -> Use {
        let p = |i: usize| self.d.vertex(self.v[i]).unwrap().point();
        let (p, q) = (p(a), p(b));
        let c = Curve::Line(Line::new(p, q - p).unwrap());
        (self.edge(c, 0.0, 1.0, a, b), Sense::Forward)
    }

    /// The arc of radius `r` about `c` in the plane z = `c[2]`, from angle `lo` up to `hi`.
    fn arc(&mut self, c: [f64; 3], r: f64, lo: f64, hi: f64, a: usize, b: usize) -> Use {
        let f = Frame::new(Point3::new(c[0], c[1], c[2]), Vec3::Z, Vec3::X).unwrap();
        let c = Curve::Circle(Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap());
        (self.edge(c, lo, hi, a, b), Sense::Forward)
    }

    fn on(mut self, surface: &Surface, loops: &[Vec<Use>]) -> Brep {
        let doc = Document::default();
        let shell = self
            .d
            .add_shell(ShellRecord::new(RegionId::OUTSIDE))
            .unwrap();
        let loops = self.d.exact_loops(surface, loops, &doc).unwrap();
        self.d
            .add_face(FaceRecord::new(surface.clone(), [shell, shell], loops))
            .unwrap();
        self.d.finish(&doc).map_err(|u| u.cause).unwrap().0
    }

    fn ring(&mut self, r: &[usize]) -> Vec<Use> {
        (0..r.len())
            .map(|i| self.line(r[i], r[(i + 1) % r.len()]))
            .collect()
    }

    /// The closed polygons through the vertices given by index.
    fn polygons(mut self, rings: &[&[usize]]) -> Brep {
        let loops: Vec<Vec<Use>> = rings.iter().map(|r| self.ring(r)).collect();
        self.on(&plane(), &loops)
    }
}

fn plane() -> Surface {
    Surface::Plane(Plane::new(Frame::WORLD))
}

fn flat(points: &[[f64; 2]]) -> Sheet {
    Sheet::new(&points.iter().map(|&[x, y]| [x, y, 0.0]).collect::<Vec<_>>())
}

fn with<R>(b: &Brep, f: impl FnOnce(&Brep, &mut Cx<'_>) -> R) -> R {
    let doc = Document::with_resolution(b.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::default(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(b, &mut cx)
}

fn found(b: &Brep) -> Findings {
    with(b, |b, cx| loops_cross(b, cx).unwrap())
}

fn clean(b: &Brep) {
    let f = found(b);
    assert!(
        f.list.is_empty() && f.undecided.is_empty(),
        "{:?} {:?}",
        f.list,
        f.undecided
    );
}

/// The crossings as (witness, depth lower bound), nothing undecided and nothing else found.
fn crossings(b: &Brep) -> Vec<(Point3, f64)> {
    let f = found(b);
    assert!(f.undecided.is_empty(), "{:?}", f.undecided);
    f.list
        .iter()
        .map(|x| match x {
            Finding::LoopsCross {
                witness,
                depth,
                allowed,
                ..
            } => {
                assert!(depth.lower() > allowed.mm(), "{x:?}");
                (*witness, depth.lower())
            }
            _ => panic!("{x:?}"),
        })
        .collect()
}

#[test]
fn a_bow_tie_crosses_once_and_the_contract_does_not_see_it() {
    let b = flat(&[[0.0, 0.0], [10.0, 10.0], [10.0, 0.0], [0.0, 6.0]]).polygons(&[&[0, 1, 2, 3]]);
    let all = crossings(&b);
    assert_eq!(all.len(), 1, "{all:?}");
    // y = x and y = 6 - 0.6 x meet at x = 3.75.
    assert!(all[0].0.distance(Point3::new(3.75, 3.75, 0.0)) < 1e-9);
    assert!(all[0].1 > 0.5);

    let loops = |s: Scope| {
        with(&b, |b, cx| {
            let f = check(b, cx, s).unwrap();
            f.list
                .iter()
                .filter(|x| matches!(x, Finding::LoopsCross { .. }))
                .count()
        })
    };
    assert_eq!((loops(Scope::Full), loops(Scope::Import)), (1, 0));
}

#[test]
fn clean_boundaries_are_clean() {
    let square = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];
    clean(&flat(&square).polygons(&[&[0, 1, 2, 3]]));
    // A hole, and a narrow spike of one degree between two edges of one vertex.
    let mut p = square.to_vec();
    p.extend([[2.0, 2.0], [2.0, 4.0], [4.0, 2.0]]);
    clean(&flat(&p).polygons(&[&[0, 1, 2, 3], &[4, 5, 6]]));
    clean(&flat(&[[0.0, 0.0], [100.0, 0.0], [100.0, 0.01]]).polygons(&[&[0, 1, 2]]));
}

#[test]
fn a_stop_ends_it_cancelled() {
    let b = flat(&[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0]]).polygons(&[&[0, 1, 2]]);
    let (doc, settings) = (Document::default(), Settings::new());
    let (mut scratch, stop) = (Scratch::default(), Stop::new());
    stop.set();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    assert_eq!(loops_cross(&b, &mut cx), Err(CheckError::Cancelled));
}

#[test]
fn a_hole_that_pokes_through_the_outline_crosses_it_twice() {
    let b = flat(&[
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 10.0],
        [0.0, 10.0],
        [8.0, 4.0],
        [8.0, 6.0],
        [12.0, 5.0],
    ])
    .polygons(&[&[0, 1, 2, 3], &[4, 5, 6]]);
    let mut y: Vec<f64> = crossings(&b).iter().map(|(p, _)| p.y).collect();
    y.sort_by(f64::total_cmp);
    assert_eq!(y.len(), 2);
    assert!(
        (y[0] - 4.5).abs() < 1e-9 && (y[1] - 5.5).abs() < 1e-9,
        "{y:?}"
    );
}

/// A square whose right side a triangle's tip pokes `delta` past; every edge recorded 1e-3.
fn poke(delta: f64) -> Brep {
    let mut s = flat(&[
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 10.0],
        [0.0, 10.0],
        [8.0, 3.0],
        [8.0, 7.0],
        [10.0 + delta, 5.0],
    ]);
    s.acc = Some(1e-3);
    s.polygons(&[&[0, 1, 2, 3], &[4, 5, 6]])
}

#[test]
fn a_crossing_is_one_only_past_both_allowances() {
    // The allowance is the sum of the two edges' reaches, 2e-3.
    clean(&poke(-1e-4));
    clean(&poke(0.0));
    clean(&poke(1e-3));
    clean(&poke(1.9e-3));
    assert_eq!(crossings(&poke(2.5e-3)).len(), 2);
    assert_eq!(crossings(&poke(1.0)).len(), 2);
}

/// The overlaps as (ends, length's lower bound), nothing undecided and nothing else found.
fn overlaps(b: &Brep) -> Vec<([Point3; 2], f64)> {
    let f = found(b);
    assert!(f.undecided.is_empty(), "{:?}", f.undecided);
    f.list
        .iter()
        .map(|x| match x {
            Finding::EdgesOverlap { ends, length, .. } => (*ends, length.lower()),
            _ => panic!("{x:?}"),
        })
        .collect()
}

#[test]
fn a_boundary_that_runs_back_along_itself_is_an_overlap() {
    // The side from x = 10 to 4 and the next back to 8.
    let b = flat(&[
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 10.0],
        [4.0, 10.0],
        [8.0, 10.0],
        [8.0, 20.0],
        [0.0, 20.0],
    ])
    .polygons(&[&[0, 1, 2, 3, 4, 5, 6]]);
    let all = overlaps(&b);
    assert_eq!(all.len(), 1, "{all:?}");
    let mut x = all[0].0.map(|p| p.x);
    x.sort_by(f64::total_cmp);
    assert!(
        (x[0] - 4.0).abs() < 1e-9 && (x[1] - 8.0).abs() < 1e-9 && (all[0].1 - 4.0).abs() < 1e-6
    );
}

#[test]
fn a_hole_whose_side_lies_on_the_outline_is_an_overlap() {
    let b = flat(&[
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 10.0],
        [0.0, 10.0],
        [10.0, 3.0],
        [8.0, 5.0],
        [10.0, 7.0],
    ])
    .polygons(&[&[0, 1, 2, 3], &[4, 5, 6]]);
    let all = overlaps(&b);
    assert_eq!(all.len(), 1, "{all:?}");
    assert!((all[0].1 - 4.0).abs() < 1e-6);
}

/// Within the wider reach the two sides are one line; past it they are two, though the sum of
/// the reaches covers the gap, and they don't cross.
#[test]
fn a_hole_whose_side_runs_beside_the_outline_is_an_overlap_only_within_one_reach() {
    let beside = |gap: f64| {
        let mut s = flat(&[
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 10.0],
            [0.0, 10.0],
            [10.0 - gap, 3.0],
            [8.0, 5.0],
            [10.0 - gap, 7.0],
        ]);
        s.acc = Some(1e-3);
        s.polygons(&[&[0, 1, 2, 3], &[4, 5, 6]])
    };
    assert_eq!(overlaps(&beside(0.9e-3)).len(), 1);
    for gap in [1.02e-3, 1.5e-3, 1.99e-3, 2.5e-3] {
        clean(&beside(gap));
    }
}

/// A hair into the face: the outline goes from a corner to a point and back by another edge.
/// Two bodies' faces that meet this one along a line leave the same records, so it is
/// undecided; `Draft::finish` refuses the same two edges as a loop of their own.
#[test]
fn two_edges_along_each_other_with_the_same_vertices_stay_undecided() {
    let b = flat(&[
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 10.0],
        [0.0, 10.0],
        [5.0, 5.0],
    ])
    .polygons(&[&[0, 1, 2, 4, 2, 3]]);
    let f = found(&b);
    assert!(f.list.is_empty(), "{:?}", f.list);
    assert!(
        matches!(
            f.undecided[..],
            [Undecided::LoopsCross {
                why: Why::Contact,
                ..
            }]
        ),
        "{:?}",
        f.undecided
    );
}

/// A round wall of radius 5 all the way round, its two ends on one ruling: the same two
/// vertices, two edges (a hole that touches another).
#[test]
fn a_wall_that_touches_itself_along_a_ruling_is_no_finding() {
    let mut s = Sheet::new(&[[5.0, 0.0, 0.0], [5.0, 0.0, 8.0]]);
    let low = s.arc([0.0; 3], 5.0, 0.0, TAU, 0, 0);
    let up = s.line(0, 1);
    let high = s.arc([0.0, 0.0, 8.0], 5.0, 0.0, TAU, 1, 1);
    let back = s.line(0, 1);
    let wall = Surface::Cylinder(
        Cylinder::new(Frame::WORLD, Length::from_mm(5.0), Sense::Forward).unwrap(),
    );
    let b = s.on(
        &wall,
        &[vec![
            low,
            up,
            (high.0, Sense::Reversed),
            (back.0, Sense::Reversed),
        ]],
    );
    let f = found(&b);
    assert!(f.is_clean(), "{f:?}");
}

/// A region under an arc of radius 10 that comes down to `y = sag` above the line y = 0 it
/// faces, every edge recorded 1e-3.
fn dip(sag: f64) -> Brep {
    let (r, h) = (10.0, 1.0);
    // The arc's centre is r above its lowest point.
    let (cy, half) = (sag + r, fmath::acos((r - h) / r));
    let (x, y) = (r * fmath::sin(half), cy - r * fmath::cos(half));
    let mut s = flat(&[
        [-20.0, 0.0],
        [20.0, 0.0],
        [20.0, y],
        [x, y],
        [-x, y],
        [-20.0, y],
    ]);
    s.acc = Some(1e-3);
    let down = -0.25 * TAU;
    let ring = [
        s.line(0, 1),
        s.line(1, 2),
        s.line(2, 3),
        {
            let (e, _) = s.arc([0.0, cy, 0.0], r, down - half, down + half, 4, 3);
            (e, Sense::Reversed)
        },
        s.line(4, 5),
        s.line(5, 0),
    ];
    s.on(&plane(), &[ring.to_vec()])
}

#[test]
fn a_tangent_contact_is_no_crossing() {
    for sag in [1e-2, 1e-3, 1e-6, 0.0, -1e-6, -1e-3, -1.9e-3] {
        clean(&dip(sag));
    }
    assert_eq!(crossings(&dip(-2.5e-3)).len(), 2);
    assert_eq!(crossings(&dip(-0.5)).len(), 2);
}

/// Two arcs of one radius with centres `off` apart that leave one vertex almost together.
#[test]
fn arcs_that_leave_a_vertex_almost_together_are_clear() {
    for off in [1e-4, 1e-3, 1e-1] {
        let r = 5.0;
        // Both circles pass the points (off / 2, +-k).
        let k = f64::sqrt(r * r - 0.25 * off * off);
        let t = fmath::atan2(k, 0.5 * off);
        // The first from the shared point down to (r, 0), the second to (off + r, 0).
        let mut s = flat(&[[0.5 * off, k], [r, 0.0], [off + r, 0.0]]);
        let a = s.arc([0.0; 3], r, 0.0, t, 1, 0);
        let b = s.arc([off, 0.0, 0.0], r, 0.0, TAU / 2.0 - t, 2, 0);
        let close = s.line(1, 2);
        let body = s.on(&plane(), &[vec![(a.0, Sense::Reversed), close, b]]);
        clean(&body);
    }
}

/// A cubic through `points` as Bezier control points.
fn cubic(points: [[f64; 2]; 4]) -> Curve {
    let p = points.map(|[x, y]| [x, y, 0.0]).to_vec();
    let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    Curve::Nurbs(Arc::new(NurbsCurve::<3>::new(knots, p, None).unwrap()))
}

/// A cubic from (0, 0) to (4, 0) over `y = 0`: with its inner poles swapped about it makes a
/// loop of its own.
fn looped(inner: [f64; 2]) -> Brep {
    let mut s = flat(&[[0.0, 0.0], [4.0, 0.0], [4.0, -3.0], [0.0, -3.0]]);
    let c = cubic([[0.0, 0.0], [inner[0], 4.0], [inner[1], 4.0], [4.0, 0.0]]);
    let e = s.edge(c, 0.0, 1.0, 0, 1);
    let ring = vec![
        s.line(3, 2),
        s.line(2, 1),
        (e, Sense::Reversed),
        s.line(0, 3),
    ];
    s.on(&plane(), &[ring])
}

#[test]
fn an_edge_that_crosses_itself_is_found_once() {
    clean(&looped([1.0, 3.0]));
    let all = crossings(&looped([9.0, -5.0]));
    assert_eq!(all.len(), 1, "{all:?}");
    // It is symmetric about x = 2. x - 2 = (2t - 1)(2 - 23 t (1 - t)) vanishes there at
    // t (1 - t) = 2 / 23, where y = 12 t (1 - t).
    assert!(
        all[0].0.distance(Point3::new(2.0, 24.0 / 23.0, 0.0)) < 1e-6,
        "{all:?}"
    );
}

/// The same body with its edges made in other orders.
#[test]
fn the_order_of_the_records_does_not_matter() {
    let points = [
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 10.0],
        [0.0, 10.0],
        [8.0, 4.0],
        [8.0, 6.0],
        [12.0, 5.0],
    ];
    let mut want: Option<Vec<[u64; 2]>> = None;
    for turn in 0..4 {
        for flip in [false, true] {
            let outer: Vec<usize> = (0..4).map(|i| (i + turn) % 4).collect();
            let inner: Vec<usize> = (0..3).map(|i| 4 + (i + turn) % 3).collect();
            let mut s = flat(&points);
            let body = if flip {
                let hole = s.ring(&inner);
                let outline = s.ring(&outer);
                s.on(&plane(), &[outline, hole])
            } else {
                s.polygons(&[&outer, &inner])
            };
            let mut got: Vec<[u64; 2]> = crossings(&body)
                .iter()
                .map(|(p, _)| [p.x, p.y].map(|c| (c * 1e9).round() as u64))
                .collect();
            got.sort_unstable();
            assert_eq!(*want.get_or_insert_with(|| got.clone()), got);
        }
    }
}

/// The pin's `round_room_tests`: a 30 x 20 face crosses itself nowhere; with its front edge's
/// curve made the segment from (0, 0) to (30, 25) it crosses the back edge at (24, 20), and the
/// joint at (0, 0) is no crossing.
#[test]
fn an_edge_swung_across_the_face_crosses_its_far_side() {
    let rect = [[0.0, 0.0], [30.0, 0.0], [30.0, 20.0], [0.0, 20.0]];
    clean(&flat(&rect).polygons(&[&[0, 1, 2, 3]]));
    let b = flat(&[[0.0, 0.0], [30.0, 25.0], [30.0, 20.0], [0.0, 20.0]]).polygons(&[&[0, 1, 2, 3]]);
    let all = crossings(&b);
    assert_eq!(all.len(), 1, "{all:?}");
    assert!(all[0].0.distance(Point3::new(24.0, 20.0, 0.0)) < 1e-9);
}

/// The pin's #21270: the meeting of two edges within their vertex's accuracy is the joint. (One
/// past it is no body here: `Draft::finish` refuses it, `GeometryFault::EdgeEndOffVertex`.)
#[test]
fn a_meeting_off_its_vertex_is_the_joint() {
    let mut d = flat(&[[0.0, 0.0], [30.0, 0.0], [30.0, 20.0], [0.0, 20.0]])
        .polygons(&[&[0, 1, 2, 3]])
        .into_draft();
    let v = d
        .vertices()
        .find(|v| v.point().distance(Point3::new(0.0, 0.0, 0.0)) < 1e-9)
        .unwrap()
        .id();
    let v = d.vertex_mut(v).unwrap();
    v.point = Point3::new(0.0, 1e-3, 0.0);
    v.accuracy = recorded(2e-3);
    clean(
        &d.finish(&Document::default())
            .map_err(|u| u.cause)
            .unwrap()
            .0,
    );
}
