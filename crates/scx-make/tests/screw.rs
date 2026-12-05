// Written for solidcorex. Apache-2.0.
//! `screw` (research 75 MK6): a region turned about the frame's y axis while it rises along
//! it, judged against closed forms.
//!
//! - The faces of the ops example: a square thread 1 x 1 from radius 5 to 6, two turns at
//!   pitch 2, is 18 faces cut in pieces and 12 joined.
//! - The volume is the axial flux of the field `z k` (its divergence is 1) through the
//!   faces. The caps lie in meridian planes and the cylinders' normals are radial, so only
//!   the procedural walls carry it, integrated from their definitions by Gauss quadrature
//!   over each face's uv box. The truth is Pappus for a screw, `V = A (Theta r + int d)`:
//!   the screw's map `(r, theta, z) -> (r + d(theta), theta, z + lambda theta)` keeps
//!   volume but for the law's radial shift.
//! - Every edge lies on the profile's screw surface: undone by the motion (the angle read
//!   from the point, each whole turn tried), its points land on the profile.
//! - A line along the axis sweeps a cylinder of its radius (plus a held law offset).
//! - The law's offsets at its turns: the profile's corners at those turns.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{PI, TAU};
use scx_brep::op::PlainCx;
use scx_check::{Class, Contacts, Finding, Scope};

use scx_brep::{Brep, Document, EdgeShape, UseGeom};
use scx_make::{
    LawPoint, MakeError, MeetingFault, Refusal, Screw, ScrewAxis, ScrewFault, Walls, screw,
};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_planar::{Region, Segment};
use scx_surface::{Definition, Motion, Surface};
use scx_testkit::bodies::check::{Tolerance, violations};

fn plain() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// A frame far from the origin, its axes along no coordinate direction.
fn tilted() -> Frame {
    Frame::new(
        Point3::new(1250.0, -2125.0, 600.0),
        Vec3::new(1.0, 2.0, 3.0),
        Vec3::new(-3.0, 0.5, 1.0),
    )
    .unwrap()
}

/// A profile shape, for the region and the on-surface check.
#[derive(Clone)]
enum Seg {
    Line([f64; 2], [f64; 2]),
    /// About the centre, from start to end, counter-clockwise or not.
    Arc([f64; 2], [f64; 2], [f64; 2], bool),
    Circle([f64; 2], f64, bool),
}

impl Seg {
    fn segment(&self) -> Segment {
        let p = |a: [f64; 2]| Point2::new(a[0], a[1]);
        let s = |ccw: bool| if ccw { Sense::Forward } else { Sense::Reversed };
        match *self {
            Self::Line(a, b) => Segment::line(p(a), p(b)),
            Self::Arc(c, a, b, ccw) => Segment::arc(p(c), p(a), p(b), s(ccw)),
            Self::Circle(c, r, ccw) => Segment::circle(p(c), r, s(ccw)),
        }
    }

    /// The distance from the stretch `x = 0, lo <= y <= hi` of the axis to a line segment
    /// (infinite for an arc or circle, which touch the axis only at a line's vertex here).
    fn dist_to_axis_span(&self, lo: f64, hi: f64) -> f64 {
        let Self::Line(a, b) = *self else {
            return f64::INFINITY;
        };
        // The segment reaches the axis inside the span, or the nearest pair is an end.
        let at_axis = if (a[0] <= 0.0) != (b[0] <= 0.0) || a[0] == 0.0 || b[0] == 0.0 {
            if a[0] == b[0] {
                // On the axis: the gap between the two stretches of it.
                let (s0, s1) = (a[1].min(b[1]), a[1].max(b[1]));
                return (s0 - hi).max(lo - s1).max(0.0);
            }
            let y = a[1] + (b[1] - a[1]) * (0.0 - a[0]) / (b[0] - a[0]);
            if (lo..=hi).contains(&y) {
                0.0
            } else {
                f64::INFINITY
            }
        } else {
            f64::INFINITY
        };
        let ends = [a, b]
            .iter()
            .map(|p| fmath::hypot(p[0], p[1] - p[1].clamp(lo, hi)))
            .fold(f64::INFINITY, f64::min);
        let span = [lo, hi]
            .iter()
            .map(|&y| self.dist(0.0, y))
            .fold(f64::INFINITY, f64::min);
        at_axis.min(ends).min(span)
    }

    /// The distance from `(x, y)` to the segment (an arc's whole circle).
    fn dist(&self, x: f64, y: f64) -> f64 {
        match *self {
            Self::Line(a, b) => {
                let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
                let t = (((x - a[0]) * dx + (y - a[1]) * dy) / (dx * dx + dy * dy)).clamp(0.0, 1.0);
                fmath::hypot(x - a[0] - t * dx, y - a[1] - t * dy)
            }
            Self::Arc(c, a, _, _) => {
                let r = fmath::hypot(a[0] - c[0], a[1] - c[1]);
                (fmath::hypot(x - c[0], y - c[1]) - r).abs()
            }
            Self::Circle(c, r, _) => (fmath::hypot(x - c[0], y - c[1]) - r).abs(),
        }
    }
}

fn polygon(p: &[[f64; 2]]) -> Vec<Seg> {
    p.iter()
        .zip(p.iter().cycle().skip(1))
        .map(|(&a, &b)| Seg::Line(a, b))
        .collect()
}

fn region(loops: &[Vec<Seg>]) -> Region {
    Region::new(
        loops[0].iter().map(Seg::segment).collect(),
        loops[1..]
            .iter()
            .map(|h| h.iter().map(Seg::segment).collect())
            .collect(),
        Document::default().resolution(),
    )
    .unwrap()
}

/// The ops example's thread profile: 1 x 1 from radius 5 to 6.
fn square() -> Vec<Seg> {
    polygon(&[[5.0, 0.0], [6.0, 0.0], [6.0, 1.0], [5.0, 1.0]])
}

fn motion(pitch: f64, turns: f64, law: &[(f64, f64)], walls: Walls) -> Screw {
    Screw {
        pitch,
        turns,
        law: law
            .iter()
            .map(|&(turn, offset)| LawPoint { turn, offset })
            .collect(),
        walls,
    }
}

/// The resolution's `approx`: the screw's certified gap is within it, and the paths (the
/// net's rows) are within that gap of the definition.
fn approx() -> f64 {
    Document::default().resolution().approx().mm()
}

/// The paths are the net's rows, within `approx` of the definition (the certified gap), so
/// the oracle reads at that: still well inside the resolution.
fn rows() -> Tolerance {
    Tolerance {
        space: approx(),
        ..Tolerance::default()
    }
}

fn make(loops: &[Vec<Seg>], frame: &Frame, m: &Screw) -> Brep {
    make_to(loops, frame, m, rows())
}

/// `make`, read to `tol`.
fn make_to(loops: &[Vec<Seg>], frame: &Frame, m: &Screw, tol: Tolerance) -> Brep {
    let b = screw(
        &region(loops),
        frame,
        ScrewAxis::of(frame),
        m,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let bad = violations(&b.edit(), tol);
    assert!(bad.is_empty(), "{bad:?}");
    b
}

fn refusal(loops: &[Vec<Seg>], m: &Screw) -> ScrewFault {
    match screw(
        &region(loops),
        &plain(),
        ScrewAxis::of(&plain()),
        m,
        &mut PlainCx::new().cx(&Document::default()),
    ) {
        Err(MakeError::Refused(Refusal::Screw(f))) => f,
        other => panic!("{other:?}"),
    }
}

/// Gauss-Legendre nodes and weights on `[-1, 1]`, by Newton's method on `P_n`.
fn gauss(n: usize) -> Vec<(f64, f64)> {
    (0..n)
        .map(|i| {
            let mut x = fmath::cos(PI * (i as f64 + 0.75) / (n as f64 + 0.5));
            let mut dp = 0.0;
            for _ in 0..100 {
                let (mut p0, mut p1) = (1.0, x);
                for k in 2..=n {
                    let k = k as f64;
                    (p0, p1) = (p1, ((2.0 * k - 1.0) * x * p1 - (k - 1.0) * p0) / k);
                }
                dp = n as f64 * (x * p1 - p0) / (x * x - 1.0);
                let dx = p1 / dp;
                x -= dx;
                if dx.abs() < 1e-16 {
                    break;
                }
            }
            (x, 2.0 / ((1.0 - x * x) * dp * dp))
        })
        .collect()
}

/// The volume: the flux of `((p - o) . k) k` out through the procedural faces (the caps'
/// and cylinders' normals are square to `k`, so they carry none).
fn volume(b: &Brep, frame: &Frame) -> f64 {
    let (o, k) = (frame.origin(), *frame.y());
    let g = gauss(10);
    let mut total = 0.0;
    for face in b.faces() {
        let s = match face.surface() {
            Surface::Procedural(s) => s.clone(),
            Surface::Plane(_) | Surface::Cylinder(_) => continue,
            other => panic!("{other:?}"),
        };
        let uv = face.uv_box().unwrap();
        let (u0, u1) = (uv.x_min(), uv.x_max());
        let (v0, v1) = (uv.y_min(), uv.y_max());
        // Cells between the screw's stations (its angle is piecewise in `u`, with a kink
        // at each) and four along `v` (an arc's or circle's quarter knots among them).
        let Definition::Sweep(sweep) = s.definition() else {
            panic!("not a sweep");
        };
        let Motion::Screw(screw) = sweep.motion() else {
            panic!("not a screw");
        };
        let mut us: Vec<f64> = screw
            .stations()
            .iter()
            .copied()
            .filter(|&t| t > u0 && t < u1)
            .collect();
        us.insert(0, u0);
        us.push(u1);
        let nv = 4;
        let dv = (v1 - v0) / f64::from(nv);
        for w in us.windows(2) {
            let du = w[1] - w[0];
            for j in 0..nv {
                let (cu, cv) = (w[0] + 0.5 * du, v0 + dv * (f64::from(j) + 0.5));
                for &(x, wx) in &g {
                    for &(y, wy) in &g {
                        let p = Point2::new(cu + 0.5 * du * x, cv + 0.5 * dv * y);
                        let jet = s.jet::<1>(p, [Approach::Above; 2]);
                        let (q, su, sv) = (
                            jet.get(0, 0).unwrap(),
                            jet.get(1, 0).unwrap(),
                            jet.get(0, 1).unwrap(),
                        );
                        let z = (Point3::ORIGIN + q - o).dot(k);
                        total += wx * wy * 0.25 * du * dv * z * k.dot(su.cross(sv));
                    }
                }
            }
        }
    }
    total
}

fn assert_volume(b: &Brep, frame: &Frame, want: f64, what: &str) {
    let got = volume(b, frame);
    assert!(
        (got - want).abs() <= 1e-9 * want.abs(),
        "{what}: {got} vs {want}"
    );
}

/// Where the motion takes the profile's `(x, y)` (on its own side of the axis) at angle
/// `t`, with the law's offset `d`, as the closed form.
fn helix(frame: &Frame, side: f64, pitch: f64, p: [f64; 2], t: f64, d: f64) -> Point3 {
    let (k, e) = (*frame.y(), *frame.x() * side);
    let (s, c) = fmath::sin_cos(t);
    let radial = e * c + k.cross(e) * s;
    frame.origin() + k * (p[1] + pitch * t / TAU) + radial * (side * p[0] + d)
}

/// The piecewise linear law at angle `t`, held beyond its ends.
fn offset(law: &[(f64, f64)], t: f64) -> f64 {
    let turn = t / TAU;
    match law {
        [] => 0.0,
        [(t0, d0), ..] if turn <= *t0 => *d0,
        [.., (t1, d1)] if turn >= *t1 => *d1,
        _ => {
            let i = law.windows(2).position(|w| turn <= w[1].0).unwrap();
            let ((t0, d0), (t1, d1)) = (law[i], law[i + 1]);
            d0 + (d1 - d0) * (turn - t0) / (t1 - t0)
        }
    }
}

/// Every edge's points (and every vertex) lie on the screw surface of a profile segment:
/// undone by the motion at an angle read from the point (each whole turn tried), they land
/// within `tol` of one.
fn assert_on_screw(
    b: &Brep,
    frame: &Frame,
    side: f64,
    pitch: f64,
    turns: f64,
    law: &[(f64, f64)],
    profile: &[Seg],
    tol: f64,
) {
    let (o, k, e) = (frame.origin(), *frame.y(), *frame.x() * side);
    let n = k.cross(e);
    let undo = |p: Point3| {
        let w = p - o;
        let z = w.dot(k);
        let (x, y) = (w.dot(e), w.dot(n));
        let rho = fmath::hypot(x, y);
        if rho <= tol {
            // On the axis the angle is any: the point is on the surface when the profile
            // reaches the axis somewhere along the heights the turn lowers it through.
            let (h0, h1) = (z, z - pitch * turns);
            return profile
                .iter()
                .map(|s| s.dist_to_axis_span(h0.min(h1), h0.max(h1)))
                .fold(f64::INFINITY, f64::min)
                + rho;
        }
        let phi = fmath::atan2(y, x).rem_euclid(TAU);
        let mut best = f64::INFINITY;
        let mut m = -1.0;
        while m <= turns + 1.0 {
            let t = (phi + TAU * m).clamp(0.0, TAU * turns);
            let r = rho - offset(law, t);
            let h = z - pitch * t / TAU;
            for s in profile {
                best = best.min(s.dist(side * r, h));
            }
            m += 1.0;
        }
        best
    };
    for edge in b.edges() {
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            continue;
        };
        for i in 0..=64 {
            let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 64.0;
            let d = undo(curve.point(t));
            assert!(d <= tol, "{:?} at {t}: {d}", edge.id());
        }
    }
}

fn faces(b: &Brep) -> usize {
    b.faces().len()
}

#[test]
fn the_ops_example_is_18_faces_in_pieces_and_12_joined() {
    let pieces = make(&[square()], &plain(), &motion(2.0, 2.0, &[], Walls::Pieces));
    assert_eq!(faces(&pieces), 18);
    let joined = make(&[square()], &plain(), &motion(2.0, 2.0, &[], Walls::Joined));
    assert_eq!(faces(&joined), 12);
}

#[test]
fn a_square_thread_holds_pappus() {
    for walls in [Walls::Pieces, Walls::Joined] {
        let b = make(&[square()], &plain(), &motion(2.0, 2.0, &[], walls));
        assert_volume(&b, &plain(), 4.0 * PI * 5.5, "square thread");
    }
}

#[test]
fn the_walls_lie_on_the_screw_surface() {
    let res = approx();
    for walls in [Walls::Pieces, Walls::Joined] {
        let b = make(&[square()], &plain(), &motion(2.0, 2.0, &[], walls));
        assert_on_screw(&b, &plain(), 1.0, 2.0, 2.0, &[], &square(), res);
    }
    let law = [(0.0, 0.0), (1.0, 0.5), (2.0, 0.0)];
    let b = make(
        &[square()],
        &tilted(),
        &motion(2.0, 2.0, &law, Walls::Joined),
    );
    assert_on_screw(&b, &tilted(), 1.0, 2.0, 2.0, &law, &square(), res);
}

/// A point of the profile sweeps a helix: each path edge follows its corner's closed form
/// at the angle that is its parameter, within the resolution.
#[test]
fn a_point_sweeps_a_helix() {
    let res = approx();
    let corners = [[5.0, 0.0], [6.0, 0.0], [6.0, 1.0], [5.0, 1.0]];
    let law = [(0.25, 0.0), (1.0, 0.5), (1.5, -0.25)];
    for (frame, law) in [(plain(), &[][..]), (tilted(), &law[..])] {
        let b = make(&[square()], &frame, &motion(2.0, 2.0, law, Walls::Pieces));
        let mut paths = 0;
        for edge in b.edges() {
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                continue;
            };
            let at = |c: &[f64; 2], t: f64| {
                (helix(&frame, 1.0, 2.0, *c, t, offset(law, t)) - curve.point(t)).length()
            };
            let (t0, t1) = (interval.min(), interval.max());
            let Some(c) = corners
                .iter()
                .find(|c| at(c, t0) <= res && at(c, t1) <= res)
            else {
                continue;
            };
            paths += 1;
            // The net's parameter is not the angle between stations, so each point is read
            // for its own angle: its radius is the corner's moved by the law (exactly with no
            // law, as the turn is exact; within the gap with one, whose offset is
            // approximated) and its height the corner's lifted by that angle, within the gap.
            let radial = if law.is_empty() { 1e-9 } else { res };
            let (o, k, e) = (frame.origin(), *frame.y(), *frame.x());
            let n = k.cross(e);
            for i in 0..=64 {
                let t = t0 + (t1 - t0) * f64::from(i) / 64.0;
                let w = curve.point(t) - o;
                let phi = fmath::atan2(w.dot(n), w.dot(e));
                // The angle near the parameter's (they differ by far less than a turn).
                let a = phi + TAU * ((t - phi) / TAU).round();
                let d = offset(law, a);
                let rho = fmath::hypot(w.dot(e), w.dot(n));
                assert!(
                    (rho - c[0] - d).abs() <= radial,
                    "{:?} at {t}: radius {rho}",
                    edge.id()
                );
                let h = w.dot(k) - 2.0 * a / TAU;
                assert!(
                    (h - c[1]).abs() <= res,
                    "{:?} at {t}: height {h}",
                    edge.id()
                );
            }
        }
        // Four corners' paths, each cut where the walls are.
        assert!(paths >= 16, "{paths}");
    }
}

/// The radius of each cylinder face, in order of the faces.
fn cylinders(b: &Brep) -> Vec<f64> {
    b.faces()
        .filter_map(|f| match f.surface() {
            Surface::Cylinder(c) => Some(c.radius().mm()),
            _ => None,
        })
        .collect()
}

#[test]
fn a_line_along_the_axis_sweeps_its_cylinder() {
    let m = screw(
        &region(&[square()]),
        &plain(),
        ScrewAxis::of(&plain()),
        &motion(2.0, 2.0, &[], Walls::Joined),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    let kind = |id| match m.body.face(id).unwrap().surface() {
        Surface::Cylinder(c) => Some(c.radius().mm()),
        _ => None,
    };
    // Segments 1 (x = 6) and 3 (x = 5) are along the axis; 0 and 2 are not.
    let walls = &m.faces.walls[0];
    assert_eq!(walls.iter().map(Vec::len).collect::<Vec<_>>(), [1, 4, 1, 4]);
    assert!(walls[1].iter().all(|&f| kind(f) == Some(6.0)));
    assert!(walls[3].iter().all(|&f| kind(f) == Some(5.0)));
    assert!(kind(walls[0][0]).is_none() && kind(walls[2][0]).is_none());
    assert_ne!(m.faces.start, m.faces.end);
}

/// The law moves the profile by its offsets at its turns; where it holds an offset the axial
/// lines are cylinders of the moved radius.
#[test]
fn the_law_offsets_the_profile_at_its_turns() {
    let law = [(0.0, 0.0), (0.5, 0.3), (1.5, 0.3), (2.0, -0.5)];
    let b = make(
        &[square()],
        &plain(),
        &motion(2.0, 2.0, &law, Walls::Joined),
    );
    let radii = cylinders(&b);
    assert_eq!(radii.len(), 4, "{radii:?}");
    for r in radii {
        assert!((r - 5.3).abs() <= 1e-12 || (r - 6.3).abs() <= 1e-12, "{r}");
    }
    for &(turn, d) in &law {
        let t = TAU * turn;
        for c in [[5.0, 0.0], [6.0, 1.0]] {
            let want = helix(&plain(), 1.0, 2.0, c, t, d);
            let near = b
                .vertices()
                .map(|v| (v.point() - want).length())
                .fold(f64::INFINITY, f64::min);
            assert!(near <= 1e-12, "{turn} {c:?}: {near}");
        }
    }
    // The volume: A (Theta r + int d): int d over the turn is
    // 2 pi (0.5 * 0.15 + 1 * 0.3 + 0.5 * -0.1).
    let int_d = TAU * (0.5 * 0.15 + 0.3 + 0.5 * (-0.1));
    assert_volume(&b, &plain(), 4.0 * PI * 5.5 + int_d, "law");
    assert_on_screw(&b, &plain(), 1.0, 2.0, 2.0, &law, &square(), approx());
}

#[test]
fn left_hands_far_sides_and_tilts_keep_the_volume() {
    let want = 2.5 * TAU * 5.5;
    let mirrored = polygon(&[[-5.0, 0.0], [-5.0, 1.0], [-6.0, 1.0], [-6.0, 0.0]]);
    for (loops, frame, pitch, side) in [
        (vec![square()], plain(), -2.0, 1.0),
        (vec![mirrored.clone()], plain(), 2.0, -1.0),
        (vec![mirrored.clone()], tilted(), -1.5, -1.0),
        (vec![square()], tilted(), 1.5, 1.0),
    ] {
        for walls in [Walls::Pieces, Walls::Joined] {
            let b = make(&loops, &frame, &motion(pitch, 2.5, &[], walls));
            assert_volume(&b, &frame, want, "hand/side/tilt");
            assert_on_screw(&b, &frame, side, pitch, 2.5, &[], &loops[0], approx());
        }
    }
}

#[test]
fn a_hole_sweeps_an_inner_wall() {
    let outer = polygon(&[[5.0, 0.0], [7.0, 0.0], [7.0, 1.5], [5.0, 1.5]]);
    let hole = polygon(&[[5.5, 0.5], [5.5, 1.0], [6.5, 1.0], [6.5, 0.5]]);
    for walls in [Walls::Pieces, Walls::Joined] {
        let b = make(
            &[outer.clone(), hole.clone()],
            &plain(),
            &motion(2.0, 1.5, &[], walls),
        );
        let want = 1.5 * TAU * (3.0 - 0.5) * 6.0;
        assert_volume(&b, &plain(), want, "hole");
    }
}

/// A circle sweeps a coil (one wall, its seam the path of its one vertex); an arc's wall is
/// procedural too.
#[test]
fn circles_and_arcs_sweep_coils() {
    let r = 0.4;
    let coil = vec![Seg::Circle([5.5, 0.5], r, true)];
    for walls in [Walls::Pieces, Walls::Joined] {
        let b = make(
            std::slice::from_ref(&coil),
            &plain(),
            &motion(2.0, 3.0, &[], walls),
        );
        assert_eq!(faces(&b), 3);
        assert_volume(&b, &plain(), 3.0 * TAU * PI * r * r * 5.5, "coil");
        assert_on_screw(&b, &plain(), 1.0, 2.0, 3.0, &[], &coil, approx());
    }
    let law = [(0.0, 0.0), (2.0, 1.0)];
    let b = make(
        std::slice::from_ref(&coil),
        &tilted(),
        &motion(-2.0, 2.0, &law, Walls::Joined),
    );
    // int d over the turn: 2 turns of a mean offset 0.5.
    let want = PI * r * r * (2.0 * TAU * 5.5 + 2.0 * TAU * 0.5);
    assert_volume(&b, &tilted(), want, "coil with law");
    // A D: down the line x = 5, out round the half circle of radius 0.5.
    let d = vec![
        Seg::Line([5.0, 1.0], [5.0, 0.0]),
        Seg::Arc([5.0, 0.5], [5.0, 0.0], [5.0, 1.0], true),
    ];
    let area = PI * 0.25 / 2.0;
    let centroid = 5.0 + 2.0 / (3.0 * PI);
    for walls in [Walls::Pieces, Walls::Joined] {
        let b = make(
            std::slice::from_ref(&d),
            &plain(),
            &motion(1.5, 1.25, &[], walls),
        );
        assert_volume(&b, &plain(), 1.25 * TAU * area * centroid, "D");
        assert_on_screw(&b, &plain(), 1.0, 1.5, 1.25, &[], &d, approx());
    }
}

#[test]
fn a_partial_turn_may_be_taller_than_its_pitch() {
    let b = make(
        &[square()],
        &plain(),
        &motion(0.5, 0.75, &[], Walls::Pieces),
    );
    assert_volume(&b, &plain(), 0.75 * TAU * 5.5, "partial");
}

#[test]
fn refusals() {
    let sq = [square()];
    let m = |pitch, turns, law: &[(f64, f64)]| motion(pitch, turns, law, Walls::Pieces);
    assert!(matches!(
        refusal(&sq, &m(f64::NAN, 1.0, &[])),
        ScrewFault::Pitch { .. }
    ));
    assert!(matches!(
        refusal(&sq, &m(0.0, 1.0, &[])),
        ScrewFault::Pitch { .. }
    ));
    assert!(matches!(
        refusal(&sq, &m(0.0, 1.0, &[(0.0, 0.0), (1.0, 0.0)])),
        ScrewFault::Pitch { .. }
    ));
    assert!(matches!(
        refusal(&sq, &m(2.0, 0.0, &[])),
        ScrewFault::Turns { .. }
    ));
    assert!(matches!(
        refusal(&sq, &m(2.0, f64::INFINITY, &[])),
        ScrewFault::Turns { .. }
    ));
    assert_eq!(
        refusal(&sq, &m(2.0, 1.0, &[(0.5, 0.0), (0.5, 1.0)])),
        ScrewFault::Law { index: 1 }
    );
    assert_eq!(
        refusal(&sq, &m(2.0, 1.0, &[(0.0, 0.0), (1.5, 1.0)])),
        ScrewFault::Law { index: 1 }
    );
    assert_eq!(
        refusal(&sq, &m(2.0, 1.0, &[(-0.1, 0.0)])),
        ScrewFault::Law { index: 0 }
    );
    assert!(matches!(
        refusal(&sq, &m(2.0, 1.0, &[(0.0, 0.0), (1.0, -5.0)])),
        ScrewFault::Axis { .. }
    ));
    // On the axis where a law moves it off: the law would sweep the edge a wall of its own
    // only part of the turn.
    let touching = [polygon(&[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]])];
    assert!(matches!(
        refusal(&touching, &m(2.0, 1.0, &[(0.0, 0.0), (1.0, 1.0)])),
        ScrewFault::Axis { .. }
    ));
    let across = [polygon(&[[-1.0, 0.0], [1.0, 0.0], [1.0, 1.0], [-1.0, 1.0]])];
    assert!(matches!(
        refusal(&across, &m(2.0, 1.0, &[])),
        ScrewFault::Axis { .. }
    ));
    // Turns that meet are a union, but not under a law.
    assert!(matches!(
        refusal(&sq, &m(1.0, 2.0, &[(0.0, 0.0), (1.0, 1.0)])),
        ScrewFault::Coils { .. }
    ));
    assert!(matches!(
        refusal(&sq, &m(1.0, 5000.0, &[])),
        ScrewFault::TooFine { .. }
    ));
    assert!(matches!(
        refusal(&sq, &m(2.0, 5000.0, &[])),
        ScrewFault::TooFine { .. }
    ));
    let f = ScrewFault::Coils {
        height: 1.0,
        pitch: 1.0,
    };
    assert_eq!(f.name(), "coils");
    assert_eq!(MakeError::Refused(Refusal::Screw(f)).name(), "screw");
}

/// solidcore #22619 (#22577): a thread along a whole rod, 202 turns of pitch 1.25, builds
/// (the fork stopped at 200 turns). Its section is a V 1 wide at radius 8.5 with its point
/// at 7.2. Truth: Pappus.
#[test]
fn a_thread_of_202_turns_builds() {
    let v = [polygon(&[[7.2, 0.5], [8.5, 0.0], [8.5, 1.0]])];
    let turns = 202.0;
    let b = make(&v, &plain(), &motion(1.25, turns, &[], Walls::Joined));
    let (area, centroid) = (0.5 * 1.3, (7.2 + 8.5 + 8.5) / 3.0);
    assert_volume(&b, &plain(), area * TAU * turns * centroid, "202 turns");
}

/// The screw walls' sweeps, as their records hold them.
fn sweeps(b: &Brep) -> Vec<scx_surface::Sweep> {
    b.faces()
        .filter_map(|f| match f.surface() {
            Surface::Procedural(p) => match p.definition() {
                Definition::Sweep(s) => Some(s.clone()),
                _ => None,
            },
            _ => None,
        })
        .collect()
}

/// A thread is saved with its walls' definitions (pin #23522, #23561): it reads back to the
/// bit, its walls still screw sweeps, and the read body still holds Pappus.
#[test]
fn a_thread_reads_back_with_its_screw_walls() {
    use scx_record::{Limits, decode, encode};
    let law = [(0.0, 0.0), (1.0, 0.5), (2.0, 0.0)];
    for (frame, m) in [
        (plain(), motion(2.0, 2.0, &[], Walls::Pieces)),
        (plain(), motion(2.0, 2.0, &[], Walls::Joined)),
        (tilted(), motion(2.0, 2.0, &law, Walls::Joined)),
    ] {
        let b = make(&[square()], &frame, &m);
        let bytes = encode(&b).unwrap();
        let back = decode(&bytes, &Document::default(), Limits::default()).unwrap();
        assert_eq!(encode(&back).unwrap(), bytes);
        let walls = sweeps(&back);
        assert!(!walls.is_empty());
        assert_eq!(walls, sweeps(&b));
        if m.law.is_empty() {
            assert_volume(&back, &frame, 4.0 * PI * 5.5, "read thread");
        }
    }
}

/// solidcore #24205 (its tests `a_section_with_an_edge_on_the_axis_builds_its_coil` and the
/// kernel's `a_coil_with_an_edge_on_the_axis_builds`): a section touching the axis is a valid
/// coil, its walls meeting along the axis. Truth: Pappus, `V = 2 pi turns A c`.
/// - A 4 x 2 rectangle from the axis out (area 8, centroid 2), pitch 8 either hand, 3 turns:
///   `96 pi`; on the far side of the axis the same.
/// - Half of it cut off along a diagonal (area 4, centroid 4/3): `32 pi`.
/// - A triangle touching the axis at a corner only (area 4, centroid 8/3): `64 pi`.
/// - An eighth of a turn, which rises 1, less than the edge, so the caps meet along the axis:
///   `4 pi`; a part turn, 2.6 turns: `2.6 x 32 pi`.
/// - The rectangle moved 0.5 off the axis by a held law: its edge sweeps a cylinder again,
///   centroid 2.5, `120 pi`.
/// - An edge 5e-4 off the axis sweeps its own thin cylinder: `6 pi (16 - a^2)`.
/// - About an axis given apart from the plane's frame (the region moved into the meridian
///   frame): `96 pi`.
#[test]
fn a_section_with_an_edge_on_the_axis_builds_its_coil() {
    // a section, its side, pitch, turns, radial law and expected volume
    type Case<'a> = (Vec<Seg>, f64, f64, &'a [(f64, f64)], f64, f64);
    let rectangle = polygon(&[[0.0, -1.0], [4.0, -1.0], [4.0, 1.0], [0.0, 1.0]]);
    let far = polygon(&[[0.0, -1.0], [0.0, 1.0], [-4.0, 1.0], [-4.0, -1.0]]);
    let half = polygon(&[[0.0, -1.0], [4.0, -1.0], [0.0, 1.0]]);
    let corner = polygon(&[[0.0, 0.0], [4.0, -1.0], [4.0, 1.0]]);
    let a = 5e-4;
    let near = polygon(&[[a, -1.0], [4.0, -1.0], [4.0, 1.0], [a, 1.0]]);
    let held: &[(f64, f64)] = &[(0.0, 0.5), (3.0, 0.5)];
    let mut cases: Vec<Case<'_>> = Vec::new();
    for (section, side, want) in [
        (rectangle.clone(), 1.0, 96.0 * PI),
        (far, -1.0, 96.0 * PI),
        (half, 1.0, 32.0 * PI),
        (corner, 1.0, 64.0 * PI),
    ] {
        for pitch in [8.0, -8.0] {
            cases.push((section.clone(), side, pitch, &[], 3.0, want));
        }
    }
    cases.push((rectangle.clone(), 1.0, 8.0, &[], 0.125, 4.0 * PI));
    cases.push((rectangle.clone(), 1.0, 8.0, &[], 2.6, 2.6 * 32.0 * PI));
    cases.push((rectangle.clone(), 1.0, 8.0, held, 3.0, 120.0 * PI));
    cases.push((near, 1.0, 8.0, &[], 3.0, 6.0 * PI * (16.0 - a * a)));
    for (section, side, pitch, law, turns, want) in cases {
        for walls in [Walls::Pieces, Walls::Joined] {
            let what = format!("{pitch} x {turns} {law:?} {walls:?}");
            let b = make(
                core::slice::from_ref(&section),
                &plain(),
                &motion(pitch, turns, law, walls),
            );
            assert_volume(&b, &plain(), want, &what);
            assert_on_screw(&b, &plain(), side, pitch, turns, law, &section, approx());
        }
    }
    // The line on the axis has no faces; the cylinder at x = 4 and the two helicoids do.
    let m = screw(
        &region(core::slice::from_ref(&rectangle)),
        &plain(),
        ScrewAxis::of(&plain()),
        &motion(8.0, 3.0, &[], Walls::Joined),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    let pieces: Vec<usize> = m.faces.walls[0].iter().map(Vec::len).collect();
    assert_eq!(pieces[3], 0, "{pieces:?}");
    assert!(pieces[..3].iter().all(|&n| n > 0), "{pieces:?}");
    // The axis given apart from the frame: the same coil.
    let axis = ScrewAxis {
        origin: Point3::new(0.0, 5.0, 0.0),
        direction: Vec3::new(0.0, 2.0, 0.0),
    };
    let b = screw(
        &region(&[rectangle]),
        &plain(),
        axis,
        &motion(8.0, 3.0, &[], Walls::Pieces),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let bad = violations(
        &b.edit(),
        Tolerance {
            space: approx(),
            ..Tolerance::default()
        },
    );
    assert!(bad.is_empty(), "{bad:?}");
    assert_volume(&b, &plain(), 96.0 * PI, "axis apart");
}

/// Sections that touch the axis where scx refuses: two runs on the axis and an arc or circle
/// reaching it inside are [`ScrewFault::Axis`].
#[test]
fn a_section_touching_the_axis_twice_or_inside_a_curve_is_refused() {
    let m = |pitch| motion(pitch, 3.0, &[], Walls::Pieces);
    let twice = [polygon(&[
        [0.0, 0.0],
        [4.0, 0.0],
        [4.0, 3.0],
        [0.0, 3.0],
        [1.0, 1.5],
    ])];
    assert!(matches!(refusal(&twice, &m(8.0)), ScrewFault::Axis { .. }));
    let circle = [vec![Seg::Circle([1.0, 0.0], 1.0, true)]];
    assert!(matches!(refusal(&circle, &m(8.0)), ScrewFault::Axis { .. }));
    // An arc bulging to the axis between ends off it.
    let bulge = [vec![
        Seg::Line([2.0, 1.0], [1.0, 1.0]),
        Seg::Arc([1.0, 0.0], [1.0, 1.0], [1.0, -1.0], true),
        Seg::Line([1.0, -1.0], [2.0, -1.0]),
        Seg::Line([2.0, -1.0], [2.0, 1.0]),
    ]];
    assert!(matches!(refusal(&bulge, &m(8.0)), ScrewFault::Axis { .. }));
}

/// The trapezoid thread of solidcore #22576, overlapping at its root.
fn trapezoid() -> Vec<Seg> {
    polygon(&[[8.0, -1.3], [8.0, -0.7], [6.0, -0.15], [6.0, -1.85]])
}

/// `make`, with every edge on the profile's screw and the volume `want`, about an ordinary
/// frame and a tilted one, either hand.
fn assert_union(loops: &[Vec<Seg>], side: f64, pitch: f64, turns: f64, want: f64) {
    let all: Vec<Seg> = loops.iter().flatten().cloned().collect();
    for pitch in [pitch, -pitch] {
        for walls in [Walls::Pieces, Walls::Joined] {
            let b = make(loops, &plain(), &motion(pitch, turns, &[], walls));
            assert_volume(&b, &plain(), want, &format!("{pitch} x {turns} {walls:?}"));
            assert_on_screw(&b, &plain(), side, pitch, turns, &[], &all, approx());
        }
    }
}

/// solidcore #24205: a 4 x 2 rectangle with an edge on the axis at pitch 1.5. A half-plane
/// holds `n` copies, `2 + 1.5 (n - 1)` tall, and each height sweeps `16 / 2` per radian.
/// - 3 turns: `8 x 2 pi x 5 = 80 pi`; the same on the far side of the axis, and where the
///   last turn ends within the resolution of a whole one.
/// - 2.6 turns: 3 copies over 0.6 of a turn, 2 over the rest: `16 pi (0.6 x 5 + 0.4 x 3.5)`.
/// - 1.5 turns, the last end at the half plane: `16 pi (0.5 x 3.5 + 0.5 x 2)`.
#[test]
fn meeting_turns_on_the_axis_build_their_union() {
    let rectangle = [polygon(&[[0.0, -1.0], [4.0, -1.0], [4.0, 1.0], [0.0, 1.0]])];
    let far = [polygon(&[
        [0.0, -1.0],
        [0.0, 1.0],
        [-4.0, 1.0],
        [-4.0, -1.0],
    ])];
    assert_union(&rectangle, 1.0, 1.5, 3.0, 80.0 * PI);
    assert_union(&far, -1.0, 1.5, 3.0, 80.0 * PI);
    assert_union(&rectangle, 1.0, 1.5, 2.6, 16.0 * PI * 4.4);
    assert_union(&far, -1.0, 1.5, 2.6, 16.0 * PI * 4.4);
    assert_union(&rectangle, 1.0, 1.5, 1.5, 16.0 * PI * 2.75);
    for turns in [3.0 + 1e-12, 3.0 - 1e-12] {
        let b = make(
            &rectangle,
            &plain(),
            &motion(1.5, turns, &[], Walls::Pieces),
        );
        assert_volume(&b, &plain(), 80.0 * PI, "near whole");
    }
    // Half of it, cut along a diagonal: `2 - r/2` tall at `r`, over its neighbour to r = 1.
    let half = [polygon(&[[0.0, -1.0], [4.0, -1.0], [0.0, 1.0]])];
    assert_union(&half, 1.0, 1.5, 3.0, TAU * 95.0 / 6.0);
    // On the axis at a corner only: `r/2` tall, over its neighbour from r = 3.
    let corner = [polygon(&[[0.0, 0.0], [4.0, -1.0], [4.0, 1.0]])];
    assert_union(&corner, 1.0, 1.5, 3.0, TAU * 181.0 / 6.0);
    // Far from the origin, its axes along no coordinate direction.
    let b = make(&rectangle, &tilted(), &motion(1.5, 2.6, &[], Walls::Pieces));
    assert_volume(&b, &tilted(), 16.0 * PI * 4.4, "tilted");
}

/// What the oracle reads a coil of `turns` at pitch 1.5 to. A path on the axis that closed to
/// a point has its vertex midway between the path's ends, so up to half the resolution from
/// where a wall or a cap's profile puts it: on top of `approx` in space (together still
/// within the resolution), and alone in a cap's plane, where uv is a length.
fn near_whole(turns: f64) -> Tolerance {
    let zone = Document::default().resolution().zone().mm();
    let off = 1.5 * (turns - turns.round()).abs();
    if off > 0.0 && off <= zone {
        Tolerance {
            space: approx() + 0.5 * zone,
            uv: 0.5 * zone,
        }
    } else {
        rows()
    }
}

/// The coil's union about the ordinary frame, both hands, its volume `want`. Walls join
/// exactly in uv. The check finds nothing wrong (no edge within the resolution, no two
/// vertices within it) and the contract holds.
fn assert_near_whole(loops: &[Vec<Seg>], turns: f64, want: f64) {
    near_whole_finds(loops, turns, want, |list, what| {
        assert!(list.is_empty(), "{what}: {list:?}");
    });
}

/// [`assert_near_whole`], the check's findings given to `told`.
fn near_whole_finds(loops: &[Vec<Seg>], turns: f64, want: f64, told: impl Fn(&[Finding], &str)) {
    let all: Vec<Seg> = loops.iter().flatten().cloned().collect();
    let doc = Document::default();
    let tol = near_whole(turns);
    for (pitch, walls) in [(1.5, Walls::Pieces), (-1.5, Walls::Joined)] {
        let what = format!("{pitch} x {turns} {walls:?}");
        let b = make_to(loops, &plain(), &motion(pitch, turns, &[], walls), tol);
        assert_volume(&b, &plain(), want, &what);
        assert_on_screw(&b, &plain(), 1.0, pitch, turns, &[], &all, tol.space);
        for f in b.faces() {
            if matches!(f.surface(), Surface::Procedural(_)) {
                assert_walls_join(&f, &what);
            }
        }
        let found = scx_check::check(&b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
        assert_eq!(found.class, Class::Solid, "{what}");
        told(&found.list, &what);
        scx_check::contract(&b, &mut PlainCx::new().cx(&doc), Contacts::Refused).unwrap();
    }
}

/// Each use of `f` ends in uv where the next starts.
fn assert_walls_join(f: &scx_brep::Face<'_>, what: &str) {
    for l in f.loops() {
        let ends: Vec<[Point2; 2]> = l
            .uses()
            .map(|u| {
                let UseGeom::Pcurve { curve, interval } = u.geom() else {
                    panic!("{what}: no pcurve");
                };
                let mut e = [interval.min(), interval.max()].map(|t| curve.point(t));
                if u.sense() == Sense::Reversed {
                    e.reverse();
                }
                e
            })
            .collect();
        for (a, b) in ends.iter().zip(ends.iter().cycle().skip(1)) {
            let gap = (b[0] - a[1]).length();
            assert!(gap <= 1e-9, "{what}: {gap}");
        }
    }
}

/// How far past a whole turn (negative: short of it) a point at `r` has moved by `arc`, at
/// pitch 1.5, in turns.
fn past(arc: f64, r: f64) -> f64 {
    arc / fmath::hypot(TAU * r, 1.5)
}

/// The last turn ends near a whole one: the profile's far corner has passed it by more than
/// the resolution, and the corners on the axis have not. Those paths close to a point. The
/// volume at `T` turns is `2 pi (a + (T - 1) d)`, `a` the profile's moment about the axis
/// and `d` what one more copy adds. `slow` is the radius of the slowest corner off the axis:
/// the outer one, or where the turns cross. One zone at the far corner moves the volume by
/// 1e-7 of itself.
fn assert_ends_on_the_axis(profile: &[Vec<Seg>], a: f64, d: f64, slow: f64) {
    let zone = Document::default().resolution().zone().mm();
    let volume = |turns: f64| TAU * (a + (turns - 1.0) * d);
    // Just past the resolution at the slowest corner, then at the axis just within it and
    // just past it. A half turn is no plane of its own there.
    for (whole, e) in [
        (3.0, past(1.02 * zone, slow)),
        (2.0, past(0.98 * zone, 0.0)),
        (3.0, past(1.02 * zone, 0.0)),
        (2.5, past(1.02 * zone, slow)),
    ] {
        for turns in [whole - e, whole + e] {
            assert_near_whole(profile, turns, volume(turns));
        }
    }
    // Within the resolution at every corner, the turn is whole.
    let count = |turns| {
        let m = motion(1.5, turns, &[], Walls::Pieces);
        faces(&make(profile, &plain(), &m))
    };
    assert_eq!(count(3.0 + past(0.98 * zone, 4.0)), count(3.0));
    assert_eq!(count(3.0 - past(0.98 * zone, 4.0)), count(3.0));
}

#[test]
fn meeting_turns_end_near_a_whole_turn_rectangle_on_the_axis() {
    let rectangle = [polygon(&[[0.0, -1.0], [4.0, -1.0], [4.0, 1.0], [0.0, 1.0]])];
    assert_ends_on_the_axis(&rectangle, 16.0, 12.0, 4.0);
    let zone = Document::default().resolution().zone().mm();
    let turns = 3.0 + past(5.0 * zone, 4.0);
    let m = motion(1.5, turns, &[], Walls::Pieces);
    let b = make_to(&rectangle, &tilted(), &m, near_whole(turns));
    assert_volume(&b, &tilted(), TAU * (16.0 + (turns - 1.0) * 12.0), "tilted");
}

#[test]
fn meeting_turns_end_near_a_whole_turn_half_on_the_axis() {
    let half = [polygon(&[[0.0, -1.0], [4.0, -1.0], [0.0, 1.0]])];
    assert_ends_on_the_axis(&half, 16.0 / 3.0, 21.0 / 4.0, 1.0);
}

#[test]
fn meeting_turns_end_near_a_whole_turn_corner_on_the_axis() {
    let corner = [polygon(&[[0.0, 0.0], [4.0, -1.0], [4.0, 1.0]])];
    assert_ends_on_the_axis(&corner, 32.0 / 3.0, 39.0 / 4.0, 3.0);
}

/// Off the axis a corner's path between the last turn's end and the whole turn is an edge,
/// and no body holds one within the resolution: the coil is refused until the nearest corner
/// has passed the whole turn too. The rectangle from `r = 1` to 4 has moments 15 and 45/4.
#[test]
fn meeting_turns_end_near_a_whole_turn_off_the_axis() {
    let zone = Document::default().resolution().zone().mm();
    let rectangle = [polygon(&[[1.0, -1.0], [4.0, -1.0], [4.0, 1.0], [1.0, 1.0]])];
    let half = [polygon(&[[0.0, -1.0], [4.0, -1.0], [0.0, 1.0]])];
    for side in [-1.0, 1.0] {
        for e in [past(1.02 * zone, 4.0), past(0.98 * zone, 1.0)] {
            for profile in [&rectangle, &half] {
                let m = motion(1.5, 3.0 + side * e, &[], Walls::Pieces);
                let fault = ScrewFault::Meeting(MeetingFault::LastTurn);
                assert_eq!(refusal(profile, &m), fault);
            }
        }
        let turns = 3.0 + side * past(1.02 * zone, 1.0);
        let want = TAU * (15.0 + (turns - 1.0) * 45.0 / 4.0);
        // Open (88, PF776 as built): the corner moves 1.02 resolutions along its path but rises 0.992 of
        // one, so the radial edges of the turn's end lie within a resolution of the whole
        // turn's, unsplit. Its fix takes this back to `assert_near_whole`.
        near_whole_finds(&rectangle, turns, want, |list, what| {
            assert!(!list.is_empty(), "{what}");
            for f in list {
                let Finding::EdgesOverlap { gap, .. } = f else {
                    panic!("{what}: {f:?}");
                };
                assert!(
                    0.992 * zone < gap.lower() && gap.upper() < 0.993 * zone,
                    "{what}: {f:?}"
                );
            }
        });
        let turns = 2.5 + side * past(1.02 * zone, 4.0);
        let want = TAU * (15.0 + (turns - 1.0) * 45.0 / 4.0);
        assert_near_whole(&rectangle, turns, want);
    }
}

/// solidcore #22576 (`issue_22576_turns_that_overlap_build_their_union`): the trapezoid
/// thread, whose flanks cross their neighbours' above the root.
#[test]
fn meeting_threads_build_their_union() {
    // `r h(r)` integrated: the trapezoid is `2.5 - 0.55 r ... ` tall, from 1.7 to 0.6.
    let whole = |a: f64, b: f64| {
        let at = |r: f64| 2.5 * r * r - 0.55 / 3.0 * r * r * r;
        at(b) - at(a)
    };
    let over = |a: f64, b: f64| {
        let at = |r: f64| 1.7 * r * r - 0.55 / 3.0 * r * r * r;
        at(b) - at(a)
    };
    let want = TAU * (8.0 * whole(6.0, 8.0) - 7.0 * over(6.0, 3.4 / 0.55));
    assert_union(&[trapezoid()], 1.0, 1.6, 8.0, want);
}

/// solidcore #22576 (`issue_22576_round_wires_that_overlap_build_their_union`): a disc of
/// radius 2 at 20, pitch 1, 3 turns: three copies' union area, about 20.
#[test]
fn meeting_round_wires_build_their_union() {
    let disc = [vec![Seg::Circle([20.0, 0.0], 2.0, true)]];
    let area = 12.0 * PI - 16.0 * fmath::acos(0.25) + 15.0_f64.sqrt();
    assert_union(&disc, 1.0, 1.0, 3.0, TAU * 20.0 * area);
}

/// Turns flank to flank have no gap between them: the 1 x 1 square at pitch 1 is a solid
/// ring with a step in it, `3 x 2 pi x 5.5`. With one turn only its two ends meet, along a
/// line, and round wires a diameter apart touch along one too
/// (`issue_22576_touching_round_wires_are_refused_with_the_reason`).
#[test]
fn turns_flank_to_flank_join_and_touching_turns_are_refused() {
    assert_union(&[square()], 1.0, 1.0, 3.0, 33.0 * PI);
    assert_union(&[square()], 1.0, 1.0, 1.5, 16.5 * PI);
    let m = |pitch, turns| motion(pitch, turns, &[], Walls::Pieces);
    let touch = ScrewFault::Meeting(MeetingFault::Touch);
    assert_eq!(refusal(&[square()], &m(1.0, 1.0)), touch);
    let wire = [vec![Seg::Circle([10.0, 0.0], 1.0, true)]];
    assert_eq!(refusal(&wire, &m(2.0, 3.0)), touch);
    assert!(touch.to_string().contains("touch along a line"), "{touch}");
    // Points up and down, each on its neighbour's.
    let diamond = [polygon(&[[5.0, 0.0], [6.0, -1.0], [7.0, 0.0], [6.0, 1.0]])];
    assert_eq!(refusal(&diamond, &m(2.0, 3.0)), touch);
}

/// A hollow section (the pin refuses one): a 4 x 4 square tube at radius 20, its hole 2 x 2.
/// - Pitch 3.5: the walls overlap by half their thickness and the bore runs through,
///   `4 x 11 - 3 x 4` in a half-plane.
/// - Pitch 2.5: each turn's walls narrow its neighbours' bores, `4 x 9 - 2 (1.5 + 1 + 1.5)`.
///
/// A bore both of whose ends the neighbours cover is a hollow, and refused.
#[test]
fn meeting_hollow_sections_build_their_union() {
    let outer = polygon(&[[18.0, -2.0], [22.0, -2.0], [22.0, 2.0], [18.0, 2.0]]);
    let hole = polygon(&[[19.0, -1.0], [19.0, 1.0], [21.0, 1.0], [21.0, -1.0]]);
    let tube = [outer, hole];
    assert_union(&tube, 1.0, 3.5, 3.0, 40.0 * PI * 32.0);
    assert_union(&tube, 1.0, 2.5, 3.0, 40.0 * PI * 28.0);
    let pipe = [
        vec![Seg::Circle([20.0, 0.0], 2.0, true)],
        vec![Seg::Circle([20.0, 0.0], 0.4, false)],
    ];
    // Its bore clear of the neighbours at pitch 3.5: three discs less two lenses and three bores.
    let lens = 8.0 * fmath::acos(0.875) - 1.75 * 3.75_f64.sqrt();
    let area = 12.0 * PI - 2.0 * lens - 3.0 * 0.16 * PI;
    assert_union(&pipe, 1.0, 3.5, 3.0, 40.0 * PI * area);
    // At pitch 1.5 the neighbours fill the bore from end to end: three discs less two lenses.
    let lens = 8.0 * fmath::acos(0.375) - 0.75 * 13.75_f64.sqrt();
    assert_union(&pipe, 1.0, 1.5, 3.0, 40.0 * PI * (12.0 * PI - 2.0 * lens));
    assert_eq!(
        refusal(&pipe, &motion(1.0, 1.5, &[], Walls::Pieces)),
        ScrewFault::Meeting(MeetingFault::Hollow)
    );
}

/// solidcore #22576 (`issue_22576_every_trimmed_wall_reports_its_profile_curve`): every face
/// but the two caps is a wall, listed once under the profile segment that swept it.
#[test]
fn every_trimmed_wall_is_listed_under_its_segment() {
    const PITCH: f64 = 1.6;
    let corners = [[8.0, -1.3], [8.0, -0.7], [6.0, -0.15], [6.0, -1.85]];
    // The same loop given clockwise is turned inside, and its walls are still listed as given.
    let mut turned = corners;
    turned.reverse();
    for corners in [corners, turned] {
        let m = screw(
            &region(&[polygon(&corners)]),
            &plain(),
            ScrewAxis::of(&plain()),
            &motion(PITCH, 8.0, &[], Walls::Pieces),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap();
        assert_eq!((m.faces.start.len(), m.faces.end.len()), (1, 1));
        let walls = &m.faces.walls[0];
        assert!(walls.iter().all(|w| !w.is_empty()));
        let mut listed: Vec<_> = walls.iter().flatten().collect();
        listed.extend(m.faces.start.iter().chain(&m.faces.end));
        listed.sort();
        listed.dedup();
        assert_eq!(listed.len(), m.body.faces().len());
        for (i, walls) in walls.iter().enumerate() {
            let (a, b) = (corners[i], corners[(i + 1) % 4]);
            let (lo, span) = (a[1].min(b[1]), (a[1] - b[1]).abs());
            for &f in walls {
                let face = m.body.face(f).unwrap();
                let uv = face.uv_box().unwrap();
                for j in 0..=4 {
                    let v = uv.y_min() + (uv.y_max() - uv.y_min()) * f64::from(j) / 4.0;
                    let p = face
                        .surface()
                        .point(Point2::new(0.5 * (uv.x_min() + uv.x_max()), v));
                    // The frame's y is the world's y here, and the angle runs from x to -z.
                    let r = fmath::hypot(p.x, p.z);
                    assert!(r >= a[0].min(b[0]) - 1e-9 && r <= a[0].max(b[0]) + 1e-9);
                    if matches!(face.surface(), Surface::Cylinder(_)) {
                        continue;
                    }
                    let turn = fmath::atan2(-p.z, p.x).rem_euclid(TAU) / TAU;
                    let z = (p.y - PITCH * turn - lo).rem_euclid(PITCH);
                    assert!(
                        z <= span + approx() || z >= PITCH - approx(),
                        "segment {i}: {p:?}"
                    );
                }
            }
        }
    }
}
