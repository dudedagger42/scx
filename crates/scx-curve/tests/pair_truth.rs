// Written for solidcorex. Apache-2.0.
//! The nearest and farthest points of two curves (research 88, curve port slice 11), against
//! closed forms; four are the pin's `global_curve_solve` unit tests
//! (`minimum_between_parallel_segments`, `projected_pair_maximum_includes_constrained_corners`,
//! `projected_pair_maximum_respects_projection_scale_and_trimmed_domains` at scale 1 and
//! `projected_pair_maximum_retention_does_not_relax_interior_peak`).

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::disallowed_methods
)]

use std::sync::Arc;

use scx_curve::{Circle, Curve, Line, PairAnswer, PairGoal, PropertyError, Seen};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};

const TOL: f64 = 1e-9;

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn ext(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

/// The segment from `a` to `b` over `[0, 1]`.
fn segment(a: Point3, b: Point3) -> Curve {
    Curve::Line(Line::new(a, b - a).unwrap())
}

fn circle(r: f64) -> Curve {
    let xy = Frame::new(
        p(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    Curve::Circle(Circle::new(xy, Length::from_mm(r), Sense::Forward).unwrap())
}

fn cubic(points: [[f64; 3]; 4]) -> Curve {
    let n = NurbsCurve::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        points.to_vec(),
        None,
    )
    .unwrap();
    Curve::Nurbs(Arc::new(n))
}

fn z() -> Seen {
    Seen::Along(Vec3::new(0.0, 0.0, 1.0))
}

fn solve(
    a: &Curve,
    ia: Extent1d,
    b: &Curve,
    ib: Extent1d,
    goal: PairGoal,
    seen: Seen,
) -> PairAnswer {
    a.pair_extreme(
        ia,
        b,
        ib,
        goal,
        seen,
        TOL,
        &mut Budget::new(1 << 20),
        &Stop::new(),
    )
    .unwrap()
}

/// The answer's points are its curves' at its parameters, inside the ranges, and its
/// distance theirs.
fn consistent(a: &Curve, ia: Extent1d, b: &Curve, ib: Extent1d, r: &PairAnswer) {
    assert!(ia.min() <= r.at[0] && r.at[0] <= ia.max());
    assert!(ib.min() <= r.at[1] && r.at[1] <= ib.max());
    assert_eq!(r.points, [a.point(r.at[0]), b.point(r.at[1])]);
}

#[test]
fn skew_segments_are_nearest_at_their_common_normal() {
    let a = segment(p(0.0, 0.0, 0.0), p(4.0, 0.0, 0.0));
    let b = segment(p(2.0, -1.0, 3.0), p(2.0, 1.0, 3.0));
    let (ia, ib) = (ext(0.0, 1.0), ext(0.0, 1.0));
    let r = solve(&a, ia, &b, ib, PairGoal::Nearest, Seen::Whole);
    consistent(&a, ia, &b, ib, &r);
    assert!((r.distance - 3.0).abs() <= TOL, "{r:?}");
    assert!(
        (r.at[0] - 0.5).abs() < 1e-4 && (r.at[1] - 0.5).abs() < 1e-4,
        "{r:?}"
    );
    // farthest: corner to corner, sqrt(2² + 1² + 3²)
    let r = solve(&a, ia, &b, ib, PairGoal::Farthest, Seen::Whole);
    assert!((r.distance - 14f64.sqrt()).abs() <= TOL, "{r:?}");
}

/// The pin's `minimum_between_parallel_segments`.
#[test]
fn parallel_segments_are_their_gap_apart() {
    let a = segment(p(0.0, 0.0, 0.0), p(4.0, 0.0, 0.0));
    let b = segment(p(0.0, 3.0, 0.0), p(4.0, 3.0, 0.0));
    let r = solve(
        &a,
        ext(0.0, 1.0),
        &b,
        ext(0.0, 1.0),
        PairGoal::Nearest,
        Seen::Whole,
    );
    assert!((r.distance - 3.0).abs() <= TOL, "{r:?}");
    assert!((r.points[0].y - 0.0).abs() < 1e-12 && (r.points[1].y - 3.0).abs() < 1e-12);
}

#[test]
fn a_circle_and_a_line_beside_it() {
    let c = circle(2.0);
    let l = segment(p(-3.0, 5.0, 0.0), p(3.0, 5.0, 0.0));
    let (ic, il) = (ext(0.0, std::f64::consts::TAU), ext(0.0, 1.0));
    let r = solve(&c, ic, &l, il, PairGoal::Nearest, Seen::Whole);
    consistent(&c, ic, &l, il, &r);
    assert!((r.distance - 3.0).abs() <= TOL, "{r:?}");
    assert!(r.points[1].x.abs() < 1e-4, "{r:?}");
    // farthest: an end of the line and the circle's point opposite it
    let r = solve(&c, ic, &l, il, PairGoal::Farthest, Seen::Whole);
    assert!((r.distance - (34f64.sqrt() + 2.0)).abs() <= TOL, "{r:?}");
}

#[test]
fn crossing_curves_are_nearest_where_they_cross() {
    let c = circle(1.0);
    let l = segment(p(-2.0, 0.5, 0.0), p(0.0, 0.5, 0.0));
    let r = solve(
        &c,
        ext(0.0, std::f64::consts::TAU),
        &l,
        ext(0.0, 1.0),
        PairGoal::Nearest,
        Seen::Whole,
    );
    assert!(r.distance <= TOL, "{r:?}");
    let x = -(0.75f64.sqrt());
    assert!((r.points[1].x - x).abs() < 1e-4, "{r:?}");
}

/// The pin's `projected_pair_maximum_includes_constrained_corners`.
#[test]
fn a_projected_farthest_pair_at_corners() {
    let a = segment(p(-1.0, 0.0, 0.0), p(1.0, 0.0, 0.0));
    let b = segment(p(-0.5, 0.5, 0.0), p(0.5, 0.5, 0.0));
    let (ia, ib) = (ext(0.0, 1.0), ext(0.0, 1.0));
    let r = solve(&a, ia, &b, ib, PairGoal::Farthest, z());
    consistent(&a, ia, &b, ib, &r);
    assert!((r.distance - 2.5f64.sqrt()).abs() <= TOL, "{r:?}");
}

/// The pin's `projected_pair_maximum_respects_projection_scale_and_trimmed_domains`: the
/// view's length scales the distance by its square, a nought view gives 0.
#[test]
fn a_projected_farthest_pair_over_trimmed_ranges() {
    let a = segment(p(-1.0, 0.0, -8.0), p(1.0, 0.0, 12.0));
    let b = segment(p(-0.5, 0.5, 20.0), p(0.5, 0.5, -40.0));
    let (ia, ib) = (ext(0.25, 0.75), ext(0.1, 0.9));
    for scale in [0.001_f64, 1.0, 1000.0, 0.0] {
        let tol = 1e-8 * (scale * scale).max(1.0);
        let r = a
            .pair_extreme(
                ia,
                &b,
                ib,
                PairGoal::Farthest,
                Seen::Along(Vec3::new(0.0, 0.0, scale)),
                tol,
                &mut Budget::new(1 << 20),
                &Stop::new(),
            )
            .unwrap();
        consistent(&a, ia, &b, ib, &r);
        let d = r.points[0] - r.points[1];
        let measured = (d.x * d.x + d.y * d.y).sqrt() * scale * scale;
        assert!((r.distance - measured).abs() <= tol, "{scale}: {r:?}");
        assert!(
            (r.distance - 1.06f64.sqrt() * scale * scale).abs() <= tol,
            "{scale}: {r:?}"
        );
    }
}

/// The pin's `projected_pair_maximum_retention_does_not_relax_interior_peak`: the Hermite
/// cubic `y = 1 - (t - 0.3)²` (as its Bezier form) peaks between its ends and middle.
#[test]
fn a_projected_farthest_pair_at_an_interior_peak() {
    let a = segment(p(-1.0, 0.0, 7.0), p(1.0, 0.0, -9.0));
    // Hermite p0 = (0, .91, 2), d0 = (0, .6, 3), p1 = (0, .51, 5), d1 = (0, -1.4, 3)
    let b = cubic([
        [0.0, 0.91, 2.0],
        [0.0, 0.91 + 0.6 / 3.0, 3.0],
        [0.0, 0.51 + 1.4 / 3.0, 4.0],
        [0.0, 0.51, 5.0],
    ]);
    let (ia, ib) = (ext(0.0, 1.0), ext(0.0, 1.0));
    let r = solve(&a, ia, &b, ib, PairGoal::Farthest, z());
    assert!((r.distance - 2f64.sqrt()).abs() <= TOL, "{r:?}");
    assert!((r.at[1] - 0.3).abs() < 1e-4, "{r:?}");
}

#[test]
fn a_cubic_and_a_line_against_dense_samples() {
    let c = cubic([
        [0.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [2.0, -1.0, 0.0],
        [3.0, 0.0, 0.5],
    ]);
    let l = segment(p(-1.0, 2.0, 1.0), p(4.0, 1.5, -1.0));
    let (ic, il) = (ext(0.0, 1.0), ext(0.0, 1.0));
    for goal in [PairGoal::Nearest, PairGoal::Farthest] {
        let r = solve(&c, ic, &l, il, goal, Seen::Whole);
        consistent(&c, ic, &l, il, &r);
        // the samples can only miss the extreme, never pass it
        let n = 400;
        let mut sampled = match goal {
            PairGoal::Nearest => f64::INFINITY,
            PairGoal::Farthest => 0.0,
        };
        for i in 0..=n {
            let q = c.point(f64::from(i) / f64::from(n));
            for j in 0..=n {
                let d = q.distance(l.point(f64::from(j) / f64::from(n)));
                sampled = match goal {
                    PairGoal::Nearest => sampled.min(d),
                    PairGoal::Farthest => sampled.max(d),
                };
            }
        }
        match goal {
            PairGoal::Nearest => {
                assert!(
                    r.distance <= sampled + TOL && r.distance > sampled - 1e-3,
                    "{r:?}"
                );
            }
            PairGoal::Farthest => {
                assert!(
                    r.distance >= sampled - TOL && r.distance < sampled + 1e-3,
                    "{r:?}"
                );
            }
        }
    }
}

#[test]
fn bad_inputs_are_refused() {
    // the nearest pair is inside both ranges: the search must halve
    let a = segment(p(0.0, 2.0, 0.0), p(3.0, 2.0, 0.0));
    let c = cubic([
        [0.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [2.0, -1.0, 0.0],
        [3.0, 0.0, 0.0],
    ]);
    let run = |ib: Extent1d, tol: f64, budget: u64| {
        a.pair_extreme(
            ext(0.0, 1.0),
            &c,
            ib,
            PairGoal::Nearest,
            Seen::Whole,
            tol,
            &mut Budget::new(budget),
            &Stop::new(),
        )
    };
    assert!(matches!(
        run(ext(0.0, 1.0), 0.0, 1000),
        Err(PropertyError::Tolerance { .. })
    ));
    assert!(matches!(
        run(ext(0.0, 2.0), TOL, 1000),
        Err(PropertyError::Range { .. })
    ));
    assert!(matches!(
        run(ext(0.0, 1.0), TOL, 0),
        Err(PropertyError::Exhausted(_))
    ));
}
