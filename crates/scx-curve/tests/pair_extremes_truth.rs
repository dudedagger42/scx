// Written for solidcorex. Apache-2.0.
//! Every nearest or farthest pair of two curves within a tolerance of the best (research 88,
//! curve port slice 14), against closed forms; four are the pin's `projected_pair_all` unit
//! tests (`all_retains_both_isolated_equal_maxima`,
//! `all_band_retains_or_excludes_second_maximum_by_caller_tolerance`,
//! `all_applies_an_external_incumbent_without_blanket_refusal`,
//! `all_refuses_a_continuous_projected_maximum_set`).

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

use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::sync::Arc;

use scx_curve::{Circle, Curve, Line, PairExtreme, PairGoal, PropertyError, Seen};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};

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

fn nurbs(degree: usize, knots: Vec<f64>, points: Vec<[f64; 3]>) -> Curve {
    let n = NurbsCurve::new(KnotVector::new(degree, knots).unwrap(), points, None).unwrap();
    Curve::Nurbs(Arc::new(n))
}

fn whole(c: &Curve) -> Extent1d {
    match c {
        Curve::Circle(_) => ext(0.0, TAU),
        _ => ext(0.0, 1.0),
    }
}

fn all(
    a: &Curve,
    b: &Curve,
    goal: PairGoal,
    seen: Seen,
    tol: f64,
    cutoff: Option<f64>,
) -> Result<Vec<PairExtreme>, PropertyError> {
    a.pair_extremes(
        whole(a),
        b,
        whole(b),
        goal,
        seen,
        tol,
        cutoff,
        &mut Budget::new(1 << 16),
        &Stop::new(),
    )
}

fn z() -> Seen {
    Seen::Along(Vec3::new(0.0, 0.0, 1.0))
}

/// Each answer is proved, its points its curves' and inside its ranges.
fn checked(a: &Curve, b: &Curve, r: &[PairExtreme]) {
    for e in r {
        assert!(e.proved, "{e:?}");
        let [s, t] = e.answer.at;
        assert!(e.within[0].min() <= s && s <= e.within[0].max(), "{e:?}");
        assert!(e.within[1].min() <= t && t <= e.within[1].max(), "{e:?}");
        assert_eq!(e.answer.points, [a.point(s), b.point(t)]);
    }
}

/// The pin's `all_retains_both_isolated_equal_maxima`.
#[test]
fn two_equal_projected_maxima_at_corners() {
    let a = segment(p(-1.0, 0.0, 0.0), p(1.0, 0.0, 0.0));
    let b = segment(p(-0.5, 0.5, 0.0), p(0.5, 0.5, 0.0));
    let r = all(&a, &b, PairGoal::Farthest, z(), 1e-8, None).unwrap();
    checked(&a, &b, &r);
    assert_eq!(r.len(), 2, "{r:?}");
    for e in &r {
        assert!((e.answer.distance - 2.5f64.sqrt()).abs() < 1e-12, "{e:?}");
    }
    assert_eq!(r[0].answer.at, [0.0, 1.0]);
    assert_eq!(r[1].answer.at, [1.0, 0.0]);
    // seen along a view of length 2, every distance is scaled by 4
    let r = all(
        &a,
        &b,
        PairGoal::Farthest,
        Seen::Along(Vec3::new(0.0, 0.0, 2.0)),
        1e-8,
        None,
    )
    .unwrap();
    assert_eq!(r.len(), 2, "{r:?}");
    for e in &r {
        assert!(
            (e.answer.distance - 4.0 * 2.5f64.sqrt()).abs() < 1e-11,
            "{e:?}"
        );
    }
}

/// The pin's `all_band_retains_or_excludes_second_maximum_by_caller_tolerance`.
#[test]
fn the_band_keeps_a_second_maximum_by_the_tolerance() {
    let a = segment(p(-1.0, 0.0, 0.0), p(1.0, 0.0, 0.0));
    let b = segment(p(-0.4, 0.5, 0.0), p(0.6, 0.5, 0.0));
    let r = all(&a, &b, PairGoal::Farthest, z(), 0.01, None).unwrap();
    assert_eq!(r.len(), 1, "{r:?}");
    assert!((r[0].answer.distance - 2.81f64.sqrt()).abs() < 1e-12);
    let r = all(&a, &b, PairGoal::Farthest, z(), 0.25, None).unwrap();
    checked(&a, &b, &r);
    assert_eq!(r.len(), 2, "{r:?}");
    assert!((r[1].answer.distance - 2.21f64.sqrt()).abs() < 1e-12);
}

/// The pin's `all_applies_an_external_incumbent_without_blanket_refusal`.
#[test]
fn a_cutoff_seeds_the_band() {
    let a = segment(p(-1.0, 0.0, 0.0), p(1.0, 0.0, 0.0));
    let b = segment(p(-0.4, 0.5, 0.0), p(0.6, 0.5, 0.0));
    let n = |c| {
        all(&a, &b, PairGoal::Farthest, z(), 0.25, Some(c))
            .unwrap()
            .len()
    };
    assert_eq!(n(1.8), 1);
    assert_eq!(n(2.0), 0);
    assert_eq!(n(1.0), 2);
}

/// The pin's `all_refuses_a_continuous_projected_maximum_set`: here the search runs out.
#[test]
fn a_line_of_maxima_runs_out() {
    let a = segment(p(0.0, 0.0, -1.0), p(0.0, 0.0, 1.0));
    let b = segment(p(1.0, 0.0, -1.0), p(1.0, 0.0, 1.0));
    let r = a.pair_extremes(
        whole(&a),
        &b,
        whole(&b),
        PairGoal::Farthest,
        z(),
        1e-8,
        None,
        &mut Budget::new(4096),
        &Stop::new(),
    );
    assert!(matches!(r, Err(PropertyError::Exhausted(_))), "{r:?}");
}

#[test]
fn a_circle_and_a_line_beside_it() {
    let c = circle(1.0);
    let l = segment(p(-3.0, 2.0, 0.0), p(3.0, 2.0, 0.0));
    // nearest: one, inside both ranges
    let r = all(&c, &l, PairGoal::Nearest, Seen::Whole, 1e-6, None).unwrap();
    checked(&c, &l, &r);
    assert_eq!(r.len(), 1, "{r:?}");
    assert!((r[0].answer.distance - 1.0).abs() < 1e-12, "{r:?}");
    assert!((r[0].answer.at[0] - FRAC_PI_2).abs() < 1e-9 && (r[0].answer.at[1] - 0.5).abs() < 1e-9);
    // farthest: each end of the line and the circle's point opposite it, on an edge
    let r = all(&c, &l, PairGoal::Farthest, Seen::Whole, 1e-6, None).unwrap();
    checked(&c, &l, &r);
    assert_eq!(r.len(), 2, "{r:?}");
    let off = (2.0f64 / 3.0).atan();
    let mut r = r;
    r.sort_by(|a, b| a.answer.at[0].total_cmp(&b.answer.at[0]));
    let want = [[PI + off, 1.0], [TAU - off, 0.0]];
    for (e, w) in r.iter().zip(want) {
        assert!(
            (e.answer.distance - (13f64.sqrt() + 1.0)).abs() < 1e-12,
            "{e:?}"
        );
        assert!(
            (e.answer.at[0] - w[0]).abs() < 1e-9 && e.answer.at[1] == w[1],
            "{e:?}"
        );
    }
}

#[test]
fn a_cubic_and_a_line_above_it() {
    let c = nurbs(
        3,
        vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        vec![
            [0.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [2.0, -1.0, 0.0],
            [3.0, 0.0, 0.0],
        ],
    );
    let l = segment(p(-1.0, 2.0, 0.0), p(4.0, 2.0, 0.0));
    // y(s) = 3s(1-s)(1-2s): its peak at s = (3 - √3) / 6 is a local nearest inside; its dip
    // a saddle; its end s = 1 rises inward of nothing, so it is a local nearest on the edge
    let s1 = (3.0 - 3f64.sqrt()) / 6.0;
    let y1 = 3.0 * s1 * (1.0 - s1) * (1.0 - 2.0 * s1);
    let r = all(&c, &l, PairGoal::Nearest, Seen::Whole, 0.5, None).unwrap();
    checked(&c, &l, &r);
    assert_eq!(r.len(), 2, "{r:?}");
    assert!((r[0].answer.distance - (2.0 - y1)).abs() < 1e-12, "{r:?}");
    assert!((r[0].answer.at[0] - s1).abs() < 1e-9, "{r:?}");
    assert!((r[1].answer.distance - 2.0).abs() < 1e-12, "{r:?}");
    assert_eq!(r[1].answer.at[0], 1.0);
    assert!((r[1].answer.at[1] - 0.8).abs() < 1e-12, "{r:?}");
    let r = all(&c, &l, PairGoal::Nearest, Seen::Whole, 0.1, None).unwrap();
    assert_eq!(r.len(), 1, "{r:?}");
}

#[test]
fn a_corner_of_a_polyline_is_an_edge() {
    // a tent: (0,0) to (1,1) to (2,0), its corner at the break s = 0.5
    let tent = nurbs(
        1,
        vec![0.0, 0.0, 0.5, 1.0, 1.0],
        vec![[0.0, 0.0, 0.0], [1.0, 1.0, 0.0], [2.0, 0.0, 0.0]],
    );
    let l = segment(p(-1.0, 3.0, 0.0), p(3.0, 3.0, 0.0));
    let r = all(&tent, &l, PairGoal::Nearest, Seen::Whole, 1e-6, None).unwrap();
    checked(&tent, &l, &r);
    assert_eq!(r.len(), 1, "{r:?}");
    assert_eq!(r[0].answer.at[0], 0.5);
    assert!((r[0].answer.at[1] - 0.5).abs() < 1e-12 && (r[0].answer.distance - 2.0).abs() < 1e-12);
    // farthest: the two crossed corners at √18, then the two others at √10
    let r = all(&tent, &l, PairGoal::Farthest, Seen::Whole, 0.1, None).unwrap();
    checked(&tent, &l, &r);
    assert_eq!(r.len(), 2, "{r:?}");
    assert_eq!(r[0].answer.at, [0.0, 1.0]);
    assert_eq!(r[1].answer.at, [1.0, 0.0]);
    let r = all(&tent, &l, PairGoal::Farthest, Seen::Whole, 2.0, None).unwrap();
    checked(&tent, &l, &r);
    assert_eq!(r.len(), 4, "{r:?}");
    assert!((r[3].answer.distance - 10f64.sqrt()).abs() < 1e-12);
}

/// Parallel segments overlapping are nearest along a stretch.
#[test]
fn parallel_segments_are_nearest_along_a_stretch() {
    let a = segment(p(0.0, 0.0, 0.0), p(4.0, 0.0, 0.0));
    let b = segment(p(2.0, 3.0, 0.0), p(6.0, 3.0, 0.0));
    let r = all(&a, &b, PairGoal::Nearest, Seen::Whole, 1e-6, None).unwrap();
    assert_eq!(r.len(), 1, "{r:?}");
    let e = r[0];
    let to = e.to.unwrap();
    assert!(!e.proved && (e.answer.distance - 3.0).abs() < 1e-9, "{e:?}");
    assert!(
        (e.answer.at[0] - 0.5).abs() < 1e-6 && e.answer.at[1].abs() < 1e-6,
        "{e:?}"
    );
    assert!(
        (to[0] - 1.0).abs() < 1e-6 && (to[1] - 0.5).abs() < 1e-6,
        "{e:?}"
    );
}

#[test]
fn bad_inputs_are_refused() {
    let a = segment(p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0));
    let b = segment(p(0.0, 1.0, 0.0), p(1.0, 2.0, 0.0));
    let r = all(&a, &b, PairGoal::Nearest, Seen::Whole, 1e-6, Some(f64::NAN));
    assert!(matches!(r, Err(PropertyError::Tolerance { .. })), "{r:?}");
    let r = all(
        &a,
        &b,
        PairGoal::Nearest,
        Seen::Along(Vec3::new(0.0, 0.0, 0.0)),
        1e-6,
        None,
    );
    assert!(matches!(r, Err(PropertyError::Parallel)), "{r:?}");
    let r = all(&a, &b, PairGoal::Nearest, Seen::Whole, 0.0, None);
    assert!(matches!(r, Err(PropertyError::Tolerance { .. })), "{r:?}");
}
