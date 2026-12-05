// Written for solidcorex. Apache-2.0.
//! Point solves (research 88, curve port slice 7): the nearest, farthest, feet, points at a
//! distance, on a point, on a ray, directed and projected, on lines, circles and a NURBS
//! curve, against closed forms. The pin has no unit tests of `global_point_solve`; these are
//! new.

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

use scx_curve::{Circle, Curve, DropTo, Line, Pick, PointAnswer, PointQuery, PropertyError, Zero};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn unit(x: f64, y: f64, z: f64) -> UnitVec3 {
    Vec3::new(x, y, z).normalized().unwrap()
}

fn ext(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

fn xy() -> Frame {
    Frame::new(
        p(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn circle(r: f64) -> Curve {
    Curve::Circle(Circle::new(xy(), Length::from_mm(r), Sense::Forward).unwrap())
}

fn line(o: Point3, d: Vec3) -> Curve {
    Curve::Line(Line::new(o, d).unwrap())
}

/// The planar S-shaped cubic through (0,0), (1,1), (2,-1), (3,0): symmetric about its
/// middle, where it inflects.
fn s_cubic() -> Curve {
    let n = NurbsCurve::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![
            [0.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [2.0, -1.0, 0.0],
            [3.0, 0.0, 0.0],
        ],
        None,
    )
    .unwrap();
    Curve::Nurbs(Arc::new(n))
}

const TOL: f64 = 1e-9;

fn solve(c: &Curve, over: Extent1d, q: PointQuery) -> Result<Vec<PointAnswer>, PropertyError> {
    c.point_solve(over, q, TOL, &mut Budget::new(1 << 20), &Stop::new())
}

fn mid(z: &Zero) -> f64 {
    match *z {
        Zero::At(t) | Zero::Near(t) => t,
        Zero::Along(e) => e.mid(),
    }
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() < 1e-7, "{a} is not {b}");
}

/// The parameters and values of the answers, in the order given.
fn found(all: &[PointAnswer]) -> Vec<(f64, f64)> {
    all.iter().map(|a| (mid(&a.at), a.value)).collect()
}

fn same(all: &[PointAnswer], want: &[(f64, f64)]) {
    let got = found(all);
    assert_eq!(got.len(), want.len(), "{got:?} is not {want:?}");
    for (g, w) in got.iter().zip(want) {
        close(g.0, w.0);
        close(g.1, w.1);
    }
}

#[test]
fn the_nearest_is_a_foot_or_an_end() {
    let c = circle(2.0);
    let at = p(5.0, 0.0, 0.0);
    // a foot inside the range
    same(
        &solve(&c, ext(-1.0, 1.0), PointQuery::Nearest(at)).unwrap(),
        &[(0.0, 3.0)],
    );
    // no foot inside: the nearer end
    let near = solve(&c, ext(0.5, 3.0), PointQuery::Nearest(at)).unwrap();
    close(mid(&near[0].at), 0.5);
    close(near[0].value, c.point(0.5).distance(at));
    assert_eq!(near.len(), 1);
}

#[test]
fn the_farthest_is_a_foot_or_an_end() {
    let c = circle(2.0);
    let at = p(5.0, 0.0, 0.0);
    same(
        &solve(&c, ext(0.5, 4.0), PointQuery::Farthest(at)).unwrap(),
        &[(PI, 7.0)],
    );
    let far = solve(&c, ext(0.5, 3.0), PointQuery::Farthest(at)).unwrap();
    close(mid(&far[0].at), 3.0);
    assert_eq!(far.len(), 1);
}

#[test]
fn tied_nearest_points_are_all_given() {
    // a point on the axis of symmetry of an arc is as near to both its ends
    let c = circle(1.0);
    let at = p(-3.0, 0.0, 0.0);
    let all = solve(&c, ext(-FRAC_PI_2, FRAC_PI_2), PointQuery::Nearest(at)).unwrap();
    assert_eq!(all.len(), 2, "{:?}", found(&all));
    let mut ts: Vec<f64> = all.iter().map(|a| mid(&a.at)).collect();
    ts.sort_by(f64::total_cmp);
    close(ts[0], -FRAC_PI_2);
    close(ts[1], FRAC_PI_2);
    close(all[0].value, 10f64.sqrt());
}

#[test]
fn every_foot() {
    let c = circle(2.0);
    same(
        &solve(&c, ext(-1.0, 4.0), PointQuery::Feet(p(5.0, 0.0, 0.0))).unwrap(),
        &[(0.0, 3.0), (PI, 7.0)],
    );
    // a line has one foot
    let l = line(p(0.0, 1.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
    same(
        &solve(&l, ext(-5.0, 5.0), PointQuery::Feet(p(2.0, 4.0, 0.0))).unwrap(),
        &[(2.0, 3.0)],
    );
}

#[test]
fn the_points_at_a_distance() {
    let c = circle(1.0);
    let q = PointQuery::AtDistance {
        at: p(1.0, 0.0, 0.0),
        distance: 2f64.sqrt(),
    };
    same(
        &solve(&c, ext(-2.0, 2.0), q).unwrap(),
        &[(-FRAC_PI_2, 2f64.sqrt()), (FRAC_PI_2, 2f64.sqrt())],
    );
    let nan = PointQuery::AtDistance {
        at: p(1.0, 0.0, 0.0),
        distance: f64::NAN,
    };
    assert!(matches!(
        solve(&c, ext(-2.0, 2.0), nan),
        Err(PropertyError::Tolerance { .. })
    ));
}

#[test]
fn the_points_on_a_point() {
    let c = circle(1.0);
    let on = solve(&c, ext(0.0, 3.0), PointQuery::On(p(0.0, 1.0, 0.0))).unwrap();
    assert_eq!(on.len(), 1);
    close(mid(&on[0].at), FRAC_PI_2);
    assert!(on[0].value <= TOL);
    assert!(
        solve(&c, ext(0.0, 3.0), PointQuery::On(p(0.0, 1.5, 0.0)))
            .unwrap()
            .is_empty()
    );
    // an end on the point
    let end = solve(&c, ext(0.0, 3.0), PointQuery::On(p(1.0, 0.0, 0.0))).unwrap();
    assert_eq!(end.len(), 1);
    close(mid(&end[0].at), 0.0);
}

#[test]
fn a_spline_through_its_middle() {
    // the S cubic's middle is (1.5, 0, 0) by symmetry
    let c = s_cubic();
    let on = solve(&c, ext(0.0, 1.0), PointQuery::On(p(1.5, 0.0, 0.0))).unwrap();
    assert_eq!(on.len(), 1);
    close(mid(&on[0].at), 0.5);
    // nearest from above the middle, on the normal there: the middle is a foot, and the
    // nearest is the least of all the feet and the ends
    let near = solve(&c, ext(0.0, 1.0), PointQuery::Nearest(p(1.5, -0.05, 0.0))).unwrap();
    let feet = solve(&c, ext(0.0, 1.0), PointQuery::Feet(p(1.5, -0.05, 0.0))).unwrap();
    let least = feet
        .iter()
        .map(|a| a.value)
        .chain([0.0, 1.0].map(|t| c.point(t).distance(p(1.5, -0.05, 0.0))))
        .fold(f64::INFINITY, f64::min);
    close(near[0].value, least);
}

#[test]
fn the_points_seen_on_a_ray() {
    let c = circle(1.0);
    let q = PointQuery::Ray {
        at: p(0.0, 0.0, 0.0),
        dir: unit(1.0, 0.0, 0.0),
    };
    same(
        &solve(&c, ext(-1.0, 4.0), q).unwrap(),
        &[(0.0, 1.0), (PI, -1.0)],
    );
    // a ray off the plane misses
    let off = PointQuery::Ray {
        at: p(0.0, 0.0, 0.5),
        dir: unit(1.0, 0.0, 0.0),
    };
    assert!(solve(&c, ext(-1.0, 4.0), off).unwrap().is_empty());
}

#[test]
fn directed_nearest_farthest_and_signed() {
    let c = circle(1.0);
    let q = |pick| PointQuery::Directed {
        at: p(0.5, 0.0, 3.0),
        view: unit(0.0, 0.0, 1.0),
        dir: unit(1.0, 0.0, 0.0),
        pick,
    };
    let over = ext(-1.0, 4.0);
    // seen from above, the circle meets the x line at x = 1 (0.5 ahead) and x = -1 (1.5 behind)
    same(&solve(&c, over, q(Pick::Nearest)).unwrap(), &[(0.0, 0.5)]);
    same(&solve(&c, over, q(Pick::Farthest)).unwrap(), &[(PI, -1.5)]);
    same(
        &solve(&c, over, q(Pick::LeastSigned)).unwrap(),
        &[(PI, -1.5)],
    );
    let parallel = PointQuery::Directed {
        at: p(0.5, 0.0, 3.0),
        view: unit(0.0, 0.0, 1.0),
        dir: unit(0.0, 0.0, -1.0),
        pick: Pick::Nearest,
    };
    assert_eq!(solve(&c, over, parallel), Err(PropertyError::Parallel));
}

#[test]
fn projected_nearest_and_farthest() {
    let l = line(p(0.0, 1.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
    let q = |farthest| PointQuery::Projected {
        at: p(0.0, 0.0, 7.0),
        view: unit(0.0, 0.0, 1.0),
        farthest,
    };
    same(&solve(&l, ext(-2.0, 3.0), q(false)).unwrap(), &[(0.0, 1.0)]);
    same(
        &solve(&l, ext(-2.0, 3.0), q(true)).unwrap(),
        &[(3.0, 10f64.sqrt())],
    );
}

fn drop(
    c: &Curve,
    over: Extent1d,
    at: Point3,
    to: DropTo,
    inside: Option<Vec3>,
) -> Option<(f64, f64)> {
    c.drop_point(
        over,
        at,
        to,
        inside,
        TOL,
        &mut Budget::new(1 << 20),
        &Stop::new(),
    )
    .unwrap()
    .map(|d| (d.at, d.distance))
}

#[test]
fn a_dropped_point_takes_the_end_it_is_asked_for() {
    // a whole circle starts and ends at (1, 0, 0); the curve leaves its start along +y and
    // its end (going back) along -y
    let c = circle(1.0);
    let over = ext(0.0, TAU);
    let at = p(1.0, 0.0, 0.0);
    let start = drop(
        &c,
        over,
        at,
        DropTo::Nearest,
        Some(Vec3::new(0.0, 1.0, 0.0)),
    )
    .unwrap();
    assert_eq!(start.0, 0.0);
    let end = drop(
        &c,
        over,
        at,
        DropTo::Nearest,
        Some(Vec3::new(0.0, -1.0, 0.0)),
    )
    .unwrap();
    assert_eq!(end.0, TAU);
    // an open arc refuses the end whose way in is against the one asked
    let arc = ext(0.0, PI);
    assert_eq!(
        drop(
            &c,
            arc,
            at,
            DropTo::Nearest,
            Some(Vec3::new(0.0, -1.0, 0.0))
        ),
        None
    );
    // away from the ends the direction is not read
    let mid = drop(&c, arc, p(0.0, 3.0, 0.0), DropTo::Nearest, Some(Vec3::X)).unwrap();
    close(mid.0, FRAC_PI_2);
    close(mid.1, 2.0);
}

#[test]
fn a_dropped_point_on_or_a_foot() {
    let c = circle(1.0);
    let over = ext(-1.0, 4.0);
    assert_eq!(drop(&c, over, p(0.0, 2.0, 0.0), DropTo::On, None), None);
    let on = drop(&c, over, p(0.0, 1.0, 0.0), DropTo::On, None).unwrap();
    close(on.0, FRAC_PI_2);
    // the first foot is the nearer one, at t = 0 before t = pi
    let foot = drop(&c, over, p(3.0, 0.0, 0.0), DropTo::Foot, None).unwrap();
    close(foot.0, 0.0);
    close(foot.1, 2.0);
}

#[test]
fn a_distance_the_same_everywhere_is_one_stretch() {
    // a circle seen down its axis, and every point of it from its centre, is as near
    // everywhere: the stationarity property is zero along the whole range (proved by the
    // centred form), one stretch, not an exhausted budget
    let c = circle(1.0);
    let q = PointQuery::Projected {
        at: p(0.0, 0.0, 7.0),
        view: unit(0.0, 0.0, 1.0),
        farthest: false,
    };
    let all = solve(&c, ext(0.0, 2.0), q).unwrap();
    assert!(
        all.iter().any(|a| a.at == Zero::Along(ext(0.0, 2.0))),
        "{:?}",
        found(&all)
    );
    for a in &all {
        close(a.value, 1.0);
    }
    let feet = solve(&c, ext(0.0, 2.0), PointQuery::Feet(p(0.0, 0.0, 0.0))).unwrap();
    assert_eq!(feet.len(), 1, "{:?}", found(&feet));
    assert_eq!(feet[0].at, Zero::Along(ext(0.0, 2.0)));
    close(feet[0].value, 1.0);
}

#[test]
fn the_least_turn_about_a_pivot_to_a_point_as_far_from_it() {
    // the circle of radius 1 about (1.5, 0) meets the unit circle at x = 3/4, y = ±√7/4;
    // from (0, 1) about the pivot the upper one is a turn of atan2(3/4, √7/4), the lower
    // atan2(3/4, -√7/4); the point lies above the plane, seen along z
    let c = circle(1.0);
    let y = 7f64.sqrt() / 4.0;
    let t = 0.75f64.acos();
    let q = |side| PointQuery::Pivot {
        at: p(1.5, 1.0, 5.0),
        pivot: p(1.5, 0.0, 0.0),
        normal: unit(0.0, 0.0, 1.0),
        side,
    };
    let all = Vec3::new(0.0, 0.0, 0.0);
    same(
        &solve(&c, ext(0.0, TAU), q(all)).unwrap(),
        &[(t, 0.75f64.atan2(y))],
    );
    // only the side below the pivot
    same(
        &solve(&c, ext(0.0, TAU), q(Vec3::new(0.0, -1.0, 0.0))).unwrap(),
        &[(TAU - t, 0.75f64.atan2(-y))],
    );
    let on_axis = PointQuery::Pivot {
        at: p(1.5, 0.0, 5.0),
        pivot: p(1.5, 0.0, 0.0),
        normal: unit(0.0, 0.0, 1.0),
        side: all,
    };
    assert_eq!(
        solve(&c, ext(0.0, TAU), on_axis),
        Err(PropertyError::Parallel)
    );
}

#[test]
fn tangents_seen_through_a_point() {
    // from (2, 0) the unit circle's tangents touch it at a sixth of a turn either side
    let c = circle(1.0);
    let q = PointQuery::TangentThrough {
        at: p(2.0, 0.0, 3.0),
        view: unit(0.0, 0.0, 1.0),
    };
    let r = 3f64.sqrt();
    same(
        &solve(&c, ext(0.0, TAU), q).unwrap(),
        &[(PI / 3.0, r), (5.0 * PI / 3.0, r)],
    );
}
