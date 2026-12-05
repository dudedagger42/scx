// Written for solidcorex. Apache-2.0.
//! The pairs of points of two curves where two equations hold (research 88, curve port
//! slices 12 and 13): common normals, points at a distance, directed pairs, against closed
//! forms. The pin has no unit tests of `global_curve_solve`'s `Normalize`, `AtDistance` or
//! directed operations; these are new.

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

use scx_curve::{Circle, Curve, Line, PairEquations, PairZero, PropertyError, Seen};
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

fn segment(a: Point3, b: Point3) -> Curve {
    Curve::Line(Line::new(a, b - a).unwrap())
}

fn circle(r: f64) -> Curve {
    circle_at(p(0.0, 0.0, 0.0), r)
}

fn circle_at(c: Point3, r: f64) -> Curve {
    let xy = Frame::new(c, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    Curve::Circle(Circle::new(xy, Length::from_mm(r), Sense::Forward).unwrap())
}

fn zeros(a: &Curve, ia: Extent1d, b: &Curve, ib: Extent1d, e: PairEquations) -> Vec<PairZero> {
    a.pair_zeros(ia, b, ib, e, TOL, &mut Budget::new(1 << 20), &Stop::new())
        .unwrap()
}

fn normals(a: &Curve, ia: Extent1d, b: &Curve, ib: Extent1d) -> Vec<PairZero> {
    zeros(a, ia, b, ib, PairEquations::Normal(Seen::Whole))
}

/// The gap at a proved answer is square to both curves.
fn square_to_both(a: &Curve, b: &Curve, n: &PairZero) {
    let ja = a.jet::<1>(n.at[0], scx_nurbs::Approach::Above);
    let jb = b.jet::<1>(n.at[1], scx_nurbs::Approach::Above);
    let w = ja.point - jb.point;
    let scale = 1.0 + w.length();
    assert!(
        w.dot(ja.d[0]).abs() <= 1e-9 * scale * ja.d[0].length(),
        "{n:?}"
    );
    assert!(
        w.dot(jb.d[0]).abs() <= 1e-9 * scale * jb.d[0].length(),
        "{n:?}"
    );
}

#[test]
fn skew_segments_have_one_common_normal() {
    let a = segment(p(0.0, 0.0, 0.0), p(4.0, 0.0, 0.0));
    let b = segment(p(2.0, -1.0, 3.0), p(2.0, 1.0, 3.0));
    let r = normals(&a, ext(0.0, 1.0), &b, ext(0.0, 1.0));
    assert_eq!(r.len(), 1, "{r:?}");
    assert!(r[0].proved);
    assert!(
        (r[0].at[0] - 0.5).abs() < 1e-12 && (r[0].at[1] - 0.5).abs() < 1e-12,
        "{r:?}"
    );
}

#[test]
fn crossing_segments_are_normal_where_they_cross() {
    let a = segment(p(-1.0, 0.0, 0.0), p(1.0, 0.0, 0.0));
    let b = segment(p(0.25, -1.0, 0.0), p(0.25, 1.0, 0.0));
    let r = normals(&a, ext(0.0, 1.0), &b, ext(0.0, 1.0));
    assert_eq!(r.len(), 1, "{r:?}");
    assert!(r[0].proved);
    assert!((r[0].at[0] - 0.625).abs() < 1e-12 && (r[0].at[1] - 0.5).abs() < 1e-12);
}

#[test]
fn a_circle_and_a_line_beside_it_have_two() {
    let c = circle(1.0);
    let l = segment(p(-2.0, 3.0, 0.0), p(2.0, 3.0, 0.0));
    let r = normals(&c, ext(0.0, TAU), &l, ext(0.0, 1.0));
    assert_eq!(r.len(), 2, "{r:?}");
    for n in &r {
        assert!(n.proved, "{n:?}");
        square_to_both(&c, &l, n);
        assert!((n.at[1] - 0.5).abs() < 1e-12, "{n:?}");
    }
    assert!((r[0].at[0] - FRAC_PI_2).abs() < 1e-12);
    assert!((r[1].at[0] - 3.0 * FRAC_PI_2).abs() < 1e-12);
}

#[test]
fn a_cubic_and_a_line() {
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
    let c = Curve::Nurbs(Arc::new(n));
    // a line along x above the cubic: the normals are at the cubic's two flat points
    // (y' = 0), each straight above
    let l = segment(p(-1.0, 2.0, 0.0), p(4.0, 2.0, 0.0));
    let r = normals(&c, ext(0.0, 1.0), &l, ext(0.0, 1.0));
    assert_eq!(r.len(), 2, "{r:?}");
    // y(s) = 3s(1-s)(1-2s): y' = 3 - 18s + 18s² = 0 at s = (3 ± √3) / 6
    let roots = [(3.0 - 3f64.sqrt()) / 6.0, (3.0 + 3f64.sqrt()) / 6.0];
    for (n, s) in r.iter().zip(roots) {
        assert!(n.proved, "{n:?}");
        square_to_both(&c, &l, n);
        assert!((n.at[0] - s).abs() < 1e-9, "{n:?}");
    }
}

/// A line of answers is a stretch: concentric circles in one plane are square to every
/// gap along a ray, `t = s` and `t = s ± π`.
#[test]
fn concentric_circles_are_stretches() {
    let (a, b) = (circle(1.0), circle(3.0));
    let tol = 1e-3;
    let mut budget = Budget::new(1 << 20);
    let r = a
        .pair_zeros(
            ext(0.0, TAU),
            &b,
            ext(0.0, TAU),
            PairEquations::Normal(Seen::Whole),
            tol,
            &mut budget,
            &Stop::new(),
        )
        .unwrap();
    assert_eq!(r.len(), 3, "{r:?}");
    let mut r = r;
    r.sort_by(|p, q| {
        let key = |z: &PairZero| [z.at[0].round(), z.at[1].round()];
        key(p)[0]
            .total_cmp(&key(q)[0])
            .then(key(p)[1].total_cmp(&key(q)[1]))
    });
    let want = [
        [[0.0, 0.0], [TAU, TAU]],
        [[0.0, PI], [PI, TAU]],
        [[PI, 0.0], [TAU, PI]],
    ];
    for (z, [from, to]) in r.iter().zip(want) {
        let end = z.to.unwrap();
        assert!(z.proved, "{z:?}");
        for (got, want) in [(z.at, from), (end, to)] {
            assert!(
                (got[0] - want[0]).abs() < 1e-3 && (got[1] - want[1]).abs() < 1e-3,
                "{z:?}"
            );
        }
    }
}

/// At a fine tolerance the stretches are proved in pieces about `∛tol` long (to second
/// order along the line of answers), within a budget the first-order bound (pieces about
/// `√tol` long, 668,310 halvings) ran far past.
#[test]
fn concentric_circles_are_stretches_at_a_fine_tolerance() {
    let (a, b) = (circle(1.0), circle(3.0));
    let mut budget = Budget::new(100_000);
    let r = a
        .pair_zeros(
            ext(0.0, TAU),
            &b,
            ext(0.0, TAU),
            PairEquations::Normal(Seen::Whole),
            1e-6,
            &mut budget,
            &Stop::new(),
        )
        .unwrap();
    assert_eq!(r.len(), 3, "{r:?}");
    assert!(r.iter().all(|z| z.proved && z.to.is_some()), "{r:?}");
}

/// Parallel segments overlapping: one stretch, proved in one piece.
#[test]
fn parallel_segments_are_a_stretch() {
    let a = segment(p(0.0, 0.0, 0.0), p(4.0, 0.0, 0.0));
    let b = segment(p(2.0, 3.0, 0.0), p(6.0, 3.0, 0.0));
    let mut budget = Budget::new(1 << 20);
    let r = a
        .pair_zeros(
            ext(0.0, 1.0),
            &b,
            ext(0.0, 1.0),
            PairEquations::Normal(Seen::Whole),
            TOL,
            &mut budget,
            &Stop::new(),
        )
        .unwrap();
    assert_eq!(r.len(), 1, "{r:?}");
    let z = r[0];
    // s from 0.5 to 1 against t from 0 to 0.5: x from 2 to 4
    let end = z.to.unwrap();
    assert!(
        (z.at[0] - 0.5).abs() < 1e-6 && z.at[1].abs() < 1e-6,
        "{z:?}"
    );
    assert!(
        (end[0] - 1.0).abs() < 1e-6 && (end[1] - 0.5).abs() < 1e-6,
        "{z:?}"
    );
}

#[test]
fn points_of_a_circle_at_a_distance_from_a_line() {
    let c = circle(1.0);
    let l = segment(p(-2.0, 3.0, 0.0), p(2.0, 3.0, 0.0));
    // 2.5 below the line: y = 0.5 on the circle
    let r = zeros(
        &c,
        ext(0.0, TAU),
        &l,
        ext(0.0, 1.0),
        PairEquations::AtDistance(2.5),
    );
    assert_eq!(r.len(), 2, "{r:?}");
    for (n, angle) in r.iter().zip([PI / 6.0, 5.0 * PI / 6.0]) {
        assert!(n.proved, "{n:?}");
        assert!((n.at[0] - angle).abs() < 1e-12, "{n:?}");
        let gap = c.point(n.at[0]) - l.point(n.at[1]);
        assert!(
            (gap.length() - 2.5).abs() < 1e-12 && gap.x.abs() < 1e-12,
            "{n:?}"
        );
    }
}

#[test]
fn directed_pairs_of_a_line_and_a_circle() {
    // tangents parallel seen along z, gap along y: the circle's top and bottom, straight
    // above the line's point
    let l = segment(p(0.0, 0.0, 0.0), p(4.0, 0.0, 0.0));
    let c = circle_at(p(2.0, 3.0, 0.0), 1.0);
    let e = PairEquations::Directed {
        normal: Vec3::new(0.0, 0.0, 1.0),
        along: Vec3::new(0.0, 1.0, 0.0),
    };
    let r = zeros(&l, ext(0.0, 1.0), &c, ext(0.0, TAU), e);
    assert_eq!(r.len(), 2, "{r:?}");
    let mut angles: Vec<f64> = r.iter().map(|n| n.at[1]).collect();
    angles.sort_by(f64::total_cmp);
    for n in &r {
        assert!(n.proved && (n.at[0] - 0.5).abs() < 1e-12, "{n:?}");
    }
    assert!((angles[0] - FRAC_PI_2).abs() < 1e-12 && (angles[1] - 3.0 * FRAC_PI_2).abs() < 1e-12);
}

#[test]
fn projected_common_normals_of_skew_segments() {
    // seen along z the segments cross: the shadows' crossing is the one answer
    let a = segment(p(0.0, 0.0, 0.0), p(4.0, 0.0, 0.0));
    let b = segment(p(1.0, -1.0, 3.0), p(1.0, 1.0, 5.0));
    let r = zeros(
        &a,
        ext(0.0, 1.0),
        &b,
        ext(0.0, 1.0),
        PairEquations::Normal(Seen::Along(Vec3::new(0.0, 0.0, 2.0))),
    );
    assert_eq!(r.len(), 1, "{r:?}");
    assert!(r[0].proved && (r[0].at[0] - 0.25).abs() < 1e-12 && (r[0].at[1] - 0.5).abs() < 1e-12);
}

fn at(c: &Curve, t: f64) -> Point3 {
    c.jet::<1>(t, scx_nurbs::Approach::Above).point
}

/// Each answer's pair of points, in the plane `z = 0`, matched once against `want`.
fn pairs_are(a: &Curve, b: &Curve, r: &[PairZero], want: &[[(f64, f64); 2]]) {
    assert_eq!(r.len(), want.len(), "{r:?}");
    let mut left: Vec<[(f64, f64); 2]> = want.to_vec();
    for n in r {
        assert!(n.proved && n.to.is_none(), "{n:?}");
        let (pa, pb) = (at(a, n.at[0]), at(b, n.at[1]));
        let i = left
            .iter()
            .position(|w| {
                (pa.x - w[0].0).abs() < 1e-9
                    && (pa.y - w[0].1).abs() < 1e-9
                    && (pb.x - w[1].0).abs() < 1e-9
                    && (pb.y - w[1].1).abs() < 1e-9
            })
            .unwrap_or_else(|| panic!("unexpected {n:?}: {pa:?} {pb:?}"));
        left.swap_remove(i);
    }
}

#[test]
fn common_tangents_of_two_circles_seen_along_their_axes() {
    // unit circles about (0, 0, 0) and (4, 0, 5), seen along z: two outer tangents
    // (y = ±1) and two crossing at (2, 0), touching at 60° from the line of centres
    let a = circle(1.0);
    let b = circle_at(p(4.0, 0.0, 5.0), 1.0);
    let e = PairEquations::Tangent {
        view: Vec3::new(0.0, 0.0, -3.0),
    };
    let r = zeros(&a, ext(0.0, TAU), &b, ext(0.0, TAU), e);
    let h = 3f64.sqrt() / 2.0;
    pairs_are(
        &a,
        &b,
        &r,
        &[
            [(0.0, 1.0), (4.0, 1.0)],
            [(0.0, -1.0), (4.0, -1.0)],
            [(0.5, h), (3.5, -h)],
            [(0.5, -h), (3.5, h)],
        ],
    );
}

#[test]
fn segments_crossing_in_view_are_tangent_where_they_cross() {
    // the pin refuses a gap whose shadow is short (`ProjectedGapShort`); the crossing of
    // the shadows is where both shadow lines are the line through the two points
    let a = segment(p(0.0, 0.0, 0.0), p(4.0, 0.0, 0.0));
    let b = segment(p(1.0, -1.0, 3.0), p(1.0, 1.0, 5.0));
    let e = PairEquations::Tangent {
        view: Vec3::new(0.0, 0.0, 1.0),
    };
    let r = zeros(&a, ext(0.0, 1.0), &b, ext(0.0, 1.0), e);
    assert_eq!(r.len(), 1, "{r:?}");
    assert!(r[0].proved && (r[0].at[0] - 0.25).abs() < 1e-12 && (r[0].at[1] - 0.5).abs() < 1e-12);
}

#[test]
fn turning_a_line_about_a_pivot_until_it_touches_a_circle() {
    // the line x = 1 turned about the z axis stays at distance 1 from it; it touches the
    // circle of radius 1/2 about (0, 3) when its normal m has 3 m_y - 1 = ±1/2. The touching
    // point q = c - (m·c - 1) m, and the line's point turned onto it is (1, q·(-m_y, m_x)).
    let a = segment(p(1.0, -5.0, 0.0), p(1.0, 5.0, 2.0));
    let b = circle_at(p(0.0, 3.0, -1.0), 0.5);
    let e = PairEquations::Pivot {
        view: Vec3::new(0.0, 0.0, 2.0),
        pivot: p(0.0, 0.0, 7.0),
    };
    let r = zeros(&a, ext(0.0, 1.0), &b, ext(0.0, TAU), e);
    let mut want = Vec::new();
    for my in [0.5f64, 1.0 / 6.0] {
        for sx in [1.0f64, -1.0] {
            let (mx, my) = (sx * (1.0 - my * my).sqrt(), my);
            let k = 3.0 * my - 1.0;
            let q = (-k * mx, 3.0 - k * my);
            want.push([(1.0, -q.0 * my + q.1 * mx), q]);
        }
    }
    pairs_are(&a, &b, &r, &want);
}

#[test]
fn mirrored_tangents_are_not_turned_onto_each_other() {
    // b is a's mirror image in y = x: equally far from the pivot along s = t, the tangents
    // meet the radii at mirrored angles (where the pin's second equation, equal |cos|,
    // holds all along), and the angle turned, 90° - 2φ, is stationary nowhere
    let c = 3f64.sqrt() / 2.0;
    let a = segment(p(1.0, 0.0, 0.0), p(1.0 + c, 0.5, 0.0));
    let b = segment(p(0.0, 1.0, 0.0), p(0.5, 1.0 + c, 0.0));
    let e = PairEquations::Pivot {
        view: Vec3::new(0.0, 0.0, 1.0),
        pivot: p(0.0, 0.0, 0.0),
    };
    let r = zeros(&a, ext(-0.2, 0.2), &b, ext(-0.2, 0.2), e);
    assert!(r.is_empty(), "{r:?}");
}

#[test]
fn bad_equations_are_refused() {
    let a = segment(p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0));
    let run = |e| {
        a.pair_zeros(
            ext(0.0, 1.0),
            &a,
            ext(0.0, 1.0),
            e,
            TOL,
            &mut Budget::new(10),
            &Stop::new(),
        )
    };
    assert!(matches!(
        run(PairEquations::Normal(Seen::Along(Vec3::new(0.0, 0.0, 0.0)))),
        Err(PropertyError::Parallel)
    ));
    assert!(matches!(
        run(PairEquations::AtDistance(-1.0)),
        Err(PropertyError::Tolerance { .. })
    ));
    assert!(matches!(
        run(PairEquations::Directed {
            normal: Vec3::new(0.0, 0.0, 1.0),
            along: Vec3::new(0.0, 0.0, 2.0)
        }),
        Err(PropertyError::Parallel)
    ));
    assert!(matches!(
        run(PairEquations::Tangent {
            view: Vec3::new(0.0, 0.0, 0.0)
        }),
        Err(PropertyError::Parallel)
    ));
    assert!(matches!(
        run(PairEquations::Pivot {
            view: Vec3::new(0.0, 0.0, 1.0),
            pivot: p(f64::NAN, 0.0, 0.0)
        }),
        Err(PropertyError::Parallel)
    ));
    for e in [
        PairEquations::Crossing {
            view: Vec3::new(f64::NAN, 0.0, 1.0),
        },
        PairEquations::Sighted {
            eye: p(0.0, 0.0, f64::INFINITY),
            normal: Vec3::new(0.0, 0.0, 1.0),
        },
        PairEquations::Sighted {
            eye: p(0.0, 0.0, 0.0),
            normal: Vec3::new(0.0, 0.0, 0.0),
        },
        PairEquations::Turned {
            point: p(0.0, 0.0, 0.0),
            axis: Vec3::new(0.0, 0.0, 0.0),
        },
    ] {
        assert!(matches!(run(e), Err(PropertyError::Parallel)), "{e:?}");
    }
}

#[test]
fn skew_segments_cross_once_in_view() {
    let a = segment(p(0.0, 0.0, 0.0), p(2.0, 0.0, 0.0));
    let b = segment(p(1.0, -1.0, 5.0), p(1.0, 1.0, 5.0));
    let e = PairEquations::Crossing {
        view: Vec3::new(0.0, 0.0, 3.0),
    };
    let r = zeros(&a, ext(0.0, 1.0), &b, ext(0.0, 1.0), e);
    pairs_are(&a, &b, &r, &[[(1.0, 0.0), (1.0, 0.0)]]);
}

#[test]
fn a_circle_crosses_a_line_twice_in_view() {
    // the unit circle 2 above, seen along z over the line y = 1/2: x = ±√3/2
    let a = segment(p(-2.0, 0.5, 0.0), p(2.0, 0.5, 0.0));
    let b = circle_at(p(0.0, 0.0, 2.0), 1.0);
    let e = PairEquations::Crossing {
        view: Vec3::new(0.0, 0.0, 1.0),
    };
    let r = zeros(&a, ext(0.0, 1.0), &b, ext(0.0, TAU), e);
    let x = 0.75f64.sqrt();
    pairs_are(&a, &b, &r, &[[(x, 0.5), (x, 0.5)], [(-x, 0.5), (-x, 0.5)]]);
}

#[test]
fn segments_overlapping_in_view_are_a_stretch() {
    // the x axis from 0 to 2 and, 3 above, from 1 to 3: they overlap from x = 1 to 2
    let a = segment(p(0.0, 0.0, 0.0), p(2.0, 0.0, 0.0));
    let b = segment(p(1.0, 0.0, 3.0), p(3.0, 0.0, 3.0));
    let e = PairEquations::Crossing {
        view: Vec3::new(0.0, 0.0, 1.0),
    };
    let r = zeros(&a, ext(0.0, 1.0), &b, ext(0.0, 1.0), e);
    assert_eq!(r.len(), 1, "{r:?}");
    let z = r[0];
    let end = z.to.unwrap();
    assert!(
        (z.at[0] - 0.5).abs() < 1e-6 && z.at[1].abs() < 1e-6,
        "{z:?}"
    );
    assert!(
        (end[0] - 1.0).abs() < 1e-6 && (end[1] - 0.5).abs() < 1e-6,
        "{z:?}"
    );
}

#[test]
fn segments_seen_from_an_eye_meet_on_one_ray() {
    // from the origin, (x, 1/2, 1) and (1, y, 2) are on one ray where x = 1/2 and y = 1
    let a = segment(p(-1.0, 0.5, 1.0), p(1.0, 0.5, 1.0));
    let b = segment(p(1.0, -2.0, 2.0), p(1.0, 2.0, 2.0));
    let e = PairEquations::Sighted {
        eye: p(0.0, 0.0, 0.0),
        normal: Vec3::new(0.0, 0.0, 1.0),
    };
    let r = zeros(&a, ext(0.0, 1.0), &b, ext(0.0, 1.0), e);
    assert_eq!(r.len(), 1, "{r:?}");
    assert!(r[0].proved, "{r:?}");
    assert!(
        (r[0].at[0] - 0.75).abs() < 1e-9 && (r[0].at[1] - 0.75).abs() < 1e-9,
        "{r:?}"
    );
}

#[test]
fn segments_turned_together_about_an_axis() {
    // about the z axis, the x axis from 1 to 3 sweeps radii 1 to 3 at height 0; the
    // segment over (0, 2) from z = −1 to 1 is at radius 2: they meet at (2, 0, 0) and (0, 2, 0)
    let a = segment(p(1.0, 0.0, 0.0), p(3.0, 0.0, 0.0));
    let b = segment(p(0.0, 2.0, -1.0), p(0.0, 2.0, 1.0));
    let e = PairEquations::Turned {
        point: p(0.0, 0.0, 4.0),
        axis: Vec3::new(0.0, 0.0, -2.0),
    };
    let r = zeros(&a, ext(0.0, 1.0), &b, ext(0.0, 1.0), e);
    pairs_are(&a, &b, &r, &[[(2.0, 0.0), (0.0, 2.0)]]);
}

#[test]
fn points_whose_rays_part_parallel_to_the_picture_do_not_meet() {
    // seen from the origin onto a plane square to z, the segment at x = 1 on the plane
    // z = 0 lies on the plane through the eye parallel to the picture, as does the other
    // segment's point (0, 2, 0): every pair of them solves the equations, and their rays
    // part, so they meet only at infinity
    let a = segment(p(1.0, -1.0, 0.0), p(1.0, 1.0, 0.0));
    let b = segment(p(0.0, 2.0, -1.0), p(0.0, 2.0, 1.0));
    let e = PairEquations::Sighted {
        eye: p(0.0, 0.0, 0.0),
        normal: Vec3::new(0.0, 0.0, 1.0),
    };
    let r = zeros(&a, ext(0.0, 1.0), &b, ext(0.0, 1.0), e);
    assert!(r.is_empty(), "{r:?}");
}

#[test]
fn rays_that_may_meet_parallel_to_the_picture_are_refused_by_name() {
    // as above, but the other segment's point (2, 0, 0) is on the ray through (1, 0, 0):
    // the line of answers holds a pair whose rays agree, at infinity in the picture
    let a = segment(p(1.0, -1.0, 0.0), p(1.0, 1.0, 0.0));
    let b = segment(p(2.0, 0.0, -1.0), p(2.0, 0.0, 1.0));
    let e = PairEquations::Sighted {
        eye: p(0.0, 0.0, 0.0),
        normal: Vec3::new(0.0, 0.0, 1.0),
    };
    let r = a.pair_zeros(
        ext(0.0, 1.0),
        &b,
        ext(0.0, 1.0),
        e,
        1e-9,
        &mut Budget::new(1 << 20),
        &Stop::new(),
    );
    assert_eq!(r, Err(PropertyError::Horizon));
}
