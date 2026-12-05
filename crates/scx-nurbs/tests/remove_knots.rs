// Written for solidcorex. Apache-2.0.
//! Removing every removable knot of a curve within a tolerance, with derivatives kept at the
//! ends ([`NurbsCurve::remove_knots`]; the pin's `crv_tool::p2::Curve::remove_knots` and
//! `crv_adv::p2::Curve::remove_knots_deriv_constraints`). The pin's own tests are ported
//! (`remove_knots_undoes_refinement`, `remove_knots_keeps_needed_knot`,
//! `remove_knots_deriv_constraints_keeps_ends`) with its goldens (`the_pins_goldens`, knots
//! compared); the rest check the certificate against sampled distances and the kept ends bit
//! for bit.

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

use scx_nurbs::{Approach, KnotVector, NurbsCurve, NurbsError};

fn kv(p: usize, k: &[f64]) -> KnotVector {
    KnotVector::new(p, k.to_vec()).unwrap()
}

/// The pin's `crv_tool::p2` test cubic.
fn cubic() -> NurbsCurve<3> {
    NurbsCurve::new(
        kv(3, &[0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0]),
        vec![
            [0.0, 0.0, 0.0],
            [1.0, 2.0, 0.0],
            [2.0, -1.0, 1.0],
            [3.0, 3.0, 0.5],
            [4.0, 0.0, 2.0],
        ],
        None,
    )
    .unwrap()
}

/// The pin's `crv_adv::p2` test cubic.
fn adv_cubic() -> NurbsCurve<3> {
    NurbsCurve::new(
        kv(3, &[0.0, 0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0, 1.0]),
        vec![
            [0.0, 0.0, 0.0],
            [1.0, 2.0, 0.0],
            [3.0, 2.0, 1.0],
            [4.0, 0.0, 1.0],
            [6.0, -1.0, 0.0],
        ],
        None,
    )
    .unwrap()
}

fn refined<const D: usize>(c: &NurbsCurve<D>, knots: &[f64]) -> NurbsCurve<D> {
    knots
        .iter()
        .fold(c.clone(), |c, &u| c.insert_knot(u, 1).unwrap())
}

fn dist<const D: usize>(a: [f64; D], b: [f64; D]) -> f64 {
    a.iter()
        .zip(b)
        .map(|(x, y)| (x - y) * (x - y))
        .sum::<f64>()
        .sqrt()
}

/// The largest distance between the curves at `n + 1` even parameters of `a`'s domain.
fn sampled<const D: usize>(a: &NurbsCurve<D>, b: &NurbsCurve<D>, n: usize) -> f64 {
    let d = a.domain();
    (0..=n)
        .map(|i| d.min() + d.length() * i as f64 / n as f64)
        .map(|t| {
            dist(
                a.point(t, Approach::Above).unwrap(),
                b.point(t, Approach::Above).unwrap(),
            )
        })
        .fold(0.0, f64::max)
}

fn close<const D: usize>(a: &NurbsCurve<D>, b: &NurbsCurve<D>, eps: f64) -> bool {
    a.knots().len() == b.knots().len()
        && a.points().len() == b.points().len()
        && a.knots()
            .iter()
            .zip(b.knots())
            .all(|(x, y)| (x - y).abs() <= eps)
        && a.points()
            .iter()
            .zip(b.points())
            .all(|(x, y)| dist(*x, *y) <= eps)
}

#[test]
fn remove_knots_undoes_refinement() {
    let c = cubic();
    let r = refined(&c, &[0.2, 0.3, 0.7]);
    let q = r.remove_knots(1e-9, [0, 0]).unwrap();
    assert_eq!(q.removed, 3);
    assert!(close(&q.curve, &c, 1e-9), "{:?}", q.curve);
    assert!(q.bound <= 1e-9);
}

#[test]
fn remove_knots_keeps_needed_knot() {
    let c = cubic();
    let q = c.remove_knots(1e-12, [0, 0]).unwrap();
    assert_eq!(q.curve, c);
    assert_eq!((q.removed, q.bound), (0, 0.0));
    // Any tolerance past the move removes the one interior knot: a single Bezier piece.
    let q = c.remove_knots(1e6, [0, 0]).unwrap();
    assert_eq!(q.curve.points().len(), 4);
    assert!(q.bound <= 1e6);
}

#[test]
fn remove_knots_deriv_constraints_keeps_ends() {
    let c = refined(&adv_cubic(), &[0.2, 0.7]);
    let free = c.remove_knots(1e-9, [0, 0]).unwrap();
    assert!(free.curve.points().len() < c.points().len());
    let both = c.remove_knots(1e-9, [3, 3]).unwrap();
    assert!(both.curve.points().len() >= free.curve.points().len());
}

/// The kept ends: the first `der + 1` points and the first `p + der + 1` knots (and the same
/// at the end) are those of the curve, bit for bit, so its derivatives of order `1..=der` at
/// the ends are; a free end of the same curve loses them.
#[test]
fn kept_derivatives_keep_the_end_points_and_knots() {
    let c = refined(&cubic(), &[0.1, 0.2, 0.3, 0.7, 0.8, 0.9]);
    let p = 3;
    for der in 1..=3 {
        for kept in [[der, 0], [0, der], [der, der]] {
            let q = c.remove_knots(1e3, kept).unwrap().curve;
            let (cp, qp) = (c.points(), q.points());
            let (ck, qk) = (c.knots(), q.knots());
            if kept[0] > 0 {
                assert_eq!(cp[..=der], qp[..=der], "{kept:?}");
                assert_eq!(ck[..=p + der], qk[..=p + der], "{kept:?}");
            }
            if kept[1] > 0 {
                assert_eq!(
                    cp[cp.len() - der - 1..],
                    qp[qp.len() - der - 1..],
                    "{kept:?}"
                );
                assert_eq!(
                    ck[ck.len() - p - der - 1..],
                    qk[qk.len() - p - der - 1..],
                    "{kept:?}"
                );
            }
            assert!(q.points().len() < c.points().len(), "{kept:?}");
        }
    }
    // With both ends free everything goes, down to one Bezier piece.
    let q = c.remove_knots(1e3, [0, 0]).unwrap();
    assert_eq!((q.curve.points().len(), q.removed), (4, 7));
}

/// The reported bound is never below the sampled distance from the curve, and stays within
/// the tolerance; a larger tolerance removes at least as much here.
#[test]
fn the_bound_covers_the_move_and_stays_within_the_tolerance() {
    let c = NurbsCurve::new(
        kv(
            3,
            &[
                0.0, 0.0, 0.0, 0.0, 0.15, 0.3, 0.45, 0.5, 0.62, 0.8, 1.0, 1.0, 1.0, 1.0,
            ],
        ),
        vec![
            [0.0, 0.0],
            [0.5, 1.2],
            [1.1, 1.5],
            [1.9, 1.0],
            [2.4, 0.2],
            [3.0, -0.4],
            [3.7, 0.1],
            [4.2, 0.9],
            [5.0, 1.0],
            [5.6, 0.4],
        ],
        None,
    )
    .unwrap();
    let mut last = 0;
    for tol in [1e-6, 1e-3, 1e-2, 5e-2, 0.2, 1.0] {
        let q = c.remove_knots(tol, [0, 0]).unwrap();
        assert!(q.bound <= tol, "{tol}: {}", q.bound);
        assert!(sampled(&c, &q.curve, 2000) <= q.bound, "{tol}");
        assert_eq!(q.curve.points().len() + q.removed, c.points().len());
        assert!(q.removed >= last, "{tol}");
        last = q.removed;
    }
    assert!(last > 0);
}

/// A rational curve is removed on its homogeneous points: a quarter circle refined comes back.
#[test]
fn a_rational_curve_comes_back() {
    let h = std::f64::consts::FRAC_1_SQRT_2;
    let c = NurbsCurve::new(
        kv(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
        vec![[1.0, 0.0], [1.0, 1.0], [0.0, 1.0]],
        Some(vec![1.0, h, 1.0]),
    )
    .unwrap();
    let r = refined(&c, &[0.25, 0.5, 0.6]);
    let q = r.remove_knots(1e-9, [0, 0]).unwrap();
    assert_eq!(q.removed, 3);
    assert!(close(&q.curve, &c, 1e-9), "{:?}", q.curve);
    assert!(sampled(&c, &q.curve, 500) <= q.bound.max(1e-15));
}

/// A double knot is removed copy by copy, a corner stays.
#[test]
fn copies_go_one_at_a_time_and_a_corner_stays() {
    let c = cubic();
    let q = c
        .insert_knot(0.3, 2)
        .unwrap()
        .remove_knots(1e-9, [0, 0])
        .unwrap();
    assert_eq!(q.removed, 2);
    assert!(close(&q.curve, &c, 1e-9));
    // A polyline corner (degree 1) is not removable within a small tolerance.
    let l = NurbsCurve::new(
        kv(1, &[0.0, 0.0, 0.5, 1.0, 1.0]),
        vec![[0.0, 0.0], [1.0, 1.0], [2.0, 0.0]],
        None,
    )
    .unwrap();
    let q = l.remove_knots(0.1, [0, 0]).unwrap();
    assert_eq!((q.removed, q.curve.clone()), (0, l.clone()));
    // The corner moves by its height, 1 at the knot: a tolerance past that removes it.
    let q = l.remove_knots(1.01, [0, 0]).unwrap();
    assert_eq!(q.removed, 1);
    assert!(q.bound >= 1.0);
}

#[test]
fn bad_tolerances_are_refused() {
    let c = cubic();
    for tol in [-1.0, f64::NAN, f64::INFINITY] {
        assert!(matches!(
            c.remove_knots(tol, [0, 0]),
            Err(NurbsError::Tolerance { .. })
        ));
    }
}

struct Case {
    name: String,
    curve: NurbsCurve<3>,
    tol: f64,
    kept: [usize; 2],
    knots: Vec<f64>,
}

fn floats(s: &str, sep: char) -> Vec<f64> {
    s.split(sep).map(|x| x.parse().unwrap()).collect()
}

fn cases() -> Vec<Case> {
    include_str!("data/crv_remove_knots.txt")
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| {
            let f: Vec<&str> = l.split('|').collect();
            let p: usize = f[1].parse().unwrap();
            let kv = kv(p, &floats(f[2], ' '));
            let pts: Vec<Vec<f64>> = f[3].split(';').map(|q| floats(q, ',')).collect();
            let xyz: Vec<[f64; 3]> = pts.iter().map(|q| [q[0], q[1], q[2]]).collect();
            let curve = if pts[0].len() == 4 {
                let w = pts.iter().map(|q| q[3]).collect();
                NurbsCurve::from_homogeneous(kv, xyz, w).unwrap()
            } else {
                NurbsCurve::new(kv, xyz, None).unwrap()
            };
            Case {
                name: f[0].to_string(),
                curve,
                tol: f[4].parse().unwrap(),
                kept: [f[5].parse().unwrap(), f[6].parse().unwrap()],
                knots: floats(f[7], ' '),
            }
        })
        .collect()
}

/// The pin's goldens (106 cases of its `nlib.crv_adv_p2` `remove_knots_deriv`, the inline
/// curves of its edge cases): every case succeeds here as there, within the tolerance, and
/// leaves the knots the pin left. The pin's control points are recorded only as block sums
/// that its polynomial weight marker overflows, so the points are checked by the bound.
#[test]
fn the_pins_goldens() {
    let cases = cases();
    assert_eq!(cases.len(), 106);
    for c in &cases {
        let q = c.curve.remove_knots(c.tol, c.kept).unwrap();
        assert!(q.bound <= c.tol, "{}", c.name);
        assert_eq!(q.curve.knots(), &c.knots[..], "{}", c.name);
        assert_eq!(
            q.curve.points().len() + q.removed,
            c.curve.points().len(),
            "{}",
            c.name
        );
    }
}
