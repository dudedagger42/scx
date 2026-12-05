// Written for solidcorex. Apache-2.0.
//! Degree reduction (the pin's `crv_tool::p2` reduction tests and `bezier::reduce_degree`):
//! an elevated curve comes back, a curve that is not one is refused within a small
//! tolerance, and every kept reduction is certified.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp
)]

use scx_nurbs::{Approach, KnotVector, NurbsCurve, NurbsError, bezier};

/// The pin's test cubic: one interior knot at 0.5.
fn cubic() -> NurbsCurve<3> {
    let kv = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0]).unwrap();
    NurbsCurve::new(
        kv,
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

fn close(a: &NurbsCurve<3>, b: &NurbsCurve<3>, eps: f64) -> bool {
    a.degree() == b.degree()
        && a.knots().len() == b.knots().len()
        && a.knots()
            .iter()
            .zip(b.knots())
            .all(|(x, y)| (x - y).abs() <= eps)
        && a.points().len() == b.points().len()
        && a.points()
            .iter()
            .zip(b.points())
            .all(|(x, y)| x.iter().zip(y).all(|(s, t)| (s - t).abs() <= eps))
}

/// The pin's `reduce_degree_once_of_elevated_curve`.
#[test]
fn an_elevated_curve_reduces_back() {
    let c = cubic();
    let e = c.elevate(1).unwrap();
    let red = e.reduce_degree_once(1e-9).unwrap().unwrap();
    assert_eq!(red.curve.degree(), 3);
    assert!(close(&red.curve, &c, 1e-9), "{:?}", red.curve);
    assert!(red.bound < 1e-9);
}

/// The pin's `reduce_degree_once_fails_beyond_tolerance`: a cubic that is not a quadratic,
/// and a line, which has no lower degree.
#[test]
fn a_reduction_past_the_tolerance_is_refused() {
    assert_eq!(cubic().reduce_degree_once(1e-12).unwrap(), None);
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let line = NurbsCurve::new(kv, vec![[0.0, 0.0, 0.0], [1.0, 1.0, 0.0]], None).unwrap();
    assert_eq!(line.reduce_degree_once(1.0).unwrap(), None);
    let red = line.reduce_degree(1.0).unwrap();
    assert_eq!((red.curve, red.bound), (line, 0.0));
}

/// The pin's `reduce_degree_repeats`.
#[test]
fn reduction_repeats_down_to_the_curve_it_came_from() {
    let c = cubic();
    let e = c.elevate(2).unwrap();
    let red = e.reduce_degree(1e-9).unwrap();
    assert_eq!(red.curve.degree(), 3);
    assert!(close(&red.curve, &c, 1e-8));
    let same = c.reduce_degree(0.0).unwrap();
    assert_eq!((same.curve, same.bound), (c, 0.0));
}

/// Each kept reduction is within the tolerance at every parameter (certified), and keeps
/// the curve's smoothness: a knot of multiplicity `m` has `m - 1` copies after it, and a
/// simple knot goes.
#[test]
fn a_kept_reduction_is_within_the_tolerance_and_as_smooth() {
    let kv = KnotVector::new(
        3,
        vec![0.0, 0.0, 0.0, 0.0, 0.3, 0.6, 0.6, 1.0, 1.0, 1.0, 1.0],
    )
    .unwrap();
    let c = NurbsCurve::new(
        kv,
        vec![
            [0.0, 0.0, 0.0],
            [1.0, 0.3, 0.0],
            [2.0, 0.5, 0.1],
            [3.0, 0.6, 0.0],
            [4.0, 0.5, 0.2],
            [5.0, 0.2, 0.1],
            [6.0, 0.0, 0.0],
        ],
        None,
    )
    .unwrap();
    let tol = 1.0;
    let red = c.reduce_degree_once(tol).unwrap().unwrap();
    assert_eq!(red.curve.degree(), 2);
    assert_eq!(
        red.curve.knots(),
        &[0.0, 0.0, 0.0, 0.6, 1.0, 1.0, 1.0],
        "the simple knot 0.3 goes, 0.6 keeps one copy"
    );
    assert!(red.bound <= tol);
    for i in 0..=200 {
        let u = f64::from(i) / 200.0;
        let a = c.point(u, Approach::Below).unwrap();
        let b = red.curve.point(u, Approach::Below).unwrap();
        let d = a
            .iter()
            .zip(&b)
            .map(|(s, t)| (s - t) * (s - t))
            .sum::<f64>()
            .sqrt();
        assert!(d <= red.bound, "{u}: {d} > {}", red.bound);
    }
    // Within a tenth of the bound, it is refused.
    assert_eq!(c.reduce_degree_once(red.bound / 10.0).unwrap(), None);
}

/// A rational curve is reduced on its homogeneous points: a rational quadratic arc raised
/// to degree 4 comes back to the arc.
#[test]
fn a_rational_curve_reduces_on_its_homogeneous_points() {
    let h = std::f64::consts::FRAC_1_SQRT_2;
    let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let arc = NurbsCurve::new(
        kv,
        vec![[1.0, 0.0], [1.0, 1.0], [0.0, 1.0]],
        Some(vec![1.0, h, 1.0]),
    )
    .unwrap();
    let e = arc.elevate(2).unwrap();
    let red = e.reduce_degree(1e-9).unwrap();
    assert_eq!(red.curve.degree(), 2);
    let w = red.curve.weights().unwrap();
    for (a, b) in w.iter().zip([1.0, h, 1.0]) {
        assert!((a - b).abs() < 1e-12, "{w:?}");
    }
}

/// The pin's `bezier::reduce_degree` on its own: exact on an elevated Bezier, ends kept, odd
/// and even degrees; fewer than three points refused.
#[test]
fn a_bezier_piece_reduces_by_one_degree() {
    for pts in [
        vec![[0.0, 0.0], [1.0, 2.0], [3.0, -1.0]],
        vec![[0.0, 0.0], [1.0, 2.0], [3.0, -1.0], [4.0, 1.0]],
    ] {
        let up = bezier::elevate(&pts, 1).unwrap();
        let back = bezier::reduce(&up).unwrap();
        assert_eq!(back.len(), pts.len());
        assert_eq!(back[0], pts[0]);
        assert_eq!(back.last(), pts.last());
        for (a, b) in back.iter().zip(&pts) {
            assert!(
                (a[0] - b[0]).abs() < 1e-14 && (a[1] - b[1]).abs() < 1e-14,
                "{back:?}"
            );
        }
    }
    assert!(matches!(
        bezier::reduce(&[[0.0], [1.0]]),
        Err(NurbsError::PointCount {
            count: 2,
            expected: 3
        })
    ));
}

#[test]
fn bad_tolerances_and_unclamped_curves_are_refused() {
    let c = cubic();
    for t in [-1.0, f64::NAN, f64::INFINITY] {
        assert!(matches!(
            c.reduce_degree_once(t),
            Err(NurbsError::Tolerance { .. })
        ));
    }
    let kv = KnotVector::new(2, vec![0.0, 1.0, 2.0, 3.0, 4.0, 5.0]).unwrap();
    let u = NurbsCurve::new(kv, vec![[0.0], [1.0], [0.0]], None).unwrap();
    assert!(matches!(u.reduce_degree(1.0), Err(NurbsError::Unclamped)));
}

/// The pin's ops `degree_reduced` (`spline.rs`, test
/// `the_degree_of_an_elevated_parabola_reduces`): one degree off whatever it moves, which is
/// [`NurbsCurve::reduce_degree_once`] at `f64::MAX`. A degree-elevated parabola comes back
/// to the parabola, a line has no lower degree, and a cubic that is no quadratic still
/// gives one, with its bound.
#[test]
fn one_degree_off_whatever_it_moves() {
    let parabola = NurbsCurve::<3>::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[0.0, 0.0, 0.0], [1.0, 2.0, 0.0], [2.0, 0.0, 0.0]],
        None,
    )
    .unwrap();
    let elevated = NurbsCurve::<3>::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![
            [0.0, 0.0, 0.0],
            [2.0 / 3.0, 4.0 / 3.0, 0.0],
            [4.0 / 3.0, 4.0 / 3.0, 0.0],
            [2.0, 0.0, 0.0],
        ],
        None,
    )
    .unwrap();
    let back = elevated.reduce_degree_once(f64::MAX).unwrap().unwrap();
    assert_eq!(back.curve.degree(), 2);
    assert!(back.bound < 1e-9);
    assert!(close(&back.curve, &parabola, 1e-12), "{:?}", back.curve);

    let line = NurbsCurve::<3>::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        vec![[0.0, 0.0, 0.0], [1.0, 1.0, 0.0]],
        None,
    )
    .unwrap();
    assert!(line.reduce_degree_once(f64::MAX).unwrap().is_none());

    let moved = cubic().reduce_degree_once(f64::MAX).unwrap().unwrap();
    assert_eq!(moved.curve.degree(), 2);
    assert!(
        moved.bound > 1e-3 && moved.bound.is_finite(),
        "{}",
        moved.bound
    );
}
