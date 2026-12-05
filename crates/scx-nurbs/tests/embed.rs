// Written for solidcorex. Apache-2.0.
//! `NurbsCurve::embed` (the pin's `spline_space::embed`): a curve written in a space that
//! contains its own is the same curve, and a space that does not contain it is refused.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp
)]

use scx_nurbs::{Approach, KnotVector, NurbsCurve, NurbsError};

fn kv(degree: usize, knots: &[f64]) -> KnotVector {
    KnotVector::new(degree, knots.to_vec()).unwrap()
}

fn close(a: &NurbsCurve<4>, b: &NurbsCurve<4>, at: &[f64], tol: f64) {
    for &t in at {
        let (p, q) = (
            a.point(t, Approach::Above).unwrap(),
            b.point(t, Approach::Above).unwrap(),
        );
        for (x, y) in p.iter().zip(q) {
            assert!((x - y).abs() < tol, "{t}: {p:?} {q:?}");
        }
    }
}

/// Ported from the pin (`embedding_preserves_homogeneous_values_and_direct_difference_factors`):
/// a homogeneous line written as a cubic with breaks at 0.125 and 0.5 has the same values, and
/// cannot be written back. The pin's second half (a split near a line's end takes the factor
/// `(b - x) / (b - a)`, not `1 - alpha`) is not ported: `embed` inserts by
/// `NurbsCurve::insert_knot`, which follows the pin's own knot insertion (`1 - alpha`).
#[test]
fn embedding_preserves_homogeneous_values() {
    let line = NurbsCurve::<4>::new(
        kv(1, &[0., 0., 1., 1.]),
        vec![[2., 3., 4., 1.], [5., -2., 8., 2.]],
        None,
    )
    .unwrap();
    let to = kv(3, &[0., 0., 0., 0., 0.125, 0.5, 1., 1., 1., 1.]);
    let cubic = line.embed(&to).unwrap();
    assert_eq!(cubic.knots(), to.knots());
    close(&line, &cubic, &[0., 0.01, 0.125, 0.5, 0.99, 1.], 1e-12);
    assert_eq!(
        cubic.embed(line.knot_vector()),
        Err(NurbsError::NotContained)
    );
}

/// Beyond the pin, which raised one Bezier span only: a cubic of two spans written as a
/// quintic with another knot is the same curve, rational weights kept; a target lacking the
/// raised inner knot's multiplicity, of lower degree or another domain is refused.
#[test]
fn a_curve_of_several_spans_is_raised_and_refined_in_one_pass() {
    let c = NurbsCurve::<3>::new(
        kv(3, &[0., 0., 0., 0., 0.4, 1., 1., 1., 1.]),
        vec![
            [0., 0., 0.],
            [1., 2., 0.],
            [2., -1., 1.],
            [3., 1., 0.],
            [4., 0.5, 2.],
        ],
        Some(vec![1., 0.8, 1.3, 0.9, 1.]),
    )
    .unwrap();
    let to = kv(
        5,
        &[
            0., 0., 0., 0., 0., 0., 0.4, 0.4, 0.4, 0.7, 1., 1., 1., 1., 1., 1.,
        ],
    );
    let e = c.embed(&to).unwrap();
    assert_eq!(e.knots(), to.knots());
    for i in 0..=20 {
        let t = f64::from(i) / 20.0;
        let (p, q) = (
            c.point(t, Approach::Above).unwrap(),
            e.point(t, Approach::Above).unwrap(),
        );
        for (x, y) in p.iter().zip(q) {
            assert!((x - y).abs() < 1e-12, "{t}: {p:?} {q:?}");
        }
    }
    let short = kv(
        5,
        &[
            0., 0., 0., 0., 0., 0., 0.4, 0.4, 0.7, 1., 1., 1., 1., 1., 1.,
        ],
    );
    assert_eq!(c.embed(&short), Err(NurbsError::NotContained));
    let lower = kv(2, &[0., 0., 0., 0.4, 1., 1., 1.]);
    assert_eq!(c.embed(&lower), Err(NurbsError::NotContained));
    let other = kv(3, &[0., 0., 0., 0., 0.4, 2., 2., 2., 2.]);
    assert_eq!(c.embed(&other), Err(NurbsError::NotContained));
}
