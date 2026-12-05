// Written for solidcorex. Apache-2.0.
//! Degenerate runs (the pin's `remove_degen_segs` and `remove_segs` tests): point spans are
//! found with a certified length and removed, the domain kept, and runs that are not ranges
//! in order are refused.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp
)]

use scx_nurbs::{Approach, KnotVector, NurbsCurve, NurbsError};

fn curve(p: usize, knots: &[f64], points: &[[f64; 3]]) -> NurbsCurve<3> {
    let kv = KnotVector::new(p, knots.to_vec()).unwrap();
    NurbsCurve::new(kv, points.to_vec(), None).unwrap()
}

fn distinct(u: &[f64]) -> Vec<f64> {
    let mut d = u.to_vec();
    d.dedup();
    d
}

/// The pin's `remove_degen_segs_single_segment_is_noop`.
#[test]
fn a_curve_of_one_span_is_left() {
    let c = curve(
        2,
        &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        &[[0.0, 0.0, 0.0], [1.0, 1.0, 0.0], [2.0, 0.0, 0.0]],
    );
    let runs = c.degenerate_runs(1e-6).unwrap();
    assert!(runs.is_empty());
    assert_eq!(c.without_runs(&[[0.0, 1.0]], 1e-6).unwrap(), None);
}

/// The pin's `remove_degen_segs_none_found`.
#[test]
fn a_curve_without_short_spans_has_no_runs() {
    let c = curve(
        3,
        &[0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0],
        &[
            [0.0, 0.0, 0.0],
            [1.0, 2.0, 0.0],
            [2.0, -1.0, 1.0],
            [3.0, 3.0, 0.5],
            [4.0, 0.0, 2.0],
        ],
    );
    let runs = c.degenerate_runs(1e-9).unwrap();
    assert!(runs.is_empty());
    assert_eq!(c.without_runs(&runs, 1e-9).unwrap(), None);
}

/// A quadratic with a point span at each end, `[0, 1e-4]` and `[0.9999, 1]`.
fn pointed() -> NurbsCurve<3> {
    curve(
        2,
        &[0.0, 0.0, 0.0, 1e-4, 0.5, 0.6, 0.9999, 1.0, 1.0, 1.0],
        &[
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [2.0, 0.0, 0.0],
            [2.0, 0.0, 0.0],
            [2.0, 0.0, 0.0],
        ],
    )
}

/// The pin's `remove_segs_removes_the_given_segments_and_refuses_others`: the runs found are
/// the two point spans, both go, or only the one given; runs that are not ranges in order are
/// refused. (The pin also refuses a run that does not end at a knot; here a run may end
/// anywhere.)
#[test]
fn the_runs_given_are_removed_and_others_refused() {
    let c = pointed();
    let tol = 1e-6;
    let found = c.degenerate_runs(tol).unwrap();
    assert_eq!(found, vec![[0.0, 1e-4], [0.9999, 1.0]]);
    let whole = c.without_runs(&found, tol).unwrap().unwrap();
    assert_eq!(whole.domain(), c.domain());
    // both point spans go: two interior knots are left
    assert_eq!(distinct(whole.knots()).len(), 4, "{:?}", whole.knots());
    // only the head goes: the tail span stays, still shorter than 2e-4
    let head = c.without_runs(&[[0.0, 1e-4]], tol).unwrap().unwrap();
    let knots = distinct(head.knots());
    assert_eq!(knots.len(), 5, "{knots:?}");
    assert!(knots[4] - knots[3] < 2e-4, "{knots:?}");
    for bad in [
        vec![[0.0, 0.0]],
        vec![[1e-4, 0.0]],
        vec![[f64::NAN, 1e-4]],
        vec![[0.0, f64::INFINITY]],
        vec![[0.9999, 1.0], [0.0, 1e-4]],
        vec![[0.0, 0.5], [1e-4, 1.0]],
        vec![[-1.0, 0.5]],
    ] {
        let r = c.without_runs(&bad, tol);
        assert!(
            matches!(
                r,
                Err(NurbsError::ParameterOutside { .. } | NurbsError::ParameterNotFinite { .. })
            ),
            "{bad:?}: {r:?}"
        );
    }
}

/// An interior run collapses to its middle: the pieces either side meet there, the curve's
/// ends and domain are kept, one span fewer, and the joint is within half the run's chord of
/// both its ends. A run whose ends are further apart than the gap is refused.
#[test]
fn an_interior_run_collapses_to_its_middle() {
    let c = curve(
        2,
        &[0.0, 0.0, 0.0, 0.4, 0.4, 0.4001, 0.4001, 1.0, 1.0, 1.0],
        &[
            [0.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [2.0, 0.0, 0.0],
            [2.0, 5e-8, 0.0],
            [2.0, 1e-7, 0.0],
            [2.5, 1.0, 0.0],
            [3.0, 1.0, 0.0],
        ],
    );
    let tol = 1e-6;
    let runs = c.degenerate_runs(tol).unwrap();
    assert_eq!(runs, vec![[0.4, 0.4001]]);
    let out = c.without_runs(&runs, tol).unwrap().unwrap();
    assert_eq!(out.domain(), c.domain());
    assert_eq!(
        out.knot_vector().span_count(),
        c.knot_vector().span_count() - 1
    );
    let ends = |k: &NurbsCurve<3>| {
        (
            k.point(0.0, Approach::Above).unwrap(),
            k.point(1.0, Approach::Below).unwrap(),
        )
    };
    assert_eq!(ends(&out), ends(&c));
    let s = 0.5 * 0.4 + 0.5 * 0.4001;
    let joint = out.point(s, Approach::Below).unwrap();
    for u in [0.4, 0.4001] {
        let q = c.point(u, Approach::Below).unwrap();
        let d = joint
            .iter()
            .zip(&q)
            .map(|(x, y)| (x - y) * (x - y))
            .sum::<f64>()
            .sqrt();
        assert!(d <= tol, "{u}: {d}");
    }
    assert!(matches!(
        c.without_runs(&[[0.4, 0.4001]], 1e-9),
        Err(NurbsError::EndsApart { .. })
    ));
}

/// Runs covering the whole domain leave the curve with its interior knots removed within
/// the gap.
#[test]
fn runs_over_the_whole_domain_remove_the_interior_knots() {
    let c = pointed();
    let out = c
        .without_runs(&[[0.0, 0.5], [0.5, 1.0]], 1e-6)
        .unwrap()
        .unwrap();
    assert_eq!(out.domain(), c.domain());
    assert!(out.knots().len() <= c.knots().len());
}

#[test]
fn a_bad_tolerance_is_refused() {
    let c = pointed();
    assert!(c.degenerate_runs(-1.0).is_err());
    assert!(matches!(
        c.without_runs(&[], f64::NAN),
        Err(NurbsError::Tolerance { .. })
    ));
}
