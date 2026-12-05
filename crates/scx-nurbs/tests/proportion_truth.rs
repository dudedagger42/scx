// Written for solidcorex. Apache-2.0.
//! A curve lengthened keeping its proportions, and certified arc length enclosures (research
//! 88 PT45), against closed forms: the lengths of segments, polylines and circular arcs.
//! None is read from the pin.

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

use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2};

use scx_nurbs::proportion::{ACCEPT_TOL, CurveEnd, ProportionError};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};

fn curve(degree: usize, knots: &[f64], pts: &[[f64; 3]], w: Option<&[f64]>) -> NurbsCurve<3> {
    NurbsCurve::new(
        KnotVector::new(degree, knots.to_vec()).unwrap(),
        pts.to_vec(),
        w.map(<[f64]>::to_vec),
    )
    .unwrap()
}

fn length(c: &NurbsCurve<3>, width: f64) -> (f64, f64) {
    let b = c.length_bracket(c.domain(), width).unwrap();
    assert!(b.short.is_none(), "{b:?}");
    (b.lower, b.upper)
}

/// A polyline's length is its legs' sum; the enclosure holds it, within the width asked.
#[test]
fn a_polyline_length_is_enclosed() {
    let c = curve(
        1,
        &[0.0, 0.0, 1.0, 2.0, 2.0],
        &[[0.0, 0.0, 0.0], [3.0, 0.0, 0.0], [3.0, 4.0, 0.0]],
        None,
    );
    let (lo, hi) = length(&c, 1e-9);
    assert!(lo <= 7.0 && 7.0 <= hi && hi - lo <= 1e-9, "{lo} {hi}");
}

/// The rational quarter circle of radius 2: length `pi`, also when split by a knot. A rational
/// piece's bounds close as the square of its width (chord and polygon), so the width asked
/// stays above where the piece caps stop.
#[test]
fn a_quarter_circle_length_is_enclosed() {
    let w = FRAC_1_SQRT_2;
    let q = curve(
        2,
        &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        &[[2.0, 0.0, 0.0], [2.0, 2.0, 0.0], [0.0, 2.0, 0.0]],
        Some(&[1.0, w, 1.0]),
    );
    let (lo, hi) = length(&q, 1e-7);
    let truth = 2.0 * FRAC_PI_2;
    assert!(lo <= truth && truth <= hi && hi - lo <= 1e-7, "{lo} {hi}");
    let (a, b) = q.split(0.3).unwrap();
    let joined = q.insert_knot(0.3, 2).unwrap();
    let (lo, hi) = length(&joined, 1e-7);
    assert!(lo <= truth && truth <= hi, "{lo} {hi}");
    let (la, ha) = length(&a, 1e-7);
    let (lb, hb) = length(&b, 1e-7);
    assert!(la + lb <= truth + 1e-12 && truth <= ha + hb + 1e-12);
}

/// A cubic whose control points are evenly spaced on a segment: the segment's length.
#[test]
fn a_straight_cubic_length_is_enclosed() {
    let c = curve(
        3,
        &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        &[
            [0.0, 0.0, 0.0],
            [1.0, 2.0, 2.0],
            [2.0, 4.0, 4.0],
            [3.0, 6.0, 6.0],
        ],
        None,
    );
    let (lo, hi) = length(&c, 1e-10);
    assert!(lo <= 9.0 && 9.0 <= hi && hi - lo <= 1e-10, "{lo} {hi}");
}

/// A segment lengthened at its end by `dist` keeps its start, and its end moves `dist` on.
#[test]
fn a_segment_grows_along_itself() {
    let c = curve(
        1,
        &[0.0, 0.0, 1.0, 1.0],
        &[[1.0, 1.0, 1.0], [1.0, 4.0, 5.0]],
        None,
    );
    let (e, achieved) = c.extend_keeping_proportion(2.5, CurveEnd::End).unwrap();
    assert!((achieved - 7.5).abs() <= 7.5 * 1e-12 + ACCEPT_TOL * 2.5);
    let p = e.points();
    assert_eq!(p[0], [1.0, 1.0, 1.0]);
    let end = [1.0, 4.0 + 1.5, 5.0 + 2.0];
    for (x, y) in p[1].iter().zip(end) {
        assert!((x - y).abs() <= 1e-6, "{:?}", p[1]);
    }
    // at the start: the end stays and the start moves back
    let (s, _) = c.extend_keeping_proportion(2.5, CurveEnd::Start).unwrap();
    assert_eq!(s.points()[1], [1.0, 4.0, 5.0]);
    let start = [1.0, 1.0 - 1.5, 1.0 - 2.0];
    for (x, y) in s.points()[0].iter().zip(start) {
        assert!((x - y).abs() <= 1e-6, "{:?}", s.points()[0]);
    }
    let (lo, hi) = length(&s, 1e-9);
    assert!(lo <= 7.5 + 2.5 * ACCEPT_TOL && hi >= 7.5 - 2.5 * ACCEPT_TOL);
}

/// A quarter circle grown by `dist`: its length grows by `dist` within the margin, its start
/// stays, and it keeps its knots and weights. The margin is `ACCEPT_TOL dist`, and the
/// enclosures are taken to a quarter of it.
#[test]
fn a_quarter_circle_grows_by_the_distance() {
    let w = FRAC_1_SQRT_2;
    let q = curve(
        2,
        &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        &[[1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]],
        Some(&[1.0, w, 1.0]),
    );
    let dist = 6.0;
    let (e, achieved) = q.extend_keeping_proportion(dist, CurveEnd::End).unwrap();
    assert_eq!(e.knots(), q.knots());
    assert_eq!(e.weights(), q.weights());
    assert_eq!(e.points()[0], [1.0, 0.0, 0.0]);
    let truth = FRAC_PI_2 + dist;
    let (lo, hi) = length(&e, 0.25 * ACCEPT_TOL * dist);
    let margin = 1.35 * ACCEPT_TOL * dist;
    assert!(
        lo >= truth - margin && hi <= truth + margin,
        "{lo} {hi} {truth}"
    );
    assert!((achieved - truth).abs() <= margin);
    // the start is still the curve's start
    let p0 = e.point(0.0, Approach::Above).unwrap();
    assert_eq!(p0, [1.0, 0.0, 0.0]);
}

#[test]
fn refusals() {
    let c = curve(1, &[0.0, 0.0, 1.0, 1.0], &[[0.0; 3], [1.0, 0.0, 0.0]], None);
    for d in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert!(matches!(
            c.extend_keeping_proportion(d, CurveEnd::End),
            Err(ProportionError::Distance { .. })
        ));
    }
    let flat = curve(1, &[0.0, 0.0, 1.0, 1.0], &[[2.0; 3], [2.0; 3]], None);
    assert_eq!(
        flat.extend_keeping_proportion(1.0, CurveEnd::End)
            .unwrap_err(),
        ProportionError::NoLength
    );
    // an unclamped curve is bracketed as any other: its one span from the first point to the
    // second
    let open = curve(1, &[0.0, 1.0, 2.0, 3.0], &[[0.0; 3], [1.0, 0.0, 0.0]], None);
    let (lo, hi) = length(&open, 1e-9);
    assert!(lo <= 1.0 && 1.0 <= hi, "{lo} {hi}");
}
