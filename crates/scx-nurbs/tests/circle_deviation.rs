// Written for solidcorex. Apache-2.0.
//! The circle certificate (`scx_nurbs::circle_deviation`), ported from the pin's
//! `nurbs/circle_deviation.rs` tests. Truths are closed forms or dense samples.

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

use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI};

use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::Vec3;
use scx_nurbs::circle_deviation::{CircleDeviationError, R_MIN, RefCircle, hausdorff_about_circle};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};

fn ext(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).expect("a range")
}

/// The quarter circle of radius `r` about `(cx, cy, z)` from angle `a0` (a rational quadratic
/// Bezier, weights 1, √½, 1).
fn quarter(r: f64, cx: f64, cy: f64, z: f64, a0: f64) -> NurbsCurve<3> {
    let (s, c) = a0.sin_cos();
    let at = |x: f64, y: f64| [cx + r * (c * x - s * y), cy + r * (s * x + c * y), z];
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).expect("knots");
    NurbsCurve::new(
        knots,
        vec![at(1.0, 0.0), at(1.0, 1.0), at(0.0, 1.0)],
        Some(vec![1.0, FRAC_1_SQRT_2, 1.0]),
    )
    .expect("a quarter")
}

fn circle(r: f64, cx: f64, cy: f64, z: f64) -> RefCircle {
    RefCircle {
        center: Vec3::new(cx, cy, z),
        x_axis: Vec3::new(1.0, 0.0, 0.0),
        y_axis: Vec3::new(0.0, 1.0, 0.0),
        radius: r,
    }
}

/// A polynomial cubic through `n + 1` points of the quarter circle of radius `r` about the
/// origin, raised by `dz`: each span the Hermite cubic of its ends and tangents.
fn cubic_along(r: f64, n: u32, dz: f64) -> NurbsCurve<3> {
    let h = FRAC_PI_2 / f64::from(n);
    let k = 4.0 / 3.0 * (h / 4.0).tan();
    let mut pts = Vec::new();
    let mut knots = vec![0.0; 4];
    for i in 0..n {
        let (a, b) = (h * f64::from(i), h * f64::from(i + 1));
        let p = |t: f64| (r * t.cos(), r * t.sin());
        let d = |t: f64| (-r * t.sin(), r * t.cos());
        let (pa, pb, da, db) = (p(a), p(b), d(a), d(b));
        if i == 0 {
            pts.push([pa.0, pa.1, dz]);
        }
        pts.push([pa.0 + k * da.0, pa.1 + k * da.1, dz]);
        pts.push([pb.0 - k * db.0, pb.1 - k * db.1, dz]);
        pts.push([pb.0, pb.1, dz]);
        if i + 1 < n {
            knots.extend([b / h; 3]);
        }
    }
    knots.extend([f64::from(n); 4]);
    NurbsCurve::new(KnotVector::new(3, knots).expect("knots"), pts, None).expect("a cubic")
}

/// The rounding allowance of two quarters about `(4, 248, 7)` of radius 1.15, the pin's: per
/// curve `2 e (1 + P) / W̃` with `e = 2 gamma(12)` of the largest coordinate (below 250), `P`
/// below 250 and `W̃ = √½`; then 1% and 1e-11 for the few remaining steps.
fn allowance() -> f64 {
    let e = 2.0 * gamma(12) * 250.0;
    2.0 * (2.0 * e * 251.0 / FRAC_1_SQRT_2) * 1.01 + 1e-11
}

fn bound(a: &NurbsCurve<3>, ia: Extent1d, b: &NurbsCurve<3>, ib: Extent1d, c: &RefCircle) -> f64 {
    hausdorff_about_circle(a, ia, b, ib, c)
        .expect("no refusal")
        .expect("a bound")
}

#[test]
fn an_arc_is_no_distance_from_itself() {
    let a = quarter(1.15, 4.0, 248.0, 7.0, 0.5);
    let c = circle(1.15, 4.0, 248.0, 7.0);
    let d = bound(&a, ext(0.0, 1.0), &a, ext(0.0, 1.0), &c);
    assert!(d <= allowance(), "{d} vs {}", allowance());
}

/// Two quarter arcs of radii `r` and `r + δ` about one centre, the second also raised by `ε`:
/// every point of each is `√(δ² + ε²)` from the other, and the bound is no less and only
/// rounding more.
#[test]
fn concentric_arcs_are_bounded_by_their_closed_form_distance() {
    for (dr, dz) in [(1e-5, 0.0), (0.0, 1e-5), (3e-6, 4e-6), (1e-3, 0.0)] {
        let a = quarter(1.15, 4.0, 248.0, 7.0, 0.0);
        let b = quarter(1.15 + dr, 4.0, 248.0, 7.0 + dz, 0.0);
        let want = dr.hypot(dz);
        let c = circle(1.15, 4.0, 248.0, 7.0);
        for (x, y) in [(&a, &b), (&b, &a)] {
            let d = bound(x, ext(0.0, 1.0), y, ext(0.0, 1.0), &c);
            assert!(
                d >= want && d <= want * (1.0 + 1e-9) + allowance(),
                "{d} vs {want}"
            );
        }
    }
}

/// One arc and the same arc turned by `θ` about its centre: the Hausdorff distance is the
/// chord `2 r sin(θ / 2)` between their ends; either orientation.
#[test]
fn arcs_of_one_circle_differing_in_extent_are_bounded_by_their_end_chord() {
    let r = 1.15;
    let c = circle(r, 0.0, 0.0, 0.0);
    for theta in [1e-5, 1e-3, 0.1] {
        let a = quarter(r, 0.0, 0.0, 0.0, 0.0);
        let b = quarter(r, 0.0, 0.0, 0.0, theta);
        let want = 2.0 * r * (theta / 2.0).sin();
        for other in [b.clone(), b.reversed()] {
            let d = bound(&a, ext(0.0, 1.0), &other, other.domain(), &c);
            assert!(
                d >= want && d <= want * (1.0 + 1e-6) + 1e-11,
                "{d} vs {want}"
            );
        }
    }
}

/// An arc against a polynomial cubic along it, of another parameterisation: the bound holds
/// the cubic's sampled distance from the circle (a lower bound of the Hausdorff distance), and
/// is within twice it.
#[test]
fn an_arc_and_a_cubic_along_it_are_bounded() {
    let r = 1.15;
    let c = circle(r, 0.0, 0.0, 0.0);
    let a = quarter(r, 0.0, 0.0, 0.0, 0.0);
    for (n, dz) in [(1, 0.0), (4, 0.0), (8, 2e-6)] {
        let b = cubic_along(r, n, dz);
        let hi = f64::from(n);
        let mut sampled = 0.0_f64;
        for i in 0..=4000 {
            let p = b
                .point(hi * f64::from(i) / 4000.0, Approach::Below)
                .expect("a point");
            let rho = p[0].hypot(p[1]);
            sampled = sampled.max((rho - r).hypot(p[2]));
        }
        let d = bound(&a, ext(0.0, 1.0), &b, ext(0.0, hi), &c);
        assert!(d >= sampled, "{d} < {sampled}");
        assert!(d <= 2.0 * sampled + 1e-10, "{d} vs {sampled}");
    }
}

#[test]
fn a_half_turn_or_a_curve_off_the_circle_has_no_bound() {
    let c = circle(1.0, 0.0, 0.0, 0.0);
    let a = quarter(1.0, 0.0, 0.0, 0.0, 0.0);
    // the opposite quarter: its ends are not on the first's side
    let b = quarter(1.0, 0.0, 0.0, 0.0, PI);
    let got = hausdorff_about_circle(&a, ext(0.0, 1.0), &b, ext(0.0, 1.0), &c);
    assert_eq!(got, Ok(None));
    // a range of no length, and one outside the domain
    let none = Extent1d::new(0.5, 0.5).expect("a point range");
    assert!(matches!(
        hausdorff_about_circle(&a, none, &a, ext(0.0, 1.0), &c),
        Err(CircleDeviationError::Range { .. })
    ));
    assert!(matches!(
        hausdorff_about_circle(&a, ext(0.0, 1.5), &a, ext(0.0, 1.0), &c),
        Err(CircleDeviationError::Range { .. })
    ));
    // a circle of no radius
    let flat = circle(0.0, 0.0, 0.0, 0.0);
    assert_eq!(
        hausdorff_about_circle(&a, ext(0.0, 1.0), &a, ext(0.0, 1.0), &flat),
        Err(CircleDeviationError::Radius { radius: 0.0 })
    );
}

/// The pin refused a degree-1 curve whose interior knot is repeated past its degree (it breaks
/// there). Such a curve cannot be made here: `NurbsCurve::new` refuses it.
#[test]
fn an_interior_knot_past_the_degree_is_refused() {
    let knots = KnotVector::new(1, vec![0.0, 0.0, 0.5, 0.5, 1.0, 1.0]);
    let curve = knots.and_then(|k| {
        NurbsCurve::new(
            k,
            vec![
                [1.0, 0.0, 0.0],
                [0.9, 0.1, 0.0],
                [0.1, 0.9, 0.0],
                [0.0, 1.0, 0.0],
            ],
            None,
        )
    });
    assert!(curve.is_err(), "{curve:?}");
}

/// A circle of a radius below `R_MIN` has no bound (an answer, not a failure), even for an
/// arc against itself.
#[test]
fn a_radius_below_the_range_has_no_bound() {
    let r = R_MIN / 10.0;
    let c = circle(r, 0.0, 0.0, 0.0);
    let a = quarter(r, 0.0, 0.0, 0.0, 0.0);
    let got = hausdorff_about_circle(&a, ext(0.0, 1.0), &a, ext(0.0, 1.0), &c);
    assert_eq!(got, Ok(None));
}

/// The arc raised by `10^-200` against the arc in the circle's plane: their distance is
/// `10^-200`, whose square underflows. The bound is still given, at least that distance and
/// at most the rounding scale of a unit arc.
#[test]
fn an_offset_whose_square_underflows_is_still_bounded() {
    let c = circle(1.0, 0.0, 0.0, 0.0);
    let a = quarter(1.0, 0.0, 0.0, 1e-200, 0.0);
    let b = quarter(1.0, 0.0, 0.0, 0.0, 0.0);
    let d = bound(&a, ext(0.0, 1.0), &b, ext(0.0, 1.0), &c);
    assert!((1e-200..1e-11).contains(&d), "{d}");
}

/// Two quadratic Beziers with every weight `w`: ends `(1, ∓1/4)` and middle control points
/// `(1, 0)` and `(33/32, 0)`, so `b`'s midpoint `(1 + 1/64, 0)` is `1/64` from `a` (the segment
/// `x = 1`). Scaling every weight by one factor leaves the curves, and the bound, as they are:
/// at `w = 2^-536` the products of weights would round in the subnormal range unscaled.
#[test]
fn a_bound_does_not_depend_on_the_weights_scale() {
    let c = circle(1.0, 0.0, 0.0, 0.0);
    let bez = |mid: f64, w: f64| {
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).expect("knots");
        NurbsCurve::new(
            knots,
            vec![[1.0, -0.25, 0.0], [mid, 0.0, 0.0], [1.0, 0.25, 0.0]],
            Some(vec![w; 3]),
        )
        .expect("a Bezier")
    };
    let tiny = 2.0_f64.powi(-536);
    let mut got = Vec::new();
    for w in [1.0, tiny, 4.0] {
        let (a, b) = (bez(1.0, w), bez(33.0 / 32.0, w));
        let d = bound(&a, ext(0.0, 1.0), &b, ext(0.0, 1.0), &c);
        assert!(d >= 1.0 / 64.0, "w = {w}: {d}");
        got.push(d);
    }
    assert!(got.windows(2).all(|p| p[0] == p[1]), "{got:?}");
}

/// Sub-ranges: the arc over `[0, 1/2]` against itself over `[0, 1/2]` and over `[0, 1]`; the
/// second differs by the second half's extent, the chord from the middle to the end.
#[test]
fn sub_ranges_are_bounded() {
    let r = 1.15;
    let c = circle(r, 0.0, 0.0, 0.0);
    let a = quarter(r, 0.0, 0.0, 0.0, 0.0);
    let d = bound(&a, ext(0.0, 0.5), &a, ext(0.0, 0.5), &c);
    assert!(d < 1e-11, "{d}");
    // the middle parameter of the rational quarter is the eighth turn
    let want = 2.0 * r * (PI / 8.0).sin();
    let d = bound(&a, ext(0.0, 0.5), &a, ext(0.0, 1.0), &c);
    assert!(d >= want && d <= want * (1.0 + 1e-9), "{d} vs {want}");
}

/// Beyond the pin: an unclamped curve (the pin refused one) is bounded. The uniform quadratic
/// on knots `-2..=3` with points `(1, -1)`, `(1, 1)`, `(-1, 1)` is, over its domain `[0, 1]`,
/// the clamped Bezier `(1, 0)`, `(1, 1)`, `(0, 1)`: the two are no distance apart. Against the
/// quarter circle, the bound holds the sampled distance from the circle.
#[test]
fn an_unclamped_curve_is_bounded_as_its_clamped_twin() {
    let c = circle(1.0, 0.0, 0.0, 0.0);
    let unclamped = NurbsCurve::new(
        KnotVector::new(2, vec![-2.0, -1.0, 0.0, 1.0, 2.0, 3.0]).expect("knots"),
        vec![[1.0, -1.0, 0.0], [1.0, 1.0, 0.0], [-1.0, 1.0, 0.0]],
        None,
    )
    .expect("an unclamped quadratic");
    let clamped = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).expect("knots"),
        vec![[1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]],
        None,
    )
    .expect("a Bezier");
    assert_eq!(unclamped.domain(), ext(0.0, 1.0));
    let d = bound(&unclamped, ext(0.0, 1.0), &clamped, ext(0.0, 1.0), &c);
    // each is bounded from the circle on its own, so the sum is twice the parabola's
    // distance from it; the sampled distance is that distance
    let mut sampled = 0.0_f64;
    for i in 0..=4000 {
        let p = clamped
            .point(f64::from(i) / 4000.0, Approach::Below)
            .expect("a point");
        sampled = sampled.max((p[0].hypot(p[1]) - 1.0).abs());
    }
    assert!(d >= sampled, "{d} < {sampled}");
    let a = quarter(1.0, 0.0, 0.0, 0.0, 0.0);
    let q = bound(&a, ext(0.0, 1.0), &unclamped, ext(0.0, 1.0), &c);
    assert!(q >= sampled && q <= 2.0 * sampled, "{q} vs {sampled}");
}
