// Written for solidcorex. Apache-2.0.
//! The pin's edge trim (`BSplineCurve::trim_with_zone_tol`, `b_spline_curve_n_lib` tests):
//! ends snapped to the domain and to knots, a rational end span that is no pole kept on its
//! conic (WR-575), an end inside a pole span moved to its knot so split pieces meet (#2090,
//! #2424), short end spans removed from model curves and only pole end spans from UV curves
//! (#2129, #21524).
//!
//! The pin's `short_span_arc` fixture carries no weight at its ends, so the pin reads it as
//! polynomial (it reads the first weight); its tests here use the polynomial curve on the
//! same control points.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp
)]

use scx_num::consts::ZONE_DEFAULT;
use scx_num::extent1d::Extent1d;
use scx_nurbs::zone_trim::POLE_TOL;
use scx_nurbs::{Approach, KnotVector, NurbsCurve, NurbsError};

const ZONE: f64 = ZONE_DEFAULT;
const HALF: [f64; 8] = [0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0];

fn ivl(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

fn distinct<const D: usize>(c: &NurbsCurve<D>) -> Vec<f64> {
    c.knot_vector().breakpoints().map(|(k, _)| k).collect()
}

fn at<const D: usize>(c: &NurbsCurve<D>, t: f64) -> [f64; D] {
    c.point(t, Approach::Above).unwrap()
}

fn dist<const D: usize>(a: [f64; D], b: [f64; D]) -> f64 {
    a.iter()
        .zip(b)
        .map(|(x, y)| (x - y) * (x - y))
        .sum::<f64>()
        .sqrt()
}

/// The pin's `cubic`.
fn cubic() -> NurbsCurve<3> {
    let kv = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.3, 0.6, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let pts = vec![
        [0.0, 0.0, 0.0],
        [1.0, 2.0, 0.0],
        [3.0, 3.0, 1.0],
        [5.0, 1.0, 0.0],
        [6.0, -1.0, 2.0],
        [8.0, 0.0, 0.0],
    ];
    NurbsCurve::new(kv, pts, None).unwrap()
}

/// The pin's `half_circle`: the rational half circle of radius `r` about the origin in
/// `z = 0`, two quarters with the middle knot at `0.5`.
fn half_circle(r: f64) -> NurbsCurve<3> {
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let kv = KnotVector::new(2, HALF.to_vec()).unwrap();
    let pts = vec![
        [r, 0.0, 0.0],
        [r, r, 0.0],
        [0.0, r, 0.0],
        [-r, r, 0.0],
        [-r, 0.0, 0.0],
    ];
    NurbsCurve::new(kv, pts, Some(vec![1.0, w, 1.0, w, 1.0])).unwrap()
}

/// [`half_circle`] with a second knot at `second`.
fn with_second(r: f64, second: f64) -> NurbsCurve<3> {
    half_circle(r).insert_knot(second, 1).unwrap()
}

/// The largest distance of the curve from the circle of radius `r` about the origin.
fn off_circle(c: &NurbsCurve<3>, r: f64) -> f64 {
    let d = c.domain();
    (0..=256)
        .map(|i| {
            let t = d.min() + (d.max() - d.min()) * f64::from(i) / 256.0;
            let p = at(c, t);
            (dist(p, [0.0; 3]) - r).abs()
        })
        .fold(0.0, f64::max)
}

/// Whether an end span's control points all lie within [`POLE_TOL`] of its first (check
/// test #15 at the ends).
fn has_pole_end<const D: usize>(c: &NurbsCurve<D>) -> bool {
    let (pts, p) = (c.points(), c.degree());
    let pole = |s: &[[f64; D]]| s.iter().all(|q| dist(*q, s[0]) <= POLE_TOL);
    pole(&pts[..=p]) || pole(&pts[pts.len() - 1 - p..])
}

/// The polynomial curve on the pin's `short_span_arc` points (module docs), in `D`
/// dimensions (`z = 0`).
fn short_span_arc<const D: usize>() -> NurbsCurve<D> {
    let r = 0.14;
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let xy = [
        [r, 0.0],
        [r * w, r * w],
        [0.0, r],
        [-r * w, r * w],
        [-r, 0.0],
    ];
    let pts = xy
        .iter()
        .map(|q| {
            let mut p = [0.0; D];
            p[0] = q[0];
            p[1] = q[1];
            p
        })
        .collect();
    NurbsCurve::new(KnotVector::new(2, HALF.to_vec()).unwrap(), pts, None).unwrap()
}

/// The largest distance between two curves at `samples + 1` parameters over `range`.
fn gap<const D: usize>(a: &NurbsCurve<D>, b: &NurbsCurve<D>, range: Extent1d) -> f64 {
    (0..=64)
        .map(|i| {
            let t = range.min() + (range.max() - range.min()) * f64::from(i) / 64.0;
            dist(at(a, t), at(b, t))
        })
        .fold(0.0, f64::max)
}

/// The pin's `knots_edit_and_trim` (its trim part).
#[test]
fn a_range_inside_the_domain_is_cut_exactly() {
    let t = cubic().zone_trimmed(ivl(0.2, 0.8), ZONE).unwrap();
    assert_eq!(t.curve.domain(), ivl(0.2, 0.8));
    assert_eq!(t.range, ivl(0.2, 0.8));
    assert!(t.exact);
    assert!(matches!(
        cubic().zone_trimmed(ivl(-5.0, 0.5), ZONE),
        Err(scx_nurbs::zone_trim::ZoneTrimError::Curve(
            NurbsError::ParameterOutside { .. }
        ))
    ));
}

/// A range holding the domain, or ends within their scaled zeros of the domain's, leaves
/// the curve as it is; an end just past the domain is clamped.
#[test]
fn the_whole_domain_leaves_the_curve() {
    let c = cubic();
    for range in [ivl(-1e-13, 1.0 + 1e-13), ivl(1e-11, 1.0), ivl(-1e-11, 0.5)] {
        let t = c.zone_trimmed(range, ZONE).unwrap();
        assert!(t.exact);
        if range.max() == 0.5 {
            assert_eq!(t.range, ivl(0.0, 0.5));
            assert_eq!(t.curve.domain(), ivl(0.0, 0.5));
        } else {
            assert_eq!(t.curve, c);
            assert_eq!(t.range, range);
        }
    }
}

/// The pin's `source_trim_evidence_reports_the_actual_complementary_knot_spans`: an end an
/// ulp from a knot moves to it, and the cut is exact.
#[test]
fn an_end_next_to_a_knot_moves_to_it() {
    let requested = f64::from_bits(0.3_f64.to_bits() + 1);
    for (input, expected) in [
        (ivl(0.0, requested), ivl(0.0, 0.3)),
        (ivl(requested, 1.0), ivl(0.3, 1.0)),
    ] {
        let t = cubic().zone_trimmed(input, ZONE).unwrap();
        assert_eq!(t.range, expected);
        assert_eq!(t.curve.domain(), expected);
        assert!(t.exact);
        assert_eq!(cubic().zone_range(input, ZONE).unwrap(), expected);
    }
}

/// The pin's `wr_575_trim_keeps_a_rational_short_end_span_on_the_circle` (#1529).
#[test]
fn wr_575_a_rational_short_end_span_is_kept_on_the_circle() {
    let r = 16.0;
    for (min, max) in [(0.5 - 1e-7, 0.9), (0.1, 0.5 + 1e-7)] {
        let t = half_circle(r).zone_trimmed(ivl(min, max), ZONE).unwrap();
        assert_eq!(distinct(&t.curve), vec![min, 0.5, max]);
        assert!(t.exact);
        let off = off_circle(&t.curve, r);
        assert!(
            off < 1e-12 * r,
            "[{min}, {max}]: kept span {off} off the circle"
        );
    }
}

/// The pin's `issue_2090_kept_rational_end_span_passes_check_test_15`.
#[test]
fn issue_2090_an_end_in_a_pole_span_moves_to_the_knot() {
    let r = 16.0;
    let full = half_circle(r);
    for (d, kept) in [
        (1e-7, true),
        (1e-8, false),
        (2e-9, false),
        (1e-9, false),
        (1e-10, false),
    ] {
        for head in [true, false] {
            let (min, max) = if head { (0.5 - d, 0.9) } else { (0.1, 0.5 + d) };
            let t = full.zone_trimmed(ivl(min, max), ZONE).unwrap();
            let want = if kept {
                ivl(min, max)
            } else if head {
                ivl(0.5, max)
            } else {
                ivl(min, 0.5)
            };
            assert_eq!(t.range, want, "d {d}, head {head}");
            assert_eq!(t.curve.domain(), want, "d {d}, head {head}");
            let knots = distinct(&t.curve);
            if kept {
                assert_eq!(knots, vec![min, 0.5, max], "d {d}, head {head}");
            } else {
                assert_eq!(knots, vec![want.min(), want.max()], "d {d}, head {head}");
            }
            let off = off_circle(&t.curve, r);
            assert!(off < 1e-12 * r, "d {d}, head {head}: {off} off the circle");
            let (d0, d1) = (t.curve.domain().min(), t.curve.domain().max());
            assert!(dist(at(&t.curve, d0), at(&full, min)) < 1e-6);
            assert!(dist(at(&t.curve, d1), at(&full, max)) < 1e-6);
            assert!(!has_pole_end(&t.curve), "d {d}, head {head}");
        }
    }
}

/// The pin's `issue_2424_both_pieces_of_a_split_end_at_the_same_parameter`.
#[test]
fn issue_2424_both_pieces_of_a_split_meet() {
    let r = 16.0;
    for (d, meet) in [
        (1e-8, 0.5),
        (-1e-8, 0.5),
        (1e-7, 0.5 + 1e-7),
        (-1e-7, 0.5 - 1e-7),
    ] {
        let split = 0.5 + d;
        let c = half_circle(r);
        let before = c.zone_trimmed(ivl(0.1, split), ZONE).unwrap();
        let after = c.zone_trimmed(ivl(split, 0.9), ZONE).unwrap();
        assert_eq!(before.range, ivl(0.1, meet), "d {d}");
        assert_eq!(after.range, ivl(meet, 0.9), "d {d}");
        assert_eq!(before.curve.domain(), before.range, "d {d}");
        assert_eq!(after.curve.domain(), after.range, "d {d}");
        assert_eq!(c.zone_range(ivl(split, 0.9), ZONE).unwrap(), after.range);
        for t in [&before, &after] {
            let off = off_circle(&t.curve, r);
            assert!(off < 1e-12 * r, "d {d}: {off} off the circle");
            assert!(!has_pole_end(&t.curve), "d {d}");
        }
    }
}

/// The pin's `wr_575_trim_end_moves_to_the_nearer_end_of_its_own_knot_span`, through the
/// range (the pin calls `knot_within_pole` with a mapped tolerance of `1`; here it is the
/// zone mapped at the end, about `2e-7`).
#[test]
fn wr_575_an_end_moves_to_the_nearer_end_of_its_own_knot_span() {
    let second = 0.5 + 2e-9;
    let c = with_second(16.0, second);
    assert_eq!(distinct(&c), vec![0.0, 0.5, second, 1.0]);
    for (t, nearer) in [
        (0.5 + 1.5e-9, second),
        (0.5 + 0.5e-9, 0.5),
        (second + 1e-9, second),
    ] {
        assert_eq!(
            c.zone_range(ivl(0.1, t), ZONE).unwrap(),
            ivl(0.1, nearer),
            "t {t}"
        );
    }
    // the same curve with radius 1e-6 lies within the zone of a point: every end stays
    let tiny = with_second(1e-6, second);
    for t in [0.5 + 1.5e-9, 0.5 + 0.5e-9, second + 1e-9, 0.45] {
        assert_eq!(
            tiny.zone_range(ivl(0.1, t), ZONE).unwrap(),
            ivl(0.1, t),
            "t {t}"
        );
    }
}

/// The pin's `wr_575_split_inside_a_short_knot_span_meets_at_the_knot_on_the_circle`.
#[test]
fn wr_575_a_split_inside_a_short_knot_span_meets_at_the_knot() {
    let r = 16.0;
    let second = 0.5 + 1e-7;
    let split = second - 1e-8;
    let c = with_second(r, second);
    let before = c.zone_trimmed(ivl(0.1, split), ZONE).unwrap();
    let after = c.zone_trimmed(ivl(split, 0.9), ZONE).unwrap();
    assert_eq!(before.range, ivl(0.1, second));
    assert_eq!(after.range, ivl(second, 0.9));
    for t in [&before, &after] {
        assert_eq!(t.curve.domain(), t.range);
        let off = off_circle(&t.curve, r);
        assert!(off < 1e-12 * r, "{off} off the circle");
        assert!(!has_pole_end(&t.curve));
    }
}

/// The pin's `wr_575_non_rational_short_end_span_is_still_removed`.
#[test]
fn wr_575_a_polynomial_short_end_span_is_removed() {
    let kv = KnotVector::new(2, HALF.to_vec()).unwrap();
    let pts = vec![
        [0.0, 0.0, 0.0],
        [10.0, 20.0, 0.0],
        [30.0, 30.0, 10.0],
        [40.0, 10.0, 0.0],
        [60.0, 0.0, 0.0],
    ];
    let c = NurbsCurve::new(kv, pts, None).unwrap();
    let range = ivl(0.5 - 1e-8, 0.9);
    let t = c.zone_trimmed(range, ZONE).unwrap();
    assert_eq!(distinct(&t.curve), vec![range.min(), range.max()]);
    assert_eq!(t.range, range);
    assert_eq!(t.curve.domain(), range);
    assert!(!t.exact);
}

/// The pin's `uv_trim_keeps_short_head_and_tail_spans`.
#[test]
fn a_uv_trim_keeps_short_head_and_tail_spans() {
    let original = short_span_arc::<2>();
    for (min, max) in [(0.5 - 3.5e-6, 0.9), (0.1, 0.5 + 3.5e-6)] {
        let range = ivl(min, max);
        let t = original.zone_trimmed(range, ZONE).unwrap();
        assert_eq!(t.range, range);
        assert_eq!(t.curve.domain(), range);
        assert!(t.exact);
        assert_eq!(distinct(&t.curve), vec![min, 0.5, max]);
        let g = gap(&original, &t.curve, range);
        assert!(g < 1e-14, "[{min}, {max}]: gap {g}");
    }
}

/// The pin's `model_space_trim_still_removes_short_end_spans` and
/// `physical_cleanup_does_not_claim_a_complete_source_trim`.
#[test]
fn a_model_trim_removes_short_end_spans() {
    let original = short_span_arc::<3>();
    for (min, max) in [(0.5 - 3.5e-6, 0.9), (0.1, 0.5 + 3.5e-6)] {
        let range = ivl(min, max);
        let t = original.zone_trimmed(range, ZONE).unwrap();
        assert_eq!(t.range, range);
        assert_eq!(t.curve.domain(), range);
        assert!(!t.exact);
        assert_eq!(distinct(&t.curve), vec![min, max]);
        assert!(gap(&original, &t.curve, range) <= ZONE);
    }
    // with a tolerance below the span, it is kept and the cut is exact
    let range = ivl(0.5 - 3.5e-6, 0.9);
    let kept = original.zone_trimmed(range, 1e-9).unwrap();
    assert!(kept.exact);
    assert_eq!(distinct(&kept.curve), vec![range.min(), 0.5, range.max()]);
}

/// The pin's `pole_head_uv_curve`: a quadratic UV curve whose first span `[0, 1e-4]` is a
/// pole, with interior knots at `0.5` and `0.75`; `reversed` runs it backwards.
fn pole_head_uv_curve(reversed: bool) -> NurbsCurve<2> {
    let mut pts = vec![
        [0.0, 0.0],
        [0.0, 0.0],
        [0.0, 0.0],
        [0.5, 0.2],
        [1.0, 0.0],
        [1.2, 0.3],
    ];
    let mut knots = vec![0.0, 0.0, 0.0, 1e-4, 0.5, 0.75, 1.0, 1.0, 1.0];
    if reversed {
        pts.reverse();
        knots.reverse();
        for u in &mut knots {
            *u = 1.0 - *u;
        }
    }
    NurbsCurve::new(KnotVector::new(2, knots).unwrap(), pts, None).unwrap()
}

/// The pin's `uv_trim_with_a_pole_end_keeps_its_short_other_end`.
#[test]
fn a_uv_trim_with_a_pole_end_keeps_its_short_other_end() {
    for reversed in [false, true] {
        let original = pole_head_uv_curve(reversed);
        let range = if reversed {
            ivl(0.25 - 1e-6, 1.0)
        } else {
            ivl(0.0, 0.75 + 1e-6)
        };
        let t = original.zone_trimmed(range, ZONE).unwrap();
        assert_eq!(t.range, range, "reversed {reversed}");
        assert_eq!(t.curve.domain(), range, "reversed {reversed}");
        assert!(!t.exact);
        // only the pole span goes
        assert_eq!(distinct(&t.curve).len(), 4, "reversed {reversed}");
        // the ends stay on the curve's ends (the pole is one point)
        for e in [range.min(), range.max()] {
            let g = dist(at(&t.curve, e), at(&original, e));
            assert!(g <= 4.0 * f64::EPSILON, "reversed {reversed}: {g}");
        }
        assert!(!has_pole_end(&t.curve), "reversed {reversed}");
        assert_runs_with_partner(&original, &t.curve, range, &format!("reversed {reversed}"));
    }
}

/// The pin's `assert_runs_with_partner` (#21524), as the bound it proves: the UV curve and
/// the same curve trimmed as a model curve on `z = 0` (which also loses a short span that
/// is no pole) lie within the zone tolerance of each other at one parameter. The pin proves
/// it in closed form on its knots; the pieces here are mapped differently (`runs` module
/// docs), so it is sampled.
fn assert_runs_with_partner(
    original: &NurbsCurve<2>,
    trimmed: &NurbsCurve<2>,
    range: Extent1d,
    label: &str,
) {
    let lifted = NurbsCurve::new(
        original.knot_vector().clone(),
        original
            .points()
            .iter()
            .map(|q| [q[0], q[1], 0.0])
            .collect(),
        None,
    )
    .unwrap();
    let partner = lifted.zone_trimmed(range, ZONE).unwrap();
    assert_eq!(partner.range, range, "{label}");
    let g = (0..=256)
        .map(|i| {
            let t = range.min() + (range.max() - range.min()) * f64::from(i) / 256.0;
            let (p, q) = (at(trimmed, t), at(&partner.curve, t));
            dist([p[0], p[1], 0.0], q)
        })
        .fold(0.0, f64::max);
    assert!(g <= ZONE, "{label}: {g:e} from the partner");
}

/// The pin's `uv_curve_on_u_axis`.
fn uv_curve_on_u_axis(knots: &[f64], xs: &[f64]) -> NurbsCurve<2> {
    let pts = xs.iter().map(|&x| [x, 0.0]).collect();
    NurbsCurve::new(KnotVector::new(2, knots.to_vec()).unwrap(), pts, None).unwrap()
}

/// The pin's `uv_trim_removes_the_whole_run_of_pole_spans_at_an_end`: in the first curve
/// the removal keeps the end control point `(0.8e-6, 0)`, and then the second span is a pole
/// too; in the second the second span is a pole longer than the zone mapped to the
/// parameter.
#[test]
fn a_uv_trim_removes_the_whole_run_of_pole_spans_at_an_end() {
    let cases = [
        uv_curve_on_u_axis(
            &[0.0, 0.0, 0.0, 1e-4, 2e-4, 0.5, 1.0, 1.0, 1.0],
            &[0.8e-6, 0.0, 0.0, 1.1e-6, 0.5, 1.0],
        ),
        uv_curve_on_u_axis(
            &[0.0, 0.0, 0.0, 1e-5, 1e-2, 0.5, 1.0, 1.0, 1.0],
            &[0.0, 0.9e-6, 0.0, 0.9e-6, 0.5, 1.0],
        ),
    ];
    for (i, (original, spans)) in cases.into_iter().zip([2, 2]).enumerate() {
        let range = ivl(0.0, 0.9);
        let t = original.zone_trimmed(range, ZONE).unwrap();
        assert_eq!(t.range, range, "case {i}");
        assert_eq!(t.curve.domain(), range, "case {i}");
        assert_eq!(distinct(&t.curve).len(), spans + 1, "case {i}");
        assert!(!has_pole_end(&t.curve), "case {i}");
        assert!(dist(at(&t.curve, 0.0), at(&original, 0.0)) <= 2.0 * POLE_TOL);
        assert_runs_with_partner(&original, &t.curve, range, &format!("case {i}"));
    }
}

/// The pin's `uv_trim_fix_preserves_interval_only_and_curve_dispatch`: the range alone is
/// the trim's.
#[test]
fn the_range_alone_is_the_trims() {
    let original = short_span_arc::<2>();
    let range = ivl(0.5 - 3.5e-6, 0.9);
    let only = original.zone_range(range, ZONE).unwrap();
    let t = original.zone_trimmed(range, ZONE).unwrap();
    assert_eq!(only, t.range);
    assert!(gap(&original, &t.curve, only) < 1e-14);
}

/// The full circle of radius `r` about the origin in `z = 0`, its knots at the quarters (the
/// pin's NURB of `Ellipse::new_circle`).
fn circle(r: f64) -> NurbsCurve<3> {
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let kv = KnotVector::new(
        2,
        vec![
            0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
        ],
    )
    .unwrap();
    let pts = vec![
        [r, 0.0, 0.0],
        [r, r, 0.0],
        [0.0, r, 0.0],
        [-r, r, 0.0],
        [-r, 0.0, 0.0],
        [-r, -r, 0.0],
        [0.0, -r, 0.0],
        [r, -r, 0.0],
        [r, 0.0, 0.0],
    ];
    let weights = vec![1.0, w, 1.0, w, 1.0, w, 1.0, w, 1.0];
    NurbsCurve::new(kv, pts, Some(weights)).unwrap()
}

/// The pin's `wr_575_split_pieces_of_a_circle_within_the_zone_tolerance_tile_as_asked`
/// (`intersect.curve_class_p5` gen0231, #17404): a circle of radius `1e-6` split into `n`
/// equal pieces; each knot span is within the zone, so no end moves to a knot and the pieces
/// meet end to end.
#[test]
fn wr_575_split_pieces_of_a_circle_within_the_zone_tile_as_asked() {
    let r = 1e-6;
    let c = circle(r);
    for n in 3..=8u32 {
        for j in 0..n {
            let range = ivl(f64::from(j) / f64::from(n), f64::from(j + 1) / f64::from(n));
            let t = c.zone_trimmed(range, ZONE).unwrap();
            assert_eq!(t.range, range, "n {n}, piece {j}");
            assert_eq!(t.curve.domain(), range, "n {n}, piece {j}");
            for e in [range.min(), range.max()] {
                let g = dist(at(&t.curve, e), at(&c, e));
                assert!(g <= 1e-12 * r, "n {n}, piece {j}, t {e}: {g}");
            }
        }
    }
}
