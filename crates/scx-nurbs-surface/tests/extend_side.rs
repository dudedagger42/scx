// Written for solidcorex. Apache-2.0.
//! Truth tests for [`NurbsSurface::extended_side`] (the pin's `srf_adv::p3` extension tests
//! ported): each side extended to its parameter, the old domain kept, the join G1 (the
//! normals from either side of the old boundary agree), the ruled row's weights positive,
//! a long extension made in steps, and a parameter not past its side refused.

#![allow(
    missing_docs,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::panic,
    clippy::cast_precision_loss
)]

use scx_num::extent2d::Extent2d;
use scx_num::jet::SurfaceJet;
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{
    Boundary, ExtendCause, Net, NurbsSurface, NurbsSurfaceError, ParamAxis, SideContinuity,
};

type P = [f64; 3];

const U: ParamAxis = ParamAxis::U;
const V: ParamAxis = ParamAxis::V;
const BELOW: [Approach; 2] = [Approach::Below, Approach::Below];

fn kv(degree: usize, knots: &[f64]) -> KnotVector {
    KnotVector::new(degree, knots.to_vec()).unwrap()
}

/// The pin's `plane_srf` (a 4 x 3 biquadratic net, `z = 0.1 i j`) with weights `w(i, j)`;
/// polynomial when `w` is `None`.
fn surface(w: Option<&dyn Fn(usize, usize) -> f64>) -> NurbsSurface<3> {
    let mut pts = Vec::new();
    let mut ws = Vec::new();
    for i in 0..4 {
        for j in 0..3 {
            let (x, y, z) = (i as f64, j as f64, 0.1 * (i * j) as f64);
            let wt = w.map_or(1.0, |w| w(i, j));
            pts.push([x * wt, y * wt, z * wt]);
            ws.push(wt);
        }
    }
    let (u, v) = (
        kv(2, &[0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]),
        kv(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
    );
    match w {
        None => NurbsSurface::new(u, v, Net::new(4, 3, pts).unwrap(), None).unwrap(),
        Some(_) => NurbsSurface::from_homogeneous(
            u,
            v,
            Net::new(4, 3, pts).unwrap(),
            Net::new(4, 3, ws).unwrap(),
        )
        .unwrap(),
    }
}

fn dist(a: P, b: P) -> f64 {
    let d = [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
}

fn cross(a: P, b: P) -> P {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn unit(a: P) -> P {
    let l = (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
    a.map(|x| x / l)
}

/// The unit normal at `uv`, approached from `side`.
fn normal(s: &NurbsSurface<3>, uv: [f64; 2], side: [Approach; 2]) -> P {
    let j: SurfaceJet<P, 1> = s.jet::<1>(uv, side).unwrap();
    unit(cross(j.get(1, 0).unwrap(), j.get(0, 1).unwrap()))
}

const SIDES: [(Boundary, f64); 4] = [
    (Boundary::UMin, -0.2),
    (Boundary::UMax, 1.3),
    (Boundary::VMin, -0.4),
    (Boundary::VMax, 1.1),
];

#[test]
fn extensions_keep_the_old_domain_and_join_g1() {
    let one = |_: usize, _: usize| 1.0;
    for s in [surface(None), surface(Some(&one))] {
        for cont in [
            SideContinuity::G1,
            SideContinuity::G2,
            SideContinuity::Ruled,
        ] {
            for (side, to) in SIDES {
                let what = format!("{} {cont:?} {side:?}", s.is_rational());
                let e = s.extended_side(side, to, cont).unwrap();
                let (axis, end) = match side {
                    Boundary::UMin => (U, 0),
                    Boundary::UMax => (U, 1),
                    Boundary::VMin => (V, 0),
                    Boundary::VMax => (V, 1),
                };
                let ends = e.knot_vector(axis).ends();
                let lim = if end == 0 { ends.0 } else { ends.1 };
                assert!((lim - to).abs() < 1e-9, "{what}: {lim}");
                // the old domain within the removals' tolerance
                for (u, v) in [(0.3, 0.6), (0.0, 0.0), (1.0, 1.0), (0.7, 0.2)] {
                    let (p, q) = (
                        s.point([u, v], BELOW).unwrap(),
                        e.point([u, v], BELOW).unwrap(),
                    );
                    assert!(dist(p, q) < 1e-5, "{what} {u} {v}");
                }
                // G1 across the old side: the normals from either side agree
                let at = if end == 0 { 0.0 } else { 1.0 };
                for t in [0.0, 0.35, 1.0] {
                    let uv = if axis == U { [at, t] } else { [t, at] };
                    let below = normal(&e, uv, [Approach::Below; 2]);
                    let above = normal(&e, uv, [Approach::Above; 2]);
                    assert!(dist(below, above) < 1e-6, "{what} {t}: {below:?} {above:?}");
                }
            }
        }
    }
}

#[test]
fn a_long_extension_is_made_in_steps() {
    let s = surface(None);
    for cont in [SideContinuity::G1, SideContinuity::G2] {
        let e = s.extended_side(Boundary::UMin, -3.0, cont).unwrap();
        assert!((e.knot_vector(U).ends().0 + 3.0).abs() < 1e-9, "{cont:?}");
        let p = s.point([0.3, 0.6], BELOW).unwrap();
        assert!(
            dist(p, e.point([0.3, 0.6], BELOW).unwrap()) < 1e-5,
            "{cont:?}"
        );
    }
}

/// Varying weights: the rational G1 row (the line with the largest weight ratio) keeps
/// the normals agreeing across the old side.
#[test]
fn a_rational_extension_with_varying_weights_joins_g1() {
    let w = |i: usize, j: usize| 1.0 + 0.25 * (i * j) as f64 + 0.1 * i as f64;
    let s = surface(Some(&w));
    for cont in [
        SideContinuity::G1,
        SideContinuity::G2,
        SideContinuity::Ruled,
    ] {
        for (side, to) in SIDES {
            let e = s.extended_side(side, to, cont).unwrap();
            let p = s.point([0.3, 0.6], BELOW).unwrap();
            assert!(
                dist(p, e.point([0.3, 0.6], BELOW).unwrap()) < 1e-5,
                "{cont:?} {side:?}"
            );
            let at = if matches!(side, Boundary::UMin | Boundary::VMin) {
                0.0
            } else {
                1.0
            };
            for t in [0.0, 0.35, 1.0] {
                let uv = if matches!(side, Boundary::UMin | Boundary::UMax) {
                    [at, t]
                } else {
                    [t, at]
                };
                let below = normal(&e, uv, [Approach::Below; 2]);
                let above = normal(&e, uv, [Approach::Above; 2]);
                assert!(dist(below, above) < 1e-6, "{cont:?} {side:?} {t}");
            }
        }
    }
}

#[test]
fn a_parameter_not_past_its_side_is_refused() {
    for w in [
        None,
        Some(&(|i: usize, j: usize| 1.0 + 3.0 * (i * j) as f64) as &dyn Fn(usize, usize) -> f64),
    ] {
        let s = surface(w);
        for cont in [
            SideContinuity::G1,
            SideContinuity::G2,
            SideContinuity::Ruled,
        ] {
            for (side, to) in [
                (Boundary::UMax, 0.25),
                (Boundary::UMax, 1.0),
                (Boundary::UMin, 0.5),
                (Boundary::VMin, f64::NAN),
                (Boundary::VMax, f64::INFINITY),
            ] {
                assert!(
                    matches!(
                        s.extended_side(side, to, cont),
                        Err(NurbsSurfaceError::Extension {
                            side: got,
                            cause: ExtendCause::NotPast { .. }
                        }) if got == side
                    ),
                    "{cont:?} {side:?} {to}"
                );
            }
        }
    }
}

/// The far row of a ruled extension at `u_max`: the last row of the net.
fn far_row(e: &NurbsSurface<3>) -> Vec<([f64; 3], f64)> {
    let (wp, w) = (e.weighted_points().unwrap(), e.weights().unwrap());
    let last = wp.nrows() - 1;
    wp.row(last)
        .unwrap()
        .iter()
        .zip(w.row(last).unwrap())
        .map(|(&p, &w)| (p, w))
        .collect()
}

/// #21383: with weight ratios `w_I / w_B` that vary along the side, the far row is
/// `cb (1 + t) B - t I` (`t = 2 (1.5 - 1) / (1 - 0.5) = 2`, exact), its weights at least
/// `cb w_B > 0`.
#[test]
fn a_ruled_row_with_mixed_ratios_is_the_homogeneous_one() {
    let w = |i: usize, j: usize| 1.0 + 0.25 * (i * j) as f64;
    let s = surface(Some(&w));
    let e = s
        .extended_side(Boundary::UMax, 1.5, SideContinuity::Ruled)
        .unwrap();
    let (sp, sw) = (s.weighted_points().unwrap(), s.weights().unwrap());
    let ratio = |j: usize| sw.get(2, j).unwrap() / sw.get(3, j).unwrap();
    let cb = (0..3).map(ratio).fold(f64::MIN, f64::max);
    for (j, (p, wt)) in far_row(&e).into_iter().enumerate() {
        let (b, i) = (sp.get(3, j).unwrap(), sp.get(2, j).unwrap());
        let k = cb * 3.0;
        let want: P = [0, 1, 2].map(|c| k * b[c] - 2.0 * i[c]);
        assert_eq!(p, want, "column {j}");
        let wb = *sw.get(3, j).unwrap();
        assert_eq!(wt, wb * (cb + 2.0 * (cb - ratio(j))), "column {j}");
        assert!(wt >= cb * wb);
    }
}

/// #21383 review: a far `to` (`t = 4 (to - 1) = 2^54`) keeps every weight positive.
#[test]
fn a_far_ruled_step_keeps_its_weights_positive() {
    let w = |i: usize, j: usize| 1.0 + 0.25 * (i * j) as f64;
    let s = surface(Some(&w));
    let e = s
        .extended_side(
            Boundary::UMax,
            4_503_599_627_370_497.0,
            SideContinuity::Ruled,
        )
        .unwrap();
    assert!(e.weights().unwrap().points().iter().all(|&w| w > 0.0));
}

/// #21383: equal ratios (`w = a_i b_j`, `b_j` powers of two) keep the pin's row:
/// `B + t (B - I)` in space, the weight `w_I`.
#[test]
fn a_ruled_row_with_equal_ratios_keeps_the_pins_row() {
    let a = [1.0, 1.3, 0.7, 1.9];
    let w = |i: usize, j: usize| a[i] * [1.0, 2.0, 0.5][j];
    let s = surface(Some(&w));
    let e = s
        .extended_side(Boundary::UMax, 1.5, SideContinuity::Ruled)
        .unwrap();
    let (sp, sw) = (s.points(), s.weights().unwrap());
    for (j, (p, wt)) in far_row(&e).into_iter().enumerate() {
        let (p1, p2) = (sp.get(2, j).unwrap(), sp.get(3, j).unwrap());
        let wi = *sw.get(2, j).unwrap();
        assert_eq!(wt, wi, "column {j}");
        let want: P = [0, 1, 2].map(|c| wi * (p2[c] + 2.0 * (p2[c] - p1[c])));
        for c in 0..3 {
            assert!(
                (p[c] - want[c]).abs() <= 1e-14 * want[c].abs().max(1.0),
                "column {j}"
            );
        }
    }
}

/// The pin's `extend_to`: a box past two sides is reached in steps of at most 0.9 of the
/// domain, the old domain kept; a box inside gives the surface back.
#[test]
fn a_box_past_the_domain_is_covered_in_steps() {
    let s = surface(None);
    let to = Extent2d::from_bounds(-2.5, 0.0, 1.0, 1.7).unwrap();
    for cont in [
        SideContinuity::G1,
        SideContinuity::G2,
        SideContinuity::Ruled,
    ] {
        let e = s.extended_over(to, cont).unwrap();
        let (u, v) = (e.knot_vector(U).ends(), e.knot_vector(V).ends());
        assert!((u.0 + 2.5).abs() < 1e-9 && u.1 == 1.0, "{cont:?} {u:?}");
        assert!(v.0 == 0.0 && (v.1 - 1.7).abs() < 1e-9, "{cont:?} {v:?}");
        for (a, b) in [(0.3, 0.6), (0.9, 0.1)] {
            let p = s.point([a, b], BELOW).unwrap();
            assert!(dist(p, e.point([a, b], BELOW).unwrap()) < 1e-5, "{cont:?}");
        }
    }
    let inside = Extent2d::from_bounds(0.2, 0.0, 0.9, 1.0).unwrap();
    assert_eq!(s.extended_over(inside, SideContinuity::G1).unwrap(), s);
}
