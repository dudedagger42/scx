// Written for solidcorex. Apache-2.0.
//! Truth tests for [`SideRows`] (the pin's `surface/extend.rs` constructions): the source's
//! net kept bit for bit, the continuity across the side each mode promises (from either side
//! of the old boundary), a Ruled extension straight along its rows, a step past the rows'
//! range mirrored in steps, the low sides as the high ones turned, and the refusals.

#![allow(
    missing_docs,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::panic,
    clippy::cast_precision_loss
)]

use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{
    Boundary, ExactContinuity, ExtendCause, Growth, Net, NurbsSurface, NurbsSurfaceError,
    ParamAxis, SideExtension, SideRows,
};

const BELOW: [Approach; 2] = [Approach::Below, Approach::Below];
const ABOVE: [Approach; 2] = [Approach::Above, Approach::Below];

fn kv(degree: usize, knots: &[f64]) -> KnotVector {
    KnotVector::new(degree, knots.to_vec()).unwrap()
}

/// A bicubic-by-quadratic patch, curved both ways, with weights `w(i, j)` (polynomial for
/// `None`).
fn surface(w: Option<&dyn Fn(usize, usize) -> f64>) -> NurbsSurface<3> {
    let (nu, nv) = (5, 4);
    let mut pts = Vec::new();
    let mut ws = Vec::new();
    for i in 0..nu {
        for j in 0..nv {
            let (x, y) = (i as f64, j as f64);
            let z = 0.3 * (x - 2.0) * (x - 2.0) - 0.2 * y * y + 0.05 * x * y;
            let wt = w.map_or(1.0, |w| w(i, j));
            pts.push([x * wt, y * wt, z * wt]);
            ws.push(wt);
        }
    }
    let u = kv(3, &[0.0, 0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0, 1.0]);
    let v = kv(2, &[0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]);
    match w {
        None => {
            let pts = pts.into_iter().collect();
            NurbsSurface::new(u, v, Net::new(nu, nv, pts).unwrap(), None).unwrap()
        }
        Some(_) => NurbsSurface::from_homogeneous(
            u,
            v,
            Net::new(nu, nv, pts).unwrap(),
            Net::new(nu, nv, ws).unwrap(),
        )
        .unwrap(),
    }
}

fn rational() -> NurbsSurface<3> {
    surface(Some(&|i, j| 1.0 + 0.1 * ((i + 2 * j) % 3) as f64))
}

fn grown(s: &NurbsSurface<3>, side: Boundary, how: ExactContinuity, e: f64) -> SideExtension {
    match SideRows::of(s, side).unwrap().grown(how, e).unwrap() {
        Growth::Grown(x) => *x,
        other => panic!("{other:?}"),
    }
}

fn dist(a: [f64; 3], b: [f64; 3]) -> f64 {
    let d = [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
}

/// The u partials of order 0..=2 at `(u, v)` from below and from above.
fn sides(s: &NurbsSurface<3>, u: f64, v: f64) -> [[[f64; 3]; 3]; 2] {
    let at = |side| {
        let j = s.jet::<2>([u, v], side).unwrap();
        [
            j.get(0, 0).unwrap(),
            j.get(1, 0).unwrap(),
            j.get(2, 0).unwrap(),
        ]
    };
    [at(BELOW), at(ABOVE)]
}

#[test]
fn the_source_net_is_kept_bit_for_bit_and_the_end_knot_moves_by_the_step() {
    for s in [surface(None), rational()] {
        for how in [
            ExactContinuity::Tangent,
            ExactContinuity::Curvature,
            ExactContinuity::Ruled,
        ] {
            let x = grown(&s, Boundary::UMax, how, 0.3);
            assert_eq!(x.source, 0.0);
            let bound = x.extension;
            assert!(bound.is_finite() && bound < 1e-10, "{how:?} {bound}");
            let r = &x.surface;
            assert_eq!(r.knot_vector(ParamAxis::V), s.knot_vector(ParamAxis::V));
            let (ku, rku) = (
                s.knot_vector(ParamAxis::U).knots(),
                r.knot_vector(ParamAxis::U).knots(),
            );
            assert_eq!(rku[..ku.len() - 1], ku[..ku.len() - 1]);
            assert_eq!(*rku.last().unwrap(), 1.3);
            for i in 0..s.points().nrows() {
                assert_eq!(r.points().row(i), s.points().row(i), "{how:?}");
            }
        }
    }
}

#[test]
fn tangent_is_c1_and_curvature_c2_across_the_side() {
    for s in [surface(None), rational()] {
        for (how, order) in [
            (ExactContinuity::Tangent, 1),
            (ExactContinuity::Curvature, 2),
        ] {
            for e in [0.2, 0.6] {
                let r = grown(&s, Boundary::UMax, how, e).surface;
                for v in [0.0, 0.3, 0.7, 1.0] {
                    let [lo, hi] = sides(&r, 1.0, v);
                    let [src, _] = sides(&s, 1.0, v);
                    for k in 0..=order {
                        let scale = 1.0 + dist(src[k], [0.0; 3]);
                        assert!(dist(lo[k], hi[k]) < 1e-9 * scale, "{how:?} {e} {v} {k}");
                        assert!(dist(lo[k], src[k]) < 1e-9 * scale, "{how:?} {e} {v} {k}");
                    }
                }
            }
        }
    }
}

#[test]
fn ruled_is_straight_along_the_end_tangent() {
    for s in [surface(None), rational()] {
        let e = 0.5;
        let r = grown(&s, Boundary::UMax, ExactContinuity::Ruled, e).surface;
        for v in [0.0, 0.4, 1.0] {
            let [lo, hi] = sides(&r, 1.0, v);
            let t = lo[1];
            assert!(dist(lo[1], hi[1]) < 1e-9 * (1.0 + dist(t, [0.0; 3])));
            let p0 = lo[0];
            for k in 1..=4 {
                let p = r.point([1.0 + e * f64::from(k) / 4.0, v], BELOW).unwrap();
                let d = [p[0] - p0[0], p[1] - p0[1], p[2] - p0[2]];
                let c = [
                    d[1] * t[2] - d[2] * t[1],
                    d[2] * t[0] - d[0] * t[2],
                    d[0] * t[1] - d[1] * t[0],
                ];
                assert!(
                    dist(c, [0.0; 3]) < 1e-9 * (1.0 + dist(d, [0.0; 3])),
                    "{v} {k}"
                );
            }
        }
    }
}

#[test]
fn a_tangent_step_past_the_rows_range_mirrors_in_steps() {
    let s = surface(None);
    let rows = SideRows::of(&s, Boundary::UMax).unwrap();
    assert_eq!(rows.range().unwrap(), 1.0);
    let Growth::Grown(x) = rows.grown(ExactContinuity::Tangent, 2.5).unwrap() else {
        panic!()
    };
    assert_eq!(
        *x.surface.knot_vector(ParamAxis::U).knots().last().unwrap(),
        3.5
    );
    // a prefix family: the shorter extension is the longer one's start
    let short = grown(&s, Boundary::UMax, ExactContinuity::Tangent, 0.9).surface;
    for u in [1.1, 1.5, 1.9] {
        let (a, b) = (
            short.point([u, 0.4], BELOW).unwrap(),
            x.surface.point([u, 0.4], BELOW).unwrap(),
        );
        assert!(dist(a, b) < 1e-9, "{u}");
    }
}

#[test]
fn a_low_side_is_the_high_side_of_the_surface_turned() {
    let s = rational();
    for how in [
        ExactContinuity::Tangent,
        ExactContinuity::Curvature,
        ExactContinuity::Ruled,
    ] {
        let low = grown(&s, Boundary::UMin, how, 0.3).surface;
        let turned = s.reversed(ParamAxis::U);
        let high = grown(&turned, Boundary::UMax, how, 0.3).surface;
        assert_eq!(low, high.reversed(ParamAxis::U), "{how:?}");
        let vlow = grown(&s, Boundary::VMin, how, 0.3).surface;
        let vhigh = grown(
            &s.swapped().reversed(ParamAxis::U),
            Boundary::UMax,
            how,
            0.3,
        );
        assert_eq!(
            vlow,
            vhigh.surface.reversed(ParamAxis::U).swapped(),
            "{how:?}"
        );
        assert_eq!(vlow.knot_vector(ParamAxis::V).knots()[0], -0.3);
    }
}

#[test]
fn natural_is_the_surface_continued() {
    let s = rational();
    let x = grown(&s, Boundary::VMax, ExactContinuity::Natural, 0.25);
    assert!(x.extension > 0.0 && x.extension < 1e-12, "{}", x.extension);
    let d = s.domain();
    let want = s
        .extended(scx_num::extent2d::Extent2d::from_intervals(
            d.x_interval(),
            scx_num::extent1d::Extent1d::new(0.0, 1.25).unwrap(),
        ))
        .unwrap();
    assert_eq!(x.surface, want);
}

#[test]
fn ruled_past_the_rows_reach_is_the_product_form() {
    // end weight ratios that differ along the side
    let s = surface(Some(&|i, j| {
        if i == 3 { 1.0 + 0.5 * j as f64 } else { 1.0 }
    }));
    let rows = SideRows::of(&s, Boundary::UMax).unwrap();
    assert!(rows.has_product_form());
    assert!(
        !SideRows::of(&surface(None), Boundary::UMax)
            .unwrap()
            .has_product_form()
    );
    let Growth::Grown(x) = rows.ruled_product(2.0).unwrap() else {
        panic!()
    };
    assert!(x.source > 0.0 && x.source < 1e-12, "{}", x.source);
    let r = &x.surface;
    assert_eq!(r.knot_vector(ParamAxis::V).degree(), 4);
    // the same surface over the source's box, C1 across, straight past it
    for v in [0.0, 0.3, 0.5, 0.8, 1.0] {
        for u in [0.0, 0.4, 0.9, 1.0] {
            let (a, b) = (
                s.point([u, v], BELOW).unwrap(),
                r.point([u, v], BELOW).unwrap(),
            );
            assert!(dist(a, b) < 1e-12, "{u} {v}");
        }
        let [lo, hi] = sides(r, 1.0, v);
        assert!(
            dist(lo[1], hi[1]) < 1e-9 * (1.0 + dist(lo[1], [0.0; 3])),
            "{v}"
        );
        let mid = r.point([2.0, v], BELOW).unwrap();
        let end = r.point([3.0, v], BELOW).unwrap();
        // equally spaced along the end tangent
        let want = [
            lo[0][0] + 2.0 * (mid[0] - lo[0][0]),
            lo[0][1] + 2.0 * (mid[1] - lo[0][1]),
            lo[0][2] + 2.0 * (mid[2] - lo[0][2]),
        ];
        assert!(dist(end, want) < 1e-9, "{v}");
    }
}

#[test]
fn steps_not_positive_or_below_the_least_step_are_refused() {
    let s = surface(None);
    let rows = SideRows::of(&s, Boundary::UMax).unwrap();
    let least = rows.least_step().unwrap();
    assert!(least > 0.0);
    let cause = |e: f64| match rows.grown(ExactContinuity::Tangent, e) {
        Err(NurbsSurfaceError::Extension { cause, .. }) => cause,
        other => panic!("{other:?}"),
    };
    assert_eq!(cause(-1.0), ExtendCause::NotPositive { step: -1.0 });
    assert!(matches!(cause(f64::NAN), ExtendCause::NotPositive { .. }));
    assert_eq!(
        cause(least / 2.0),
        ExtendCause::BelowLeastStep {
            step: least / 2.0,
            least
        }
    );
    assert!(matches!(
        rows.grown(ExactContinuity::Tangent, least),
        Ok(Growth::Grown(_))
    ));
}

#[test]
fn an_unclamped_side_is_refused() {
    let u = kv(1, &[-1.0, 0.0, 1.0, 2.0]);
    let v = kv(1, &[0.0, 0.0, 1.0, 1.0]);
    let pts = vec![
        [0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
    ];
    let s = NurbsSurface::new(u, v, Net::new(2, 2, pts).unwrap(), None).unwrap();
    assert!(matches!(
        SideRows::of(&s, Boundary::UMax),
        Err(NurbsSurfaceError::Extension {
            cause: ExtendCause::NotClamped,
            ..
        })
    ));
}
