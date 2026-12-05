// Written for solidcorex. Apache-2.0.
//! Truth tests for [`NurbsSurface::seam_moved`] (the pin's `surface::spline_seam::spline_seam_at`,
//! its two tests ported, and a rational cylinder): the moved surface is the input's point set,
//! its parameter starting at the new seam and running once round, the new seam closed exactly.
//! A creased seam and an open net are not moved; a seam at or past the domain's ends is no move.

#![allow(
    missing_docs,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic
)]

use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface, NurbsSurfaceError, ParamAxis};

type P = [f64; 3];

const BELOW: [Approach; 2] = [Approach::Below, Approach::Below];

fn kv(degree: usize, knots: &[f64]) -> KnotVector {
    KnotVector::new(degree, knots.to_vec()).unwrap()
}

/// A tensor surface: `rows` along u, each a list of points along v.
fn surface(
    u: KnotVector,
    v: KnotVector,
    rows: &[Vec<P>],
    w: Option<&[Vec<f64>]>,
) -> NurbsSurface<3> {
    let (r, c) = (rows.len(), rows[0].len());
    let pts = Net::new(r, c, rows.concat()).unwrap();
    let w = w.map(|w| Net::new(r, c, w.concat()).unwrap());
    NurbsSurface::new(u, v, pts, w).unwrap()
}

/// The pin's test surface: a closed cubic outline of four Bezier spans, C1 at its seam,
/// extruded 1 along z (u round the outline over `[0, 4]`, v up).
fn outline_rows() -> Vec<Vec<P>> {
    let pts = [
        (2.0, 0.0),
        (2.0, 1.0),
        (1.0, 2.0),
        (0.0, 2.0),
        (-1.0, 2.0),
        (-2.0, 1.0),
        (-2.0, 0.0),
        (-2.0, -1.0),
        (-1.0, -2.0),
        (0.0, -2.0),
        (1.0, -2.0),
        (2.0, -1.0),
        (2.0, 0.0),
    ];
    pts.iter()
        .map(|&(x, y)| vec![[x, y, 0.0], [x, y, 1.0]])
        .collect()
}

const OUTLINE_U: [f64; 17] = [
    0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 3.0, 3.0, 3.0, 4.0, 4.0, 4.0, 4.0,
];

fn outline(rows: &[Vec<P>]) -> NurbsSurface<3> {
    surface(kv(3, &OUTLINE_U), kv(1, &[0.0, 0.0, 1.0, 1.0]), rows, None)
}

fn at(s: &NurbsSurface<3>, u: f64, v: f64) -> P {
    s.point([u, v], BELOW).unwrap()
}

fn dist(a: P, b: P) -> f64 {
    let d = [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
}

#[test]
fn a_closed_spline_surfaces_seam_moves_and_its_points_stay() {
    let s = outline(&outline_rows());
    let turned = s.seam_moved(ParamAxis::U, 1.5).unwrap();
    // over [1.5, 5.5]: the old domain from 1.5 on, then the period again up to 1.5
    let knots = turned.knot_vector(ParamAxis::U).knots();
    assert_eq!(knots.first(), Some(&1.5));
    assert_eq!(knots.last(), Some(&5.5));
    assert_eq!(turned.period(ParamAxis::U), Some(4.0));
    for i in 0..=40 {
        let u = 1.5 + 4.0 * f64::from(i) / 40.0;
        let back = if u > 4.0 { u - 4.0 } else { u };
        for v in [0.0, 0.3, 1.0] {
            let (a, b) = (at(&turned, u, v), at(&s, back, v));
            assert!(dist(a, b) < 1e-12, "{u} {v}: {a:?} {b:?}");
        }
    }
    // closed at the new seam exactly
    assert_eq!(at(&turned, 1.5, 0.5), at(&turned, 5.5, 0.5));
}

#[test]
fn a_seam_that_is_a_crease_or_open_is_not_moved() {
    let s = outline(&outline_rows());
    // the leg after the seam turned: closed, not G1
    let mut rows = outline_rows();
    rows[1] = vec![[3.0, 1.0, 0.0], [3.0, 1.0, 1.0]];
    let creased = outline(&rows);
    assert!(matches!(
        creased.seam_moved(ParamAxis::U, 1.5),
        Err(NurbsSurfaceError::SeamCrease { axis: ParamAxis::U })
    ));
    rows[0][0] = [2.0, -0.1, 0.0];
    let open = outline(&rows);
    assert!(matches!(
        open.seam_moved(ParamAxis::U, 1.5),
        Err(NurbsSurfaceError::NotClosed { axis: ParamAxis::U })
    ));
    // open across v: a straight extrusion does not close up the axis
    assert!(matches!(
        s.seam_moved(ParamAxis::V, 0.5),
        Err(NurbsSurfaceError::NotClosed { axis: ParamAxis::V })
    ));
    // at or past the ends
    for t in [0.0, 4.0, -1.0, 5.0] {
        assert!(
            matches!(
                s.seam_moved(ParamAxis::U, t),
                Err(NurbsSurfaceError::Edit { .. })
            ),
            "{t}"
        );
    }
}

/// The nine-point rational circle of radius `r` about the z axis at height `z`.
fn circle(r: f64, z: f64) -> (Vec<P>, Vec<f64>) {
    let h = core::f64::consts::FRAC_1_SQRT_2;
    let xy = [
        (1.0, 0.0),
        (1.0, 1.0),
        (0.0, 1.0),
        (-1.0, 1.0),
        (-1.0, 0.0),
        (-1.0, -1.0),
        (0.0, -1.0),
        (1.0, -1.0),
        (1.0, 0.0),
    ];
    let pts = xy.iter().map(|&(x, y)| [r * x, r * y, z]).collect();
    let w = (0..9).map(|i| if i % 2 == 1 { h } else { 1.0 }).collect();
    (pts, w)
}

/// A rational cylinder of radius 3 and height 2, round the z axis in u over `[0, 1]`.
fn cylinder() -> NurbsSurface<3> {
    let (bottom, w) = circle(3.0, 0.0);
    let (top, _) = circle(3.0, 2.0);
    let rows: Vec<Vec<P>> = bottom.iter().zip(&top).map(|(a, b)| vec![*a, *b]).collect();
    let ws: Vec<Vec<f64>> = w.iter().map(|&x| vec![x, x]).collect();
    surface(
        kv(
            2,
            &[
                0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
            ],
        ),
        kv(1, &[0.0, 0.0, 1.0, 1.0]),
        &rows,
        Some(&ws),
    )
}

#[test]
fn a_rational_cylinders_seam_moves_inside_a_span_either_way_round() {
    let s = cylinder();
    let t = 0.3;
    for (axis, moved) in [
        (ParamAxis::U, s.seam_moved(ParamAxis::U, t).unwrap()),
        (
            ParamAxis::V,
            s.swapped().seam_moved(ParamAxis::V, t).unwrap().swapped(),
        ),
    ] {
        assert!(moved.is_rational(), "{axis}");
        // The seam where `t + 1` is exact, an ulp of it away: the domain's length is the period.
        let (lo, hi) = moved.knot_vector(ParamAxis::U).ends();
        assert!(
            (lo - t).abs() <= 1e-15 && hi - lo == 1.0,
            "{axis}: {lo} {hi}"
        );
        assert_eq!(moved.period(ParamAxis::U), Some(1.0), "{axis}");
        for i in 0..=64 {
            let u = lo + f64::from(i) / 64.0;
            let back = if u > 1.0 { u - 1.0 } else { u };
            for v in [0.0, 0.7, 1.0] {
                let (a, b) = (at(&moved, u, v), at(&s, back, v));
                // on the cylinder, at the input's point
                let r = (a[0] * a[0] + a[1] * a[1]).sqrt();
                assert!((r - 3.0).abs() < 1e-13, "{axis} {u} {v}: r {r}");
                assert!((a[2] - 2.0 * v).abs() < 1e-13, "{axis} {u} {v}");
                assert!(dist(a, b) < 1e-13, "{axis} {u} {v}: {a:?} {b:?}");
            }
        }
        assert_eq!(at(&moved, lo, 0.4), at(&moved, hi, 0.4), "{axis}");
    }
}
