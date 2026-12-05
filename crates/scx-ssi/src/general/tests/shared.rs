// Written for solidcorex. Apache-2.0.
//! Two patches on one basis whose rims are shared (research 73 §36, row `SM6f`).

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{About, EnclosureCause, Net, NurbsSurface, NurbsSurfaceError};
use scx_surface::Surface;

use super::super::shared::{shared_rims, slope};
use super::super::{End, Ends, Rim};
use super::{run, zone};

/// A biquadratic Bézier patch over `[0, 1]^2`: an arched sheet (`z` down to `-0.6` in the
/// middle row), its centre control point moved by `centre`.
fn patch(centre: [f64; 3], corner: f64) -> (Surface, Extent2d) {
    let kv = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let mut pts = Vec::new();
    for i in 0..3_u32 {
        for j in 0..3_u32 {
            let (x, y) = (f64::from(i) - 1.0, f64::from(j) - 1.0);
            let z = if i == 1 { -0.6 } else { 0.0 };
            pts.push([x, y, z]);
        }
    }
    if let Some(c) = pts.get_mut(4) {
        *c = [c[0] + centre[0], c[1] + centre[1], c[2] + centre[2]];
    }
    if let Some(c) = pts.first_mut() {
        c[2] += corner;
    }
    let n = NurbsSurface::new(kv(), kv(), Net::new(3, 3, pts).unwrap(), None).unwrap();
    (
        Surface::Nurbs(Arc::new(n)),
        Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap(),
    )
}

fn tol() -> f64 {
    zone().mm()
}

/// The dome over the sheet meets it along the four rims alone: each answered once, from
/// corner to corner, on the first patch's rim exactly, and the same set in either order.
#[test]
fn patches_sharing_their_rims_meet_along_the_rims() {
    let dome = patch([0.1, 0.2, -0.8], 0.0);
    let sheet = patch([0.0; 3], 0.0);
    let mut ends = Vec::new();
    for pair in [[dome.clone(), sheet.clone()], [sheet, dome]] {
        let mut budget = Budget::unlimited();
        let t = run(&pair, &mut budget, &Stop::new()).unwrap();
        assert_eq!(t.branches.len(), 4);
        assert!(t.nodes.is_empty() && t.touches.is_empty());
        let mut these = Vec::new();
        for b in &t.branches {
            assert_eq!(
                b.ends,
                Ends::Open {
                    start: End::Rim(Rim::Both),
                    end: End::Rim(Rim::Both)
                }
            );
            assert!(b.certificate.curve.to_surfaces().mm() <= tol());
            let (lo, hi) = (b.curve.knots()[0], *b.curve.knots().last().unwrap());
            let at = |t: f64| b.curve.point(t, Approach::Above).unwrap();
            for k in 0..=16 {
                let t = lo + (hi - lo) * f64::from(k) / 16.0;
                let p = at(t);
                // On a rim of the sheet's net: `x = ±1` with `z` on the arch, or `y = ±1`.
                let on_x = (p[0].abs() - 1.0).abs() < 1e-12 && p[2].abs() < 1e-12;
                let on_y = (p[1].abs() - 1.0).abs() < 1e-12;
                assert!(on_x || on_y, "{p:?} is on no rim");
            }
            let mut e = [at(lo), at(hi)];
            e.sort_unstable_by(|p, q| p.partial_cmp(q).unwrap());
            these.push(e);
        }
        these.sort_unstable_by(|p, q| p.partial_cmp(q).unwrap());
        ends.push(these);
    }
    for (p, q) in ends[0].iter().zip(&ends[1]) {
        for (a, b) in p.iter().zip(q) {
            assert!(a.iter().zip(b).all(|(x, y)| (x - y).abs() < 1e-12));
        }
    }
}

/// A difference along the sheet's tangent plane at the centre (the dome slid sideways,
/// not raised) does not keep one side of the normal: the proof does not close, and the
/// pair is left to the survey.
#[test]
fn a_difference_along_the_tangent_plane_is_left_to_the_survey() {
    let slid = patch([0.3, 0.0, 0.0], 0.0);
    let sheet = patch([0.0; 3], 0.0);
    let mut budget = Budget::unlimited();
    let out = shared_rims(
        [&slid.0, &sheet.0],
        [&slid.1, &sheet.1],
        tol(),
        false,
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    assert!(out.is_none());
}

/// Rims more than `tol / 8` apart are not shared: no answer from the rims.
#[test]
fn rims_apart_by_more_than_an_eighth_of_the_tolerance_are_not_shared() {
    let dome = patch([0.1, 0.2, -0.8], 0.25 * tol());
    let sheet = patch([0.0; 3], 0.0);
    let mut budget = Budget::unlimited();
    let out = shared_rims(
        [&dome.0, &sheet.0],
        [&dome.1, &sheet.1],
        tol(),
        false,
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    assert!(out.is_none());
    assert_eq!(budget.used(), 0);
}

/// A rational patch whose weights the interval form cannot prove positive over the whole box
/// (weights of 1e-3 inside and 1 at the ends, degree 7 across): the slope is still bounded, by halves of
/// the box (row PF907), and holds the partials at every point of a grid.
#[test]
fn a_slope_is_bounded_where_the_whole_box_cannot_prove_the_weights() {
    let ku = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let kv = KnotVector::new(7, [0.0; 8].into_iter().chain([1.0; 8]).collect()).unwrap();
    let (mut pts, mut ws) = (Vec::new(), Vec::new());
    for i in 0..2_u32 {
        for j in 0..8_u32 {
            let (x, y) = (f64::from(i), f64::from(j) / 7.0);
            pts.push([x, y, y * y]);
            ws.push(if j == 0 || j == 7 { 1.0 } else { 1e-3 });
        }
    }
    let n = NurbsSurface::new(
        ku,
        kv,
        Net::new(2, 8, pts).unwrap(),
        Some(Net::new(2, 8, ws).unwrap()),
    )
    .unwrap();
    let d = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let whole = [Ivl::new(0.0, 1.0), Ivl::new(0.0, 1.0)];
    assert!(matches!(
        n.partials_over::<1>(whole, 0, About::Middle),
        Err(NurbsSurfaceError::Enclosure(
            EnclosureCause::WeightsNotPositive { .. }
        ))
    ));
    let bound = slope(&n, &d).unwrap();
    let s = Surface::Nurbs(Arc::new(n));
    for i in 0..=16 {
        for j in 0..=16 {
            let uv = d.evaluate(f64::from(i) / 16.0, f64::from(j) / 16.0);
            let jet = s.jet::<1>(uv, [Approach::Above; 2]);
            let len = |v: Option<scx_num::vector3d::Vec3>| v.unwrap().length();
            assert!(len(jet.get(1, 0)) + len(jet.get(0, 1)) <= bound);
        }
    }
}
