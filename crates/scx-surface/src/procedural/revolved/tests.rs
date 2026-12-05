// Written for solidcorex. Apache-2.0.
//! The revolved offset against closed forms: a sphere's meridian grown and shrunk (`r + d`,
//! square at the poles), an oblate spheroid's meridian against the exact normal offset of
//! the ellipse, a NURBS ball's net read as a revolution and offset to the ball of `r + d`;
//! and the typed refusals (a fold past the radius of curvature, a cone's apex, a generator
//! off its half-plane, a net that is not a revolution).

use core::f64::consts::FRAC_1_SQRT_2 as H;
use std::sync::Arc;

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};

use super::*;
use crate::Surface;
use crate::procedural::{Definition, Procedural, Revolution};

/// Loose, so the debug build's fits stay short.
const AIM: f64 = 1e-4;

/// The half meridian of an ellipse of semi-axes `a` (radial, along x) and `c` (along z),
/// south pole to north pole: two rational quarters.
fn half_ellipse(a: f64, c: f64) -> NurbsCurve<3> {
    NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]).unwrap(),
        vec![
            [0.0, 0.0, -c],
            [a, 0.0, -c],
            [a, 0.0, 0.0],
            [a, 0.0, c],
            [0.0, 0.0, c],
        ],
        Some(vec![1.0, H, 1.0, H, 1.0]),
    )
    .unwrap()
}

fn revolution(g: &NurbsCurve<3>) -> Surface {
    let r = Revolution::new(
        &Curve::Nurbs(Arc::new(g.clone())),
        Extent1d::new(0.0, 1.0).unwrap(),
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap();
    Surface::Procedural(Arc::new(
        Procedural::new(Definition::Revolution(r)).unwrap(),
    ))
}

fn offset(s: &Surface, d: f64) -> Result<Option<RevolvedOffset>, RevolvedError> {
    let mut budget = Budget::new(50_000_000);
    offset_revolved(s, d, AIM, &mut budget, &Stop::new())
}

fn samples() -> impl Iterator<Item = f64> {
    (0..=64).map(|k| f64::from(k) / 64.0)
}

/// The point at `v` of the meridian, and its exact offset by `d` along the ellipse's outward
/// normal.
fn ellipse_offset(g: &NurbsCurve<3>, a: f64, c: f64, v: f64, d: f64) -> Point3 {
    let p = Point3::from_array(g.point_over(v, Approach::Above));
    let grad = Vec3::new(p.x / (a * a), 0.0, p.z / (c * c));
    p + grad * (d / grad.length())
}

#[test]
fn sphere_grows_and_shrinks_to_concentric_spheres() {
    let g = half_ellipse(2.0, 2.0);
    let s = revolution(&g);
    for d in [1.0, -0.5, 1.5] {
        let off = offset(&s, d).unwrap().unwrap();
        assert!(off.bound <= AIM, "{}", off.bound);
        let tol = off.bound + 1e-12;
        for v in samples() {
            for u in [0.0, 0.3, 0.71] {
                let p = off.surface.point(Point2::new(u, v));
                let r = p.to_vec().length();
                assert!((r - (2.0 + d)).abs() <= tol, "d {d} at ({u}, {v}): {r}");
            }
        }
        // The poles are on the axis exactly, the meridian square to it there.
        for v in [0.0, 1.0] {
            let p = off.meridian.point_over(v, Approach::Above);
            assert_eq!((p[0], p[1]), (0.0, 0.0), "pole at {v}");
            assert!((p[2].abs() - (2.0 + d)).abs() <= tol);
        }
        assert!(matches!(off.surface, Surface::Procedural(_)));
    }
}

#[test]
fn oblate_spheroid_meridian_is_the_exact_offset() {
    let (a, c) = (6.0, 3.0);
    let g = half_ellipse(a, c);
    let s = revolution(&g);
    // The least radius of curvature is c^2/a = 1.5: grown by 1 and shrunk by 1 both hold.
    for d in [1.0, -1.0] {
        let off = offset(&s, d).unwrap().unwrap();
        let tol = off.bound + 1e-12;
        for v in samples() {
            let want = ellipse_offset(&g, a, c, v, d);
            let got = Point3::from_array(off.meridian.point_over(v, Approach::Above));
            assert!(
                (got - want).length() <= tol,
                "d {d} at {v}: {got:?} vs {want:?}"
            );
            // The surface at the seam is the meridian; elsewhere, its turn about the axis.
            let p = off.surface.point(Point2::new(0.37, v));
            let radial = (p.x * p.x + p.y * p.y).sqrt();
            assert!((radial - want.x).abs() <= tol && (p.z - want.z).abs() <= tol);
        }
    }
}

#[test]
fn fold_past_the_radius_of_curvature_is_refused() {
    let g = half_ellipse(6.0, 3.0);
    let s = revolution(&g);
    // Shrunk by 2 > 1.5 the meridian folds at the rim.
    let e = offset(&s, -2.0).unwrap_err();
    assert!(matches!(e, RevolvedError::Fold { .. }), "{e:?}");
    assert_eq!(e.kind(), ErrorKind::Refused);
    // A sphere shrunk past its centre folds everywhere: a collapse, its radius 2 at most.
    let e = offset(&revolution(&half_ellipse(2.0, 2.0)), -3.0).unwrap_err();
    let RevolvedError::Collapses { radius } = e else {
        panic!("{e:?}");
    };
    assert!((2.0 - 1e-9..3.0).contains(&radius), "{radius}");
    assert_eq!(e.kind(), ErrorKind::Refused);
}

/// The pin's WR-567 (`SurfOfRevolution` `OffsetCollapses`) against the closed form: a
/// sphere's meridian has radius of curvature `r` everywhere, so its offset by `d` collapses
/// everywhere exactly when `|d| + tol >= r` inward; an oblate spheroid's meridian (semi-axes
/// 6 and 3) has radii of curvature from `c^2 / a = 1.5` at the rim to `a^2 / c = 12` at the
/// poles, so it collapses everywhere only past 12, and a fold short of that is no collapse.
#[test]
fn an_offset_past_every_centre_of_curvature_collapses_everywhere() {
    let stop = Stop::new();
    let whole = |s: &Surface, d: f64, tol: f64| {
        let mut budget = Budget::new(1_000_000);
        collapses_everywhere(s, d, tol, &mut budget, &stop).unwrap()
    };
    let ball = revolution(&half_ellipse(2.0, 2.0));
    for d in [-2.5, -3.0, -40.0] {
        let r = whole(&ball, d, 1e-7).unwrap();
        assert!((2.0 - 1e-9..-d).contains(&r), "d {d}: {r}");
    }
    // At the radius itself the widening by the tolerance decides it: 1e-1 is proved, while
    // 1e-7 is within the enclosures' width and stays undecided, so no collapse is claimed.
    assert!(whole(&ball, -2.0, 1e-1).is_some());
    assert_eq!(whole(&ball, -2.0, 1e-7), None);
    for d in [-2.0 + 1e-6, -1.0, 0.0, 1.0, 3.0] {
        assert_eq!(whole(&ball, d, 1e-7), None, "d {d}");
    }
    let oblate = revolution(&half_ellipse(6.0, 3.0));
    for d in [-2.0, -11.0, 2.0] {
        assert_eq!(whole(&oblate, d, 1e-7), None, "d {d}");
    }
    let r = whole(&oblate, -12.5, 1e-7).unwrap();
    assert!((12.0 - 1e-9..12.5).contains(&r), "{r}");
    // A surface that is no revolution has no such collapse.
    let plane = Surface::Plane(crate::Plane::new(scx_num::frame::Frame::WORLD));
    assert_eq!(whole(&plane, -1.0, 1e-7), None);
}

#[test]
fn cone_apex_is_refused() {
    let g = NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        vec![[0.0, 0.0, 2.0], [1.0, 0.0, 0.0]],
        None,
    )
    .unwrap();
    let e = offset(&revolution(&g), 0.5).unwrap_err();
    assert_eq!(e, RevolvedError::Apex { at: 0.0 });
    assert_eq!(e.kind(), ErrorKind::Unsupported);
}

#[test]
fn generator_off_its_half_plane_is_refused() {
    let g = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[1.0, 0.0, 0.0], [2.0, 1.0, 1.0], [1.0, 0.0, 2.0]],
        None,
    )
    .unwrap();
    let e = offset(&revolution(&g), 0.1).unwrap_err();
    assert_eq!(e, RevolvedError::OffPlane);
}

/// The ball of radius `r` as a 9 x 5 rational biquadratic net (Piegl and Tiller §8.5): rows
/// the circle about z, columns the half meridian.
fn nurbs_ball(r: f64, skew: f64) -> NurbsSurface<3> {
    let circle = [
        (1.0, 0.0, 1.0),
        (1.0, 1.0, H),
        (0.0, 1.0, 1.0),
        (-1.0, 1.0, H),
        (-1.0, 0.0, 1.0),
        (-1.0, -1.0, H),
        (0.0, -1.0, 1.0),
        (1.0, -1.0, H),
        (1.0, 0.0, 1.0),
    ];
    let meridian = [
        (0.0, -r, 1.0),
        (r, -r, H),
        (r, 0.0, 1.0),
        (r, r, H),
        (0.0, r, 1.0),
    ];
    let mut pts = Vec::new();
    let mut ws = Vec::new();
    for &(cx, cy, cw) in &circle {
        for &(mx, mz, mw) in &meridian {
            pts.push([cx * mx, cy * mx + skew * mz * cx, mz]);
            ws.push(cw * mw);
        }
    }
    NurbsSurface::new(
        KnotVector::new(
            2,
            vec![
                0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
            ],
        )
        .unwrap(),
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]).unwrap(),
        Net::new(9, 5, pts).unwrap(),
        Some(Net::new(9, 5, ws).unwrap()),
    )
    .unwrap()
}

#[test]
fn nurbs_ball_offsets_to_the_ball_of_r_plus_d() {
    let ball = Surface::Nurbs(Arc::new(nurbs_ball(5.0, 0.0)));
    for d in [2.0, -1.0] {
        let off = offset(&ball, d).unwrap().unwrap();
        assert!(matches!(off.surface, Surface::Nurbs(_)));
        let tol = off.bound + 1e-12;
        for v in samples() {
            for u in [0.0, 0.1, 0.4, 0.66, 0.9] {
                let p = off.surface.point(Point2::new(u, v));
                let r = p.to_vec().length();
                assert!((r - (5.0 + d)).abs() <= tol, "d {d} at ({u}, {v}): {r}");
            }
        }
    }
}

#[test]
fn a_net_that_is_not_a_revolution_is_not_read_as_one() {
    // The columns sheared off the axis: not a revolution's net.
    let sheared = Surface::Nurbs(Arc::new(nurbs_ball(5.0, 0.01)));
    assert!(offset(&sheared, 1.0).unwrap().is_none());
}
