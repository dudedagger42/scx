// Written for solidcorex. Apache-2.0.
//! A NURBS curve against a NURBS surface through [`intersect_curve`] (research 80 BO23g):
//! the curve's Bézier pieces against the surface's Bézier patches, judged against closed
//! forms and invariants:
//! - NURBS lines (one span and several) through the exact rational sphere meet it twice, each
//!   at `|p - c| = r` and at the `t` the quadratic gives, the same bits under any budget that
//!   lets the search finish, and the same places as the analytic line's;
//! - the exact rational circle crossing the rational sphere gives its two closed-form points;
//! - a NURBS line tangent to the rational cylinder gives one tangent at the touching point;
//! - a NURBS line along a ruling of a bilinear patch is one overlap, clipped by the patch;
//! - a cubic spline across a biquadratic plane crosses it at each root of its height, across
//!   the knots of both;
//! - the budget and the stop end the search with their errors.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic
)]

use core::f64::consts::FRAC_1_SQRT_2;
use std::sync::Arc;

use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{
    Contact, CurveSurfaceHit, Cylinder, Sphere, Surface, SurfaceError, intersect_curve,
    intersect_curve_ranged,
};

const TOL: f64 = 1e-6;

fn zone() -> Resolution {
    Resolution::new(Length::from_mm(TOL)).unwrap()
}

fn bounds(s: &Surface, v_far: f64) -> Extent2d {
    let side = |d: ParamDomain| match d {
        ParamDomain::Periodic { period, base, .. } => (base, base + period),
        ParamDomain::Bounded(e) => (e.min(), e.max()),
        _ => (-v_far, v_far),
    };
    let d = s.domain();
    let (u, v) = (side(d.u), side(d.v));
    Extent2d::from_bounds(u.0, v.0, u.1, v.1).unwrap()
}

/// The exact rational sphere of radius `r` about `c`, over its whole domain.
fn sphere(c: Point3, r: f64) -> (Surface, Extent2d) {
    let f = Frame::new(c, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let s: Surface = Sphere::new(f, Length::from_mm(r), Sense::Forward)
        .unwrap()
        .into();
    let se = bounds(&s, 0.0);
    (Surface::from(s.to_nurbs(&se).unwrap()), se)
}

fn nurbs(degree: usize, knots: Vec<f64>, points: Vec<[f64; 3]>, w: Option<Vec<f64>>) -> Curve {
    let k = KnotVector::new(degree, knots).unwrap();
    Curve::Nurbs(Arc::new(NurbsCurve::new(k, points, w).unwrap()))
}

/// The segment from `a` to `b` as a NURBS curve of degree 1 over `spans` equal spans on
/// `[0, 1]`: affine in its parameter, `a + t (b - a)`.
fn nurbs_segment(a: [f64; 3], b: [f64; 3], spans: usize) -> Curve {
    let at = |t: f64| [0, 1, 2].map(|k| a[k] + t * (b[k] - a[k]));
    let mut knots = vec![0.0];
    knots.extend((0..=spans).map(|i| i as f64 / spans as f64));
    knots.push(1.0);
    let points = (0..=spans).map(|i| at(i as f64 / spans as f64)).collect();
    nurbs(1, knots, points, None)
}

fn domain(c: &Curve) -> Extent1d {
    let Curve::Nurbs(n) = c else { panic!() };
    n.domain()
}

fn hits(c: &Curve, s: &Surface, se: &Extent2d) -> Result<Vec<CurveSurfaceHit>, SurfaceError> {
    intersect_curve(
        c,
        &domain(c),
        s,
        se,
        zone(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

fn points(h: &[CurveSurfaceHit]) -> Vec<(f64, Point3, Contact)> {
    h.iter()
        .map(|h| match h {
            CurveSurfaceHit::Point {
                t, point, contact, ..
            } => (*t, *point, *contact),
            CurveSurfaceHit::Overlap { t } => panic!("an overlap {t:?} in {h:?}"),
        })
        .collect()
}

/// The two `t` at which `a + t (b - a)` meets the sphere, from the quadratic.
fn roots(a: [f64; 3], b: [f64; 3], c: Point3, r: f64) -> [f64; 2] {
    let d = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
    let q = [a[0] - c.x, a[1] - c.y, a[2] - c.z];
    let qa = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
    let qb = 2.0 * (q[0] * d[0] + q[1] * d[1] + q[2] * d[2]);
    let qc = q[0] * q[0] + q[1] * q[1] + q[2] * q[2] - r * r;
    let s = (qb * qb - 4.0 * qa * qc).sqrt();
    [(-qb - s) / (2.0 * qa), (-qb + s) / (2.0 * qa)]
}

#[test]
fn nurbs_lines_through_the_sphere_meet_it_at_the_radius() {
    let (c, r) = (Point3::new(0.3, -0.2, 0.1), 2.0);
    let (s, se) = sphere(c, r);
    for (i, (a, b)) in [
        ([-3.0, 0.1, 0.2], [3.0, 0.4, 0.5]),
        ([0.3, -4.0, -0.6], [0.5, 3.5, 1.1]),
        // through the seam and the equator's knot line
        ([-3.0, -0.2, 0.1], [3.0, -0.2, 0.1]),
        ([0.2, 0.1, -3.5], [0.6, -0.4, 2.9]),
    ]
    .into_iter()
    .enumerate()
    {
        let want = roots(a, b, c, r);
        for spans in [1, 3, 7] {
            let cv = nurbs_segment(a, b, spans);
            let got = points(&hits(&cv, &s, &se).unwrap());
            assert_eq!(got.len(), 2, "{i} {spans}: {got:?}");
            let len = Vec3::new(b[0] - a[0], b[1] - a[1], b[2] - a[2]).length();
            for ((t, p, contact), w) in got.iter().zip(want) {
                assert_eq!(*contact, Contact::Crossing, "{i} {spans}");
                assert!((t - w).abs() * len <= 4.0 * TOL, "{i} {spans}: {t} vs {w}");
                assert!((p.distance(c) - r).abs() <= 4.0 * TOL, "{i} {spans}: {p:?}");
            }
            // The analytic line over the same points finds the same places.
            let l: Curve = Line::new(
                Point3::new(a[0], a[1], a[2]),
                Vec3::new(b[0] - a[0], b[1] - a[1], b[2] - a[2]),
            )
            .unwrap()
            .into();
            let lh = intersect_curve(
                &l,
                &Extent1d::new(0.0, 1.0).unwrap(),
                &s,
                &se,
                zone(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            let lp = points(&lh);
            assert_eq!(lp.len(), 2);
            for ((_, p, _), (_, q, _)) in got.iter().zip(&lp) {
                assert!(p.distance(*q) <= 4.0 * TOL, "{i} {spans}: {p:?} vs {q:?}");
            }
        }
    }
    // The same bits under any budget that lets it finish; one unit short is exhausted.
    let cv = nurbs_segment([-3.0, 0.1, 0.2], [3.0, 0.4, 0.5], 3);
    let ce = domain(&cv);
    let mut free = Budget::unlimited();
    let want = intersect_curve(&cv, &ce, &s, &se, zone(), &mut free, &Stop::new()).unwrap();
    let used = free.used();
    for limit in [used, used + 1, 10 * used] {
        let mut b = Budget::new(limit);
        let got = intersect_curve(&cv, &ce, &s, &se, zone(), &mut b, &Stop::new()).unwrap();
        assert_eq!(got, want);
    }
    let e = intersect_curve(
        &cv,
        &ce,
        &s,
        &se,
        zone(),
        &mut Budget::new(used - 1),
        &Stop::new(),
    )
    .unwrap_err();
    assert!(matches!(e, SurfaceError::Exhausted(_)), "{e:?}");
    let stop = Stop::new();
    stop.set();
    let e =
        intersect_curve(&cv, &ce, &s, &se, zone(), &mut Budget::unlimited(), &stop).unwrap_err();
    assert_eq!(e, SurfaceError::Stopped);
}

/// The exact NURBS circle of radius `r` about `o` in the plane spanned by `a` and `b` (unit,
/// orthogonal): quarter spans.
fn nurbs_circle(o: [f64; 3], a: [f64; 3], b: [f64; 3], r: f64) -> Curve {
    let at = |x: f64, y: f64| [0, 1, 2].map(|k| o[k] + r * (x * a[k] + y * b[k]));
    let points = vec![
        at(1.0, 0.0),
        at(1.0, 1.0),
        at(0.0, 1.0),
        at(-1.0, 1.0),
        at(-1.0, 0.0),
        at(-1.0, -1.0),
        at(0.0, -1.0),
        at(1.0, -1.0),
        at(1.0, 0.0),
    ];
    let h = FRAC_1_SQRT_2;
    let knots = vec![
        0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
    ];
    nurbs(
        2,
        knots,
        points,
        Some(vec![1.0, h, 1.0, h, 1.0, h, 1.0, h, 1.0]),
    )
}

#[test]
fn a_nurbs_circle_crosses_the_sphere_twice() {
    let (s, se) = sphere(Point3::new(0.0, 0.0, 0.0), 1.0);
    // In the plane y = 0.2, radius 1 about (1, 0.2, 0): it crosses x^2 + z^2 = 0.96 where
    // (x - 1)^2 + z^2 = 1, at x = 0.48, z = +-sqrt(0.96 - 0.48^2).
    let c = nurbs_circle([1.0, 0.2, 0.0], [0.0, 0.0, 1.0], [-1.0, 0.0, 0.0], 1.0);
    let got = points(&hits(&c, &s, &se).unwrap());
    assert_eq!(got.len(), 2, "{got:?}");
    let z = (0.96f64 - 0.48 * 0.48).sqrt();
    for ((_, p, contact), wz) in got.iter().zip([z, -z]) {
        assert_eq!(*contact, Contact::Crossing);
        let want = Point3::new(0.48, 0.2, wz);
        assert!(p.distance(want) <= 4.0 * TOL, "{p:?} vs {want:?}");
    }
}

#[test]
fn a_nurbs_line_tangent_to_the_cylinder_touches_it_once() {
    let f = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let cyl: Surface = Cylinder::new(f, Length::from_mm(1.0), Sense::Forward)
        .unwrap()
        .into();
    let se = bounds(&cyl, 5.0);
    let s = Surface::from(cyl.to_nurbs(&se).unwrap());
    // x = 1 along y (touching at the seam), x = -1 (across a knot line), a skew tangent.
    for (a, b, at) in [
        ([1.0, -2.0, 0.3], [1.0, 2.0, 0.3], [1.0, 0.0, 0.3]),
        ([-1.0, 2.5, -1.2], [-1.0, -1.5, -1.2], [-1.0, 0.0, -1.2]),
        ([-2.7, 1.0, -0.6], [1.3, 1.0, 1.0], [0.0, 1.0, 0.48]),
    ] {
        for spans in [1, 4] {
            let got = points(&hits(&nurbs_segment(a, b, spans), &s, &se).unwrap());
            assert_eq!(got.len(), 1, "{a:?} {spans}: {got:?}");
            let (_, p, contact) = got[0];
            assert_eq!(contact, Contact::Tangent, "{a:?} {spans}");
            let want = Point3::new(at[0], at[1], at[2]);
            // A tangent's place along the line is good to sqrt(tol r).
            assert!(
                (p - want).length() <= 4.0 * TOL.sqrt(),
                "{a:?} {spans}: {p:?}"
            );
        }
    }
}

/// `z = u v` over the unit square: the hyperbolic paraboloid, straight along each parameter.
fn saddle() -> NurbsSurface<3> {
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points = vec![
        [0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 1.0],
    ];
    NurbsSurface::new(k(), k(), Net::new(2, 2, points).unwrap(), None).unwrap()
}

#[test]
fn a_nurbs_line_along_a_ruling_of_a_bilinear_patch_overlaps_it() {
    let s = Surface::from(saddle());
    let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    // The ruling u = 0.4: (0.4, v, 0.4 v), from v = -0.5 to 1.5 over three spans, v = 2t - 0.5:
    // on the patch for t in [0.25, 0.75].
    let c = nurbs_segment([0.4, -0.5, -0.2], [0.4, 1.5, 0.6], 3);
    let got = hits(&c, &s, &se).unwrap();
    let [CurveSurfaceHit::Overlap { t }] = got.as_slice() else {
        panic!("{got:?}");
    };
    let len = 2.0 * (1.0f64 + 0.16).sqrt();
    assert!((t.min() - 0.25).abs() * len <= 4.0 * TOL, "{t:?}");
    assert!((t.max() - 0.75).abs() * len <= 4.0 * TOL, "{t:?}");
    // Inside the patch over the whole curve: the whole extent.
    let c = nurbs_segment([0.4, 0.0, 0.0], [0.4, 1.0, 0.4], 2);
    let got = hits(&c, &s, &se).unwrap();
    assert_eq!(
        got,
        vec![CurveSurfaceHit::Overlap {
            t: Extent1d::new(0.0, 1.0).unwrap()
        }]
    );
}

/// The plane `z = 0` over `[0, 3] x [0, 3]` as a biquadratic surface of three by three
/// patches.
fn flat() -> NurbsSurface<3> {
    flat_with(false)
}

fn flat_with(rational: bool) -> NurbsSurface<3> {
    let k = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0]).unwrap();
    // The control points of the identity at these knots (Greville abscissae).
    let g = [0.0, 0.5, 1.5, 2.5, 3.0];
    let mut points = Vec::new();
    for &x in &g {
        for &y in &g {
            points.push([x, y, 0.0]);
        }
    }
    let weights = rational.then(|| Net::new(5, 5, vec![1.0; 25]).unwrap());
    NurbsSurface::new(k(), k(), Net::new(5, 5, points).unwrap(), weights).unwrap()
}

#[test]
fn a_cubic_spline_crosses_a_plane_patch_where_its_height_changes_sign() {
    let s = Surface::from(flat());
    let se = Extent2d::from_bounds(0.0, 0.0, 3.0, 3.0).unwrap();
    // A cubic spline of four spans running across the patches, its height waving about 0.
    let knots = vec![0.0, 0.0, 0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0, 1.0, 1.0];
    let zs = [0.6, -0.5, 0.7, -0.4, 0.5, -0.6, 0.3];
    let cps: Vec<[f64; 3]> = zs
        .iter()
        .enumerate()
        .map(|(i, &z)| {
            let f = i as f64 / 6.0;
            [0.2 + 2.6 * f, 0.3 + 2.4 * f * f, z]
        })
        .collect();
    let c = nurbs(3, knots, cps, None);
    let got = points(&hits(&c, &s, &se).unwrap());
    // The truth: the sign changes of the curve's height, found apart by bisection.
    let z = |t: f64| c.point(t).z;
    let mut want = Vec::new();
    let n = 4000;
    for i in 0..n {
        let (a, b) = (i as f64 / n as f64, (i + 1) as f64 / n as f64);
        if (z(a) > 0.0) != (z(b) > 0.0) {
            let (mut lo, mut hi) = (a, b);
            for _ in 0..80 {
                let m = 0.5 * (lo + hi);
                if (z(m) > 0.0) == (z(a) > 0.0) {
                    lo = m;
                } else {
                    hi = m;
                }
            }
            want.push(0.5 * (lo + hi));
        }
    }
    assert!(want.len() >= 4, "{want:?}");
    assert_eq!(got.len(), want.len(), "{got:?} vs {want:?}");
    for ((t, p, contact), w) in got.iter().zip(&want) {
        assert_eq!(*contact, Contact::Crossing);
        assert!(p.z.abs() <= TOL, "{p:?}");
        assert!(
            (c.point(*t) - c.point(*w)).length() <= 4.0 * TOL,
            "{t} vs {w}"
        );
    }
}

/// `flat()` with every weight 1: the same plane as a rational surface.
fn flat_rational() -> NurbsSurface<3> {
    flat_with(true)
}

/// A circle lying in the plane patch `flat()` over part of its length (80 `BO23m`): the pin's
/// coincidence check reads it as lying on the surface, [`intersect_curve`] leaves that
/// undecided, and [`intersect_curve_ranged`] gives the stretch inside the patch, the pin's
/// `coincident_drop`, flagged sampled. The circle of radius 1 about (3, 1.5, 0) is inside
/// `x <= 3` for the angles `[pi/2, 3 pi/2]`. The
/// patch's weights change nothing. More of the stretches: `nurbs_stretches.rs`.
#[test]
fn a_circle_lying_in_a_rational_plane_patch_is_answered_by_the_stretch_inside_it() {
    let se = Extent2d::from_bounds(0.0, 0.0, 3.0, 3.0).unwrap();
    let f = Frame::new(
        Point3::new(3.0, 1.5, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let c = Curve::Circle(scx_curve::Circle::new(f, Length::from_mm(1.0), Sense::Forward).unwrap());
    let ce = Extent1d::new(0.0, 2.0 * core::f64::consts::PI).unwrap();
    let run = |s: &Surface| {
        intersect_curve_ranged(
            &c,
            &ce,
            s,
            &se,
            zone(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    };
    let rational = Surface::from(flat_rational());
    assert!(
        matches!(
            intersect_curve(
                &c,
                &ce,
                &rational,
                &se,
                zone(),
                &mut Budget::unlimited(),
                &Stop::new()
            ),
            Err(SurfaceError::Undecided { .. })
        ),
        "undecided where the pin's check reads it coincident"
    );
    let (got, sampled) = run(&rational).unwrap();
    assert!(sampled);
    let [CurveSurfaceHit::Overlap { t }] = got.as_slice() else {
        panic!("{got:?}");
    };
    // the stretch ends where the circle leaves the patch, within the tolerance beyond it
    let half = core::f64::consts::FRAC_PI_2;
    assert!((t.min() - half).abs() <= 2.0 * TOL, "{t:?}");
    assert!((t.max() - 3.0 * half).abs() <= 2.0 * TOL, "{t:?}");
    let (polynomial, sampled) = run(&Surface::from(flat())).unwrap();
    assert!(sampled);
    assert!(
        matches!(polynomial.as_slice(), [CurveSurfaceHit::Overlap { .. }]),
        "{polynomial:?}"
    );
    // a curve crossing the plane, not lying in it, is the search's answer, not sampled
    let up = nurbs_segment([1.0, 1.0, -1.0], [1.0, 1.0, 1.0], 1);
    let (got, sampled) = intersect_curve_ranged(
        &up,
        &domain(&up),
        &rational,
        &se,
        zone(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(!sampled);
    assert!(
        matches!(got.as_slice(), [CurveSurfaceHit::Point { .. }]),
        "{got:?}"
    );
}

/// One patch of a helical channel's flank (booleans case 13462): rational quadratic along the
/// helix, straight across it, so its end `u = 0` is the segment returned beside it.
fn flank() -> (Surface, Extent2d, [[f64; 3]; 2]) {
    let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let end = [
        [16.08205195777746, -2.5654660462046173, 124.0],
        [16.222606424802095, -3.0128127705345857, 124.0],
    ];
    let points = vec![
        end[0],
        end[1],
        [15.53674531591502, -5.983811714948441, 123.0],
        [15.582213301341731, -6.4610342135165295, 123.0],
        [13.648216468041683, -8.884829680323556, 122.0],
        [13.594667057998489, -9.350669900413402, 122.0],
    ];
    let w = 0.9781476007338057;
    let weights = Net::new(3, 2, vec![1.0, 1.0, w, w, 1.0, 1.0]).unwrap();
    let n = NurbsSurface::new(u, v, Net::new(3, 2, points).unwrap(), Some(weights)).unwrap();
    let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    (Surface::from(n), se, end)
}

/// A straight edge held as a one-span NURBS curve lying on the patch's straight end (N1d) is
/// one overlap decided with no search, either way round and over a part of it; off the end by
/// many tolerances it is none.
#[test]
fn a_nurbs_segment_on_a_patchs_straight_end_overlaps_it_with_no_search() {
    let (s, se, [a, b]) = flank();
    let whole = Extent1d::new(0.0, 1.0).unwrap();
    let part = Extent1d::new(0.25, 0.75).unwrap();
    for (c, ce) in [
        (nurbs_segment(a, b, 1), whole),
        (nurbs_segment(b, a, 1), whole),
        (nurbs_segment(a, b, 1), part),
    ] {
        let mut budget = Budget::new(0);
        let got = intersect_curve(&c, &ce, &s, &se, zone(), &mut budget, &Stop::new());
        assert_eq!(got.unwrap(), vec![CurveSurfaceHit::Overlap { t: ce }]);
        assert_eq!(budget.used(), 0);
    }
    // Lifted off the end, past the patch (the helix falls from it).
    let up = |p: [f64; 3]| [p[0], p[1], p[2] + 100.0 * TOL];
    let off = nurbs_segment(up(a), up(b), 1);
    let got = hits(&off, &s, &se).unwrap();
    assert!(
        !got.iter()
            .any(|h| matches!(h, CurveSurfaceHit::Overlap { .. })),
        "{got:?}"
    );
}

/// A segment beside the crown `x = 1` of the exact rational unit cylinder, as a NURBS curve and
/// as a line. The gap decides: tangent (0, or half a tolerance either way) is one touch at the
/// crown, missing by two tolerances is nothing, and crossing by `h` is the chord's two ends,
/// `y = -+ sqrt(2 h - h^2)`.
#[test]
fn a_segment_grazing_a_curved_patch_touches_misses_or_crosses_it() {
    let f = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let cyl: Surface = Cylinder::new(f, Length::from_mm(1.0), Sense::Forward)
        .unwrap()
        .into();
    let se = bounds(&cyl, 5.0);
    let s = Surface::from(cyl.to_nurbs(&se).unwrap());
    // About the angle 0.7, inside a patch: radial `gap`, along the tangent by `y`.
    let (sn, cs) = scx_num::fmath::sin_cos(0.7);
    let at = |gap: f64, y: f64| {
        let r = 1.0 + gap;
        [r * cs - y * sn, r * sn + y * cs, 0.3]
    };
    for gap in [0.0, 0.5 * TOL, -0.5 * TOL, 2.0 * TOL, -20.0 * TOL, -1e-3] {
        let (a, b) = (at(gap, -0.9), at(gap, 1.1));
        let as_line = Curve::from(
            Line::new(
                Point3::new(a[0], a[1], a[2]),
                Vec3::new(b[0] - a[0], b[1] - a[1], b[2] - a[2]),
            )
            .unwrap(),
        );
        let ce = Extent1d::new(0.0, 2.0).unwrap();
        for (c, ce) in [
            (nurbs_segment(a, b, 1), Extent1d::new(0.0, 1.0).unwrap()),
            (as_line, ce),
        ] {
            let mut budget = Budget::unlimited();
            let got = intersect_curve(&c, &ce, &s, &se, zone(), &mut budget, &Stop::new());
            let got = points(&got.unwrap());
            let along = |p: Point3| p.y * cs - p.x * sn;
            if gap > TOL {
                assert!(got.is_empty(), "{gap}: {got:?}");
            } else if gap >= -TOL {
                assert_eq!(got.len(), 1, "{gap}: {got:?}");
                assert_eq!(got[0].2, Contact::Tangent, "{gap}");
                // a touch's place along the line is good to sqrt(tol r)
                assert!(along(got[0].1).abs() <= 4.0 * TOL.sqrt(), "{gap}: {got:?}");
            } else {
                assert_eq!(got.len(), 2, "{gap}: {got:?}");
                let y = (-2.0 * gap - gap * gap).sqrt();
                for ((_, p, contact), want) in got.iter().zip([-y, y]) {
                    assert_eq!(*contact, Contact::Crossing, "{gap}");
                    assert!((along(*p) - want).abs() < 1e-9, "{gap}: {p:?}, {want}");
                }
            }
        }
    }
}

/// The pin's B-spline dome (`the_foot_rule_types_b_spline_tangencies`), `z = (1 - x^2)(1 - y^2)`
/// over the square of side 2: a segment over the crown at gap 0 and half a tolerance is one
/// touch at `(0, 0, 1)`. Along the dome's side `y = -1`, straight but of degree 2, the pin's
/// pass decides nothing; the truth is one overlap over the side, `t` from 1/4 to 3/4.
#[test]
fn a_segment_touches_the_crown_of_a_dome_and_overlaps_its_straight_side() {
    let k = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let mut net = Vec::new();
    for i in 0..3 {
        for j in 0..3 {
            let z = if i == 1 && j == 1 { 4.0 } else { 0.0 };
            net.push([f64::from(i) - 1.0, f64::from(j) - 1.0, z]);
        }
    }
    let dome = NurbsSurface::new(k(), k(), Net::new(3, 3, net).unwrap(), None).unwrap();
    let s = Surface::from(dome);
    let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    for gap in [0.0, 0.5 * TOL] {
        let c = nurbs_segment([-2.0, 0.0, 1.0 + gap], [2.0, 0.0, 1.0 + gap], 1);
        let got = points(&hits(&c, &s, &se).unwrap());
        assert_eq!(got.len(), 1, "{gap}: {got:?}");
        assert_eq!(got[0].2, Contact::Tangent, "{gap}");
        let off = got[0].1.distance(Point3::new(0.0, 0.0, 1.0));
        assert!(off <= 4.0 * TOL.sqrt(), "{gap}: {got:?}");
    }
    let c = nurbs_segment([-2.0, -1.0, 0.0], [2.0, -1.0, 0.0], 1);
    let got = hits(&c, &s, &se).unwrap();
    let [CurveSurfaceHit::Overlap { t }] = got.as_slice() else {
        panic!("{got:?}");
    };
    assert!((t.min() - 0.25).abs() <= 4.0 * TOL, "{t:?}");
    assert!((t.max() - 0.75).abs() <= 4.0 * TOL, "{t:?}");
}

/// A biquadratic bowl over `10 x 4` with an inner knot at `v = 0.25`.
fn bowl_with_knot() -> NurbsSurface<3> {
    let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.25, 1.0, 1.0, 1.0]).unwrap();
    // the Greville abscissae: u 0, 0.5, 1; v 0, 0.125, 0.625, 1
    let mut points = Vec::new();
    for u in [0.0, 0.5, 1.0] {
        for v in [0.0, 0.125, 0.625, 1.0] {
            let (x, y) = (10.0 * u, 4.0 * v);
            points.push([
                x,
                y,
                0.05 * (x - 5.0) * (x - 5.0) + 0.1 * (y - 2.0) * (y - 2.0),
            ]);
        }
    }
    NurbsSurface::new(ku, kv, Net::new(3, 4, points).unwrap(), None).unwrap()
}

/// Curves leaving the bowl's corner at `(u, v) = (1, 0.25)`, on the inner knot, five ways
/// (outward, up, along the knot, across both sides, back over the patch), with the
/// extent passing the knot by rounding (`v` to `0.25 + 1.2e-15`, as booleans/1140's face's uv
/// box does): the piece of the upper patch inside the extent, 1.2e-15 wide, belongs to the
/// lower patch, so the search never sees it. On it no box could be halved, and the search
/// was `Undecided` at the corner. The answer is the crossing at the curve's end, the same as
/// for the extent ending on the knot itself: the stretch within `tol` about it, which reaches
/// the curve's end and the extent's edge, is no overlap.
#[test]
fn a_patch_piece_thinner_than_the_knots_rounding_belongs_to_its_neighbour() {
    let n = bowl_with_knot();
    let p = n
        .point([1.0, 0.25], [scx_nurbs::Approach::Below; 2])
        .unwrap();
    let s = Surface::from(n);
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let end = 219.0808366647669;
    let ways = [
        [1.0, 0.0, 0.0],
        [1.0, 0.0, 1.0],
        [0.0, 1.0, 0.5],
        [1.0, 1.0, 0.0],
        [-1.0, 0.3, 0.0],
    ];
    for (way, over) in ways.into_iter().flat_map(|w| [(w, 0.0), (w, 1.2e-15)]) {
        let away = [0, 1, 2].map(|k| p[k] + 3.0 * way[k]);
        let mid = [0, 1, 2].map(|k| 0.5 * (p[k] + away[k]) + if k == 1 { 0.2 } else { 0.0 });
        let c = nurbs(
            2,
            vec![0.0, 0.0, 0.0, end, end, end],
            vec![away, mid, p],
            None,
        );
        let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 0.25 + over).unwrap();
        let (got, sampled) = intersect_curve_ranged(
            &c,
            &domain(&c),
            &s,
            &se,
            res,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert!(!sampled);
        let [
            CurveSurfaceHit::Point {
                t,
                uv,
                contact: Contact::Crossing,
                ..
            },
        ] = got[..]
        else {
            panic!("{way:?}, past the knot by {over:e}: {got:?}");
        };
        assert!((t - end).abs() < 1e-9 * end, "t {t}");
        assert!(
            (uv.x - 1.0).abs() < 1e-12 && (uv.y - 0.25).abs() < 1e-12,
            "uv {uv:?}"
        );
    }
}
