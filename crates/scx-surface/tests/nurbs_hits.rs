// Written for solidcorex. Apache-2.0.
//! An analytic curve against a NURBS surface through [`intersect_curve`] (research 77 §6.3,
//! RY2), judged against closed forms:
//! - a line through the exact rational sphere meets it twice, each at `|p - c| = r` and at
//!   the `t` the quadratic gives; one through the seam and the knot lines (the equator, the
//!   quarter meridians) gives no doubled or lost hit;
//! - a line tangent to the exact rational cylinder gives one tangent at the touching point,
//!   and so does a big circle grazing it on the edge of its extent (PT45c);
//! - a line along a ruling of a bilinear patch gives one overlap over the ruling;
//! - a line along a straight span of a patch's boundary overlaps it with no search, rational
//!   or not; one off the boundary, or a boundary outside the face's extent, is no overlap;
//! - a circle crossing the sphere gives its two crossings;
//! - a circle beside the sphere at one distance all round is clear of it within a budget that
//!   holds only if boxes are dropped along the surface's normal (N1a);
//! - the budget and the stop end the search with their errors; a search that finishes gives
//!   the same bits under any budget (a NURBS curve: `nurbs_curve_hits.rs`).

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic
)]

use core::f64::consts::TAU;

use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{
    Cone, Contact, CurveSurfaceHit, Cylinder, Sphere, Surface, SurfaceError, intersect_curve,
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

fn line(o: [f64; 3], d: [f64; 3]) -> Curve {
    Line::new(Point3::new(o[0], o[1], o[2]), Vec3::new(d[0], d[1], d[2]))
        .unwrap()
        .into()
}

fn hits(
    c: &Curve,
    ce: &Extent1d,
    s: &Surface,
    se: &Extent2d,
) -> Result<Vec<CurveSurfaceHit>, SurfaceError> {
    intersect_curve(c, ce, s, se, zone(), &mut Budget::unlimited(), &Stop::new())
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

/// The two `t` at which `o + t d` meets the sphere, from the quadratic.
fn roots(o: [f64; 3], d: [f64; 3], c: Point3, r: f64) -> Option<[f64; 2]> {
    let q = [o[0] - c.x, o[1] - c.y, o[2] - c.z];
    let a = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
    let b = 2.0 * (q[0] * d[0] + q[1] * d[1] + q[2] * d[2]);
    let k = q[0] * q[0] + q[1] * q[1] + q[2] * q[2] - r * r;
    let disc = b * b - 4.0 * a * k;
    (disc > 0.0).then(|| {
        let s = disc.sqrt();
        [(-b - s) / (2.0 * a), (-b + s) / (2.0 * a)]
    })
}

#[test]
fn a_line_through_the_sphere_meets_it_at_the_radius() {
    let (c, r) = (Point3::new(0.3, -0.2, 0.1), 2.0);
    let (s, se) = sphere(c, r);
    let ce = Extent1d::new(-50.0, 50.0).unwrap();
    let mut n = 0;
    // Off-centre lines in many directions, none through a pole.
    for i in 0..24 {
        let a = 0.37 + i as f64 * 0.61;
        let b = 0.11 + i as f64 * 0.29;
        let d = [
            fmath::cos(a) * fmath::cos(b),
            fmath::sin(a) * fmath::cos(b),
            0.8 * fmath::sin(b),
        ];
        let off = (i % 5) as f64 * 0.35;
        let o = [
            c.x + off * fmath::sin(a),
            c.y - off * fmath::cos(a),
            c.z + 0.05 * i as f64 - 0.4,
        ];
        let want = roots(o, d, c, r).unwrap();
        let got = points(&hits(&line(o, d), &ce, &s, &se).unwrap());
        assert_eq!(got.len(), 2, "line {i}: {got:?}");
        for ((t, p, contact), w) in got.iter().zip(want) {
            assert_eq!(*contact, Contact::Crossing, "line {i}");
            let dist = (*p - c).length();
            assert!((dist - r).abs() <= 4.0 * TOL, "line {i}: |p| = {dist}");
            let len = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
            assert!((t - w).abs() * len <= 4.0 * TOL, "line {i}: t {t} vs {w}");
            n += 1;
        }
    }
    assert_eq!(n, 48);
}

#[test]
fn a_line_through_the_seam_and_the_knot_lines_meets_each_place_once() {
    let (c, r) = (Point3::new(0.0, 0.0, 0.0), 1.5);
    let (s, se) = sphere(c, r);
    let ce = Extent1d::new(-10.0, 10.0).unwrap();
    // Along x and y through the centre on the equator: the seam (u = 0), the quarter
    // meridians and the equator are all knot lines of the exact rational image.
    for d in [
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [-1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
    ] {
        let got = points(&hits(&line([0.0; 3], d), &ce, &s, &se).unwrap());
        assert_eq!(got.len(), 2, "{d:?}: {got:?}");
        let len = (d[0] * d[0] + d[1] * d[1]).sqrt();
        for ((t, p, contact), w) in got.iter().zip([-r / len, r / len]) {
            assert_eq!(*contact, Contact::Crossing);
            assert!((t - w).abs() * len <= 4.0 * TOL, "{d:?}: {t} vs {w}");
            assert!(((*p - c).length() - r).abs() <= 4.0 * TOL);
        }
    }
    // Through a knot line off the equator, crossing the meridian u = a quarter.
    let got = points(&hits(&line([0.0, -5.0, 0.7], [0.0, 1.0, 0.0]), &ce, &s, &se).unwrap());
    assert_eq!(got.len(), 2, "{got:?}");
}

#[test]
fn a_line_tangent_to_the_cylinder_touches_it_once() {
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
    let ce = Extent1d::new(-4.0, 4.0).unwrap();
    // x = 1 along y at height 0.3 (touching at u = 0, the seam), and x = -1 along y
    // (touching across a knot line), and a skew tangent at y = 1.
    for (o, d, at) in [
        ([1.0, -2.0, 0.3], [0.0, 1.0, 0.0], [1.0, 0.0, 0.3]),
        ([-1.0, 0.5, -1.2], [0.0, -1.0, 0.0], [-1.0, 0.0, -1.2]),
        ([-0.7, 1.0, 0.2], [1.0, 0.0, 0.4], [0.0, 1.0, 0.48]),
    ] {
        let got = points(&hits(&line(o, d), &ce, &s, &se).unwrap());
        assert_eq!(got.len(), 1, "{o:?}: {got:?}");
        let (_, p, contact) = got[0];
        assert_eq!(contact, Contact::Tangent, "{o:?}");
        let want = Point3::new(at[0], at[1], at[2]);
        // A tangent's place along the line is good to sqrt(tol r).
        assert!(
            (p - want).length() <= 4.0 * (TOL * 1.0f64).sqrt(),
            "{o:?}: {p:?}"
        );
    }
}

/// A big circle grazing a cylinder on an oblique axis, a hair inside its extent's edge
/// (PT45d): the feet move along the ruling, which an axis-aligned box of the curve spreads
/// over both foot rows, so the foot proof failed and the search came back `Undecided`.
/// Within `tol` of the surface it touches once, a certified tangent; past `tol`, not at all.
#[test]
fn a_circle_grazing_an_oblique_cylinder_within_tol_touches_it_once() {
    for axis in [Vec3::new(1.0, 2.0, 3.0), Vec3::new(0.3, -1.0, 0.8)] {
        let z = axis * (1.0 / axis.length());
        let x0 = Vec3::new(1.0, 0.0, 0.0);
        let xd = x0 - z * x0.dot(z);
        let xd = xd * (1.0 / xd.length());
        let yd = z.cross(xd);
        let f = Frame::new(Point3::new(0.0, 0.0, 0.0), z, xd).unwrap();
        for rad in [1.0, 4.17] {
            let cyl: Surface = Cylinder::new(f, Length::from_mm(rad), Sense::Forward)
                .unwrap()
                .into();
            let se = Extent2d::from_bounds(0.0, 0.0, TAU, 1.0).unwrap();
            let s = Surface::from(cyl.to_nurbs(&se).unwrap());
            for (a, big) in [(0.7, 22.5), (0.26, 22.5), (0.7, 5.0)] {
                for (gap, want) in [(0.0, 1), (0.5e-6, 1), (0.9e-6, 1), (1.1e-6, 0), (2e-6, 0)] {
                    // The circle's plane holds the axis; it touches (or misses by `gap`)
                    // at height 1e-6, just inside v = 0.
                    let (c, sn) = (fmath::cos(a), fmath::sin(a));
                    let out = xd * c + yd * sn;
                    let centre = Point3::new(0.0, 0.0, 0.0) + z * 1e-6 + out * (rad + gap + big);
                    let frame = Frame::new(centre, xd * (-sn) + yd * c, out * -1.0).unwrap();
                    let circle: Curve = Circle::new(frame, Length::from_mm(big), Sense::Forward)
                        .unwrap()
                        .into();
                    let ce = Extent1d::new(-0.3, 0.2).unwrap();
                    let got = points(&hits(&circle, &ce, &s, &se).unwrap());
                    let at = format!("{axis:?} {rad} {a} {big} {gap}");
                    assert_eq!(got.len(), want, "{at}: {got:?}");
                    if let Some(&(_, p, contact)) = got.first() {
                        assert_eq!(contact, Contact::Tangent, "{at}");
                        let touch = Point3::new(0.0, 0.0, 0.0) + z * 1e-6 + out * rad;
                        // A tangent's place along the curve is good to sqrt(tol r).
                        assert!(
                            (p - touch).length() <= 4.0 * (TOL * big).sqrt(),
                            "{at}: {p:?}"
                        );
                    }
                }
            }
        }
    }
}

/// A big circle tangent to the exact rational cylinder on the edge of its extent, moving
/// across that edge (fillets case 14755, PT45c): the curve grazes the surface where the
/// feet move faster over a box's `t` than the box is wide, and the hit is a tangent at the
/// touching point, not `Undecided`.
#[test]
fn a_circle_grazing_the_cylinder_on_its_edge_touches_it_once() {
    let f = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let cyl: Surface = Cylinder::new(f, Length::from_mm(1.0), Sense::Forward)
        .unwrap()
        .into();
    let se = Extent2d::from_bounds(0.0, 0.0, TAU, 1.0).unwrap();
    let s = Surface::from(cyl.to_nurbs(&se).unwrap());
    // A circle of radius `big` in the plane through the axis at angle `a`, centred
    // `1 + big` out at height 0: it touches the cylinder only at (cos a, sin a, 0), on the
    // edge v = 0, moving along the ruling (up the cylinder).
    for (a, big) in [(0.7, 22.5), (2.0, 22.5), (0.7, 5.0)] {
        let (c, sn) = (fmath::cos(a), fmath::sin(a));
        let out = Vec3::new(c, sn, 0.0);
        let centre = Point3::new(0.0, 0.0, 0.0) + out * (1.0 + big);
        let frame = Frame::new(centre, Vec3::new(-sn, c, 0.0), out * -1.0).unwrap();
        let circle: Curve = Circle::new(frame, Length::from_mm(big), Sense::Forward)
            .unwrap()
            .into();
        // The touch is at angle 0; the extent runs past it either way.
        let ce = Extent1d::new(-0.3, 0.2).unwrap();
        let got = points(&hits(&circle, &ce, &s, &se).unwrap());
        assert_eq!(got.len(), 1, "{a} {big}: {got:?}");
        let (_, p, contact) = got[0];
        assert_eq!(contact, Contact::Tangent, "{a} {big}");
        let want = Point3::new(c, sn, 0.0);
        // A tangent's place along the curve is good to sqrt(tol r).
        assert!(
            (p - want).length() <= 4.0 * (TOL * big).sqrt(),
            "{a} {big}: {p:?}"
        );
    }
}

/// The image of a cylinder over a uv box rounded a few ulps past the turn (a face's box, as
/// the Boolean's NURBS twins take it): a line through the seam crosses it at the radius on
/// both sides, not `Undecided` at a sliver patch past the seam (BO23b).
#[test]
fn a_line_through_the_seam_of_a_box_rounded_past_the_turn_crosses_it() {
    let f = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let cyl: Surface = Cylinder::new(f, Length::from_mm(2.0), Sense::Forward)
        .unwrap()
        .into();
    let b = bounds(&cyl, 6.0);
    let u = b.x_interval();
    let se = Extent2d::from_bounds(u.min(), -6.0, u.max() + 2e-14, 6.0).unwrap();
    let s = Surface::from(cyl.to_nurbs(&se).unwrap());
    let ce = Extent1d::new(0.0, 1.0).unwrap();
    let got = points(&hits(&line([-6.0, 0.0, 1.5], [12.0, 0.0, 0.0]), &ce, &s, &se).unwrap());
    assert_eq!(got.len(), 2, "{got:?}");
    for ((t, p, contact), w) in got.iter().zip([1.0 / 3.0, 2.0 / 3.0]) {
        assert_eq!(*contact, Contact::Crossing);
        assert!((t - w).abs() * 12.0 <= 4.0 * TOL, "{t} vs {w}");
        assert!((fmath::hypot(p.x, p.y) - 2.0).abs() <= 4.0 * TOL, "{p:?}");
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
fn a_line_along_a_ruling_of_a_bilinear_patch_overlaps_it() {
    let s = Surface::from(saddle());
    let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    // The ruling u = 0.4: (0.4, v, 0.4 v) for v in [0, 1], at t = v.
    let c = line([0.4, 0.0, 0.0], [0.0, 1.0, 0.4]);
    let got = hits(&c, &Extent1d::new(-1.0, 2.0).unwrap(), &s, &se).unwrap();
    let [CurveSurfaceHit::Overlap { t }] = got.as_slice() else {
        panic!("{got:?}");
    };
    let len = (1.0f64 + 0.16).sqrt();
    assert!(t.min().abs() * len <= 4.0 * TOL, "{t:?}");
    assert!((t.max() - 1.0).abs() * len <= 4.0 * TOL, "{t:?}");
    // Clipped by the curve's own extent.
    let got = hits(&c, &Extent1d::new(0.25, 0.5).unwrap(), &s, &se).unwrap();
    assert_eq!(
        got,
        vec![CurveSurfaceHit::Overlap {
            t: Extent1d::new(0.25, 0.5).unwrap()
        }]
    );
    // A line across the saddle crosses it once: z = 0.5 over (u, 0.6) meets u v at u = 5/6.
    let c = line([0.0, 0.6, 0.5], [1.0, 0.0, 0.0]);
    let got = points(&hits(&c, &Extent1d::new(-1.0, 2.0).unwrap(), &s, &se).unwrap());
    assert_eq!(got.len(), 1, "{got:?}");
    assert!((got[0].0 - 5.0 / 6.0).abs() <= 4.0 * TOL);
}

#[test]
fn a_circle_crosses_the_sphere_twice() {
    let (c, r) = (Point3::new(0.0, 0.0, 0.0), 1.0);
    let (s, se) = sphere(c, r);
    // In the plane y = 0.2, radius 1 about (1, 0.2, 0): it crosses x^2 + z^2 = 0.96 where
    // (x - 1)^2 + z^2 = 1, at x = 0.48.
    let f = Frame::new(
        Point3::new(1.0, 0.2, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap();
    let circle: Curve = Circle::new(f, Length::from_mm(1.0), Sense::Forward)
        .unwrap()
        .into();
    let got = points(&hits(&circle, &Extent1d::new(0.0, TAU).unwrap(), &s, &se).unwrap());
    assert_eq!(got.len(), 2, "{got:?}");
    for (_, p, contact) in got {
        assert_eq!(contact, Contact::Crossing);
        assert!((p.x - 0.48).abs() <= 4.0 * TOL, "{p:?}");
        assert!(
            (p.distance(Point3::new(0.0, 0.0, 0.0)) - r).abs() <= 4.0 * TOL,
            "{p:?}"
        );
    }
}

#[test]
fn the_budget_and_stop_end_the_search() {
    let (s, se) = sphere(Point3::new(0.0, 0.0, 0.0), 1.0);
    let c = line([-3.0, 0.1, 0.2], [1.0, 0.05, 0.02]);
    let ce = Extent1d::new(-10.0, 10.0).unwrap();
    let mut budget = Budget::new(3);
    let e = intersect_curve(&c, &ce, &s, &se, zone(), &mut budget, &Stop::new()).unwrap_err();
    assert!(matches!(e, SurfaceError::Exhausted(_)), "{e:?}");
    let stop = Stop::new();
    stop.set();
    let e = intersect_curve(&c, &ce, &s, &se, zone(), &mut Budget::unlimited(), &stop).unwrap_err();
    assert_eq!(e, SurfaceError::Stopped);
    // The same bits under any budget that lets it finish.
    let mut free = Budget::unlimited();
    let want = intersect_curve(&c, &ce, &s, &se, zone(), &mut free, &Stop::new()).unwrap();
    let used = free.used();
    assert_eq!(want.len(), 2);
    for limit in [used, used + 1, 10 * used] {
        let got = intersect_curve(
            &c,
            &ce,
            &s,
            &se,
            zone(),
            &mut Budget::new(limit),
            &Stop::new(),
        )
        .unwrap();
        assert_eq!(got, want);
    }
    let e = intersect_curve(
        &c,
        &ce,
        &s,
        &se,
        zone(),
        &mut Budget::new(used - 1),
        &Stop::new(),
    )
    .unwrap_err();
    assert!(matches!(e, SurfaceError::Exhausted(_)), "{e:?}");
}

/// The exact sphere's poles are sides of its net that are one point. A line through one
/// crosses there once, at any lean short of the tangent plane.
#[test]
fn a_line_through_a_pole_crosses_there_once() {
    for c in [Point3::new(0.0, 0.0, 0.0), Point3::new(0.3, -0.2, 0.1)] {
        let (s, se) = sphere(c, 1.0);
        let ce = Extent1d::new(-3.0, 3.0).unwrap();
        for d in [
            [0.0, 0.0, 1.0],
            [0.3, 0.1, 1.0],
            [-1.0, 0.0, 0.5],
            [1.0, 1.0, -0.01],
        ] {
            let o = [c.x, c.y, c.z + 1.0];
            let got = points(&hits(&line(o, d), &ce, &s, &se).unwrap());
            let want = roots(o, d, c, 1.0).unwrap();
            assert_eq!(got.len(), 2, "{d:?}: {got:?}");
            for ((t, p, contact), w) in got.iter().zip(want) {
                assert_eq!(*contact, Contact::Crossing, "{d:?}");
                assert!((t - w).abs() <= 4.0 * TOL, "{d:?}: {t} {w}");
                assert!(((*p - c).length() - 1.0).abs() <= 4.0 * TOL, "{d:?}: {p:?}");
            }
        }
    }
}

/// A line beside the pole by more than the tolerance is met where it meets the sphere, not at
/// the pole.
#[test]
fn a_line_beside_a_pole_is_not_met_there() {
    let c = Point3::new(0.0, 0.0, 0.0);
    let (s, se) = sphere(c, 1.0);
    let ce = Extent1d::new(-3.0, 3.0).unwrap();
    for off in [1e-5, 1e-3, 0.1] {
        let (o, d) = ([off, 0.3 * off, 0.0], [0.0, 0.0, 1.0]);
        let got = points(&hits(&line(o, d), &ce, &s, &se).unwrap());
        assert_eq!(got.len(), 2, "{off}: {got:?}");
        for ((_, p, _), w) in got.iter().zip([-1.0, 1.0]) {
            let z = w * (1.0 - 1.09 * off * off).sqrt();
            assert!(
                (*p - Point3::new(o[0], o[1], z)).length() <= TOL,
                "{off}: {p:?}"
            );
        }
    }
}

/// A line in the tangent plane at the pole touches the sphere there: undecided, or one tangent,
/// never a crossing and never clear.
#[test]
fn a_line_touching_a_pole_is_no_crossing() {
    let (s, se) = sphere(Point3::new(0.0, 0.0, 0.0), 1.0);
    let ce = Extent1d::new(-3.0, 3.0).unwrap();
    match hits(&line([0.0, 0.0, 1.0], [1.0, 0.4, 0.0]), &ce, &s, &se) {
        Ok(h) => {
            let got = points(&h);
            assert_eq!(got.len(), 1, "{got:?}");
            assert_eq!(got[0].2, Contact::Tangent, "{got:?}");
        }
        Err(e) => assert!(matches!(e, SurfaceError::Undecided { .. }), "{e:?}"),
    }
}

/// The exact cone's apex is a side of its net that is one point. A line out of the apex,
/// square to the axis, meets the cone there only: the curve is near the sheet only about the
/// apex, and that stretch holds the line's end, so it is one crossing at that end (the
/// pin's answer on the NURB, `Surface::base_global_line_intersect_from`).
#[test]
fn a_line_out_of_a_cones_apex_square_to_its_axis_crosses_at_its_end() {
    for (c, lean) in [
        (Point3::new(0.0, 0.0, 0.0), 0.25),
        (Point3::new(0.3, -0.2, 0.1), 0.6),
    ] {
        let f = Frame::new(c, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let cone = Cone::new(f, Length::from_mm(0.0), lean, Sense::Forward).unwrap();
        let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 2.0).unwrap();
        let s = Surface::from(Surface::from(cone).to_nurbs(&se).unwrap());
        let o = [c.x, c.y, c.z];
        for d in [[1.0, 0.4, 0.0], [-0.3, 1.0, 0.0]] {
            for (ce, end) in [
                (Extent1d::new(-3.0, 0.0).unwrap(), 0.0),
                (Extent1d::new(0.0, 2.0).unwrap(), 0.0),
            ] {
                let got = points(&hits(&line(o, d), &ce, &s, &se).unwrap());
                assert_eq!(got.len(), 1, "{lean} {d:?} {ce:?}: {got:?}");
                let (t, p, contact) = got[0];
                assert_eq!(contact, Contact::Crossing, "{lean} {d:?} {ce:?}");
                assert!((t - end).abs() <= TOL, "{lean} {d:?} {ce:?}: {t}");
                assert!((p - c).length() <= TOL, "{p:?}");
            }
        }
    }
}

/// A circle about the sphere's centre, in a plane tilted to its axis, keeps the one distance
/// from it all the way round: clear of it for little work, and never read as clear where that
/// distance is within the tolerance.
#[test]
fn a_circle_beside_the_sphere_is_clear_for_little_work() {
    let c = Point3::new(1.0, 2.0, 3.0);
    let (s, se) = sphere(c, 81.0);
    let round = Extent1d::new(0.0, TAU).unwrap();
    let about = |r: f64| -> Curve {
        let f = Frame::new(c, Vec3::new(0.3, -0.2, 1.0), Vec3::new(1.0, 0.1, 0.0)).unwrap();
        Circle::new(f, Length::from_mm(r), Sense::Forward)
            .unwrap()
            .into()
    };
    // Without the drop along the normal, 3 mm beside takes over 21 000 units.
    for (gap, work) in [(3.0, 16_000), (-3.0, 16_000), (0.1, 60_000)] {
        let mut b = Budget::new(work);
        let h = intersect_curve(
            &about(81.0 - gap),
            &round,
            &s,
            &se,
            zone(),
            &mut b,
            &Stop::new(),
        );
        assert_eq!(h.unwrap(), [], "gap {gap}");
    }
    let mut b = Budget::new(200_000);
    let h = intersect_curve(
        &about(81.0 - 0.5 * TOL),
        &round,
        &s,
        &se,
        zone(),
        &mut b,
        &Stop::new(),
    );
    assert!(!matches!(h, Ok(h) if h.is_empty()));
}

/// Degree 2 in u, 1 in v (two spans, knot 0.5): the boundary `u = 0` is the polyline
/// `(0, 0, 0) (1, 0, 0) (2, 0.5, 0)`; rational with weights 3 and 2 on interior points.
fn strip(rational: bool) -> NurbsSurface<3> {
    let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
    let points = vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [2.0, 0.5, 0.0],
        [0.0, 1.0, 1.0],
        [1.0, 1.0, 1.0],
        [2.0, 1.5, 1.0],
        [0.0, 2.0, 0.0],
        [1.0, 2.0, 0.0],
        [2.0, 2.5, 0.0],
    ];
    let weights = rational
        .then(|| Net::new(3, 3, vec![1.0, 3.0, 1.0, 2.0, 2.0, 2.0, 1.0, 1.0, 1.0]).unwrap());
    NurbsSurface::new(u, v, Net::new(3, 3, points).unwrap(), weights).unwrap()
}

#[test]
fn a_line_along_a_straight_boundary_span_overlaps_it_with_no_search() {
    for rational in [false, true] {
        let s = Surface::from(strip(rational));
        let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        // Along the first span, (0.2 + t, 0, 0).
        let first = (
            line([0.2, 0.0, 0.0], [1.0, 0.0, 0.0]),
            Extent1d::new(0.0, 0.6),
        );
        // Along the second, slanted span, (1 + t, 0.5 t, 0).
        let second = (
            line([1.0, 0.0, 0.0], [1.0, 0.5, 0.0]),
            Extent1d::new(0.1, 0.9),
        );
        for (c, ce) in [first, second] {
            let ce = ce.unwrap();
            let mut budget = Budget::new(0);
            let got = intersect_curve(&c, &ce, &s, &se, zone(), &mut budget, &Stop::new());
            assert_eq!(got.unwrap(), vec![CurveSurfaceHit::Overlap { t: ce }]);
            assert_eq!(budget.used(), 0);
        }
    }
}

#[test]
fn a_line_off_the_boundary_or_outside_the_extent_is_no_overlap() {
    let s = Surface::from(strip(false));
    let overlaps = |c: &Curve, se: &Extent2d| {
        let ce = Extent1d::new(0.0, 0.6).unwrap();
        let got = hits(c, &ce, &s, se).unwrap();
        got.iter()
            .any(|h| matches!(h, CurveSurfaceHit::Overlap { .. }))
    };
    let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    // 100 tolerances below the boundary, off the surface.
    let below = line([0.2, 0.0, -100.0 * TOL], [1.0, 0.0, 0.0]);
    assert!(!overlaps(&below, &whole));
    // On the boundary, but the face's extent stops short of `u = 0`.
    let on = line([0.2, 0.0, 0.0], [1.0, 0.0, 0.0]);
    let inner = Extent2d::from_bounds(0.1, 0.0, 1.0, 1.0).unwrap();
    assert!(!overlaps(&on, &inner));
}

/// The quarter annulus `1 <= r <= 2`, `x, y >= 0` of the plane `z = 0`: a rational quadratic
/// arc in u, straight in v (`r = 1 + v`), its point `i, j` raised by `lift` (row N1a).
fn annulus(lift: Option<(usize, f64)>) -> Surface {
    let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let mut points = vec![
        [1.0, 0.0, 0.0],
        [2.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [2.0, 2.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 2.0, 0.0],
    ];
    if let Some((i, z)) = lift {
        points[i][2] = z;
    }
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let weights = Net::new(3, 2, vec![1.0, 1.0, w, w, 1.0, 1.0]).unwrap();
    let points = Net::new(3, 2, points).unwrap();
    Surface::from(NurbsSurface::new(u, v, points, Some(weights)).unwrap())
}

/// The overlaps' ends, after checking that every hit is one.
fn stretches(h: &[CurveSurfaceHit]) -> Vec<[f64; 2]> {
    h.iter()
        .map(|h| match h {
            CurveSurfaceHit::Overlap { t } => [t.min(), t.max()],
            CurveSurfaceHit::Point { .. } => panic!("{h:?}"),
        })
        .collect()
}

fn same(got: &[[f64; 2]], want: &[[f64; 2]]) {
    assert_eq!(got.len(), want.len(), "{got:?} vs {want:?}");
    for (g, w) in got.iter().flatten().zip(want.iter().flatten()) {
        assert!((g - w).abs() <= 4.0 * TOL, "{got:?} vs {want:?}");
    }
}

#[test]
fn a_line_in_a_flat_patch_overlaps_it_where_the_patch_covers_it() {
    let s = annulus(None);
    let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let on = |o: [f64; 3], d: [f64; 3], a: f64, b: f64| {
        stretches(&hits(&line(o, d), &Extent1d::new(a, b).unwrap(), &s, &se).unwrap())
    };
    // y = 0.5: in over the inner arc, out over the outer one.
    let (lo, hi) = (0.75f64.sqrt(), 3.75f64.sqrt());
    same(
        &on([0.0, 0.5, 0.0], [1.0, 0.0, 0.0], -1.0, 3.0),
        &[[lo, hi]],
    );
    // From inside the patch out of it, and wholly inside.
    same(
        &on([0.0, 0.5, 0.0], [1.0, 0.0, 0.0], 1.0, 3.0),
        &[[1.0, hi]],
    );
    same(
        &on([0.0, 0.5, 0.0], [1.0, 0.0, 0.0], 1.0, 1.5),
        &[[1.0, 1.5]],
    );
    // x + y = 1.2 crosses both straight sides and the hole: x^2 + (1.2 - x)^2 = 1.
    let half = 0.14f64.sqrt();
    let (a, b) = (0.6 - half, 0.6 + half);
    assert!((a * a + (1.2 - a) * (1.2 - a) - 1.0).abs() < 1e-12);
    same(
        &on([0.0, 1.2, 0.0], [1.0, -1.0, 0.0], -1.0, 2.0),
        &[[0.0, a], [b, 1.2]],
    );
    // Beside the patch, in its plane.
    same(&on([0.0, 3.2, 0.0], [1.0, -1.0, 0.0], -1.0, 4.0), &[]);
    same(&on([0.0, 0.3, 0.0], [1.0, 0.0, 0.0], -1.0, 0.5), &[]);
}

#[test]
fn a_line_in_a_flat_patch_is_cut_by_the_extent() {
    let s = annulus(None);
    // r <= 1.5 only: y = 0.5 leaves where x^2 = 2.
    let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 0.5).unwrap();
    let c = line([0.0, 0.5, 0.0], [1.0, 0.0, 0.0]);
    let got = hits(&c, &Extent1d::new(-1.0, 3.0).unwrap(), &s, &se).unwrap();
    same(&stretches(&got), &[[0.75f64.sqrt(), 2.0f64.sqrt()]]);
}

#[test]
fn a_line_touching_a_flat_patch_in_its_plane_is_never_read_as_clear() {
    let s = annulus(None);
    let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let ce = Extent1d::new(-1.0, 4.0).unwrap();
    // x + y = 2 sqrt 2 touches the outer arc from outside; (2, 0) is a corner x = 2 touches.
    for (o, d) in [
        ([0.0, 8.0f64.sqrt(), 0.0], [1.0, -1.0, 0.0]),
        ([2.0, -1.0, 0.0], [0.0, 1.0, 0.0]),
    ] {
        match hits(&line(o, d), &ce, &s, &se) {
            Ok(h) => assert!(!h.is_empty()),
            Err(e) => assert!(matches!(e, SurfaceError::Undecided { .. }), "{e:?}"),
        }
    }
}

#[test]
fn a_line_leaving_a_flat_patch_from_its_side_touches_it_there() {
    let s = annulus(None);
    let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let r = core::f64::consts::SQRT_2;
    // From the outer arc outwards, from the corner (2, 0) on, and ending at the inner arc.
    for (o, d, at) in [
        ([r, r, 0.0], [1.0, 1.0, 0.0], 0.0),
        ([2.0, 0.0, 0.0], [1.0, -1.0, 0.0], 0.0),
        ([0.0, 0.0, 0.0], [0.5 * r, 0.5 * r, 0.0], 1.0),
    ] {
        let c = line(o, d);
        let got = points(&hits(&c, &Extent1d::new(0.0, 1.0).unwrap(), &s, &se).unwrap());
        let [(t, p, contact)] = got.as_slice() else {
            panic!("{got:?}");
        };
        assert!((t - at).abs() <= 4.0 * TOL, "{got:?}");
        assert!((*p - c.point(at)).length() <= 4.0 * TOL, "{got:?}");
        assert_eq!(*contact, Contact::Tangent);
    }
}

#[test]
fn a_line_along_a_straight_side_of_a_flat_patch_overlaps_it_between_its_ends() {
    let s = annulus(None);
    let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    // The side y = 0 runs from x = 1 to x = 2, and the line on it or half a tolerance off.
    for y in [0.0, 0.5 * TOL, -0.5 * TOL] {
        for (a, b, want) in [
            (-1.0, 3.0, [1.0, 2.0]),
            (1.5, 3.0, [1.5, 2.0]),
            (0.5, 1.5, [1.0, 1.5]),
        ] {
            let c = line([0.0, y, 0.0], [1.0, 0.0, 0.0]);
            let got = hits(&c, &Extent1d::new(a, b).unwrap(), &s, &se).unwrap();
            same(&stretches(&got), &[want]);
        }
    }
    // Four tolerances outside it, the line is clear.
    let c = line([0.0, -4.0 * TOL, 0.0], [1.0, 0.0, 0.0]);
    let got = hits(&c, &Extent1d::new(1.2, 3.0).unwrap(), &s, &se).unwrap();
    assert_eq!(got, vec![]);
}

#[test]
fn a_line_out_of_the_plane_or_a_bent_patch_is_searched_as_before() {
    let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let ce = Extent1d::new(-1.0, 3.0).unwrap();
    // 100 tolerances above the patch, and through it.
    let above = line([0.0, 0.5, 100.0 * TOL], [1.0, 0.0, 0.0]);
    assert_eq!(hits(&above, &ce, &annulus(None), &se).unwrap(), vec![]);
    let through = line([1.0, 1.0, -0.5], [0.0, 0.0, 1.0]);
    let got = points(&hits(&through, &ce, &annulus(None), &se).unwrap());
    assert_eq!(got.len(), 1, "{got:?}");
    assert!((got[0].0 - 0.5).abs() <= 4.0 * TOL);
    // One outer corner raised: the line in z = 0 is on the patch at no stretch.
    let got = hits(
        &line([0.0, 0.5, 0.0], [1.0, 0.0, 0.0]),
        &ce,
        &annulus(Some((5, 0.5))),
        &se,
    );
    assert!(
        !matches!(&got, Ok(h) if h.iter().any(|h| matches!(h, CurveSurfaceHit::Overlap { .. }))),
        "{got:?}"
    );
}
