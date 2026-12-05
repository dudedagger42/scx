// Written for solidcorex. Apache-2.0.
//! Blend curves and end deformations (research 88, curve port slice 6), against closed forms
//! and an independent measure of each end's contact. Ported from the pin's `curve::blend`
//! tests (two lines at G0, G1 and G2; a circle's arc to a line at G2; the shape factor; the
//! refusals) and its `deform_and_backedges` test; the rest are new.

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

use std::f64::consts::FRAC_PI_2;
use std::sync::Arc;

use scx_curve::{
    BlendEnd, BlendError, Circle, Contact, Curve, CurveError, DeformError, End, EndTangent,
    EndTarget, Line, Side,
};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn unit(x: f64, y: f64, z: f64) -> UnitVec3 {
    Vec3::new(x, y, z).normalized().unwrap()
}

fn ext(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

fn segment(a: Point3, b: Point3) -> Curve {
    Curve::Line(Line::through(a, b).unwrap())
}

fn nurbs(degree: usize, knots: &[f64], points: &[[f64; 3]], weights: Option<&[f64]>) -> Curve {
    let k = KnotVector::new(degree, knots.to_vec()).unwrap();
    Curve::Nurbs(Arc::new(
        NurbsCurve::new(k, points.to_vec(), weights.map(<[f64]>::to_vec)).unwrap(),
    ))
}

/// The pin's test cubic: six control points, knots at 0.3 and 0.6.
fn cubic() -> Curve {
    nurbs(
        3,
        &[0.0, 0.0, 0.0, 0.0, 0.3, 0.6, 1.0, 1.0, 1.0, 1.0],
        &[
            [0.0, 0.0, 0.0],
            [1.0, 2.0, 0.0],
            [3.0, 3.0, 1.0],
            [5.0, 1.0, 0.0],
            [6.0, -1.0, 2.0],
            [8.0, 0.0, 0.0],
        ],
        None,
    )
}

fn end<'a>(curve: &'a Curve, over: Extent1d, e: End, contact: Contact, shape: f64) -> BlendEnd<'a> {
    BlendEnd {
        curve,
        over,
        end: e,
        contact,
        shape,
    }
}

fn close(a: Point3, b: Point3, tol: f64) -> bool {
    a.distance(b) < tol
}

/// The Frenet curvature vector `((d1 x d2) x d1) / |d1|^4`.
fn curvature_vector(d1: Vec3, d2: Vec3) -> Vec3 {
    let l2 = d1.length_squared();
    d1.cross(d2).cross(d1) * (1.0 / (l2 * l2))
}

/// The contact two jets make, measured independently of the construction: G0 where the
/// points agree to `tol`, G1 where the unit tangents agree too, G2 where the curvature vectors
/// agree too (each to `tol`, relative to its size). `d1` of each points the same way.
fn contact(a: (Point3, Vec3, Vec3), b: (Point3, Vec3, Vec3), tol: f64) -> Option<Contact> {
    if !close(a.0, b.0, tol * (1.0 + a.0.to_vec().length())) {
        return None;
    }
    let (ta, tb) = (a.1.normalized()?, b.1.normalized()?);
    if (*ta - *tb).length() > tol {
        return Some(Contact::G0);
    }
    let (ka, kb) = (curvature_vector(a.1, a.2), curvature_vector(b.1, b.2));
    if (ka - kb).length() > tol * (1.0 + ka.length()) {
        return Some(Contact::G1);
    }
    Some(Contact::G2)
}

/// The jet of `c` at `t` from `side`, its first derivative negated when `flip`.
fn jet(c: &Curve, t: f64, side: Approach, flip: bool) -> (Point3, Vec3, Vec3) {
    let j = c.jet::<2>(t, side);
    let s = if flip { -1.0 } else { 1.0 };
    (j.point, j.d[0] * s, j.d[1])
}

/// The contact the blend makes at each end: the first curve arriving at its end, the blend
/// leaving; the blend arriving at its end, the second curve leaving.
fn contacts(b: &NurbsCurve<3>, from: &BlendEnd<'_>, to: &BlendEnd<'_>) -> [Option<Contact>; 2] {
    let blend = Curve::Nurbs(Arc::new(b.clone()));
    let at = |e: &BlendEnd<'_>| match e.end {
        End::Start => (e.over.min(), Approach::Above),
        End::End => (e.over.max(), Approach::Below),
    };
    // the first curve leaves its end along the blend's direction: at its start turned round
    let (t, side) = at(from);
    let a = jet(from.curve, t, side, from.end == End::Start);
    let first = contact(a, jet(&blend, 0.0, Approach::Above, false), 1e-9);
    let (t, side) = at(to);
    let c = jet(to.curve, t, side, to.end == End::End);
    let second = contact(jet(&blend, 1.0, Approach::Below, false), c, 1e-9);
    [first, second]
}

/// Two lines, the first ending at (10, 0, 0) along +x, the second starting at (20, 5, 0)
/// along +x: the blend at G0, G1 and G2 is of degree 1, 3 and 5, its ends on the lines' and
/// its contact measured at least the one asked at both ends (the pin's
/// `two_lines_at_g0_g1_and_g2`).
#[test]
fn two_lines_at_g0_g1_and_g2() {
    let a = segment(p(0.0, 0.0, 0.0), p(10.0, 0.0, 0.0));
    let b = segment(p(20.0, 5.0, 0.0), p(30.0, 5.0, 0.0));
    let chord = Vec3::new(10.0, 5.0, 0.0).length();
    for c in [Contact::G0, Contact::G1, Contact::G2] {
        let from = end(&a, ext(0.0, 1.0), End::End, c, 0.3);
        let to = end(&b, ext(0.0, 1.0), End::Start, c, 0.3);
        let r = Curve::blend_to(&from, &to).unwrap();
        let n = r.degree();
        assert_eq!(n, 2 * c.order() + 1, "{c:?}");
        let pts: Vec<Point3> = r.points().iter().map(|&q| Point3::from(q)).collect();
        assert_eq!(pts.len(), n + 1);
        for m in contacts(&r, &from, &to) {
            assert!(m >= Some(c), "{c:?}: {m:?}");
        }
        assert!(close(pts[0], p(10.0, 0.0, 0.0), 1e-12));
        assert!(close(pts[n], p(20.0, 5.0, 0.0), 1e-12));
        if c.order() >= 1 {
            // the inner points on each line's tangent, 0.3 of the chord from the end
            assert!(close(pts[1], p(10.0 + 0.3 * chord, 0.0, 0.0), 1e-12));
            assert!(close(pts[n - 1], p(20.0 - 0.3 * chord, 5.0, 0.0), 1e-12));
        }
        if c == Contact::G2 {
            // a line has no curvature: the second points stay on the tangents
            assert!(pts[2].y.abs() < 1e-12);
            assert!((pts[n - 2].y - 5.0).abs() < 1e-12);
        }
    }
}

/// A quarter circle of radius 10 (curvature 1/10) ending at (0, 10, 0) along -x, to a line
/// starting at (-10, 14, 0) along -x: met at G2 the blend's curvature at its start is the
/// circle's, pointing the same way, towards the centre (the pin's
/// `a_circle_arc_to_a_line_at_g2`, on an exact circle where the pin built its arc as a
/// rational Bezier).
#[test]
fn a_circle_arc_to_a_line_at_g2() {
    let arc =
        Curve::Circle(Circle::new(Frame::WORLD, Length::from_mm(10.0), Sense::Forward).unwrap());
    let b = segment(p(-10.0, 14.0, 0.0), p(-20.0, 14.0, 0.0));
    let from = end(&arc, ext(0.0, FRAC_PI_2), End::End, Contact::G2, 0.4);
    let to = end(&b, ext(0.0, 1.0), End::Start, Contact::G1, 0.4);
    let r = Curve::blend_to(&from, &to).unwrap();
    assert_eq!(r.degree(), 4);
    let [first, second] = contacts(&r, &from, &to);
    assert_eq!(first, Some(Contact::G2));
    assert!(second >= Some(Contact::G1));
    let blend = Curve::Nurbs(r.clone());
    let j = blend.jet::<2>(0.0, Approach::Above);
    let k = curvature_vector(j.d[0], j.d[1]);
    assert!((k.length() - 0.1).abs() < 1e-12, "{}", k.length());
    assert!(k.y < 0.0);
    assert!(close(Point3::from(r.points()[0]), p(0.0, 10.0, 0.0), 1e-12));
}

/// A larger shape factor sets the inner control points farther along the tangents (the
/// pin's `a_larger_shape_factor_pushes_the_inner_points_out`).
#[test]
fn a_larger_shape_factor_pushes_the_inner_points_out() {
    let a = segment(p(0.0, 0.0, 0.0), p(10.0, 0.0, 0.0));
    let b = segment(p(20.0, 5.0, 0.0), p(20.0, 15.0, 0.0));
    for c in [Contact::G1, Contact::G2] {
        let mut last: Option<(f64, f64, f64)> = None;
        for shape in [0.1, 0.25, 0.5, 1.0] {
            let r = Curve::blend_to(
                &end(&a, ext(0.0, 1.0), End::End, c, shape),
                &end(&b, ext(0.0, 1.0), End::Start, c, shape),
            )
            .unwrap();
            let pts: Vec<Point3> = r.points().iter().map(|&q| Point3::from(q)).collect();
            let n = r.degree();
            let from_a = pts[1].distance(pts[0]);
            let from_b = pts[n - 1].distance(pts[n]);
            let second = pts[2].distance(pts[0]);
            if let Some((fa, fb, s2)) = last {
                let further = c == Contact::G1 || second > s2;
                assert!(from_a > fa && from_b > fb && further, "{c:?} {shape}");
            }
            last = Some((from_a, from_b, second));
        }
    }
}

/// A tangent of no length at an end met at G1 or G2 is refused (at G0 the end is enough),
/// and so are coincident ends and a shape factor that is not finite and positive (the pin's
/// `degenerate_asks_are_refused`).
#[test]
fn degenerate_asks_are_refused() {
    // a quadratic whose first two control points coincide: no tangent at its start
    let stub = nurbs(
        2,
        &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        &[[0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [10.0, 0.0, 0.0]],
        None,
    );
    let b = segment(p(20.0, 5.0, 0.0), p(30.0, 5.0, 0.0));
    let to = end(&b, ext(0.0, 1.0), End::Start, Contact::G1, 0.3);
    let blend = |c: Contact| Curve::blend_to(&end(&stub, ext(0.0, 1.0), End::Start, c, 0.3), &to);
    for c in [Contact::G1, Contact::G2] {
        assert_eq!(
            blend(c).unwrap_err(),
            CurveError::Blend(BlendError::NoTangent { side: Side::From })
        );
    }
    assert!(blend(Contact::G0).is_ok());
    // the second line starts where the first ends
    let a = segment(p(0.0, 0.0, 0.0), p(10.0, 0.0, 0.0));
    let touching = segment(p(10.0, 0.0, 0.0), p(20.0, 5.0, 0.0));
    let r = Curve::blend_to(
        &end(&a, ext(0.0, 1.0), End::End, Contact::G1, 0.3),
        &end(&touching, ext(0.0, 1.0), End::Start, Contact::G1, 0.3),
    );
    assert!(matches!(
        r,
        Err(CurveError::Blend(BlendError::Coincident { .. }))
    ));
    for shape in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let r = Curve::blend_to(&end(&a, ext(0.0, 1.0), End::End, Contact::G1, shape), &to);
        assert!(matches!(
            r,
            Err(CurveError::Blend(BlendError::Shape {
                side: Side::From,
                ..
            }))
        ));
    }
    // a G0 end reads no shape factor
    let r = Curve::blend_to(
        &end(&a, ext(0.0, 1.0), End::End, Contact::G0, f64::NAN),
        &to,
    );
    assert!(r.is_ok());
}

/// A blend from a NURBS curve's start: the curve is taken over the extent asked, and the
/// blend leaves its start against the curve's direction, at G2.
#[test]
fn a_blend_from_a_spline_start_at_g2() {
    let c = cubic();
    let b = segment(p(-5.0, 4.0, 1.0), p(-9.0, 6.0, 1.0));
    let from = end(&c, ext(0.1, 0.9), End::Start, Contact::G2, 0.3);
    let to = end(&b, ext(0.0, 1.0), End::Start, Contact::G2, 0.3);
    let r = Curve::blend_to(&from, &to).unwrap();
    assert_eq!(r.degree(), 5);
    assert_eq!(
        contacts(&r, &from, &to),
        [Some(Contact::G2), Some(Contact::G2)]
    );
    // past the domain: refused
    let past = end(&c, ext(-0.5, 0.5), End::Start, Contact::G1, 0.3);
    assert!(Curve::blend_to(&past, &to).is_err());
}

fn ends(d: &scx_curve::Deformed) -> (Point3, Point3) {
    (d.curve.point(d.over.min()), d.curve.point(d.over.max()))
}

fn tangents(d: &scx_curve::Deformed) -> (UnitVec3, UnitVec3) {
    let s = d.curve.jet::<1>(d.over.min(), Approach::Above).d[0];
    let e = d.curve.jet::<1>(d.over.max(), Approach::Below).d[0];
    (s.normalized().unwrap(), e.normalized().unwrap())
}

fn at(point: Point3, tangent: EndTangent) -> EndTarget {
    EndTarget {
        point: Some(point),
        tangent,
    }
}

/// The pin's `deform_and_backedges`: the cubic's start moved to (0, 0.5, 0), its tangent kept;
/// a quadratic is raised to degree 3 first.
#[test]
fn a_spline_start_moves_to_its_target() {
    let c = cubic();
    let target = p(0.0, 0.5, 0.0);
    let d = c
        .deformed_to_ends(
            ext(0.0, 1.0),
            &at(target, EndTangent::Keep),
            &EndTarget::KEEP,
        )
        .unwrap();
    let (s, e) = ends(&d);
    assert!(close(s, target, 1e-12));
    assert!(close(e, p(8.0, 0.0, 0.0), 1e-12));
    let (ts, te) = tangents(&d);
    let (cs, ce) = (
        c.jet::<1>(0.0, Approach::Above).d[0].normalized().unwrap(),
        c.jet::<1>(1.0, Approach::Below).d[0].normalized().unwrap(),
    );
    assert!((*ts - *cs).length() < 1e-12 && (*te - *ce).length() < 1e-12);
    // the end region is translated: the curve near its start is the old one moved
    for t in [0.0, 0.02, 0.05] {
        let moved = d.curve.point(t) - c.point(t);
        assert!(
            (moved - (target - p(0.0, 0.0, 0.0))).length() < 1e-12,
            "{t}"
        );
    }
    let q = nurbs(
        2,
        &[0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0],
        &[
            [0.0, 0.0, 0.0],
            [2.0, 2.0, 0.0],
            [5.0, 2.0, 0.0],
            [8.0, 0.0, 0.0],
        ],
        None,
    );
    let d = q
        .deformed_to_ends(
            ext(0.0, 1.0),
            &at(target, EndTangent::Keep),
            &EndTarget::KEEP,
        )
        .unwrap();
    let Curve::Nurbs(n) = &d.curve else { panic!() };
    assert_eq!(n.degree(), 3);
    assert!(close(ends(&d).0, target, 1e-12));
}

/// Tangents asked at both ends: the ends land on the targets with those tangents, a degree
/// 4 curve raised to 5, and the curve's middle follows.
#[test]
fn both_ends_moved_and_turned() {
    let c = cubic().deformed_to_ends(ext(0.0, 1.0), &EndTarget::KEEP, &EndTarget::KEEP);
    assert_eq!(c.unwrap().curve, cubic());
    let (gs, ge) = (unit(0.0, 1.0, 0.0), unit(1.0, 0.0, -1.0));
    let (s, e) = (p(-1.0, 0.0, 0.5), p(9.0, 1.0, 0.0));
    let d = cubic()
        .deformed_to_ends(
            ext(0.0, 1.0),
            &at(s, EndTangent::Along(gs)),
            &at(e, EndTangent::Along(ge)),
        )
        .unwrap();
    let (ds, de) = ends(&d);
    assert!(close(ds, s, 1e-12) && close(de, e, 1e-12));
    let (ts, te) = tangents(&d);
    assert!((*ts - *gs).length() < 1e-12, "{ts:?}");
    assert!((*te - *ge).length() < 1e-12, "{te:?}");
    let quartic = cubic()
        .nurbs_form(ext(0.0, 1.0))
        .unwrap()
        .curve
        .elevate(1)
        .unwrap();
    let d = Curve::Nurbs(Arc::new(quartic))
        .deformed_to_ends(
            ext(0.0, 1.0),
            &at(s, EndTangent::Along(gs)),
            &EndTarget::KEEP,
        )
        .unwrap();
    let Curve::Nurbs(n) = &d.curve else { panic!() };
    assert_eq!(n.degree(), 5);
    assert!(close(ends(&d).0, s, 1e-12));
    assert!((*tangents(&d).0 - *gs).length() < 1e-12);
}

/// Asking for the tangent the curve already has moves the end region rigidly without
/// turning it, so the curvature there is kept (`bug:deform-kept-tangent-turns-end-over`:
/// the pin half-turns the region about the tangent).
#[test]
fn the_tangent_it_has_keeps_the_end_region() {
    let c = cubic();
    let own = c.jet::<1>(0.0, Approach::Above).d[0].normalized().unwrap();
    let shift = Vec3::new(0.0, 0.0, 1.0);
    let d = c
        .deformed_to_ends(
            ext(0.0, 1.0),
            &at(p(0.0, 0.0, 1.0), EndTangent::Along(own)),
            &EndTarget::KEEP,
        )
        .unwrap();
    for t in [0.0, 0.02, 0.05] {
        assert!(
            (d.curve.point(t) - c.point(t) - shift).length() < 1e-12,
            "{t}"
        );
    }
    // the opposite tangent: a half-turn, so the region's curvature is reversed in its plane
    let opposite = (-*own).normalized().unwrap();
    let d = c
        .deformed_to_ends(
            ext(0.0, 1.0),
            &at(p(0.0, 0.0, 0.0), EndTangent::Along(opposite)),
            &EndTarget::KEEP,
        )
        .unwrap();
    assert!((*tangents(&d).0 - *opposite).length() < 1e-12);
}

/// On a rational curve the tangent asked is the tangent made, read from the points and not
/// from the weighted points (`bug:deform-rational-end-tangent-weighted`).
#[test]
fn a_rational_curve_gets_the_tangent_asked() {
    let c = nurbs(
        3,
        &[0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0],
        &[
            [0.0, 0.0, 0.0],
            [1.0, 2.0, 0.0],
            [3.0, 3.0, 0.0],
            [6.0, 1.0, 0.0],
            [8.0, 0.0, 0.0],
        ],
        Some(&[1.0, 3.0, 0.5, 2.0, 1.0]),
    );
    let g = unit(1.0, -1.0, 0.0);
    let d = c
        .deformed_to_ends(
            ext(0.0, 1.0),
            &at(p(0.0, 1.0, 0.0), EndTangent::Along(g)),
            &EndTarget::KEEP,
        )
        .unwrap();
    assert!(close(ends(&d).0, p(0.0, 1.0, 0.0), 1e-12));
    assert!(
        (*tangents(&d).0 - *g).length() < 1e-12,
        "{:?}",
        tangents(&d).0
    );
    let Curve::Nurbs(n) = &d.curve else { panic!() };
    assert!(n.is_rational());
}

/// A line freed at both ends stays a line, between its new ends over [0, 1]; kept at an end
/// it becomes a cubic spline, the other end where it was.
#[test]
fn a_line_freed_at_both_ends_stays_a_line() {
    let l = segment(p(0.0, 0.0, 0.0), p(4.0, 0.0, 0.0));
    let free = |q: Option<Point3>| EndTarget {
        point: q,
        tangent: EndTangent::Free,
    };
    let d = l
        .deformed_to_ends(ext(0.25, 0.75), &free(Some(p(0.0, 1.0, 0.0))), &free(None))
        .unwrap();
    assert!(matches!(d.curve, Curve::Line(_)));
    assert_eq!(d.over, ext(0.0, 1.0));
    let (s, e) = ends(&d);
    assert!(close(s, p(0.0, 1.0, 0.0), 1e-15) && close(e, p(3.0, 0.0, 0.0), 1e-15));
    let d = l
        .deformed_to_ends(
            ext(0.25, 0.75),
            &at(p(0.0, 1.0, 0.0), EndTangent::Keep),
            &free(None),
        )
        .unwrap();
    let Curve::Nurbs(n) = &d.curve else { panic!() };
    assert_eq!(n.degree(), 3);
    let (s, e) = ends(&d);
    assert!(close(s, p(0.0, 1.0, 0.0), 1e-12) && close(e, p(3.0, 0.0, 0.0), 1e-12));
    // the line's ends made one: no line
    let r = l.deformed_to_ends(ext(0.0, 1.0), &free(Some(p(4.0, 0.0, 0.0))), &free(None));
    assert!(matches!(r, Err(CurveError::Degenerate(_))));
}

/// A circle's arc is deformed through its NURBS form.
#[test]
fn a_circle_arc_through_its_form() {
    let arc =
        Curve::Circle(Circle::new(Frame::WORLD, Length::from_mm(10.0), Sense::Forward).unwrap());
    let target = p(0.0, 11.0, 0.0);
    let d = arc
        .deformed_to_ends(
            ext(0.0, FRAC_PI_2),
            &EndTarget::KEEP,
            &at(target, EndTangent::Keep),
        )
        .unwrap();
    let (s, e) = ends(&d);
    assert!(close(s, p(10.0, 0.0, 0.0), 1e-12) && close(e, target, 1e-12));
    let te = tangents(&d).1;
    assert!((*te - Vec3::new(-1.0, 0.0, 0.0)).length() < 1e-12, "{te:?}");
}

/// The refusals: a tangent asked where the curve has none, a target not finite, a form whose
/// end knots are not clamped.
#[test]
fn deformation_refusals() {
    let stub = nurbs(
        3,
        &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        &[
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0],
            [5.0, 1.0, 0.0],
            [10.0, 0.0, 0.0],
        ],
        None,
    );
    let r = stub.deformed_to_ends(
        ext(0.0, 1.0),
        &EndTarget {
            point: None,
            tangent: EndTangent::Along(unit(0.0, 1.0, 0.0)),
        },
        &EndTarget::KEEP,
    );
    assert_eq!(
        r.unwrap_err(),
        CurveError::Deform(DeformError::NoTangent { end: End::Start })
    );
    let r = cubic().deformed_to_ends(
        ext(0.0, 1.0),
        &EndTarget::KEEP,
        &at(p(f64::NAN, 0.0, 0.0), EndTangent::Keep),
    );
    assert_eq!(
        r.unwrap_err(),
        CurveError::Deform(DeformError::NotFinite { end: End::End })
    );
    let open = nurbs(
        3,
        &[0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0],
        &[
            [0.0, 0.0, 0.0],
            [1.0, 2.0, 0.0],
            [3.0, 2.0, 0.0],
            [4.0, 0.0, 0.0],
        ],
        None,
    );
    let r = open.deformed_to_ends(
        ext(3.0, 4.0),
        &at(p(0.0, 0.0, 1.0), EndTangent::Keep),
        &EndTarget::KEEP,
    );
    assert!(r.is_err(), "{r:?}");
}

/// The planar cubic Bezier's turn `B' × B''` (z part) at `u`, from its control points.
fn turn_at(c: [Point3; 4], u: f64) -> f64 {
    let d = [c[1] - c[0], c[2] - c[1], c[3] - c[2]];
    let first =
        (d[0] * ((1.0 - u) * (1.0 - u)) + d[1] * (2.0 * u * (1.0 - u)) + d[2] * (u * u)) * 3.0;
    let second = ((d[1] - d[0]) * (1.0 - u) + (d[2] - d[1]) * u) * 6.0;
    first.cross(second).z
}

fn hermite_net(pts: [Point3; 2], tans: [Vec3; 2], s: scx_curve::HermiteScales) -> [Point3; 4] {
    [
        pts[0],
        pts[0] + tans[0] * (s.start / 3.0),
        pts[1] - tans[1] * (s.end / 3.0),
        pts[1],
    ]
}

#[test]
fn a_faired_hermite_has_three_equal_legs() {
    // the pin's `fair_blend` points and tangents: the legs are t, t, t with
    // t² - 8√2 t + 16 = 0, the least root 4√2 - 4
    let pts = [p(0.0, 0.0, 0.0), p(4.0, 0.0, 0.0)];
    let tans = [Vec3::new(1.0, 1.0, 0.0), Vec3::new(1.0, -1.0, 0.0)];
    let t = 4.0 * 2f64.sqrt() - 4.0;
    for no_inflection in [false, true] {
        let s = scx_curve::fair_hermite(pts, tans, no_inflection).unwrap();
        let net = hermite_net(pts, tans, s);
        for (a, b) in [(0, 1), (1, 2), (2, 3)] {
            assert!((net[a].distance(net[b]) - t).abs() < 1e-12, "{net:?}");
        }
    }
}

#[test]
fn a_faired_hermite_kept_from_inflecting_does_not() {
    // leaving along x from the origin and arriving at (4, 1) along (1, 1): the equal legs
    // (t = 1.48...) put the end's inner point just below the start's tangent line, an S; the
    // cut brings it onto that line, so the blend turns one way only
    let pts = [p(0.0, 0.0, 0.0), p(4.0, 1.0, 0.0)];
    let tans = [Vec3::X, Vec3::new(1.0, 1.0, 0.0)];
    let turns = |c| {
        (0..=40)
            .map(|i| turn_at(c, f64::from(i) / 40.0))
            .collect::<Vec<_>>()
    };
    let free = hermite_net(
        pts,
        tans,
        scx_curve::fair_hermite(pts, tans, false).unwrap(),
    );
    assert!(free[2].y < 0.0, "{free:?}");
    let t = turns(free);
    assert!(
        t.iter().any(|&x| x > 0.0) && t.iter().any(|&x| x < 0.0),
        "{t:?}"
    );
    let s = scx_curve::fair_hermite(pts, tans, true).unwrap();
    let cut = hermite_net(pts, tans, s);
    assert!(cut[2].y.abs() < 1e-12, "{cut:?}");
    assert!(turns(cut).iter().all(|&x| x >= -1e-12), "{cut:?}");
    // both scales are cut by the one fraction
    let f = scx_curve::fair_hermite(pts, tans, false).unwrap();
    assert!((s.start / f.start - s.end / f.end).abs() < 1e-15 && s.start < f.start);
}

#[test]
fn fair_hermite_refusals() {
    let pts = [p(0.0, 0.0, 0.0), p(4.0, 0.0, 0.0)];
    assert_eq!(
        scx_curve::fair_hermite(pts, [Vec3::new(0.0, 0.0, 0.0), Vec3::X], false),
        Err(BlendError::NoTangent { side: Side::From })
    );
    assert_eq!(
        scx_curve::fair_hermite(pts, [Vec3::Y, Vec3::Y], true),
        Err(BlendError::Parallel)
    );
    // parallel tangents are fine without the inflection test
    assert!(scx_curve::fair_hermite(pts, [Vec3::Y, Vec3::Y], false).is_ok());
}
