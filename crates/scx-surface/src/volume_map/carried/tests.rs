// Written for solidcorex. Apache-2.0.
//! Curves through volumes against closed forms: a line bent into a circle, a line through a
//! lattice that squares one coordinate, an affine lattice, and the parameter edits, the
//! exact image and the breaks checked against the definition of each.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_curve::{Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};

use scx_nurbs_surface::closure::{Join, Order};

use super::super::{BSplineVolume, Bend, CurveImage, KnotJoin, VolumeMap};
use super::{CurveInVolume, InVolumeError};

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn span(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

fn world() -> Frame {
    Frame::new(
        p(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn bend(d: f64) -> VolumeMap {
    VolumeMap::Bend(Bend::new(world(), Length::from_mm(d)).unwrap())
}

fn line(o: Point3, d: Vec3) -> Curve {
    Curve::Line(Line::new(o, d).unwrap())
}

fn near(a: Vec3, b: Vec3, tol: f64) {
    let scale = 1.0 + b.x.abs().max(b.y.abs()).max(b.z.abs());
    let e = (a.x - b.x)
        .abs()
        .max((a.y - b.y).abs())
        .max((a.z - b.z).abs());
    assert!(e <= tol * scale, "{a:?} vs {b:?}");
}

fn near_p(a: Point3, b: Point3, tol: f64) {
    near(a - Point3::ORIGIN, b - Point3::ORIGIN, tol);
}

fn knots(degree: usize, interior: &[f64]) -> KnotVector {
    let mut k = vec![0.0; degree + 1];
    k.extend_from_slice(interior);
    k.extend(std::iter::repeat_n(1.0, degree + 1));
    KnotVector::new(degree, k).unwrap()
}

/// The lattice over `kvs` whose control point at the Greville point `g` is `f(g)`.
fn lattice(kvs: [KnotVector; 3], f: impl Fn(Point3) -> Point3) -> Arc<BSplineVolume> {
    let grev = |kv: &KnotVector| -> Vec<f64> {
        let q = kv.degree();
        #[allow(clippy::cast_precision_loss)]
        (0..kv.point_count())
            .map(|i| kv.knots()[i + 1..=i + q].iter().sum::<f64>() / q as f64)
            .collect()
    };
    let [gu, gv, gw] = [&kvs[0], &kvs[1], &kvs[2]].map(grev);
    let mut points = Vec::new();
    for &u in &gu {
        for &v in &gv {
            for &w in &gw {
                points.push(f(p(u, v, w)));
            }
        }
    }
    Arc::new(BSplineVolume::new(kvs, points, None).unwrap())
}

/// The bend of the line `(u0, s, w0)` is the circle of radius `u0` at angle `s / d`.
#[test]
fn a_line_bent_is_a_circle_with_its_derivatives() {
    let (u0, w0, d) = (3.0, 0.5, 2.0);
    let c = CurveInVolume::in_space(
        line(p(u0, 0.0, w0), Vec3::new(0.0, 1.0, 0.0)),
        span(-2.0, 2.5),
        bend(d),
    )
    .unwrap();
    for s in [-2.0, -0.3, 0.0, 1.1, 2.5] {
        let (sn, cs) = fmath::sin_cos(s / d);
        let j = c.jet(s, Approach::Above).unwrap();
        near_p(j.point, p(u0 * cs, u0 * sn, w0), 1e-14);
        near_p(c.point(s).unwrap(), j.point, 0.0);
        let k = u0 / d;
        near(j.d[0], Vec3::new(-k * sn, k * cs, 0.0), 1e-14);
        near(j.d[1], Vec3::new(-k / d * cs, -k / d * sn, 0.0), 1e-14);
        near(
            j.d[2],
            Vec3::new(k / (d * d) * sn, -k / (d * d) * cs, 0.0),
            1e-14,
        );
    }
    assert_eq!(c.point(2.6), Err(InVolumeError::Outside { s: 2.6 }));
}

/// The lattice with `x = u^2` (degree 2, controls 0, 0, 1) and `y = v`, `z = w`: the line
/// `(s, 1/2, 1/4)` maps to `(s^2, 1/2, 1/4)`, exactly at dyadic `s`.
#[test]
fn a_line_through_a_squaring_lattice() {
    let l = lattice([knots(2, &[]), knots(1, &[]), knots(1, &[])], |g| {
        p(2.0 * g.x * g.x - g.x, g.y, g.z)
    });
    let c = CurveInVolume::in_parameters(
        line(p(0.0, 0.5, 0.25), Vec3::new(1.0, 0.0, 0.0)),
        span(0.0, 1.0),
        l,
        None,
    )
    .unwrap();
    for s in [0.0, 0.25, 0.5, 0.875, 1.0] {
        let j = c.jet(s, Approach::Above).unwrap();
        assert_eq!(j.point, p(s * s, 0.5, 0.25));
        assert_eq!(j.d[0], Vec3::new(2.0 * s, 0.0, 0.0));
        assert_eq!(j.d[1], Vec3::new(2.0, 0.0, 0.0));
        assert_eq!(j.d[2], Vec3::new(0.0, 0.0, 0.0));
    }
    // the lattice's domain bounds the image
    let wide = CurveInVolume::in_parameters(
        line(p(0.0, 0.5, 0.25), Vec3::new(1.0, 0.0, 0.0)),
        span(0.0, 2.0),
        lattice([knots(1, &[]), knots(1, &[]), knots(1, &[])], |g| g),
        None,
    )
    .unwrap();
    assert!(matches!(wide.point(1.5), Err(InVolumeError::Volume(_))));
}

/// An affine lattice is the affine map: a cubic's jet through it is the map of the jet.
#[test]
fn an_affine_lattice_carries_the_jet_linearly() {
    let a = Affine::from_axes(
        Vec3::new(2.0, 0.5, 0.0),
        Vec3::new(-0.25, 1.0, 0.5),
        Vec3::new(0.0, 0.75, 3.0),
        p(1.0, -2.0, 0.5),
    );
    let l = lattice([knots(1, &[]), knots(2, &[0.5]), knots(1, &[])], |g| {
        a.apply(g)
    });
    let cubic = NurbsCurve::new(
        knots(3, &[]),
        vec![
            [0.1, 0.2, 0.3],
            [0.9, 0.1, 0.5],
            [0.2, 0.8, 0.7],
            [0.6, 0.9, 0.2],
        ],
        None,
    )
    .unwrap();
    let curve = Curve::Nurbs(Arc::new(cubic));
    let c = CurveInVolume::in_parameters(curve.clone(), span(0.0, 1.0), l, None).unwrap();
    for s in [0.0, 0.3, 0.5, 0.71, 1.0] {
        let want = curve.jet::<3>(s, Approach::Above);
        let got = c.jet(s, Approach::Above).unwrap();
        near_p(got.point, a.apply(want.point), 1e-14);
        for i in 0..3 {
            near(got.d[i], a.apply_vec(want.d[i]), 1e-13);
        }
    }
}

/// Reparametrising, reversing, trimming and transforming change the parameter or the
/// image by their definitions.
#[test]
fn edits_follow_their_definitions() {
    let c = CurveInVolume::in_space(
        line(p(3.0, 0.0, 0.5), Vec3::new(0.0, 1.0, 0.0)),
        span(-2.0, 2.0),
        bend(2.0),
    )
    .unwrap();
    // [-2, 2] onto [10, 12]: r = 10 + (s + 2) / 2
    let r = c.reparametrized(span(10.0, 12.0)).unwrap();
    for s in [-2.0, -0.5, 1.0, 2.0] {
        let rr = 10.0 + (s + 2.0) / 2.0;
        near_p(r.point(rr).unwrap(), c.point(s).unwrap(), 1e-15);
        let (jr, jc) = (
            r.jet(rr, Approach::Above).unwrap(),
            c.jet(s, Approach::Above).unwrap(),
        );
        near(jr.d[0], jc.d[0] * 2.0, 1e-14);
        near(jr.d[1], jc.d[1] * 4.0, 1e-14);
        near(jr.d[2], jc.d[2] * 8.0, 1e-14);
    }
    let rev = c.reversed();
    assert_eq!(rev.over(), span(-2.0, 2.0));
    for s in [-1.5, 0.25, 2.0] {
        near_p(rev.point(-s).unwrap(), c.point(s).unwrap(), 0.0);
        near(
            rev.jet(-s, Approach::Above).unwrap().d[0],
            -c.jet(s, Approach::Above).unwrap().d[0],
            1e-15,
        );
    }
    let t = c.trimmed(span(-1.0, 0.5)).unwrap();
    assert_eq!(t.point(0.0).unwrap(), c.point(0.0).unwrap());
    assert!(t.point(1.0).is_err());
    assert_eq!(c.trimmed(span(-1.0, 3.0)), Err(InVolumeError::BadSpan));
    let a = Affine::from_axes(
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(-1.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        p(5.0, 0.0, -1.0),
    );
    let m = c.transformed(&a).transformed(&a);
    for s in [-2.0, 0.3, 1.7] {
        near_p(
            m.point(s).unwrap(),
            a.apply(a.apply(c.point(s).unwrap())),
            1e-14,
        );
        near(
            m.jet(s, Approach::Above).unwrap().d[1],
            a.apply_vec(a.apply_vec(c.jet(s, Approach::Above).unwrap().d[1])),
            1e-14,
        );
    }
}

/// The exact image, where there is one, runs through the same points at its parameter.
#[test]
fn the_exact_image_matches_the_points() {
    let a = Affine::translation(Vec3::new(1.0, 2.0, 3.0));
    let c = CurveInVolume::in_space(
        line(p(3.0, 0.0, 0.5), Vec3::new(0.0, 1.0, 0.0)),
        span(-2.0, 2.0),
        bend(2.0),
    )
    .unwrap()
    .reparametrized(span(0.0, 1.0))
    .unwrap()
    .transformed(&a);
    let Some(CurveImage::Exact { curve, param, .. }) = c.exact().unwrap() else {
        panic!("a bent line along v has an exact image");
    };
    assert!(matches!(curve, Curve::Circle(_)));
    let (k, sh) = match param {
        super::super::CurveParam::Same => (1.0, 0.0),
        super::super::CurveParam::Affine { scale, shift } => (scale, shift),
    };
    for s in [0.0, 0.2, 0.5, 1.0] {
        near_p(curve.point(k * s + sh), c.point(s).unwrap(), 1e-14);
    }
    // a lattice has no exact image
    let l = lattice([knots(1, &[]), knots(1, &[]), knots(1, &[])], |g| g);
    let through = CurveInVolume::in_parameters(
        line(p(0.0, 0.5, 0.5), Vec3::new(1.0, 0.0, 0.0)),
        span(0.0, 1.0),
        l,
        None,
    )
    .unwrap();
    assert_eq!(through.exact(), Ok(None));
}

/// Breaks: the ends, a cubic's knots by multiplicity, a line's crossing of a lattice knot
/// with the lattice's join, and the refusals.
#[test]
fn breaks_by_knot_and_crossing() {
    let cubic = NurbsCurve::new(
        KnotVector::new(
            3,
            vec![0.0, 0.0, 0.0, 0.0, 0.25, 0.5, 0.5, 1.0, 1.0, 1.0, 1.0],
        )
        .unwrap(),
        (0..7).map(|i| [f64::from(i), 0.0, 1.0]).collect(),
        None,
    )
    .unwrap();
    let c =
        CurveInVolume::in_space(Curve::Nurbs(Arc::new(cubic)), span(0.0, 1.0), bend(5.0)).unwrap();
    assert_eq!(
        c.breaks().unwrap(),
        vec![
            (0.0, KnotJoin::Broken),
            (0.25, KnotJoin::C(2)),
            (0.5, KnotJoin::C(1)),
            (1.0, KnotJoin::Broken),
        ]
    );
    // u knot 0.5 repeated once at degree 2: C1; the line u = s crosses it at s = 0.5
    let l = lattice([knots(2, &[0.5]), knots(1, &[]), knots(1, &[])], |g| g);
    let through = |curve: Curve| {
        CurveInVolume::in_parameters(curve, span(0.0, 1.0), l.clone(), None).unwrap()
    };
    let crossing = through(line(p(0.0, 0.5, 0.5), Vec3::new(1.0, 0.0, 0.0)));
    assert_eq!(
        crossing.breaks().unwrap(),
        vec![
            (0.0, KnotJoin::Broken),
            (0.5, KnotJoin::C(1)),
            (1.0, KnotJoin::Broken)
        ]
    );
    // reparametrised, the crossing moves with the parameter
    assert_eq!(
        crossing
            .reparametrized(span(2.0, 6.0))
            .unwrap()
            .breaks()
            .unwrap(),
        vec![
            (2.0, KnotJoin::Broken),
            (4.0, KnotJoin::C(1)),
            (6.0, KnotJoin::Broken)
        ]
    );
    // a line in v alone never meets the u knot
    let along_v = through(line(p(0.25, 0.0, 0.5), Vec3::new(0.0, 1.0, 0.0)));
    assert_eq!(
        along_v.breaks().unwrap(),
        vec![(0.0, KnotJoin::Broken), (1.0, KnotJoin::Broken)]
    );
    // a cubic across the knot, symmetric about it: one crossing at its middle
    let bow = NurbsCurve::new(
        knots(3, &[]),
        vec![
            [0.1, 0.5, 0.5],
            [0.4, 0.6, 0.5],
            [0.6, 0.6, 0.5],
            [0.9, 0.5, 0.5],
        ],
        None,
    )
    .unwrap();
    let b = through(Curve::Nurbs(Arc::new(bow))).breaks().unwrap();
    assert_eq!(b.len(), 3);
    assert!((b[1].0 - 0.5).abs() <= 1e-15, "{b:?}");
    assert_eq!(b[1].1, KnotJoin::C(1));
    // a curve that may meet an unbend's cut (x <= 0 on y = 0)
    let unbend = VolumeMap::Unbend(Bend::new(world(), Length::from_mm(2.0)).unwrap());
    let across = CurveInVolume::in_space(
        line(p(-1.0, -1.0, 0.0), Vec3::new(0.0, 1.0, 0.0)),
        span(0.0, 2.0),
        unbend.clone(),
    )
    .unwrap();
    assert_eq!(across.breaks(), Err(InVolumeError::OnCut));
    let clear = CurveInVolume::in_space(
        line(p(1.0, -1.0, 0.0), Vec3::new(0.0, 1.0, 0.0)),
        span(0.0, 2.0),
        unbend,
    )
    .unwrap();
    assert_eq!(clear.breaks().unwrap().len(), 2);
}

/// The crossings of each kind of curve with a lattice's knot planes: every break between
/// the ends is a point of the base curve on a knot plane, and their number is the closed
/// form's; a curve in a knot plane is refused by name.
#[test]
fn breaks_where_each_kind_crosses_a_knot_plane() {
    use scx_curve::{Circle, Ellipse, Hyperbola, Parabola};
    use scx_num::frame::Sense;
    use std::f64::consts::{FRAC_PI_2, PI};

    // u knot 0.5 (C1) and v knot 0.25 (C0)
    let l = lattice([knots(2, &[0.5]), knots(1, &[0.25]), knots(1, &[])], |g| g);
    let through = |curve: Curve, a: f64, b: f64| {
        CurveInVolume::in_parameters(curve.clone(), span(a, b), l.clone(), None)
            .unwrap()
            .breaks()
            .map(|x| (curve, x))
    };
    let check = |(curve, b): (Curve, Vec<(f64, KnotJoin)>), count: usize| {
        assert_eq!(b.len(), count + 2, "{b:?}");
        for &(t, j) in &b[1..b.len() - 1] {
            let q = curve.point(t);
            let on_u = (q.x - 0.5).abs() <= 1e-15 && j == KnotJoin::C(1);
            let on_v = (q.y - 0.25).abs() <= 1e-15 && j == KnotJoin::C(0);
            assert!(on_u || on_v, "{t} {q:?} {j:?}");
        }
        b
    };
    let flat = Frame::new(
        p(0.5, 0.5, 0.5),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    // a circle about (0.5, 0.5) of radius 0.4: u = 0.5 at t = pi/2, 3pi/2; v = 0.25 twice
    let circle = Curve::Circle(Circle::new(flat, Length::from_mm(0.4), Sense::Forward).unwrap());
    let b = check(through(circle.clone(), 0.1, 6.2).unwrap(), 4);
    assert!(b.iter().any(|x| (x.0 - FRAC_PI_2).abs() <= 1e-15));
    assert!(b.iter().any(|x| (x.0 - 3.0 * FRAC_PI_2).abs() <= 1e-15));
    // past a turn: the same crossings a turn on
    check(through(circle, 2.0 * PI + 0.1, 4.0 * PI - 0.1).unwrap(), 4);
    let ellipse = Curve::Ellipse(
        Ellipse::new(
            flat,
            Length::from_mm(0.45),
            Length::from_mm(0.2),
            Sense::Reversed,
        )
        .unwrap(),
    );
    // an ellipse 0.45 by 0.2 meets u = 0.5 at t = +-pi/2 and stays clear of v = 0.25
    check(through(ellipse, -3.0, 3.0).unwrap(), 2);
    // a parabola from (0.3, 0.5): u = 0.3 + 0.1 t^2 is 0.5 at t = +-sqrt 2
    let corner = Frame::new(
        p(0.3, 0.5, 0.5),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let parabola =
        Curve::Parabola(Parabola::new(corner, Length::from_mm(0.1), Sense::Forward).unwrap());
    let b = check(through(parabola, -1.6, 1.6).unwrap(), 3);
    assert!((b[1].0 + 2.0_f64.sqrt()).abs() <= 1e-15 && (b[3].0 - 2.0_f64.sqrt()).abs() <= 1e-15);
    // a hyperbola's branch about (0.1, 0.5): u = 0.1 + 0.3 cosh t
    let centre = Frame::new(
        p(0.1, 0.5, 0.5),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let hyperbola = Curve::Hyperbola(
        Hyperbola::new(
            centre,
            Length::from_mm(0.3),
            Length::from_mm(0.2),
            Sense::Forward,
        )
        .unwrap(),
    );
    check(through(hyperbola, -1.2, 1.2).unwrap(), 3);
    // a rational quarter circle about (0.5, 0.0) of radius 0.4 from (0.9, 0) to (0.5, 0.4)
    // crosses v = 0.25 once and reaches u = 0.5 only at its end
    let r = 0.5_f64.sqrt();
    let quarter = NurbsCurve::new(
        knots(2, &[]),
        vec![[0.9, 0.0, 0.5], [0.9, 0.4, 0.5], [0.5, 0.4, 0.5]],
        Some(vec![1.0, r, 1.0]),
    )
    .unwrap();
    check(
        through(Curve::Nurbs(Arc::new(quarter)), 0.0, 1.0).unwrap(),
        1,
    );
    // a curve in the knot plane u = 0.5 follows it: no break inside
    let in_plane = NurbsCurve::new(
        knots(2, &[]),
        vec![[0.5, 0.1, 0.2], [0.5, 0.15, 0.6], [0.5, 0.2, 0.9]],
        None,
    )
    .unwrap();
    assert_eq!(
        through(Curve::Nurbs(Arc::new(in_plane)), 0.0, 1.0)
            .unwrap()
            .1,
        vec![(0.0, KnotJoin::Broken), (1.0, KnotJoin::Broken)]
    );
    // a polyline in the plane, then off it: it leaves at its corner, joined as the rougher
    // of the corner (C0) and the lattice (C1)
    let leaves = NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap(),
        vec![[0.5, 0.1, 0.5], [0.5, 0.2, 0.5], [0.8, 0.2, 0.5]],
        None,
    )
    .unwrap();
    assert_eq!(
        through(Curve::Nurbs(Arc::new(leaves)), 0.0, 1.0).unwrap().1,
        vec![
            (0.0, KnotJoin::Broken),
            (0.5, KnotJoin::C(0)),
            (1.0, KnotJoin::Broken)
        ]
    );
}

/// The pin's geometric grades at the breaks: the identity lattice is smooth across its C1
/// knot, so a line crossing it joins at the top grade there though the knots say C1; a
/// quadratic with a corner at its double knot joins at G0 only; the ends are not graded.
#[test]
fn the_joins_are_graded_from_the_image_on_both_sides() {
    let l = lattice([knots(2, &[0.5]), knots(1, &[]), knots(1, &[])], |g| g);
    let through = |curve: Curve| {
        CurveInVolume::in_parameters(curve, span(0.0, 1.0), l.clone(), None).unwrap()
    };
    let crossing = through(line(p(0.0, 0.5, 0.5), Vec3::new(1.0, 0.0, 0.0)));
    assert_eq!(
        crossing.joins().unwrap(),
        vec![(0.0, None), (0.5, Some(Join::TOP)), (1.0, None)]
    );
    let corner = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]).unwrap(),
        vec![
            [0.1, 0.1, 0.5],
            [0.3, 0.2, 0.5],
            [0.5, 0.3, 0.5],
            [0.6, 0.6, 0.5],
            [0.7, 0.9, 0.5],
        ],
        None,
    )
    .unwrap();
    let j = through(Curve::Nurbs(Arc::new(corner))).joins().unwrap();
    assert_eq!(j.len(), 3);
    let at = j[1].1.unwrap();
    assert_eq!(
        (j[1].0, at.geometric, at.parametric),
        (0.5, Order::Zero, Order::Zero)
    );
}
