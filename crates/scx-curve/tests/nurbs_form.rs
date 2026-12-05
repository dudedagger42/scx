// Written for solidcorex. Apache-2.0.
//! The NURBS form of every curve kind (`Curve::nurbs_form`; research 88, area curve slice 1)
//! and the parameter at an arc length through it. The forms are checked against the curve
//! itself at mapped parameters, and the lengths against closed forms or a quadrature of the
//! curve's own speed; nothing is read from the pin. Ported from the pin's eval tests
//! `a_circles_forms_have_its_curvature` and `an_arcs_form_of_five_quarters_is_cut_to_the_arc`.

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

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_curve::nurbs_form::FormMap;
use scx_curve::{Circle, Curve, CurveError, Degenerate, Ellipse, Hyperbola, Line, Parabola};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs::arc_length::{ArcLengthError, AtLength};

fn tilted() -> Frame {
    Frame::new(
        Point3::new(1.0, -2.0, 3.0),
        Vec3::new(0.3, -0.4, 1.0),
        Vec3::new(1.0, 0.2, 0.1),
    )
    .unwrap()
}

fn ext(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn kinds() -> Vec<(Curve, Extent1d)> {
    let f = tilted();
    vec![
        (
            Line::new(Point3::new(1.0, 2.0, 3.0), Vec3::new(0.5, -1.0, 2.0))
                .unwrap()
                .into(),
            ext(-1.5, 2.0),
        ),
        (
            Circle::new(f, mm(7.0), Sense::Forward).unwrap().into(),
            ext(1.0, 6.5),
        ),
        (
            Circle::new(f, mm(7.0), Sense::Reversed).unwrap().into(),
            ext(-2.5, -2.5 + TAU),
        ),
        (
            Ellipse::new(f, mm(7.0), mm(3.0), Sense::Forward)
                .unwrap()
                .into(),
            ext(30.02_f64.to_radians(), TAU + 0.02_f64.to_radians()),
        ),
        (
            Ellipse::new(f, mm(7.0), mm(3.0), Sense::Reversed)
                .unwrap()
                .into(),
            ext(FRAC_PI_2 - 0.02_f64.to_radians(), 4.5 * FRAC_PI_2),
        ),
        (
            Parabola::new(f, mm(2.5), Sense::Forward).unwrap().into(),
            ext(-1.2, 2.3),
        ),
        (
            Hyperbola::new(f, mm(2.0), mm(1.5), Sense::Reversed)
                .unwrap()
                .into(),
            ext(-0.7, 1.9),
        ),
    ]
}

fn size(c: &Curve, e: Extent1d) -> f64 {
    let p = c.point(e.min());
    let q = c.point(e.max());
    1.0 + p
        .to_array()
        .iter()
        .chain(q.to_array().iter())
        .fold(0.0_f64, |m, v| m.max(v.abs()))
}

/// Every kind's form is the curve: at 401 parameters across the extent, the form at the
/// mapped parameter is the curve's point to rounding, the map round-trips, and the form's
/// domain is the extent mapped.
#[test]
fn a_form_is_its_curve_at_the_mapped_parameters() {
    for (c, e) in kinds() {
        let form = c.nurbs_form(e).unwrap();
        let d = form.curve.domain();
        assert!((d.min() - form.map.to_form(e.min())).abs() <= 1e-14 * (1.0 + d.min().abs()));
        assert!((d.max() - form.map.to_form(e.max())).abs() <= 1e-14 * (1.0 + d.max().abs()));
        let s = size(&c, e);
        for k in 0..=400 {
            let t = e.min() + (e.max() - e.min()) * f64::from(k) / 400.0;
            let u = form.map.to_form(t).clamp(d.min(), d.max());
            let p = Point3::from(form.curve.point(u, Approach::Above).unwrap());
            let want = c.point(t);
            assert!(
                (p - want).length() <= 1e-13 * s,
                "{c:?} at {t}: {p:?} vs {want:?}"
            );
            assert!((form.map.from_form(form.map.to_form(t)) - t).abs() <= 1e-12 * (1.0 + t.abs()));
        }
    }
}

/// An arc across the frame's x axis needs five quarters of the turn's grid; its form is cut
/// to it: its knots start and end at the mapped extent, its joints between are the grid's
/// quarter lines, every weight is positive and it has 11 control points.
#[test]
fn an_arcs_form_of_five_quarters_is_cut_to_the_arc() {
    for (c, e) in kinds() {
        let (Curve::Circle(_) | Curve::Ellipse(_)) = c else {
            continue;
        };
        let form = c.nurbs_form(e).unwrap();
        let FormMap::Arcs(arcs) = form.map else {
            panic!("{:?}", form.map)
        };
        let on = [arcs.parameter(e.min()), arcs.parameter(e.max())];
        let q = (on[0] / FRAC_PI_2).floor();
        let joints = [1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0].map(|k| (q + k) * FRAC_PI_2);
        let expected: Vec<f64> = [on[0]; 3]
            .into_iter()
            .chain(joints)
            .chain([on[1]; 3])
            .collect();
        assert_eq!(form.curve.knots(), &expected[..], "{e:?}");
        assert_eq!(form.curve.points().len(), 11);
        assert!(form.curve.weights().unwrap().iter().all(|&w| w > 0.0));
    }
}

/// A circle's form has the circle's curvature `1/R` towards its centre everywhere.
#[test]
fn a_circles_form_has_its_curvature() {
    let f = tilted();
    let c: Curve = Circle::new(f, mm(7.0), Sense::Forward).unwrap().into();
    let form = c.nurbs_form(ext(0.2, 6.2)).unwrap();
    let d = form.curve.domain();
    let centre = f.origin();
    for k in 0..200 {
        let s = d.min() + (d.max() - d.min()) * (f64::from(k) + 0.37) / 200.0;
        let [p, d1, d2] = form.curve.derivs::<3>(s, Approach::Above).unwrap();
        let (p, d1, d2) = (Point3::from(p), Vec3::from(d1), Vec3::from(d2));
        assert!(((p - centre).length() - 7.0).abs() < 1e-13 * 7.0);
        // the curvature vector: (d2 - (d2 . t) t) / |d1|^2
        let speed2 = d1.dot(d1);
        let tangent = d1 * (1.0 / speed2.sqrt());
        let kappa = (d2 - tangent * d2.dot(tangent)) * (1.0 / speed2);
        let want = (centre - p) * (1.0 / 49.0);
        assert!(
            (kappa - want).length() < 1e-12,
            "{s}: {kappa:?} vs {want:?}"
        );
    }
}

/// An extent of no length, and a conic over more than a turn, are refused.
#[test]
fn a_form_refuses_an_empty_extent_and_more_than_a_turn() {
    let c: Curve = Circle::new(tilted(), mm(7.0), Sense::Forward)
        .unwrap()
        .into();
    assert!(matches!(
        c.nurbs_form(ext(1.0, 1.0)),
        Err(CurveError::Degenerate(Degenerate::Extent { .. }))
    ));
    assert!(matches!(
        c.nurbs_form(ext(0.0, TAU + 0.1)),
        Err(CurveError::OutsideDomain { .. })
    ));
    // a whole turn is a form
    assert!(c.nurbs_form(ext(-1.0, TAU - 1.0)).is_ok());
}

/// The length of `c` over `[a, b]` by composite Simpson's rule on its speed (a truth
/// independent of the form; the speed is smooth, so 20,000 panels give some 1e-14).
fn simpson(c: &Curve, a: f64, b: f64) -> f64 {
    let n = 20_000;
    let h = (b - a) / f64::from(n);
    let speed = |t: f64| c.jet::<1>(t, Approach::Above).d[0].length();
    let mut s = speed(a) + speed(b);
    for i in 1..n {
        let w = if i % 2 == 1 { 4.0 } else { 2.0 };
        s += w * speed(a + h * f64::from(i));
    }
    s * h / 3.0
}

/// The parameter at an arc length, forwards and backwards, on every kind: the length from
/// the start to the parameter found is the length asked, to within the bound returned, and
/// the bound is within the accuracy. Truth: a circle's `R dt`, a line's speed, a parabola's
/// closed form `F (t sqrt(1 + t^2) + asinh t)`, a quadrature elsewhere.
#[test]
fn the_parameter_at_an_arc_length_is_enclosed() {
    // the pin's `length_bound` brackets (slice 3): 1e-6 on curves some 10 across, where
    // slice 1's reached 1e-4 (the arc-length tests in scx-nurbs go to 1e-8)
    let accuracy = 1e-6;
    for (c, e) in kinds() {
        let start = e.min() + 0.3 * (e.max() - e.min());
        let total = simpson(&c, start, e.max());
        for (length, back) in [(0.4 * total, false), (0.9 * total, false), (-0.5, true)] {
            let AtLength::Reached { param, bound } =
                c.parameter_at_length(e, start, length, accuracy).unwrap()
            else {
                panic!("{c:?}: past the end at {length}")
            };
            assert!(bound <= accuracy, "{c:?}: bound {bound}");
            let along = if back {
                -simpson(&c, param, start)
            } else {
                simpson(&c, start, param)
            };
            assert!(
                (along - length).abs() <= bound + 1e-12 * total,
                "{c:?}: {length} reached {along} (bound {bound})"
            );
        }
    }
}

/// Every kind's length bracket holds its quadrature length over part of its extent, as
/// narrow as asked; a line's and a circle's are their closed forms.
#[test]
fn a_curve_s_length_bracket_holds_its_length() {
    for (c, e) in kinds() {
        let (a, b) = (
            e.min() + 0.2 * (e.max() - e.min()),
            e.min() + 0.7 * (e.max() - e.min()),
        );
        let truth = simpson(&c, a, b);
        let width = 1e-8 * truth;
        let br = c.length_bracket(ext(a, b), width).unwrap();
        assert!(br.short.is_none() && br.width() <= width, "{c:?}: {br:?}");
        assert!(
            br.lower - 1e-12 * truth <= truth && truth <= br.upper + 1e-12 * truth,
            "{c:?}: {br:?} vs {truth}"
        );
    }
    let (c, e) = kinds().into_iter().next().unwrap();
    assert!(matches!(
        c.length_bracket(e, f64::NAN),
        Err(CurveError::Length(_))
    ));
}

/// Closed forms: a circle's parameter at length `s` is `s / R` on, through its form as
/// directly, and a parabola's matches its closed-form length.
#[test]
fn arc_length_parameters_match_closed_forms() {
    let f = tilted();
    let c: Curve = Circle::new(f, mm(4.0), Sense::Forward).unwrap().into();
    let AtLength::Reached { param, bound } =
        c.parameter_at_length(ext(0.0, PI), 0.0, PI, 1e-8).unwrap()
    else {
        panic!()
    };
    assert!(4.0 * (param - PI / 4.0).abs() <= bound + 1e-15, "{param}");
    assert!(bound <= 1e-12);
    let form = c.nurbs_form(ext(0.0, PI)).unwrap();
    let AtLength::Reached { param, bound } = form.parameter_at_length(0.0, PI, 1e-4).unwrap()
    else {
        panic!()
    };
    assert!(4.0 * (param - PI / 4.0).abs() <= bound + 1e-12, "{param}");

    let p: Curve = Parabola::new(f, mm(2.5), Sense::Forward).unwrap().into();
    let len = |t: f64| 2.5 * (t * (1.0 + t * t).sqrt() + t.asinh());
    let form = p.nurbs_form(ext(0.0, 2.0)).unwrap();
    let want = 1.3;
    let AtLength::Reached { param, bound } =
        form.parameter_at_length(0.0, len(want), 1e-6).unwrap()
    else {
        panic!()
    };
    assert!((len(param) - len(want)).abs() <= bound + 1e-12, "{param}");
}

/// Past the end gives the end; bad inputs are refused with their causes.
#[test]
fn arc_length_past_the_end_and_refusals() {
    let c: Curve = Ellipse::new(tilted(), mm(2.0), mm(1.0), Sense::Forward)
        .unwrap()
        .into();
    let form = c.nurbs_form(ext(0.0, 1.0)).unwrap();
    let AtLength::PastEnd { param, .. } = form.parameter_at_length(0.0, 2.5, 1e-6).unwrap() else {
        panic!()
    };
    assert!((param - 1.0).abs() < 1e-12);
    let AtLength::PastEnd { param, .. } = form.parameter_at_length(0.5, -1.5, 1e-6).unwrap() else {
        panic!()
    };
    assert!(param.abs() < 1e-12);
    assert!(matches!(
        form.parameter_at_length(0.0, 1.0, 0.0),
        Err(ArcLengthError::Accuracy { .. })
    ));
    assert!(matches!(
        form.parameter_at_length(0.0, f64::NAN, 1e-6),
        Err(ArcLengthError::Length { .. })
    ));
    assert!(matches!(
        form.parameter_at_length(1.5, 0.1, 1e-6),
        Err(ArcLengthError::StartOutside { .. })
    ));
    // zero length is the start
    let AtLength::Reached { param, .. } = form.parameter_at_length(0.25, 0.0, 1e-6).unwrap() else {
        panic!()
    };
    assert!((param - 0.25).abs() < 1e-6);
}

/// The line's and the circle's closed forms refuse as the form does and stop at the
/// extent's ends.
#[test]
fn closed_form_arc_lengths_stop_at_the_extent_and_refuse() {
    let c: Curve = Circle::new(tilted(), mm(2.0), Sense::Forward)
        .unwrap()
        .into();
    let e = ext(0.0, 1.0);
    let AtLength::PastEnd { param, .. } = c.parameter_at_length(e, 0.0, 2.5, 1e-6).unwrap() else {
        panic!()
    };
    assert_eq!(param, 1.0);
    let AtLength::PastEnd { param, .. } = c.parameter_at_length(e, 0.5, -1.5, 1e-6).unwrap() else {
        panic!()
    };
    assert_eq!(param, 0.0);
    assert!(matches!(
        c.parameter_at_length(e, 0.0, 1.0, -1.0),
        Err(CurveError::ArcLength(ArcLengthError::Accuracy { .. }))
    ));
    assert!(matches!(
        c.parameter_at_length(e, 2.0, 1.0, 1e-6),
        Err(CurveError::ArcLength(ArcLengthError::StartOutside { .. }))
    ));
    let l: Curve = Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(3.0, 4.0, 0.0))
        .unwrap()
        .into();
    let AtLength::Reached { param, bound } = l
        .parameter_at_length(ext(-1.0, 1.0), 0.0, 2.5, 1e-9)
        .unwrap()
    else {
        panic!()
    };
    assert_eq!(param, 0.5);
    assert!(bound < 1e-13);
}

/// Two curves are proved within a budget of each other from their ends and their lengths:
/// parallel segments a millimetre apart, and an arc against its chord (its sagitta); a
/// budget below the true distance is never proved. A length is settled against a limit
/// either side of it.
#[test]
fn curves_are_proved_within_a_budget_and_lengths_against_a_limit() {
    let a: Curve = Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0))
        .unwrap()
        .into();
    let b: Curve = Line::new(Point3::new(0.0, 1e-3, 0.0), Vec3::new(1.0, 0.0, 0.0))
        .unwrap()
        .into();
    let e = ext(0.0, 10.0);
    assert!(a.proved_within(e, &b, e, 2e-3));
    assert!(!a.proved_within(e, &b, e, 0.9e-3));
    let f = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    // a 0.1 rad arc of radius 10: sagitta 10 (1 - cos 0.05), about 0.0125
    let arc: Curve = Ellipse::new(f, mm(10.0), mm(10.0), Sense::Forward)
        .unwrap()
        .into();
    let (p, q) = (arc.point(0.0), arc.point(0.1));
    let chord: Curve = Line::new(p, q - p).unwrap().into();
    let sagitta = 10.0 * (1.0 - 0.05_f64.cos());
    // the bound is the ellipse's semi-minor axis `sqrt(L^2 - c^2) / 2`, some 1.15 sagittas,
    // counted for both curves' share of the budget
    assert!(arc.proved_within(ext(0.0, 0.1), &chord, ext(0.0, 1.0), 2.5 * sagitta));
    assert!(!arc.proved_within(ext(0.0, 0.1), &chord, ext(0.0, 1.0), 0.9 * sagitta));
    assert!(!arc.proved_within(ext(0.0, 0.1), &chord, ext(0.0, 1.0), f64::NAN));
    // the arc's length 1, either side
    assert_eq!(
        arc.length_at_most(ext(0.0, 0.1), 1.0 + 1e-6, 1 << 16),
        Ok(Some(true))
    );
    assert_eq!(
        arc.length_at_most(ext(0.0, 0.1), 1.0 - 1e-6, 1 << 16),
        Ok(Some(false))
    );
    let c: Curve = Circle::new(f, mm(2.0), Sense::Forward).unwrap().into();
    assert_eq!(
        c.length_at_most(ext(0.0, 1.0), 2.0 + 1e-9, 1),
        Ok(Some(true))
    );
    assert_eq!(c.length_at_most(ext(0.0, 1.0), 2.0, 1), Ok(None));
}
