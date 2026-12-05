// Written for solidcorex. Apache-2.0.
//! FT5's truth tests (77 §2): each fitted pcurve's certified gap within its aim, and its
//! image checked against the closed form of the curve and of the surface.

use super::*;
use crate::{Cylinder, Plane, Sphere, Torus};
use core::f64::consts::{FRAC_PI_2, TAU};
use scx_curve::{Circle, Line};
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_nurbs::KnotVector;
use scx_nurbs::fit::{End, interpolate};
use scx_nurbs_surface::Net;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The resolution whose approximation tolerance is `approx` (twice it is exact).
fn res(approx: f64) -> Resolution {
    Resolution::new(mm(approx * 2.0)).unwrap()
}

fn span(lo: f64, hi: f64) -> Extent1d {
    Extent1d::new(lo, hi).unwrap()
}

fn world() -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The cubic interpolating `f` at `count + 1` even parameters over `[lo, hi]`, at those
/// parameters, with `f`'s tangent at each end (by a central difference): its parameter is
/// `f`'s to the interpolation's error, which is fourth order up to the ends.
fn through(f: impl Fn(f64) -> [f64; 3], lo: f64, hi: f64, count: u32) -> Curve {
    let t: Vec<f64> = (0..=count)
        .map(|i| lo + (hi - lo) * f64::from(i) / f64::from(count))
        .collect();
    let points: Vec<[f64; 3]> = t.iter().map(|&t| f(t)).collect();
    let h = 1e-4;
    let d1 = |t: f64| {
        let (a, b) = (f(t - h), f(t + h));
        End::Tangent {
            d1: core::array::from_fn(|k| (b[k] - a[k]) / (2.0 * h)),
        }
    };
    let spline = interpolate(&points, &t, 3, &d1(lo), &d1(hi)).unwrap();
    Curve::Nurbs(Arc::new(spline.into_curve().unwrap()))
}

fn point(p: [f64; 3]) -> Point3 {
    Point3::new(p[0], p[1], p[2])
}

/// The largest `|S(p(t)) - C(t)|` over `n + 1` even parameters of `over`, and of
/// `|S(p(t)) - truth(t)|`.
fn sampled(
    surface: &Surface,
    pc: &Curve2,
    curve: &Curve,
    truth: impl Fn(f64) -> Point3,
    over: Extent1d,
    n: u32,
) -> (f64, f64) {
    let (mut edge, mut exact) = (0.0_f64, 0.0_f64);
    for i in 0..=n {
        let t = over.min() + (over.max() - over.min()) * f64::from(i) / f64::from(n);
        let s = surface.point(pc.point(t));
        edge = edge.max((s - curve.point(t)).length());
        exact = exact.max((s - truth(t)).length());
    }
    (edge, exact)
}

/// The oblique plane through a torus's centre, tilted by `alpha` about `x`, cuts it in a
/// spiric quartic; its outer branch at the angle `t` in the plane is at
/// `rho = R k + sqrt(R^2 k^2 - R^2 + r^2)`, `k = sqrt(cos^2 t + sin^2 t cos^2 alpha)`.
fn spiric(major: f64, minor: f64, alpha: f64) -> impl Fn(f64) -> [f64; 3] {
    move |t: f64| {
        let (s, c) = fmath::sin_cos(t);
        let k = (c * c + s * s * fmath::cos(alpha) * fmath::cos(alpha)).sqrt();
        let rho = major * k + (major * major * k * k - major * major + minor * minor).sqrt();
        [
            rho * c,
            rho * s * fmath::cos(alpha),
            rho * s * fmath::sin(alpha),
        ]
    }
}

/// The closed-form distance from a torus about the world's `z`.
fn torus_distance(p: Point3, major: f64, minor: f64) -> f64 {
    (fmath::hypot(fmath::hypot(p.x, p.y) - major, p.z) - minor).abs()
}

/// 77 §2: the spiric section of a torus, a whole turn, fitted in uv for a ladder of aims:
/// each fit's certified gap within its aim, its image within the aim of the edge and of
/// the closed-form spiric (to the edge's own interpolation error) at dense samples, and the
/// edge itself on the torus by the closed-form distance. `fit_pcurve` gives the exact
/// pcurve through the chart where the resolution covers the edge, and fits where not.
#[test]
fn a_spiric_section_of_a_torus_fits_within_each_aim() {
    let (major, minor, alpha) = (3.0, 1.0, 0.25);
    let torus = Surface::Torus(Torus::new(world(), mm(major), mm(minor), Sense::Forward).unwrap());
    let f = spiric(major, minor, alpha);
    let over = span(0.0, TAU);
    let edge = through(&f, 0.0, TAU, 480);
    // The edge's own error: from the torus, and from the spiric at the same parameter.
    let (mut off, mut interp) = (0.0_f64, 0.0_f64);
    for i in 0..=4000 {
        let t = TAU * f64::from(i) / 4000.0;
        let p = edge.point(t);
        off = off.max(torus_distance(p, major, minor));
        interp = interp.max((p - point(f(t))).length());
    }
    assert!(off < 1e-8 && interp < 1e-8, "{off} {interp}");
    let stop = Stop::new();
    let mut spans = Vec::new();
    for within in [1e-3, 1e-5] {
        let mut budget = Budget::unlimited();
        let fit = spline_pcurve(
            &edge,
            &torus,
            over,
            PcurveAim::within(within),
            res(1e-9),
            &mut budget,
            &stop,
        )
        .unwrap();
        assert!(fit.bound <= within, "{} past {within}", fit.bound);
        assert!(fit.spans.iter().all(|s| s.bound <= within));
        let pc = fit.curve();
        let (to_edge, to_truth) = sampled(&torus, &pc, &edge, |t| point(f(t)), over, 4000);
        assert!(to_edge <= within, "{to_edge} past {within}");
        assert!(to_truth <= within + interp, "{to_truth} past {within}");
        // A closed lift: the pcurve ends a whole turn of `u` from where it starts, `v`
        // where it started.
        let (a, b) = (pc.point(0.0), pc.point(TAU));
        assert!(
            ((b.x - a.x) - 1.0).abs() < 1e-12 && (b.y - a.y).abs() < 1e-12,
            "{a:?} {b:?}"
        );
        spans.push(fit.spans.len());
    }
    assert!(spans.windows(2).all(|w| w[0] <= w[1]), "{spans:?}");
    let mut budget = Budget::unlimited();
    let aim = PcurveAim::within(1e-5);
    let exact = fit_pcurve(&edge, &torus, over, aim, res(1e-6), &mut budget, &stop).unwrap();
    assert!(
        matches!(exact, PcurveFit::Exact(Curve2::OnChart(_))),
        "{exact:?}"
    );
}

/// 77 §2's helix. The cylinder's `u` (63 D13) is the pin's: each quarter arc's rational
/// parameter, stretched to a quarter of `2 pi r`, not the angle, so a helix is not a line in
/// it (77 assumed it was). What 77's row asks holds for the curve that is a line in this uv,
/// `S(u0 + a t, v0 + b t)`: a degree-1 pcurve of one span, its points the line's, within the
/// aim. The helix itself, at degree 3, is fitted within the aim, its image within the aim
/// of the helix's closed form.
#[test]
fn a_helix_on_a_cylinder_fits_one_line() {
    let (r, pitch) = (2.0, 0.3);
    let analytic = Cylinder::new(world(), mm(r), Sense::Forward).unwrap();
    let cyl = Surface::Cylinder(analytic);
    let (lo, hi) = (0.2, 2.8);
    let over = span(lo, hi);
    let uv_line = |t: f64| Point2::new(1.1 * t, pitch * t);
    let on_line = |t: f64| cyl.point(uv_line(t)).to_array();
    let edge = through(on_line, lo, hi, 400);
    let mut budget = Budget::unlimited();
    let aim = PcurveAim {
        within: 1e-6,
        degree: 1,
    };
    let fit = spline_pcurve(&edge, &cyl, over, aim, res(1e-9), &mut budget, &Stop::new()).unwrap();
    assert_eq!((fit.spans.len(), fit.fits), (1, 1), "{:?}", fit.spans);
    assert!(fit.bound <= 1e-6, "{}", fit.bound);
    let pc = fit.curve();
    for t in [lo, 1.0, 2.5, hi] {
        let (p, q) = (pc.point(t), uv_line(t));
        assert!(
            (p.x - q.x).abs() < 1e-6 && (p.y - q.y).abs() < 1e-6,
            "{t} {p:?}"
        );
    }
    let (to_edge, to_truth) = sampled(&cyl, &pc, &edge, |t| point(on_line(t)), over, 2000);
    assert!(to_edge <= 1e-6 && to_truth <= 2e-6, "{to_edge} {to_truth}");
    // The helix, at degree 3.
    let helix = |t: f64| [r * fmath::cos(t), r * fmath::sin(t), pitch * t];
    let edge = through(helix, 0.5, 5.0, 240);
    let interp = (0..=2000)
        .map(|i| 0.5 + 4.5 * f64::from(i) / 2000.0)
        .map(|t| (edge.point(t) - point(helix(t))).length())
        .fold(0.0_f64, f64::max);
    assert!(interp < 1e-8, "{interp}");
    let over = span(0.5, 5.0);
    let fit = spline_pcurve(
        &edge,
        &cyl,
        over,
        PcurveAim::within(1e-6),
        res(1e-9),
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    let (to_edge, to_truth) = sampled(&cyl, &fit.curve(), &edge, |t| point(helix(t)), over, 2000);
    assert!(
        fit.bound <= 1e-6 && to_edge <= 1e-6 && to_truth <= 1e-6 + interp,
        "{to_edge} {to_truth}"
    );
}

/// 77 §2: a small circle of a sphere through its pole. Over an interval across the pole
/// it is refused where it crosses (the caller splits there); each part, ending on the
/// pole, is fitted within the aim, its `u` at the pole the azimuth of the circle's tangent
/// there (`y`, a quarter turn, on the part before; the opposite after).
#[test]
fn a_circle_through_a_sphere_pole_fits_each_side() {
    let sphere = Surface::Sphere(Sphere::new(world(), mm(1.0), Sense::Forward).unwrap());
    let beta: f64 = 0.6;
    let n = Vec3::new(fmath::sin(beta), 0.0, fmath::cos(beta));
    // The circle's frame: centre `n cos beta`, x toward the pole, so `t = 0` is the pole
    // and the tangent there is the frame's y, `n` cross x.
    let centre = Point3::new(0.0, 0.0, 0.0) + n * fmath::cos(beta);
    let to_pole = Point3::new(0.0, 0.0, 1.0) - centre;
    let frame = Frame::new(centre, n, to_pole).unwrap();
    let circle = Curve::Circle(Circle::new(frame, mm(fmath::sin(beta)), Sense::Forward).unwrap());
    assert!((circle.point(0.0) - Point3::new(0.0, 0.0, 1.0)).length() < 1e-15);
    let stop = Stop::new();
    let aim = PcurveAim::within(1e-6);
    let mut budget = Budget::unlimited();
    let e = fit_pcurve(
        &circle,
        &sphere,
        span(-1.0, 1.0),
        aim,
        res(1e-9),
        &mut budget,
        &stop,
    )
    .unwrap_err();
    let PcurveFitError::CrossesPole { at } = e else {
        panic!("{e:?}");
    };
    assert!(at.abs() < 1e-6, "{at}");
    assert_eq!(
        (e.kind(), e.name()),
        (ErrorKind::Refused, "fit_pcurve_crosses_pole")
    );
    let tangent = *frame.y();
    for (over, sign) in [(span(-1.0, 0.0), -1.0), (span(0.0, 1.0), 1.0)] {
        let got = fit_pcurve(&circle, &sphere, over, aim, res(1e-9), &mut budget, &stop).unwrap();
        let PcurveFit::Fitted(fit) = &got else {
            panic!("{got:?}");
        };
        assert!(fit.bound <= 1e-6, "{}", fit.bound);
        let pc = fit.curve();
        let (to_edge, _) = sampled(&sphere, &pc, &circle, |t| circle.point(t), over, 2000);
        assert!(to_edge <= 1e-6, "{to_edge}");
        // The azimuth the circle leaves the pole along, into the part.
        let d = tangent * sign;
        let want = (fmath::atan2(d.y, d.x) / TAU).rem_euclid(1.0);
        let u = pc.point(0.0).x.rem_euclid(1.0);
        let turn = (u - want).rem_euclid(1.0);
        assert!(turn.min(1.0 - turn) < 1e-9, "{u} against {want}");
    }
}

/// The refusals: a NURBS face (the seam for the NURBS gap), a curve farther than the aim
/// from the surface, an empty interval, a bad aim.
#[test]
fn refusals_are_typed() {
    let stop = Stop::new();
    let mut budget = Budget::unlimited();
    let aim = PcurveAim::within(1e-6);
    let line =
        Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap());
    // A line through a unit sphere's centre leaves it by up to 1.
    let sphere = Surface::Sphere(Sphere::new(world(), mm(1.0), Sense::Forward).unwrap());
    let e = fit_pcurve(
        &line,
        &sphere,
        span(-0.5, 0.5),
        aim,
        res(1e-9),
        &mut budget,
        &stop,
    )
    .unwrap_err();
    let PcurveFitError::OffSurface { bracket } = e else {
        panic!("{e:?}");
    };
    assert!(bracket.lower() > 1e-6, "{bracket:?}");
    let e = spline_pcurve(
        &line,
        &sphere,
        span(1.0, 1.0),
        aim,
        res(1e-9),
        &mut budget,
        &stop,
    )
    .unwrap_err();
    assert_eq!(e, PcurveFitError::EmptyInterval { at: 1.0 });
    let bad = PcurveAim::within(-1.0);
    let e = spline_pcurve(
        &line,
        &sphere,
        span(0.0, 1.0),
        bad,
        res(1e-9),
        &mut budget,
        &stop,
    )
    .unwrap_err();
    assert_eq!(e, PcurveFitError::Aim { within: -1.0 });
}

/// PF740: a line off a cylinder by the aim, to a few units either side of it, is refused before
/// the search, as one past it is; nearer by a part of the aim, down to 1e-5, it is fitted. A turned
/// cylinder, so that the distance has rounding of its own along the line.
#[test]
fn a_line_off_a_cylinder_by_the_aim_is_not_searched_to_the_cap() {
    let stop = Stop::new();
    let frame = Frame::new(
        Point3::new(3.0, -2.0, 7.0),
        Vec3::new(0.36, 0.48, 0.8),
        Vec3::new(0.8, -0.6, 0.0),
    )
    .unwrap();
    let (r, aim) = (2.0, 5e-6);
    let wall = Surface::Cylinder(Cylinder::new(frame, mm(r), Sense::Forward).unwrap());
    let out = (Vec3::new(0.8, -0.6, 0.0) + Vec3::new(0.48, 0.64, -0.6)) * 0.5_f64.sqrt();
    let fit = |off: f64| {
        let line =
            Curve::Line(Line::new(frame.origin() + out * (r + off), frame.z().as_vec()).unwrap());
        let mut budget = Budget::unlimited();
        spline_pcurve(
            &line,
            &wall,
            span(-3.0, 5.0),
            PcurveAim::within(aim),
            res(1e-9),
            &mut budget,
            &stop,
        )
    };
    for side in [1.0, -1.0] {
        for off in [1.0 - 1e-9, 1.0 - 1e-12, 1.0, 1.0 + 1e-12, 1.0 + 1e-9, 1.1] {
            let e = fit(side * off * aim).unwrap_err();
            let PcurveFitError::OffSurface { bracket } = e else {
                panic!("{off}: {e:?}");
            };
            assert!(
                (bracket.upper() - off * aim).abs() < 1e-11,
                "{off}: {bracket:?}"
            );
        }
        for room in [0.1, 1e-3, 1e-5] {
            let fit = fit(side * (1.0 - room) * aim).unwrap();
            assert!(fit.bound <= aim && fit.spans.len() <= 2, "{room}: {fit:?}");
        }
    }
}

/// 77 §8 FT5: a circle on a cylinder written as NURBS (its `to_nurbs`, in the analytic uv:
/// `u` arc length, `v` height). The face has no chart, so the uv is its certified nearest
/// point; the fit is within each aim, its image within the aim of the circle's closed form,
/// its `v` the height and its `u` rising from one copy of the seam to the other. Started
/// at the seam it fits whole, each end on its own copy of the seam; started past it, it is
/// refused where it crosses (the caller splits there) and each part fits.
#[test]
fn a_circle_on_a_nurbs_cylinder_fits_within_each_aim() {
    let (r, h) = (2.0, 0.3);
    let analytic = Cylinder::new(world(), mm(r), Sense::Forward).unwrap();
    let net = analytic
        .to_nurbs(&Extent2d::from_bounds(0.0, -1.0, TAU * r, 1.0).unwrap())
        .unwrap();
    let face = Surface::Nurbs(Arc::new(net));
    let frame = Frame::new(
        Point3::new(0.0, 0.0, h),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let circle = Curve::Circle(Circle::new(frame, mm(r), Sense::Forward).unwrap());
    let truth = |t: f64| Point3::new(r * fmath::cos(t), r * fmath::sin(t), h);
    let stop = Stop::new();
    let over = span(0.0, TAU);
    for within in [1e-3, 1e-5] {
        let mut budget = Budget::unlimited();
        let aim = PcurveAim::within(within);
        let fit = fit_pcurve(&circle, &face, over, aim, res(1e-9), &mut budget, &stop).unwrap();
        let PcurveFit::Fitted(fit) = fit else {
            panic!("a NURBS face has no exact pcurve: {fit:?}");
        };
        assert!(fit.bound <= within, "{within}: {}", fit.bound);
        let pc = fit.curve();
        let (to_edge, to_truth) = sampled(&face, &pc, &circle, truth, over, 2000);
        assert!(
            to_edge <= within && to_truth <= within + 1e-12,
            "{within}: {to_edge} {to_truth}"
        );
        // The net's `u` is its rational arcs' parameter, not the angle: the image is checked
        // above; here `v` is the height, `u` rises, and each end is its own copy of the seam.
        let mut last = f64::NEG_INFINITY;
        for i in 0..=200 {
            let t = TAU * f64::from(i) / 200.0;
            let p = pc.point(t);
            assert!(
                (p.y - h).abs() <= 2.0 * within && p.x > last,
                "{within}: {t} {p:?}"
            );
            last = p.x;
        }
        let (a, b) = (pc.point(0.0).x, pc.point(TAU).x);
        assert!(
            a.abs() <= within && (b - TAU * r).abs() <= within,
            "{a} {b}"
        );
        // The circle crosses the net's quarter lines, where `u` is only C1: the fit is cut
        // there, each crossing a knot of multiplicity the degree (a C2 fit across it would
        // need ever shorter spans).
        let kv = fit.pcurve.knot_vector();
        for k in 1..4 {
            let at = FRAC_PI_2 * f64::from(k);
            let knot = fit
                .pcurve
                .knots()
                .iter()
                .copied()
                .find(|&x| (x - at).abs() <= 1e-6);
            assert!(
                knot.is_some_and(|x| kv.multiplicity(x) == fit.pcurve.degree()),
                "{within}: {at} {:?}",
                fit.pcurve.knots()
            );
        }
    }
    // Past the seam: refused where it crosses, at `t = 2 pi`.
    let mut budget = Budget::unlimited();
    let aim = PcurveAim::within(1e-5);
    let e = fit_pcurve(
        &circle,
        &face,
        span(1.0, 1.0 + TAU),
        aim,
        res(1e-9),
        &mut budget,
        &stop,
    )
    .unwrap_err();
    let PcurveFitError::Jumps { at } = e else {
        panic!("{e:?}");
    };
    assert!((at - TAU).abs() < 1e-6, "{at}");
    assert_eq!(
        (e.kind(), e.name()),
        (ErrorKind::Refused, "fit_pcurve_jumps")
    );
    for part in [span(1.0, TAU), span(TAU, 1.0 + TAU)] {
        let fit = spline_pcurve(&circle, &face, part, aim, res(1e-9), &mut budget, &stop).unwrap();
        let (to_edge, _) = sampled(&face, &fit.curve(), &circle, truth, part, 1000);
        assert!(
            fit.bound <= 1e-5 && to_edge <= 1e-5,
            "{part:?}: {} {to_edge}",
            fit.bound
        );
    }
}

/// A meridian of a sphere written as NURBS, from the equator to the pole, where the net's
/// `u` edge is degenerate: the pole end takes the meridian's own `u`, the fit is within the
/// aim, and its uv is the analytic sphere's (the same uv) along it.
#[test]
fn a_meridian_to_a_nurbs_sphere_pole_fits() {
    let analytic = Sphere::new(world(), mm(1.0), Sense::Forward).unwrap();
    let net = analytic
        .to_nurbs(&Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap())
        .unwrap();
    let face = Surface::Nurbs(Arc::new(net));
    let (s, c) = fmath::sin_cos(1.0_f64);
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(s, -c, 0.0),
        Vec3::new(c, s, 0.0),
    )
    .unwrap();
    let meridian = Curve::Circle(Circle::new(frame, mm(1.0), Sense::Forward).unwrap());
    let over = span(0.0, FRAC_PI_2);
    let mut budget = Budget::unlimited();
    let aim = PcurveAim::within(1e-6);
    let fit = spline_pcurve(
        &meridian,
        &face,
        over,
        aim,
        res(1e-9),
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    assert!(fit.bound <= 1e-6, "{}", fit.bound);
    let pc = fit.curve();
    let sphere = Surface::Sphere(analytic);
    let u = sphere
        .invert(meridian.point(0.5), None, None, &mut budget, &Stop::new())
        .unwrap()
        .into_foot()
        .at
        .x;
    for t in [0.0, 0.5, 1.0, 1.5, FRAC_PI_2] {
        assert!(
            (pc.point(t).x - u).abs() < 1e-4,
            "{t} {:?} {u}",
            pc.point(t)
        );
    }
    let (to_edge, _) = sampled(&face, &pc, &meridian, |t| meridian.point(t), over, 1000);
    assert!(to_edge <= 1e-6, "{to_edge}");
}

/// A line on a plane written as NURBS fits within the aim, its uv the line's own.
#[test]
fn a_line_on_a_nurbs_plane_fits() {
    let face = Surface::Nurbs(Arc::new(
        Plane::new(world())
            .to_nurbs(&Extent2d::from_bounds(-2.0, -2.0, 2.0, 2.0).unwrap())
            .unwrap(),
    ));
    let line =
        Curve::Line(Line::new(Point3::new(0.0, 0.5, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap());
    let mut budget = Budget::unlimited();
    let aim = PcurveAim::within(1e-6);
    let fit = fit_pcurve(
        &line,
        &face,
        span(-1.0, 1.0),
        aim,
        res(1e-9),
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    let pc = fit.curve();
    for t in [-1.0, 0.0, 1.0] {
        let p = pc.point(t);
        assert!(
            (p.x - t).abs() < 1e-6 && (p.y - 0.5).abs() < 1e-6,
            "{t} {p:?}"
        );
    }
}

/// A circle run down from the seam of a NURBS cylinder: its start's foot is found a rounding
/// off the seam's low copy, and the curve leaves from the high one. Each fits whole, from one
/// copy of the seam to the other. The centre's height and the radius vary the rounding.
#[test]
fn a_circle_run_down_from_a_seam_starts_on_the_high_copy() {
    let mut off_the_seam = 0;
    for (r, h) in [(18.0, 100.0), (2.0, 0.3), (7.3, 41.7), (24.0, -63.1)] {
        for lean in [0.0, 1e-16] {
            let net = Cylinder::new(world(), mm(r), Sense::Forward)
                .unwrap()
                .to_nurbs(&Extent2d::from_bounds(0.0, h - 1.0, TAU * r, h + 1.0).unwrap())
                .unwrap();
            let face = Surface::Nurbs(Arc::new(net));
            let frame = Frame::new(
                Point3::new(0.0, 0.0, h),
                Vec3::new(0.0, 0.0, -1.0),
                Vec3::new(1.0, lean, 0.0),
            )
            .unwrap();
            let circle = Curve::Circle(Circle::new(frame, mm(r), Sense::Forward).unwrap());
            let truth = |t: f64| Point3::new(r * fmath::cos(t), -r * fmath::sin(t), h);
            let over = span(0.0, TAU);
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let Surface::Nurbs(n) = &face else {
                panic!("a net");
            };
            let start = invert(n, circle.point(0.0), None, None, &mut budget, &stop).unwrap();
            let u = start.into_foot().at.x;
            off_the_seam += usize::from(u != 0.0 && u != TAU * r);
            let aim = PcurveAim::within(1e-5);
            let fit = spline_pcurve(&circle, &face, over, aim, res(1e-9), &mut budget, &stop)
                .unwrap_or_else(|e| panic!("{r} {h} {lean} {u}: {e}"));
            assert!(fit.bound <= 1e-5, "{}", fit.bound);
            let pc = fit.curve();
            let (to_edge, to_truth) = sampled(&face, &pc, &circle, truth, over, 1000);
            assert!(to_edge <= 1e-5 && to_truth <= 1e-5 + 1e-12);
            let (a, b) = (pc.point(0.0).x, pc.point(TAU).x);
            assert!((a - TAU * r).abs() <= 1e-5 && b.abs() <= 1e-5, "{a} {b}");
        }
    }
    assert!(off_the_seam > 0, "no start's foot stands off the seam");
}

/// A line along the seam of a closed net keeps to one copy of it, both ways and whichever
/// direction closes (the pin's motion along a seam). The tube is a triangle's, straight up.
#[test]
fn a_line_along_a_seam_keeps_to_one_copy() {
    let ring = [(1.0, 0.0), (-0.5, 1.0), (-0.5, -1.0), (1.0, 0.0)];
    let open = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let closed = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 3.0]).unwrap();
    for closes_in_u in [false, true] {
        let (ku, kv) = if closes_in_u {
            (closed.clone(), open.clone())
        } else {
            (open.clone(), closed.clone())
        };
        let at = |i: usize, j: usize| {
            let (along, round) = if closes_in_u { (j, i) } else { (i, j) };
            [ring[round].0, ring[round].1, along as f64]
        };
        let (rows, cols) = if closes_in_u { (4, 2) } else { (2, 4) };
        let net: Vec<[f64; 3]> = (0..rows)
            .flat_map(|i| (0..cols).map(move |j| (i, j)))
            .map(|(i, j)| at(i, j))
            .collect();
        let face = Surface::Nurbs(Arc::new(
            NurbsSurface::new(ku, kv, Net::new(rows, cols, net).unwrap(), None).unwrap(),
        ));
        for (from, way) in [(0.2, 1.0), (0.8, -1.0)] {
            let line = Curve::Line(
                Line::new(Point3::new(1.0, 0.0, from), Vec3::new(0.0, 0.0, way)).unwrap(),
            );
            let fit = spline_pcurve(
                &line,
                &face,
                span(0.0, 0.6),
                PcurveAim::within(1e-6),
                res(1e-9),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            let pc = fit.curve();
            let round = |t: f64| {
                let p = pc.point(t);
                if closes_in_u { p.x } else { p.y }
            };
            let side = round(0.0);
            assert!(side.abs() <= 1e-6 || (side - 3.0).abs() <= 1e-6, "{side}");
            for i in 0..=60 {
                let x = round(0.6 * f64::from(i) / 60.0);
                assert!(
                    (x - side).abs() <= 1e-6,
                    "{closes_in_u} {way}: {x} from {side}"
                );
            }
        }
    }
}

/// A curve that swings round a cylinder and back, `theta = a sin t` at height `cos t`: its
/// angles span a band half a turn wide or more about any one line where `a` is a quarter turn
/// or more, so its lift is made in pieces along the walk. Each is fitted on one
/// copy of the angle throughout, and ends where it starts. Swings of under a quarter turn (one piece), most of a turn
/// (the curve stays short of itself at the back) and over a turn and a half each way.
#[test]
fn a_curve_swinging_round_a_cylinder_and_back_fits_on_one_copy() {
    let r = 2.0;
    let wall = Surface::Cylinder(Cylinder::new(world(), mm(r), Sense::Forward).unwrap());
    let (over, aim, stop) = (span(0.0, TAU), PcurveAim::within(1e-6), Stop::new());
    for swing in [1.0, FRAC_PI_2, 2.5, 3.1, 10.0] {
        let f = |t: f64| {
            let (s, c) = fmath::sin_cos(swing * fmath::sin(t));
            [r * c, r * s, fmath::cos(t)]
        };
        let edge = through(f, 0.0, TAU, 2400);
        let got = spline_pcurve(
            &edge,
            &wall,
            over,
            aim,
            res(1e-9),
            &mut Budget::unlimited(),
            &stop,
        )
        .unwrap_or_else(|e| panic!("swing {swing}: {e:?}"));
        assert!(got.bound <= 1e-6, "swing {swing}: {}", got.bound);
        let pc = got.curve();
        let (to_edge, _) = sampled(&wall, &pc, &edge, |t| edge.point(t), over, 4000);
        assert!(to_edge <= got.bound, "swing {swing}: {to_edge}");
        // The image is the edge whatever whole turns `u` is off by; that it is one copy
        // throughout shows in `u` itself, which is the angle's arc but for the chart's own
        // pace inside each quarter (a few hundredths of a turn).
        let period = match wall.domain().u {
            scx_num::domain::ParamDomain::Periodic { period, .. } => period,
            d => panic!("{d:?}"),
        };
        for i in 0..=4000 {
            let t = TAU * f64::from(i) / 4000.0;
            let turns = (pc.point(t).x - pc.point(0.0).x) / period;
            let want = swing * fmath::sin(t) / TAU;
            assert!(
                (turns - want).abs() <= 0.05,
                "swing {swing} at {t}: {turns} turns against {want}"
            );
        }
        let (p, q) = (pc.point(0.0), pc.point(TAU));
        assert!((p.x - q.x).abs() <= 1e-6, "swing {swing}: {p:?} {q:?}");
    }
}
