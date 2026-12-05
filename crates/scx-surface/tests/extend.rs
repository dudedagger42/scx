// Written for solidcorex. Apache-2.0.
//! `extend` against closed forms (research 78 LO1's truth row):
//! - an extended plane, cylinder, cone, sphere and torus is the surface itself, and its
//!   points past the old box lie on the kind's implicit form; the domain's ends (pole,
//!   apex, a period) are refused;
//! - a NURBS surface continued past its knots is the same surface: bit for bit on the old
//!   domain, the source's own continuation past it, and a rational patch of a sphere stays
//!   on the sphere.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic
)]

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath::{self, hypot};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::Boundary;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{
    Cone, ContinueAs, Continuity, Cylinder, Joint, Plane, Sphere, Surface, SurfaceError, Torus,
    extend, extend_by_distance, extend_by_margin, extend_offset_by_distance,
};

fn frame() -> Frame {
    Frame::new(
        Point3::new(1.0, -2.0, 0.5),
        Vec3::new(0.2, 0.3, 1.0),
        Vec3::new(1.0, 0.0, -0.2),
    )
    .unwrap()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn boxed(u0: f64, v0: f64, u1: f64, v1: f64) -> Extent2d {
    Extent2d::from_bounds(u0, v0, u1, v1).unwrap()
}

fn grid(e: &Extent2d) -> impl Iterator<Item = Point2> + '_ {
    let n = 12;
    (0..=n).flat_map(move |i| {
        (0..=n).map(move |j| {
            let (a, b) = (e.min(), e.max());
            let (s, t) = (f64::from(i) / f64::from(n), f64::from(j) / f64::from(n));
            Point2::new(a.x + (b.x - a.x) * s, a.y + (b.y - a.y) * t)
        })
    })
}

/// The point in the kind's frame: (x, y, z) along its axes.
fn local(f: &Frame, p: Point3) -> [f64; 3] {
    let w = p - f.origin();
    [w.dot(*f.x()), w.dot(*f.y()), w.dot(*f.z())]
}

#[test]
fn analytic_kinds_are_themselves_and_on_their_closed_forms() {
    let f = frame();
    let (r, big, half) = (2.0, 5.0, 0.3_f64);
    // Each kind with a box well past where a face of it might have been, and the residual
    // of its implicit form in its frame.
    type Implicit = Box<dyn Fn([f64; 3]) -> f64>;
    let kinds: Vec<(Surface, Extent2d, Implicit)> = vec![
        (
            Surface::Plane(Plane::new(f)),
            boxed(-40.0, -30.0, 25.0, 60.0),
            Box::new(|p: [f64; 3]| p[2]),
        ),
        (
            Surface::Cylinder(Cylinder::new(f, mm(r), Sense::Forward).unwrap()),
            boxed(-3.0, -50.0, 3.0 * r, 80.0),
            Box::new(move |p: [f64; 3]| hypot(p[0], p[1]) - r),
        ),
        (
            Surface::Cone(Cone::new(f, mm(r), half, Sense::Forward).unwrap()),
            boxed(-0.3, -r / fmath::tan(half) + 0.5, 0.6, 40.0),
            Box::new(move |p: [f64; 3]| hypot(p[0], p[1]) - (r + fmath::tan(half) * p[2])),
        ),
        (
            Surface::Sphere(Sphere::new(f, mm(r), Sense::Forward).unwrap()),
            boxed(-0.4, 0.0, 0.5, 1.0),
            Box::new(move |p: [f64; 3]| (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt() - r),
        ),
        (
            Surface::Torus(Torus::new(f, mm(big), mm(r), Sense::Forward).unwrap()),
            boxed(-0.5, 0.25, 0.5, 1.25),
            Box::new(move |p: [f64; 3]| hypot(hypot(p[0], p[1]) - big, p[2]) - r),
        ),
    ];
    for (s, to, implicit) in &kinds {
        let e = extend(s, *to).unwrap();
        assert_eq!(&e.surface, s, "an analytic kind is itself");
        assert!(e.joints.is_empty());
        let scale = 1.0 + to.max().x.abs().max(to.max().y.abs());
        for uv in grid(to) {
            let p = e.surface.point(uv);
            let res = implicit(local(&f, p));
            assert!(res.abs() <= 1e-13 * scale * 10.0, "{s:?} at {uv:?}: {res}");
        }
    }
}

#[test]
fn analytic_domain_ends_are_refused() {
    let f = frame();
    let outside = |s: &Surface, to: Extent2d, axis: ParamAxis| {
        let e = extend(s, to).unwrap_err();
        assert!(
            matches!(e, SurfaceError::OutsideDomain { axis: a, .. } if a == axis),
            "{s:?} {to:?}: {e:?}"
        );
    };
    let sphere = Surface::Sphere(Sphere::new(f, mm(2.0), Sense::Forward).unwrap());
    outside(&sphere, boxed(0.0, -0.1, 0.5, 0.5), ParamAxis::V);
    outside(&sphere, boxed(0.0, 0.5, 0.5, 1.01), ParamAxis::V);
    outside(&sphere, boxed(-0.5, 0.2, 0.6, 0.5), ParamAxis::U);
    let cone = Surface::Cone(Cone::new(f, mm(2.0), 0.3, Sense::Forward).unwrap());
    let apex = -2.0 / fmath::tan(0.3);
    outside(&cone, boxed(0.0, apex - 0.5, 0.5, 1.0), ParamAxis::V);
    let cyl = Surface::Cylinder(Cylinder::new(f, mm(2.0), Sense::Forward).unwrap());
    let turn = 2.0 * core::f64::consts::PI * 2.0;
    outside(&cyl, boxed(0.0, 0.0, turn * 1.001, 1.0), ParamAxis::U);
    let torus = Surface::Torus(Torus::new(f, mm(5.0), mm(2.0), Sense::Forward).unwrap());
    outside(&torus, boxed(0.0, 0.0, 0.5, 1.5), ParamAxis::V);
    let e = extend(&sphere, boxed(0.0, 0.3, 0.0, 0.4)).unwrap_err();
    assert!(matches!(
        e,
        SurfaceError::EmptyExtent {
            axis: ParamAxis::U,
            ..
        }
    ));
}

#[test]
fn a_rational_sphere_patch_continues_on_the_sphere() {
    let f = frame();
    let r = 3.0;
    let sphere = Sphere::new(f, mm(r), Sense::Forward).unwrap();
    let old = boxed(0.05, 0.35, 0.2, 0.55);
    let n = Arc::new(sphere.to_nurbs(&old).unwrap());
    let s = Surface::Nurbs(Arc::clone(&n));
    let to = boxed(0.0, 0.3, 0.3, 0.6);
    let e = extend(&s, to).unwrap();
    let joints: Vec<(ParamAxis, f64)> = e.joints.iter().map(|j| (j.axis, j.at)).collect();
    assert_eq!(
        joints,
        vec![
            (ParamAxis::U, 0.05),
            (ParamAxis::U, 0.2),
            (ParamAxis::V, 0.35),
            (ParamAxis::V, 0.55)
        ]
    );
    assert!(
        e.joints
            .iter()
            .all(|j: &Joint| j.continuity == Continuity::SamePiece)
    );
    let Surface::Nurbs(m) = &e.surface else {
        panic!("a NURBS surface stays one");
    };
    assert_eq!(m.domain(), to);
    for uv in grid(&old) {
        let p = n.point([uv.x, uv.y], [Approach::Above; 2]).unwrap();
        let q = m.point([uv.x, uv.y], [Approach::Above; 2]).unwrap();
        assert_eq!(p, q, "bit for bit on the old domain at {uv:?}");
    }
    for uv in grid(&to) {
        let p = e.surface.point(uv);
        let d = (p - f.origin()).length();
        assert!((d - r).abs() <= 1e-13 * r * 10.0, "{uv:?}: {d}");
        let q = s.point(uv);
        assert!(
            (p - q).length() <= 1e-13 * r * 10.0,
            "{uv:?}: the source's own continuation"
        );
    }
    // A box inside the domain gives the same surface back.
    let same = extend(&s, old).unwrap();
    assert!(same.joints.is_empty());
    let Surface::Nurbs(k) = &same.surface else {
        panic!();
    };
    assert!(Arc::ptr_eq(k, &n));
}

/// Ported from the pin (81 §9): a degree-1 sheet with corners 1e9 apart, one corner raised,
/// widened by 1% each way (1e7 at its scale) is its bilinear closed form everywhere on the
/// new box, to rounding at that scale, and keeps the old net bit for bit.
#[test]
fn a_huge_bilinear_sheet_extends_as_its_closed_form() {
    let p = [
        [0.0, 0.0, 0.0],
        [0.0, 1e9, 0.0],
        [1e9, 0.0, 62_500_000.0],
        [1e9, 1e9, 187_500_000.0],
    ];
    let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let n = NurbsSurface::new(knots(), knots(), Net::new(2, 2, p.to_vec()).unwrap(), None).unwrap();
    let s = Surface::Nurbs(Arc::new(n));
    let closed = |uv: Point2| {
        let (u, v) = (uv.x, uv.y);
        let w = [(1.0 - u) * (1.0 - v), (1.0 - u) * v, u * (1.0 - v), u * v];
        let c = |i: usize| w.iter().zip(&p).map(|(w, q)| w * q[i]).sum::<f64>();
        Point3::new(c(0), c(1), c(2))
    };
    let to = boxed(-0.01, -0.01, 1.01, 1.01);
    let e = extend(&s, to).unwrap();
    assert_eq!(e.joints.len(), 4);
    for uv in grid(&to) {
        let got = e.surface.point(uv);
        assert!(got.distance(closed(uv)) <= 1e-6, "{uv:?}: {got:?}");
    }
    for uv in grid(&boxed(0.0, 0.0, 1.0, 1.0)) {
        assert_eq!(e.surface.point(uv), s.point(uv), "{uv:?}");
    }
}

/// A short arc of a far cylinder (radius 80, 9 degrees, 94 high), as its rational form, extended
/// 500 down and 1500 up along its rulings and 0.4 rad round its axis: every point of the
/// extension stays on the cylinder, at its radius to rounding at that size (the pin's
/// `extend_short_arc_long_rulings`: its iso was interpolated between rulings 3 m long).
#[test]
fn a_short_far_cylinder_arc_extends_along_long_rulings_on_its_cylinder() {
    let f = Frame::new(
        Point3::new(1.0e3, -2.0e3, 5.0e2),
        Vec3::new(0.2, 0.3, 1.0),
        Vec3::new(1.0, 0.0, -0.2),
    )
    .unwrap();
    let r = 80.0;
    let cyl = Cylinder::new(f, mm(r), Sense::Forward).unwrap();
    let (a0, a1) = (90f64.to_radians(), 99f64.to_radians());
    let old = boxed(a0, 0.0, a1, 94.0);
    let n = Arc::new(cyl.to_nurbs(&old).unwrap());
    let s = Surface::Nurbs(Arc::clone(&n));
    let to = boxed(a0 - 0.4, -500.0, a1 + 0.4, 94.0 + 1500.0);
    let e = extend(&s, to).unwrap();
    let Surface::Nurbs(m) = &e.surface else {
        panic!("a NURBS surface stays one");
    };
    assert_eq!(m.domain(), to);
    let mut worst = 0.0_f64;
    for uv in grid(&to) {
        let l = local(&f, e.surface.point(uv));
        worst = worst.max((hypot(l[0], l[1]) - r).abs());
    }
    assert!(worst <= 1e-9, "farthest off the cylinder: {worst:e}");
    // and the old patch is untouched, bit for bit
    for uv in grid(&old) {
        let p = n.point([uv.x, uv.y], [Approach::Above; 2]).unwrap();
        let q = m.point([uv.x, uv.y], [Approach::Above; 2]).unwrap();
        assert_eq!(p, q, "{uv:?}");
    }
}

/// A small cylinder arc (radius 1, 60 degrees, 1 high) extended along its rulings and round its
/// axis by far more than its own size (1e5 along, 1e3 rad round): every point of the extension
/// is on the cylinder (the pin's `a_small_arc_extends_far_beyond_its_size_on_its_cylinder`).
#[test]
fn a_small_cylinder_arc_extends_far_beyond_its_size_on_its_cylinder() {
    let f = frame();
    let cyl = Cylinder::new(f, mm(1.0), Sense::Forward).unwrap();
    let old = boxed(0.0, 0.0, 60f64.to_radians(), 1.0);
    let n = Arc::new(cyl.to_nurbs(&old).unwrap());
    let s = Surface::Nurbs(n);
    for (du, dv) in [(1.0, 1e2), (1e2, 1e5), (1e3, 1e5)] {
        let to = boxed(-du, -dv, 60f64.to_radians() + du, 1.0 + dv);
        let e = extend(&s, to).unwrap();
        let mut worst = 0.0_f64;
        for uv in grid(&to) {
            let l = local(&f, e.surface.point(uv));
            worst = worst.max((hypot(l[0], l[1]) - 1.0).abs());
        }
        assert!(
            worst <= 1e-9,
            "by ({du}, {dv}): off the cylinder by {worst:e}"
        );
    }
}

/// A cubic tube round z closed in u, its rows leaning outwards and up with v.
fn tube() -> NurbsSurface<3> {
    let ring = [
        [5.0, 0.0],
        [5.0, 4.0],
        [-1.0, 7.0],
        [-6.0, 2.0],
        [-5.0, -5.0],
        [5.0, -4.0],
        [5.0, 0.0],
    ];
    let points = ring
        .iter()
        .flat_map(|&[x, y]| [0.0, 1.0].map(|v| [x * (1.0 + v), y * (1.0 + v), 3.0 * v]))
        .collect();
    let u = [0.0, 0.0, 0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0, 1.0, 1.0];
    NurbsSurface::new(
        KnotVector::new(3, u.to_vec()).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(7, 2, points).unwrap(),
        None,
    )
    .unwrap()
}

/// PF717: a net that closes is continued past its rims only. Across its cut it is met by
/// whole periods, not by the end span's polynomial, and the continued net still closes.
#[test]
fn a_closed_net_is_continued_past_its_rims_only() {
    let open = tube();
    let n = open.clone().with_period(ParamAxis::U).unwrap();
    let s = Surface::from(n.clone());
    // Across the cut alone nothing is continued.
    let across = extend(&s, boxed(0.75, 0.0, 1.25, 1.0)).unwrap();
    assert!(across.joints.is_empty() && across.surface == s);
    let wide = extend(&s, boxed(0.75, -0.25, 1.25, 1.5)).unwrap();
    assert!(wide.joints.iter().all(|j| j.axis == ParamAxis::V));
    assert_eq!(wide.joints.len(), 2);
    let Surface::Nurbs(w) = &wide.surface else {
        panic!("a net")
    };
    assert_eq!(w.period(ParamAxis::U), Some(1.0));
    assert_eq!(w.domain(), boxed(0.0, -0.25, 1.0, 1.5));
    for i in 0..=16 {
        let u = 0.75 + 0.5 * f64::from(i) / 16.0;
        let [x, y, _] = open.point([u % 1.0, 0.0], [Approach::Above; 2]).unwrap();
        for v in [-0.25, 0.5, 1.5] {
            // The tube's rows are the first one scaled and lifted.
            let want = Point3::new(x * (1.0 + v), y * (1.0 + v), 3.0 * v);
            let got = wide.surface.point(Point2::new(u, v));
            assert!(got.distance(want) < 1e-12, "{u} {v} {got:?} {want:?}");
        }
    }
    // A face all the way round is grown past its rims and stays one turn.
    let (_, to) = extend_by_margin(&s, boxed(0.0, 0.0, 1.0, 1.0), 1.0);
    assert_eq!(to.x_interval(), n.domain().x_interval());
    assert!(to.y_interval().min() < 0.0 && 1.0 < to.y_interval().max());
}

/// The parabola `y = x^2`, `x` in `[0, 1]` along u, extruded along z over `[0, 1]` in v (the
/// pin's `parabola`).
fn parabola() -> Surface {
    let points = [[0.0, 0.0], [0.5, 0.0], [1.0, 1.0]]
        .iter()
        .flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 1.0]])
        .collect();
    let n = NurbsSurface::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(3, 2, points).unwrap(),
        None,
    )
    .unwrap();
    Surface::Nurbs(Arc::new(n))
}

/// The parabola's arc length from `x = 0` to `x`.
fn parabola_arc(x: f64) -> f64 {
    let t = 2.0 * x;
    0.5 * x * (1.0 + t * t).sqrt() + 0.25 * fmath::ln(t + (t * t + 1.0).sqrt())
}

/// The extension's points along u at the middle v, from the old side to the new one.
fn past(s: &Surface, from: f64, to: f64) -> Vec<Point3> {
    (0..=8)
        .map(|i| s.point(Point2::new(from + (to - from) * f64::from(i) / 8.0, 0.5)))
        .collect()
}

/// Ported from the pin (`natural_continues_the_parabola_on_itself_at_both_ends`): Natural by
/// 0.75 past either end of the parabola stays on it, and the arc from the old end to the new
/// one is 0.75 in closed form.
#[test]
fn natural_by_a_distance_continues_the_parabola_on_itself_at_both_ends() {
    let s = parabola();
    let dom = boxed(0.0, 0.0, 1.0, 1.0);
    let d = 0.75;
    let e = extend_by_distance(&s, dom, Boundary::UMax, d, ContinueAs::Natural).unwrap();
    assert!(e.bound <= 1e-9 * d, "{}", e.bound);
    let pts = past(&e.extended.surface, 1.0, e.to.x_interval().max());
    for p in &pts {
        assert!((p.y - p.x * p.x).abs() < 1e-12, "{p:?}");
    }
    let end = pts.last().unwrap().x;
    assert!(
        (parabola_arc(end) - parabola_arc(1.0) - d).abs() < 1e-7,
        "{end}"
    );
    let e = extend_by_distance(&s, dom, Boundary::UMin, d, ContinueAs::Natural).unwrap();
    let pts = past(&e.extended.surface, 0.0, e.to.x_interval().min());
    for p in &pts {
        assert!((p.y - p.x * p.x).abs() < 1e-12, "{p:?}");
    }
    assert!((parabola_arc(-pts.last().unwrap().x) - d).abs() < 1e-7);
    // The other box sides are where they were.
    assert_eq!(e.to.y_interval(), dom.y_interval());
}

/// Ported from the pin (`bad_asks_are_refused`, the parts that reach a NURBS surface): a
/// distance not finite and positive is refused; a mirror past a side that is not the net's
/// end is refused; an analytic kind is not grown by a distance here.
#[test]
fn bad_asks_by_a_distance_are_refused() {
    let s = parabola();
    let dom = boxed(0.0, 0.0, 1.0, 1.0);
    for x in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let err = extend_by_distance(&s, dom, Boundary::UMax, x, ContinueAs::Natural).unwrap_err();
        assert!(matches!(err, SurfaceError::NotReached { .. }), "{err:?}");
    }
    let inner = boxed(0.0, 0.0, 0.5, 1.0);
    for how in [
        ContinueAs::Tangent,
        ContinueAs::Curvature,
        ContinueAs::Ruled,
    ] {
        let err = extend_by_distance(&s, inner, Boundary::UMax, 0.5, how).unwrap_err();
        assert_eq!(err, SurfaceError::SideNotAtFormEnd { at: 0.5, end: 1.0 });
    }
    let plane = Surface::Plane(Plane::new(frame()));
    let err =
        extend_by_distance(&plane, dom, Boundary::UMax, 0.5, ContinueAs::Natural).unwrap_err();
    assert!(matches!(err, SurfaceError::NotExtendable { .. }), "{err:?}");
}

/// A quarter of the circle of radius 2 about the z axis as a rational quadratic along u,
/// extruded along z over `[0, 1]` in v (the pin's `quarter`).
fn quarter() -> Surface {
    let h = std::f64::consts::FRAC_1_SQRT_2;
    let points = [[2.0, 0.0], [2.0, 2.0], [0.0, 2.0]]
        .iter()
        .flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 1.0]])
        .collect();
    let n = NurbsSurface::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(3, 2, points).unwrap(),
        Some(Net::new(3, 2, vec![1.0, 1.0, h, h, 1.0, 1.0]).unwrap()),
    )
    .unwrap();
    Surface::Nurbs(Arc::new(n))
}

/// Ported from the pin (`a_circle_continues_on_itself_and_mirrors_tangent_and_curvature_continuous`,
/// its Natural part; row PF1036): the rational quarter circle continued by an arc of 1 stays on
/// the circle and ends at angle 90 degrees + 0.5 radians, the length across met to `1e-9` of
/// the distance. Its Tangent and Curvature parts are
/// `a_circle_mirrors_tangent_and_curvature_continuous` below.
#[test]
fn natural_by_a_distance_continues_a_rational_circle_on_itself() {
    let s = quarter();
    let dom = boxed(0.0, 0.0, 1.0, 1.0);
    let d = 1.0;
    let e = extend_by_distance(&s, dom, Boundary::UMax, d, ContinueAs::Natural).unwrap();
    assert!(e.bound <= 1e-9 * d, "{}", e.bound);
    let pts = past(&e.extended.surface, 1.0, e.to.x_interval().max());
    for p in &pts {
        assert!((hypot(p.x, p.y) - 2.0).abs() < 1e-12, "{p:?}");
    }
    let end = pts.last().unwrap();
    let want = std::f64::consts::FRAC_PI_2 + 0.5;
    assert!((fmath::atan2(end.y, end.x) - want).abs() < 1e-7, "{end:?}");
}

/// A mirror or ruled extension met within the stop: its bound at most `1e-9` of the distance
/// (or the rounding that held its bracket, at most `1e-6` of it), its construction's bound at
/// most `1e-6` of it, the source kept (the pin's `meets`).
fn meets(e: &scx_surface::ByDistance, d: f64) {
    assert!(e.bound <= 1e-6 * d, "bound {} for {d}", e.bound);
    let x = e.extension.unwrap();
    assert!((0.0..=1e-6 * d).contains(&x), "extension bound {x} for {d}");
    assert_eq!(e.source, 0.0);
}

/// The unit tangent and the curvature vector of the u iso curve at `v`, either side of `u`.
fn jets(s: &Surface, u: f64, v: f64) -> [(Vec3, Vec3); 2] {
    let Surface::Nurbs(n) = s else { panic!() };
    let c = n.iso(ParamAxis::V, v).unwrap();
    [Approach::Below, Approach::Above].map(|side| {
        let [d1, d2] = c.derivs::<2>(u, side).unwrap();
        let (d1, d2) = (Vec3::from_array(d1), Vec3::from_array(d2));
        let t = d1 / d1.length();
        let kappa = (d2 - t * d2.dot(t)) / d1.dot(d1);
        (t, kappa)
    })
}

/// Ported from the pin (`curvature_on_a_quadratic_is_its_natural_continuation`): a quadratic
/// row matched in value, slope and second derivative is the same quadratic, so Curvature past
/// the parabola stays on it.
#[test]
fn curvature_by_a_distance_on_a_quadratic_is_its_natural_continuation() {
    let s = parabola();
    let e = extend_by_distance(
        &s,
        boxed(0.0, 0.0, 1.0, 1.0),
        Boundary::UMax,
        0.4,
        ContinueAs::Curvature,
    )
    .unwrap();
    meets(&e, 0.4);
    assert_eq!(e.extended.joints[0].continuity, Continuity::Curvature);
    for p in past(&e.extended.surface, 1.0, e.to.x_interval().max()) {
        assert!((p.y - p.x * p.x).abs() < 1e-12, "{p:?}");
    }
}

/// Ported from the pin (`tangent_is_the_mirror_of_the_boundary_piece`): Tangent past the
/// parabola's end at 1 + t is C(1 - t) mirrored in the plane through (1, 1) normal to the
/// tangent (1, 2).
#[test]
fn tangent_by_a_distance_is_the_mirror_of_the_boundary_piece() {
    let s = parabola();
    let e = extend_by_distance(
        &s,
        boxed(0.0, 0.0, 1.0, 1.0),
        Boundary::UMax,
        0.4,
        ContinueAs::Tangent,
    )
    .unwrap();
    meets(&e, 0.4);
    assert_eq!(e.extended.joints[0].continuity, Continuity::Tangent);
    let ext = e.to.x_interval().max() - 1.0;
    let n = Vec3::new(1.0, 2.0, 0.0) / 5f64.sqrt();
    let o = Point3::new(1.0, 1.0, 0.5);
    for i in 1..=4 {
        let t = ext * f64::from(i) / 4.0;
        let c = Point3::new(1.0 - t, (1.0 - t) * (1.0 - t), 0.5);
        let m = c - n * (2.0 * (c - o).dot(n));
        let got = e.extended.surface.point(Point2::new(1.0 + t, 0.5));
        assert!((got - m).length() < 1e-12, "{got:?} vs {m:?}");
    }
}

/// Ported from the pin (`a_circle_continues_on_itself_and_mirrors_tangent_and_curvature_continuous`,
/// its mirror parts): Curvature within the quarter circle's boundary span is the circle's own
/// homogeneous quadratic, so it stays on the circle; Tangent is another conic, tangent
/// continuous at the joint.
#[test]
fn a_circle_mirrors_tangent_and_curvature_continuous() {
    let s = quarter();
    let dom = boxed(0.0, 0.0, 1.0, 1.0);
    let e = extend_by_distance(&s, dom, Boundary::UMax, 1.0, ContinueAs::Curvature).unwrap();
    meets(&e, 1.0);
    for p in past(&e.extended.surface, 1.0, e.to.x_interval().max()) {
        assert!((hypot(p.x, p.y) - 2.0).abs() < 1e-11, "{p:?}");
    }
    let e = extend_by_distance(&s, dom, Boundary::UMax, 1.0, ContinueAs::Tangent).unwrap();
    meets(&e, 1.0);
    let [(tl, _), (tr, _)] = jets(&e.extended.surface, 1.0, 0.5);
    assert!((tl - tr).length() < 1e-12, "{tl:?} {tr:?}");
}

/// Ported from the pin (`curvature_is_curvature_continuous_across_interior_knots`): a cubic
/// row with an interior knot, Curvature by 2 (past more than its last span) is tangent and
/// curvature continuous at the joint; Tangent by 30, past the surface's range, mirrors in
/// steps and stays tangent continuous.
#[test]
fn curvature_by_a_distance_is_curvature_continuous_across_interior_knots() {
    let points = [[0.0, 0.0], [1.0, 2.0], [2.0, -1.0], [3.0, 1.0], [4.0, 0.5]]
        .iter()
        .flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 1.0]])
        .collect();
    let n = NurbsSurface::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(5, 2, points).unwrap(),
        None,
    )
    .unwrap();
    let s = Surface::Nurbs(Arc::new(n));
    let dom = boxed(0.0, 0.0, 1.0, 1.0);
    let e = extend_by_distance(&s, dom, Boundary::UMax, 2.0, ContinueAs::Curvature).unwrap();
    meets(&e, 2.0);
    let [(tl, kl), (tr, kr)] = jets(&e.extended.surface, 1.0, 0.5);
    assert!((tl - tr).length() < 1e-12, "{tl:?} {tr:?}");
    assert!(
        (kl - kr).length() < 1e-9 * kl.length().max(1.0),
        "{kl:?} {kr:?}"
    );
    // longer than the surface's range, mirrored in steps: met, as the pin's
    let e = extend_by_distance(&s, dom, Boundary::UMax, 30.0, ContinueAs::Tangent).unwrap();
    assert!(e.to.x_interval().max() > 2.0, "{:?}", e.to);
    meets(&e, 30.0);
    let [(tl, _), (tr, _)] = jets(&e.extended.surface, 1.0, 0.5);
    assert!((tl - tr).length() < 1e-12, "{tl:?} {tr:?}");
}

/// Ported from the pin (`ruled_on_a_rational_row_is_the_straight_tangent_line_at_any_distance`):
/// the quarter cylinder of radius 2 ends at (0, 2) heading -x; Ruled by 50 past either end is
/// its tangent line, equally spaced, C1 at the joint, its construction's bound rounding only.
#[test]
fn ruled_by_a_distance_on_a_rational_row_is_the_straight_tangent_line() {
    let s = quarter();
    let dom = boxed(0.0, 0.0, 1.0, 1.0);
    for (side, end, u) in [
        (Boundary::UMax, [0.0, 2.0], 1.0),
        (Boundary::UMin, [2.0, 0.0], 0.0),
    ] {
        let e = extend_by_distance(&s, dom, side, 50.0, ContinueAs::Ruled).unwrap();
        meets(&e, 50.0);
        assert!(e.extension.unwrap() < 1e-12 * 50.0, "{:?}", e.extension);
        let to = if side == Boundary::UMax {
            e.to.x_interval().max()
        } else {
            e.to.x_interval().min()
        };
        for (i, p) in past(&e.extended.surface, u, to).iter().enumerate() {
            let t = 50.0 * f64::from(u32::try_from(i).unwrap()) / 8.0;
            let want = if side == Boundary::UMax {
                Point3::new(end[0] - t, end[1], 0.5)
            } else {
                Point3::new(end[0], end[1] - t, 0.5)
            };
            assert!(
                (*p - want).length() < 1e-7,
                "{side:?} {i}: {p:?} vs {want:?}"
            );
        }
        let [(tl, _), (tr, _)] = jets(&e.extended.surface, u, 0.5);
        assert!((tl - tr).length() < 1e-12, "{tl:?} {tr:?}");
    }
}

/// Ported from the pin (`ruled_on_a_polynomial_row_is_the_elevated_tangent_line`): the
/// parabola ends at (1, 1) with tangent (1, 2); Ruled by 3 is the line (1, 1) + s (1, 2) / sqrt
/// 5, its end 3 along it.
#[test]
fn ruled_by_a_distance_on_a_polynomial_row_is_the_tangent_line() {
    let s = parabola();
    let d = 3.0;
    let e = extend_by_distance(
        &s,
        boxed(0.0, 0.0, 1.0, 1.0),
        Boundary::UMax,
        d,
        ContinueAs::Ruled,
    )
    .unwrap();
    meets(&e, d);
    let pts = past(&e.extended.surface, 1.0, e.to.x_interval().max());
    for p in &pts {
        let off = (p.y - 1.0) - 2.0 * (p.x - 1.0);
        assert!(off.abs() < 1e-12, "{p:?}");
    }
    let end = pts.last().unwrap();
    assert!(((end.x - 1.0) * 5f64.sqrt() - d).abs() < 1e-8, "{end:?}");
}

/// Ported from the pin (`ruled_with_end_weight_ratios_that_differ_is_c1_straight_and_reaches_any_distance`):
/// a rational net whose rows' last two weights differ in ratio. Within the rows' reach (0.1)
/// the source's net is kept; past it (1e3) the ruled surface itself, the source written in its
/// product form within its rounding; straight past the joint and C1 there either way.
#[test]
fn ruled_with_end_weight_ratios_that_differ_reaches_any_distance() {
    let points = vec![
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 1.0],
        [0.5, 0.0, 0.0],
        [0.5, 0.0, 1.0],
        [1.0, 1.0, 0.0],
        [1.0, 1.0, 1.0],
    ];
    let n = NurbsSurface::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(3, 2, points).unwrap(),
        Some(Net::new(3, 2, vec![1.0, 1.0, 1.0, 2.0, 1.0, 1.0]).unwrap()),
    )
    .unwrap();
    let s = Surface::Nurbs(Arc::new(n));
    let dom = boxed(0.0, 0.0, 1.0, 1.0);
    for d in [0.1, 10.0, 1e3] {
        let e = extend_by_distance(&s, dom, Boundary::UMax, d, ContinueAs::Ruled).unwrap();
        assert!(e.bound <= 1e-6 * d, "{} for {d}", e.bound);
        assert!(e.source <= 1e-12, "{}", e.source);
        if d == 0.1 {
            assert_eq!(e.source, 0.0);
        } else if d == 1e3 {
            assert!(e.source > 0.0);
        }
        let g = &e.extended.surface;
        for u in [0.0, 0.25, 0.5, 0.75, 1.0] {
            for v in [0.0, 0.3, 0.5, 0.9, 1.0] {
                let uv = Point2::new(u, v);
                assert!((s.point(uv) - g.point(uv)).length() <= e.source, "{u} {v}");
            }
        }
        let end = e.to.x_interval().max();
        for v in [0.0, 0.3, 0.5, 0.9, 1.0] {
            let [(tl, _), (tr, _)] = jets(g, 1.0, v);
            assert!((tl - tr).length() < 1e-12, "{v}: {tl:?} {tr:?}");
            let p0 = g.point(Point2::new(1.0, v));
            let chord = g.point(Point2::new(end, v)) - p0;
            for i in 1..=8 {
                let u = 1.0 + (end - 1.0) * f64::from(i) / 8.0;
                let off = (g.point(Point2::new(u, v)) - p0).cross(chord).length() / chord.length();
                assert!(off <= 1e-9 * chord.length(), "{v} {u}: off {off}");
            }
        }
    }
}

/// A distance the side's least step is proved past is below the side's resolution: refused
/// by name (the pin's `a_rounding_sized_distance_leaves_a_b_spline_side_unchanged`, which
/// answers none).
#[test]
fn a_rounding_sized_mirror_is_below_the_least_step() {
    let s = parabola();
    let err = extend_by_distance(
        &s,
        boxed(0.0, 0.0, 1.0, 1.0),
        Boundary::UMax,
        1e-14,
        ContinueAs::Tangent,
    )
    .unwrap_err();
    assert_eq!(err, SurfaceError::BelowLeastStep { distance: 1e-14 });
}

/// The offset by `d` of [`parabola`] at `(x, z)`: `(x, x^2, z) + d (2x, -1, 0) / sqrt(1 + 4x^2)`
/// (the base's normal `B_u x B_v`).
fn parabola_offset(x: f64, z: f64, d: f64) -> Point3 {
    let r = hypot(1.0, 2.0 * x);
    Point3::new(x + d * 2.0 * x / r, x * x - d / r, z)
}

/// Ported from the pin (`offset_extended`'s rule): an offset extended by a distance is the
/// offset of its base extended by that distance, measured across the base. The parabola's
/// offset by 0.2, past either end of `u` by 0.75 Natural, and again with its `u` reversed: the
/// grown part is on the offset of the continued parabola (closed form), the new end is 0.75
/// of the base's arc from the old one, and the joint is the base's.
#[test]
fn an_offset_extended_by_a_distance_is_the_offset_of_its_base_extended() {
    let d = 0.2;
    let dom = boxed(0.0, 0.0, 1.0, 1.0);
    let made = scx_surface::Offset::new(
        parabola(),
        Length::from_mm(d),
        dom,
        1e-9,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let off = Surface::Procedural(Arc::new(scx_surface::Procedural::new(made).unwrap()));
    let grow = |s: &Surface, dom: Extent2d, side| {
        extend_offset_by_distance(
            s,
            dom,
            side,
            0.75,
            ContinueAs::Natural,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    };
    // As made, past u = 1 and past u = 0.
    let e = grow(&off, dom, Boundary::UMax);
    let end = e.to.x_interval().max();
    assert!(
        (parabola_arc(end) - parabola_arc(1.0) - 0.75).abs() < 1e-7,
        "{end}"
    );
    assert_eq!(e.extended.joints.len(), 1);
    assert_eq!(e.extended.joints[0].at, 1.0);
    for i in 0..=8 {
        let x = 1.0 + (end - 1.0) * f64::from(i) / 8.0;
        let got = e.extended.surface.point(Point2::new(x, 0.5));
        assert!(
            got.distance(parabola_offset(x, 0.5, d)) < 1e-8,
            "{x}: {got:?}"
        );
    }
    let e = grow(&off, dom, Boundary::UMin);
    let end = e.to.x_interval().min();
    assert!((parabola_arc(-end) - 0.75).abs() < 1e-7, "{end}");
    let got = e.extended.surface.point(Point2::new(end, 0.25));
    assert!(
        got.distance(parabola_offset(end, 0.25, d)) < 1e-8,
        "{got:?}"
    );
    // Reversed in u: the offset's u max is the base's u min.
    let (rev, _) = off.reversed(ParamAxis::U);
    let e = grow(&rev, boxed(-1.0, 0.0, 0.0, 1.0), Boundary::UMax);
    let end = e.to.x_interval().max();
    assert!((parabola_arc(end) - 0.75).abs() < 1e-7, "{end}");
    assert_eq!(e.extended.joints[0].at, 0.0);
    let got = e.extended.surface.point(Point2::new(end, 0.5));
    assert!(
        got.distance(parabola_offset(-end, 0.5, d)) < 1e-8,
        "{got:?}"
    );
    // Not an offset: refused.
    assert!(matches!(
        extend_offset_by_distance(
            &parabola(),
            dom,
            Boundary::UMax,
            0.75,
            ContinueAs::Natural,
            &mut Budget::unlimited(),
            &Stop::new(),
        ),
        Err(SurfaceError::NotExtendable { .. })
    ));
}
