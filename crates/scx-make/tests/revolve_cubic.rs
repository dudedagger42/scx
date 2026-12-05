// Written for solidcorex. Apache-2.0.
//! `revolve` of a cubic Bezier segment (row PT1004; the pin builds a revolved Bezier profile):
//! the exact procedural revolution of the curve, judged against Pappus's volume computed by
//! hand from the curve's own polynomial, a quadrature of `2 pi rho ds` for its area, the
//! closed-solid structure with the BR8 oracle, a pole where an end lies on the axis, and the
//! refusals of a curve that touches the axis or crosses it.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::many_single_char_names
)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};
use scx_brep::op::PlainCx;

use scx_brep::op::Scratch;
use scx_brep::{Brep, Document};
use scx_make::{MakeError, Refusal, Turn, Unsupported, revolve};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_testkit::bodies::check::{Tolerance, violations};

fn plain() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn tilted() -> Frame {
    Frame::new(
        Point3::new(1250.0, -2125.0, 600.0),
        Vec3::new(1.0, 2.0, 3.0),
        Vec3::new(-3.0, 0.5, 1.0),
    )
    .unwrap()
}

fn p(a: [f64; 2]) -> Point2 {
    Point2::from(a)
}

fn line(a: [f64; 2], b: [f64; 2]) -> Segment {
    Segment::line(p(a), p(b))
}

/// The quadratic Bezier through `a`, `b`, `c` as the cubic it is.
fn quadratic(a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> Segment {
    let at = |s: [f64; 2], q: [f64; 2]| {
        [
            s[0] + 2.0 / 3.0 * (q[0] - s[0]),
            s[1] + 2.0 / 3.0 * (q[1] - s[1]),
        ]
    };
    Segment::cubic(p(a), p(at(a, b)), p(at(c, b)), p(c))
}

fn region(loop_: Vec<Segment>) -> Region {
    Region::new(loop_, vec![], Document::default().resolution()).unwrap()
}

fn turns() -> [Turn; 3] {
    [
        Turn::Full,
        Turn::Partial {
            from: 0.0,
            to: FRAC_PI_2,
        },
        Turn::Partial {
            from: 0.5,
            to: 0.5 + TAU - 0.25,
        },
    ]
}

fn fraction(t: Turn) -> f64 {
    match t {
        Turn::Full => 1.0,
        Turn::Partial { from, to } => (to - from) / TAU,
    }
}

fn measure(b: &Brep, o: Point3) -> scx_mass::Mass {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(o);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

fn assert_valid(b: &Brep) {
    let bad = violations(&b.edit(), Tolerance::default());
    assert!(bad.is_empty(), "{bad:?}");
}

/// The profile `(2, 0) (4, 2) (2, 4)` (a quadratic Bezier) from the bottom to the top on
/// the `side` of the axis, then back by the lines at `rho = 1`: `(2 - 1, 4)`, `(1, 4)`,
/// `(1, 0)`, `(2, 0)`. Mirrored (`side < 0`) it runs the other way round.
fn profile(side: f64) -> Vec<Segment> {
    let m = |x: f64, y: f64| [side * x, y];
    if side > 0.0 {
        vec![
            quadratic(m(2.0, 0.0), m(4.0, 2.0), m(2.0, 4.0)),
            line(m(2.0, 4.0), m(1.0, 4.0)),
            line(m(1.0, 4.0), m(1.0, 0.0)),
            line(m(1.0, 0.0), m(2.0, 0.0)),
        ]
    } else {
        vec![
            line(m(2.0, 0.0), m(1.0, 0.0)),
            line(m(1.0, 0.0), m(1.0, 4.0)),
            line(m(1.0, 4.0), m(2.0, 4.0)),
            quadratic(m(2.0, 4.0), m(4.0, 2.0), m(2.0, 0.0)),
        ]
    }
}

/// The curve's wall area by `2 pi rho |C'|` over its parameter (Gauss-Legendre, 16 points per
/// tenth), with `rho(t) = 2 + 4t - 4t^2`, `h(t) = 4t`.
fn wall_area() -> f64 {
    let (nodes, weights) = gauss16();
    let mut total = 0.0;
    for k in 0..10 {
        let (a, b) = (f64::from(k) / 10.0, f64::from(k + 1) / 10.0);
        for (x, w) in nodes.iter().zip(&weights) {
            let t = 0.5 * (a + b) + 0.5 * (b - a) * x;
            let rho = 2.0 + 4.0 * t - 4.0 * t * t;
            let speed = fmath::hypot(4.0 - 8.0 * t, 4.0);
            total += 0.5 * (b - a) * w * 2.0 * PI * rho * speed;
        }
    }
    total
}

fn gauss16() -> ([f64; 16], [f64; 16]) {
    // The nodes of a 16-point Legendre rule, by Newton on `P_16`.
    let n = 16usize;
    let mut x = [0.0; 16];
    let mut w = [0.0; 16];
    for i in 0..n / 2 {
        let mut z = fmath::cos(PI * (i as f64 + 0.75) / (n as f64 + 0.5));
        let mut dp = 1.0;
        for _ in 0..100 {
            let (mut p0, mut p1) = (1.0, z);
            for k in 2..=n {
                let k = k as f64;
                let p2 = ((2.0 * k - 1.0) * z * p1 - (k - 1.0) * p0) / k;
                p0 = p1;
                p1 = p2;
            }
            dp = n as f64 * (z * p1 - p0) / (z * z - 1.0);
            let dz = p1 / dp;
            z -= dz;
            if dz.abs() < 1e-15 {
                break;
            }
        }
        x[i] = -z;
        x[n - 1 - i] = z;
        w[i] = 2.0 / ((1.0 - z * z) * dp * dp);
        w[n - 1 - i] = w[i];
    }
    (x, w)
}

#[test]
fn a_bezier_profile_sweeps_the_pappus_volume_and_the_quadrature_area() {
    // Volume: pi * 4 * integral of (rho^2 - 1) dt over [0, 1] = 24.8 pi, by hand from
    // rho(t) = 2 + 4t - 4t^2 (integral of rho^2 = 7.2).
    let full_volume = 24.8 * PI;
    // Area: the wall, the inner cylinder (radius 1, height 4) and the annuli at both heights
    // (radius 1 to 2).
    let full_area = wall_area() + 2.0 * PI * 4.0 + 2.0 * PI * (4.0 - 1.0);
    for side in [1.0, -1.0] {
        for frame in [plain(), tilted()] {
            for t in turns() {
                let what = format!("side {side} {t:?}");
                let made = revolve(
                    &region(profile(side)),
                    &frame,
                    t,
                    &mut PlainCx::new().cx(&Document::default()),
                )
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                let f = fraction(t);
                let caps = if f < 1.0 {
                    // Two caps: the region's area, `A = 12.4 pi / pi...`: its own quadrature.
                    2.0 * region_area()
                } else {
                    0.0
                };
                let m = measure(&made.body, frame.origin());
                let (want_v, want_a) = (full_volume * f, full_area * f + caps);
                assert!(
                    (m.volume - want_v).abs() <= 1e-8 * want_v && m.error.volume <= 1e-8 * want_v,
                    "{what}: volume {:e} vs {want_v:e}",
                    m.volume
                );
                assert!(
                    (m.area - want_a).abs() <= 1e-8 * want_a && m.error.area <= 1e-8 * want_a,
                    "{what}: area {:e} vs {want_a:e}",
                    m.area
                );
                assert_valid(&made.body);
                assert!(
                    made.body
                        .faces()
                        .any(|f| matches!(f.surface(), Surface::Procedural(_))),
                    "{what}: the Bezier wall is a procedural revolution"
                );
            }
        }
    }
}

/// The area of the profile region: the integral of `rho - 1` over `h` from 0 to 4.
fn region_area() -> f64 {
    // integral over t of (rho(t) - 1) * 4 = 4 * (2 + 2 - 4/3 - 1) = 4 * (5/3).
    4.0 * (3.0 - 4.0 / 3.0)
}

#[test]
fn a_bezier_profile_touching_the_axis_or_across_it_is_refused() {
    // An inner control point on the axis: the curve reaches its pole tangent to the axis,
    // a touch that is not built.
    let on = region(vec![
        Segment::cubic(p([2.0, 0.0]), p([2.0, 1.0]), p([0.0, 2.0]), p([0.0, 3.0])),
        line([0.0, 3.0], [3.0, 3.0]),
        line([3.0, 3.0], [3.0, 0.0]),
        line([3.0, 0.0], [2.0, 0.0]),
    ]);
    assert!(matches!(
        revolve(
            &on,
            &plain(),
            Turn::Full,
            &mut PlainCx::new().cx(&Document::default())
        ),
        Err(MakeError::Unsupported(Unsupported::Segment(_)))
    ));
    // A curve whose hull reaches across the axis.
    let across = region(vec![
        Segment::cubic(p([2.0, 0.0]), p([-1.0, 1.0]), p([-1.0, 2.0]), p([2.0, 3.0])),
        line([2.0, 3.0], [3.0, 3.0]),
        line([3.0, 3.0], [3.0, 0.0]),
        line([3.0, 0.0], [2.0, 0.0]),
    ]);
    assert!(matches!(
        revolve(
            &across,
            &plain(),
            Turn::Full,
            &mut PlainCx::new().cx(&Document::default())
        ),
        Err(MakeError::Refused(Refusal::CrossesAxis { .. }))
    ));
}

/// For a profile closed by the cubic `pts` (in `(rho, h)`), a flat top and the axis: the
/// volume `pi` times the integral of `rho^2 h'` along the curve (the top has `h' = 0`, the
/// axis `rho = 0`), the curve's wall area by `2 pi rho |C'|`, and the profile's area as the
/// integral of `rho h'`. The volume's and area's integrands are polynomials (degree 8 and
/// 5), which the 16-point rule takes exactly on each tenth.
fn bezier_measures(pts: [[f64; 2]; 4]) -> (f64, f64, f64) {
    let at = |t: f64| {
        let u = 1.0 - t;
        let b = [u * u * u, 3.0 * u * u * t, 3.0 * u * t * t, t * t * t];
        let d = [
            -3.0 * u * u,
            3.0 * u * (u - 2.0 * t),
            3.0 * t * (2.0 * u - t),
            3.0 * t * t,
        ];
        let mut q = [0.0; 4];
        for k in 0..4 {
            q[0] += b[k] * pts[k][0];
            q[1] += b[k] * pts[k][1];
            q[2] += d[k] * pts[k][0];
            q[3] += d[k] * pts[k][1];
        }
        q
    };
    let (nodes, weights) = gauss16();
    let (mut volume, mut wall, mut area) = (0.0, 0.0, 0.0);
    for k in 0..10 {
        let (a, b) = (f64::from(k) / 10.0, f64::from(k + 1) / 10.0);
        for (x, w) in nodes.iter().zip(&weights) {
            let [rho, _, drho, dh] = at(0.5 * (a + b) + 0.5 * (b - a) * x);
            volume += 0.5 * (b - a) * w * PI * rho * rho * dh;
            wall += 0.5 * (b - a) * w * 2.0 * PI * rho * fmath::hypot(drho, dh);
            area += 0.5 * (b - a) * w * rho * dh;
        }
    }
    (volume.abs(), wall, area.abs())
}

#[test]
fn a_bezier_profile_ending_on_the_axis_revolves_to_a_pole() {
    // The pin revolves a B-spline profile edge whose end lies on the axis: the face closes
    // at a pole there. One pole: the curve from the axis to the rim of a flat top. Two: a
    // dome-like curve from the axis back to it, over the axis's own segment.
    let one = [[0.0, 0.0], [2.0, 0.0], [3.0, 1.0], [3.0, 3.0]];
    let two = [[0.0, 0.0], [2.0, 0.5], [2.0, 2.5], [0.0, 3.0]];
    for (pts, top) in [(one, 9.0 * PI), (two, 0.0)] {
        let mut loop_ = vec![Segment::cubic(p(pts[0]), p(pts[1]), p(pts[2]), p(pts[3]))];
        if pts[3][0] > 0.0 {
            loop_.push(line(pts[3], [0.0, pts[3][1]]));
        }
        loop_.push(line([0.0, pts[3][1]], pts[0]));
        let profile = region(loop_);
        let (full_volume, wall, profile_area) = bezier_measures(pts);
        for frame in [plain(), tilted()] {
            for t in turns() {
                let what = format!("{pts:?} {t:?}");
                let made = revolve(
                    &profile,
                    &frame,
                    t,
                    &mut PlainCx::new().cx(&Document::default()),
                )
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                let f = fraction(t);
                let caps = if f < 1.0 { 2.0 * profile_area } else { 0.0 };
                let m = measure(&made.body, frame.origin());
                let (want_v, want_a) = (full_volume * f, (wall + top) * f + caps);
                assert!(
                    (m.volume - want_v).abs() <= 1e-8 * want_v && m.error.volume <= 1e-8 * want_v,
                    "{what}: volume {:e} vs {want_v:e}",
                    m.volume
                );
                assert!(
                    (m.area - want_a).abs() <= 1e-8 * want_a && m.error.area <= 1e-8 * want_a,
                    "{what}: area {:e} vs {want_a:e}",
                    m.area
                );
                assert_valid(&made.body);
                // The pole is one vertex of the body, on the axis.
                let pole = frame.origin();
                assert!(
                    made.body
                        .vertices()
                        .any(|v| (v.point() - pole).length() <= 1e-12),
                    "{what}: the pole is a vertex"
                );
            }
        }
    }
}
