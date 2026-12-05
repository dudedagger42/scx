// Written for solidcorex. Apache-2.0.
//! The spindle torus's parts against the torus formula and against Pappus's closed forms.

use super::*;
use core::f64::consts::PI;
use scx_num::error::ErrorKind;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;

const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];
const TURN: Arcs = Arcs::turn(1.0);

/// A frame askew to the world, off its origin.
fn frame() -> Frame {
    Frame::new(
        Point3::new(1.5, -2.0, 0.75),
        Vec3::new(0.3, -0.4, 1.0),
        Vec3::new(1.0, 0.2, 0.1),
    )
    .unwrap()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn part(major: f64, minor: f64, part: TorusPart) -> SpindlePart {
    SpindlePart::new(&frame(), mm(major), mm(minor), part).unwrap()
}

/// The torus formula's point and normal direction (`S_u x S_v`, unit; `None` on the axis)
/// at the angles `(u, v)`.
fn torus(major: f64, minor: f64, u: f64, v: f64) -> (Point3, Option<Vec3>) {
    let f = frame();
    let (x, y, z) = (f.x().as_vec(), f.y().as_vec(), f.z().as_vec());
    let d = x * fmath::cos(u) + y * fmath::sin(u);
    let rho = major + minor * fmath::cos(v);
    let p = f.origin() + d * rho + z * (minor * fmath::sin(v));
    let n = (d * fmath::cos(v) + z * fmath::sin(v)) * rho.signum();
    (p, (rho.abs() > 1e-9).then_some(n))
}

/// Whether the part lies on the torus's own meridian (`u = 0`) or the one across the axis.
fn own(major: f64, p: TorusPart) -> bool {
    (p == TorusPart::Apple) == (major >= 0.0)
}

/// A grid of the face box.
fn grid(s: &SpindlePart) -> Vec<Point2> {
    let o = s.over();
    let mut out = Vec::new();
    for i in 0..=16 {
        for j in 0..=12 {
            let (a, b) = (f64::from(i) / 16.0, f64::from(j) / 12.0);
            out.push(Point2::new(
                o.x_min() + a * (o.x_max() - o.x_min()),
                o.y_min() + b * (o.y_max() - o.y_min()),
            ));
        }
    }
    out
}

const CASES: [(f64, f64); 5] = [
    (1.0, 2.0),
    (-1.0, 2.0),
    (0.5, 3.0),
    (-1.75, 2.0),
    (0.0, 1.5),
];

/// Each part is the torus formula, point and normal, at the torus's angles: `(u, t)` on the
/// torus's own meridian and `(u + pi, t + pi)` across the axis.
#[test]
fn each_part_is_the_torus_formula_with_its_normal() {
    for (major, minor) in CASES {
        for p in [TorusPart::Apple, TorusPart::Lemon] {
            let s = part(major, minor, p);
            assert_eq!(s.part(), p);
            let shift = if own(major, p) { 0.0 } else { PI };
            for uv in grid(&s) {
                let (u, t) = (TURN.angle(uv.x) + shift, TURN.angle(uv.y) + shift);
                let (want, n) = torus(major, minor, u, t);
                let got = s.surface().point(uv);
                assert!((got - want).length() <= 1e-13 * 8.0, "{major} {p:?} {uv:?}");
                if let (Some(n), Some(m)) = (n, s.surface().normal(uv, ABOVE)) {
                    assert!((*m - n).length() <= 1e-9, "{major} {p:?} {uv:?}");
                }
            }
        }
    }
}

/// The ends of `v` are the apexes, on the axis.
#[test]
fn the_face_box_runs_apex_to_apex() {
    for (major, minor) in CASES {
        for p in [TorusPart::Apple, TorusPart::Lemon] {
            let s = part(major, minor, p);
            let f = frame();
            let o = s.over();
            assert_eq!((o.x_min(), o.x_max()), (0.0, 1.0));
            for v in [o.y_min(), o.y_max()] {
                let w = s.surface().point(Point2::new(0.3, v)) - f.origin();
                let off = w - f.z().as_vec() * w.dot(f.z().as_vec());
                assert!(off.length() <= 1e-14 * 8.0, "{major} {p:?} {v}");
            }
        }
    }
}

/// The 10-point Gauss-Legendre rule on `[-1, 1]`.
const GAUSS: [(f64, f64); 5] = [
    (0.148_874_338_981_631_2, 0.295_524_224_714_752_9),
    (0.433_395_394_129_247_2, 0.269_266_719_309_996_3),
    (0.679_409_568_299_024_4, 0.219_086_362_515_982),
    (0.865_063_366_688_984_5, 0.149_451_349_150_580_6),
    (0.973_906_528_517_171_7, 0.066_671_344_308_688_1),
];

/// `(area, volume)` of the part by quadrature over its face box: the area the integral of
/// `|S_u x S_v|`, the volume `1/3` of the integral of `(S - O) . (S_u x S_v)`, signed by the
/// normal (positive where it points out of what the part bounds).
fn measured(s: &SpindlePart) -> (f64, f64) {
    let o = s.over();
    let origin = frame().origin();
    let cuts = |lo: f64, hi: f64| {
        // The quarter arcs, each cut in four.
        let mut c = vec![lo];
        let mut k = (lo * 4.0).floor() + 1.0;
        while k / 4.0 < hi {
            c.push(k / 4.0);
            k += 1.0;
        }
        c.push(hi);
        c.windows(2)
            .flat_map(|w| (0..4).map(move |i| (w[0], w[1], i)))
            .map(|(a, b, i)| {
                let h = (b - a) / 4.0;
                (a + h * f64::from(i), a + h * f64::from(i + 1))
            })
            .collect::<Vec<_>>()
    };
    let (us, vs) = (cuts(o.x_min(), o.x_max()), cuts(o.y_min(), o.y_max()));
    let nodes = |(a, b): (f64, f64)| {
        let (m, h) = (0.5 * (a + b), 0.5 * (b - a));
        GAUSS
            .iter()
            .flat_map(move |&(x, w)| [(m - h * x, w * h), (m + h * x, w * h)])
    };
    let (mut area, mut vol) = (0.0, 0.0);
    for &iu in &us {
        for (u, wu) in nodes(iu) {
            for &iv in &vs {
                for (v, wv) in nodes(iv) {
                    let uv = Point2::new(u, v);
                    let j = s.surface().jet::<1>(uv, ABOVE);
                    let n = j.get(1, 0).unwrap().cross(j.get(0, 1).unwrap());
                    area += wu * wv * n.length();
                    vol += wu * wv * (s.surface().point(uv) - origin).dot(n) / 3.0;
                }
            }
        }
    }
    (area, vol)
}

/// Pappus: the arc `rho = c + r cos t, z = r sin t`, `|t| <= theta`, turned about the axis.
fn pappus(c: f64, r: f64) -> (f64, f64) {
    let theta = fmath::acos(-c / r);
    let (s, co) = (fmath::sin(theta), fmath::cos(theta));
    let area = 4.0 * PI * r * (c * theta + r * s);
    let vol = PI
        * r
        * (2.0 * c * c * s + 2.0 * c * r * (theta + s * co) + 2.0 * r * r * (s - s * s * s / 3.0));
    (area, vol)
}

/// Truth: each part's area and enclosed volume are Pappus's, the volume signed by the torus's
/// normal (out of the apple and into the lemon for `R > 0`, the other way for `R < 0`).
#[test]
fn areas_and_volumes_are_pappus() {
    for (major, minor) in CASES {
        for p in [TorusPart::Apple, TorusPart::Lemon] {
            let s = part(major, minor, p);
            let c = if p == TorusPart::Apple {
                major.abs()
            } else {
                -major.abs()
            };
            let (area, vol) = pappus(c, minor);
            let sign = if own(major, p) { 1.0 } else { -1.0 };
            let (a, v) = measured(&s);
            let tol = 1e-10 * minor * minor * minor;
            assert!((a - area).abs() <= tol, "{major} {p:?} {a} {area}");
            assert!((v - sign * vol).abs() <= tol, "{major} {p:?} {v} {vol}");
        }
    }
    // The sphere, both ways.
    let (a, v) = measured(&part(0.0, 2.0, TorusPart::Apple));
    assert!((a - 16.0 * PI).abs() <= 1e-9 && (v - 32.0 * PI / 3.0).abs() <= 1e-9);
}

/// The two parts, each signed by the torus's normal, are the whole torus: their volumes add
/// to Pappus on the tube's disc, `2 pi^2 R r^2` (the part of the disc past the axis counted
/// negative, as the formula's normal does).
#[test]
fn apple_and_lemon_add_to_the_torus() {
    let (major, minor) = (1.0, 2.0);
    let (_, apple) = measured(&part(major, minor, TorusPart::Apple));
    let (_, lemon) = measured(&part(major, minor, TorusPart::Lemon));
    let disc = 2.0 * PI * PI * major * minor * minor;
    assert!(
        (apple + lemon - disc).abs() <= 1e-9,
        "{apple} {lemon} {disc}"
    );
}

/// The NURBS form is the surface over the face box, in the same uv.
#[test]
fn the_nurbs_form_is_the_surface() {
    for (major, minor) in CASES.into_iter().chain([(2.0, 2.0)]) {
        for p in [TorusPart::Apple, TorusPart::Lemon] {
            let Ok(s) = SpindlePart::new(&frame(), mm(major), mm(minor), p) else {
                assert_eq!((major, p), (2.0, TorusPart::Lemon));
                continue;
            };
            let n = s.to_nurbs().unwrap();
            for uv in grid(&s) {
                let q = n.point([uv.x, uv.y], ABOVE).unwrap();
                let d = (Point3::from_array(q) - s.surface().point(uv)).length();
                assert!(d <= 1e-13 * 16.0, "{major} {p:?} {uv:?} {d}");
            }
        }
    }
}

/// A side point picks the part whose tube circle passes nearer it; an apex, or any point of
/// a torus with zero major radius, picks neither.
#[test]
fn a_side_point_picks_its_part() {
    let f = frame();
    for (major, minor) in CASES {
        for p in [TorusPart::Apple, TorusPart::Lemon] {
            let s = part(major, minor, p);
            let o = s.over();
            let uv = Point2::new(
                0.4,
                0.5 * (o.y_min() + o.y_max()) + 0.1 * (o.y_max() - o.y_min()),
            );
            let at = SpindlePart::at(&f, mm(major), mm(minor), s.surface().point(uv));
            if major == 0.0 {
                let e = at.unwrap_err();
                assert_eq!(
                    (e.name(), e.kind()),
                    ("spindle_side_ambiguous", ErrorKind::Refused)
                );
                continue;
            }
            assert_eq!(at.unwrap().part(), p, "{major} {p:?}");
        }
        let apex = s_apex(major, minor);
        let e = SpindlePart::at(&f, mm(major), mm(minor), apex).unwrap_err();
        assert!(matches!(e, SurfaceError::SideAmbiguous { .. }), "{major}");
    }
    let nan = Point3::new(f64::NAN, 0.0, 0.0);
    let e = SpindlePart::at(&f, mm(1.0), mm(2.0), nan).unwrap_err();
    assert!(matches!(e, SurfaceError::SideAmbiguous { .. }));
}

/// The upper apex: on the axis at `sqrt(r^2 - R^2)`.
fn s_apex(major: f64, minor: f64) -> Point3 {
    let f = frame();
    f.origin() + f.z().as_vec() * (minor * minor - major * major).sqrt()
}

/// A ring torus has no apex, and a horn torus's lemon is a point: both refused; the horn's
/// apple is the whole tube.
#[test]
fn ring_tori_and_the_horns_lemon_are_refused() {
    let f = frame();
    for (major, p) in [
        (3.0, TorusPart::Apple),
        (-3.0, TorusPart::Lemon),
        (2.0, TorusPart::Lemon),
    ] {
        let e = SpindlePart::new(&f, mm(major), mm(2.0), p).unwrap_err();
        assert_eq!(
            (e.name(), e.kind()),
            ("size_degenerate", ErrorKind::Refused)
        );
    }
    let e = SpindlePart::new(&f, mm(1.0), mm(0.0), TorusPart::Apple).unwrap_err();
    assert_eq!(e.name(), "size_degenerate");
    let e = SpindlePart::new(&f, mm(f64::INFINITY), mm(1.0), TorusPart::Apple).unwrap_err();
    assert_eq!(e.name(), "size_not_finite");
    let horn = part(2.0, 2.0, TorusPart::Apple);
    let (a, v) = measured(&horn);
    let (area, vol) = pappus(2.0, 2.0);
    assert!(
        (a - area).abs() <= 1e-9 && (v - vol).abs() <= 1e-9,
        "{a} {area} {v} {vol}"
    );
    assert!((area - 4.0 * PI * PI * 2.0 * 2.0).abs() <= 1e-12);
}

/// PF1069: the NURBS form of an apple at 1e4 from the origin, its tube well past a horn, has no
/// crease. The u lines at the apex are points up to the rounding of the far-off centre, so
/// their tangents are noise; the health check skips them, as the pin's `CalculateContinuities`
/// skips a degenerate iso line, and reads the smooth revolution elsewhere.
#[test]
fn an_apple_far_off_has_no_crease_at_its_apex() {
    let far = Frame::new(
        Point3::new(0.0, 0.0, 1e4),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    for (major, minor) in [(1.3, 2.0), (0.5, 2.0), (1.3, 1.3 + 1e-9)] {
        for p in [TorusPart::Apple, TorusPart::Lemon] {
            let Ok(s) = SpindlePart::new(&far, mm(major), mm(minor), p) else {
                continue;
            };
            let flaws = crate::health::nurbs_health(&s.to_nurbs().unwrap()).flaws;
            assert!(
                !flaws
                    .iter()
                    .any(|f| matches!(f, crate::health::Flaw::Crease { .. })),
                "{major} {minor} {p:?}: {flaws:?}"
            );
        }
    }
}
