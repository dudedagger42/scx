// Written for solidcorex. Apache-2.0.
//! Faces long in `v`: a face crossing twelve or more of its surface's `v` breaks is integrated
//! in bands between them (the pin's #14460, `issue_2091_precise_volume_spans`). Here the curved
//! faces of bodies with closed forms are the same surfaces as NURBS with many knots, so what is
//! measured is known and only the way the work is cut changes.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::f64::consts::PI;
use std::sync::Arc;

use scx_brep::op::Scratch;
use scx_brep::record::UseGeom;
use scx_brep::{Brep, Document, FaceId};
use scx_curve::Curve2;
use scx_mass::{Estimate, MassSpec, RelAccuracy, area, mass, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;
use scx_testkit::bodies::made::{cone, cut_sphere, sphere, torus};

/// `body` with face `id`'s surface as a NURBS surface of the same uv, with knots at `u` and `v`
/// equal steps of the face's box.
fn knotted(body: Brep, id: FaceId, (u, v): (usize, usize)) -> Brep {
    let doc = Document::default();
    let face = body.faces().find(|f| f.id() == id).unwrap();
    // The box is widened by its roundings; the faces' true ends are short binary fractions.
    let end = |x: f64| (x * 1024.0).round() / 1024.0;
    let wide = face.uv_box().unwrap();
    let over = Extent2d::from_bounds(
        end(wide.x_min()),
        end(wide.y_min()),
        end(wide.x_max()),
        end(wide.y_max()),
    )
    .unwrap();
    let mut net = face.surface().to_nurbs(&over).unwrap();
    for (axis, n, lo, hi) in [
        (ParamAxis::U, u, over.x_min(), over.x_max()),
        (ParamAxis::V, v, over.y_min(), over.y_max()),
    ] {
        for i in 1..n {
            let t = lo + (hi - lo) * (i as f64 / n as f64);
            if !net.knots(axis).contains(&t) {
                net = net.insert_knot(axis, t, 1).unwrap();
            }
        }
    }
    let mut d = body.into_draft();
    d.face_mut(id).unwrap().surface = Surface::Nurbs(Arc::new(net));
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The volume and area of `b` at `acc`, and what each took.
fn measured(b: &Brep, acc: f64) -> [(Estimate, u64); 2] {
    let acc = RelAccuracy::new(acc).unwrap();
    let stop = Stop::new();
    let mut on_volume = Budget::unlimited();
    let mut on_area = Budget::unlimited();
    let v = volume(b, acc, &mut Scratch::new(), &mut on_volume, &stop).unwrap();
    let a = area(b, acc, &mut Scratch::new(), &mut on_area, &stop).unwrap();
    [(v, on_volume.used()), (a, on_area.used())]
}

/// Checks `b`'s volume and area against `want`: each true error inside the stated one, and the
/// stated one inside the asked.
fn holds(b: &Brep, want: [f64; 2], what: &str) {
    for acc in [1e-8, 1e-10, 1e-12] {
        for ((e, _), want) in measured(b, acc).into_iter().zip(want) {
            let miss = (e.value - want).abs();
            assert!(
                miss <= e.error && e.error <= 10.0 * acc * want,
                "{what} at {acc:e}: {e:?} against {want}, miss {miss:e}"
            );
        }
    }
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The frustum's radii and height: 3, 4, 5 up the slope.
const BASE: f64 = 5.0;
const TOP: f64 = 2.0;
const HIGH: f64 = 4.0;

/// The frustum's volume and area.
fn frustum() -> [f64; 2] {
    let rims = BASE * BASE + TOP * TOP;
    [
        PI * HIGH / 3.0 * (rims + BASE * TOP),
        PI * (rims + 5.0 * (BASE + TOP)),
    ]
}

/// Spheres, a ball cut by a plane, a torus and a cone's ruled wall, each over many knots: every
/// one holds its closed form within its stated error.
#[test]
fn bodies_of_many_bands_hold_their_closed_forms() {
    let doc = Document::default();
    let w = Frame::WORLD;
    for spans in [(5, 40), (30, 30), (1, 150)] {
        let what = |s: &str| format!("{s}, {spans:?} spans");
        let (r, h) = (3.0, 1.25);
        let m = sphere(&w, mm(r), &doc).unwrap();
        let b = knotted(m.body, m.faces.face, spans);
        let ball = [4.0 / 3.0 * PI * r * r * r, 4.0 * PI * r * r];
        holds(&b, ball, &what("sphere"));

        // The cap beyond the plane has height `r - h`.
        let m = cut_sphere(&w, mm(r), mm(h), &doc).unwrap();
        let b = knotted(m.body, m.faces.sphere, spans);
        let cap = r - h;
        let cut = [
            ball[0] - PI * cap * cap * (3.0 * r - cap) / 3.0,
            ball[1] - 2.0 * PI * r * cap + PI * (r * r - h * h),
        ];
        holds(&b, cut, &what("cut sphere"));

        let (big, small) = (5.0, 1.5);
        let m = torus(&w, mm(big), mm(small), &doc).unwrap();
        let b = knotted(m.body, m.faces.face, spans);
        let ring = [
            2.0 * PI * PI * big * small * small,
            4.0 * PI * PI * big * small,
        ];
        holds(&b, ring, &what("torus"));

        let m = cone(&w, [mm(BASE), mm(TOP)], mm(HIGH), &doc).unwrap();
        let b = knotted(m.body, m.faces.wall, spans);
        holds(&b, frustum(), &what("cone"));
    }
}

/// Eleven `v` lines keep one base, twelve and more make bands: the frustum's volume, area and
/// moments are the same to either side within what each states, and each holds its closed form.
#[test]
fn the_first_banded_face_measures_as_the_last_unbanded() {
    let doc = Document::default();
    let made = || cone(&Frame::WORLD, [mm(BASE), mm(TOP)], mm(HIGH), &doc).unwrap();
    // `∫ r^2`, `∫ r^2 z`, `∫ r^2 z^2` and `∫ r^4` along the axis, `r = a - c z`.
    let (a, c, h) = (BASE, (BASE - TOP) / HIGH, HIGH);
    let first = a * a * h * h / 2.0 - 2.0 * a * c * h * h * h / 3.0 + c * c * h * h * h * h / 4.0;
    let second =
        a * a * h * h * h / 3.0 - a * c * h * h * h * h / 2.0 + c * c * h * h * h * h * h / 5.0;
    let fourth = (a * a * a * a * a - TOP * TOP * TOP * TOP * TOP) / (5.0 * c);
    let want = [
        frustum()[0],
        PI * first,
        PI * second,
        PI / 4.0 * fourth,
        frustum()[1],
    ];
    let mut before: Option<[(f64, f64); 5]> = None;
    // `n` steps of a ruled wall have `n - 1` lines between them.
    for n in [11, 12, 13, 14] {
        let m = made();
        let b = knotted(m.body, m.faces.wall, (6, n));
        let spec =
            MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::new(0.0, 0.0, 0.0));
        let budget = &mut Budget::unlimited();
        let m = mass(&b, &spec, &mut Scratch::new(), budget, &Stop::new()).unwrap();
        let got = [
            (m.volume, m.error.volume),
            (m.first.z, m.error.first.z),
            (m.second.zz, m.error.second.zz),
            (m.second.xx, m.error.second.xx),
            (m.area, m.error.area),
        ];
        for (i, ((g, e), w)) in got.iter().zip(want).enumerate() {
            assert!(
                (g - w).abs() <= *e && *e <= 1e-9 * w,
                "{n} steps, {i}: {g} against {w}, stated {e:e}"
            );
        }
        for ((g, e), (g0, e0)) in got.iter().zip(before.iter().flatten()) {
            assert!((g - g0).abs() <= e + e0, "{n} steps: {g} after {g0}");
        }
        before = Some(got);
    }
}

/// The work of a face long in `v` grows with its spans, not with their square (the pin's
/// `a_long_face_costs_linearly_in_its_knot_spans`): the cut ball's inner trim has samples in
/// half the spans it is cut into.
#[test]
fn a_long_faces_work_grows_with_its_spans() {
    let doc = Document::default();
    let work = [16, 64, 256].map(|n| {
        let m = cut_sphere(&Frame::WORLD, mm(3.0), mm(1.25), &doc).unwrap();
        let b = knotted(m.body, m.faces.sphere, (4, n));
        measured(&b, 1e-9).map(|(_, used)| used as f64 / n as f64)
    });
    for w in work.windows(2) {
        for (few, many) in w[0].iter().zip(w[1]) {
            assert!(many <= 1.3 * few, "evaluations a span grow: {work:?}");
        }
    }
}

/// A net dense both ways holds the pin's bound of evaluations a cell
/// (`a_dense_grid_face_costs_few_evaluations_per_cell`).
#[test]
fn a_dense_nets_work_is_its_cells() {
    let doc = Document::default();
    let m = torus(&Frame::WORLD, mm(5.0), mm(1.5), &doc).unwrap();
    let n = 24;
    let b = knotted(m.body, m.faces.face, (n, n));
    for (_, used) in measured(&b, 1e-8) {
        let cell = used / (n * n) as u64;
        assert!(cell <= 450, "{cell} evaluations a cell");
    }
}

/// `curve` over `[lo, hi]` as `n` cubic pieces through its points and tangents, each cut into
/// `cuts` equal spans: the same curve for every `cuts`.
fn pieces(curve: &Curve2, (lo, hi): (f64, f64), n: usize, cuts: usize) -> Curve2 {
    let at = |i: usize| lo + (hi - lo) * (i as f64 / n as f64);
    let mut points: Vec<[f64; 2]> = Vec::new();
    let mut knots = vec![lo];
    for i in 0..n {
        let (a, b) = (at(i), at(i + 1));
        let (from, to) = (
            curve.jet::<1>(a, Approach::Above),
            curve.jet::<1>(b, Approach::Below),
        );
        let third = (b - a) / 3.0;
        let bezier = [
            from.point,
            from.point + from.d[0] * third,
            to.point - to.d[0] * third,
            to.point,
        ];
        // The cubic's blossom at the thirds of each part: that part's own control points.
        let blossom = |t: [f64; 3]| {
            let mut p = bezier;
            for (k, t) in t.into_iter().enumerate() {
                for j in 0..3 - k {
                    p[j] = p[j] + (p[j + 1] - p[j]) * t;
                }
            }
            [p[0].x, p[0].y]
        };
        for c in 0..cuts {
            let (s, e) = (c as f64 / cuts as f64, (c + 1) as f64 / cuts as f64);
            if points.is_empty() {
                points.push(blossom([s, s, s]));
            }
            points.extend([blossom([s, s, e]), blossom([s, e, e]), blossom([e, e, e])]);
            let end = if c + 1 == cuts { b } else { a + (b - a) * e };
            knots.extend([end; 3]);
        }
    }
    knots.splice(0..1, [lo; 4]);
    knots.push(hi);
    let knots = KnotVector::new(3, knots).unwrap();
    Curve2::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
}

/// The cut ball with the cut's pcurve on both its faces drawn by [`pieces`].
fn drawn(n: usize, cuts: usize) -> Brep {
    let doc = Document::default();
    let m = cut_sphere(&Frame::WORLD, mm(3.0), mm(1.25), &doc).unwrap();
    let mut d = m.body.into_draft();
    let mut drawn = 0;
    for (id, ring) in [(m.faces.sphere, 1), (m.faces.disc, 0)] {
        for u in &mut d.face_mut(id).unwrap().loops[ring].uses {
            let UseGeom::Pcurve { curve, interval } = &mut u.geom else {
                panic!("the cut is a curve");
            };
            *curve = pieces(curve, (interval.min(), interval.max()), n, cuts);
            drawn += 1;
        }
    }
    assert_eq!(drawn, 2);
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// A trim drawn with thousands of tiny spans (a section as the operations write it, the
/// blades' of `crashes/2992`) measures as the same trim drawn with few, within what each
/// states, and as the closed form; and each of its spans is a piece of few evaluations.
#[test]
fn a_trim_of_tiny_spans_measures_as_one_of_few() {
    let (r, h) = (3.0_f64, 1.25_f64);
    let cap = r - h;
    let want = [
        4.0 / 3.0 * PI * r * r * r - PI * cap * cap * (3.0 * r - cap) / 3.0,
        4.0 * PI * r * r - 2.0 * PI * r * cap + PI * (r * r - h * h),
    ];
    let (few, many) = (drawn(512, 1), drawn(512, 16));
    let finer = drawn(8192, 1);
    for acc in [1e-8, 1e-10] {
        let (f, m, x) = (
            measured(&few, acc),
            measured(&many, acc),
            measured(&finer, acc),
        );
        for (i, want) in want.into_iter().enumerate() {
            let ((f, _), (m, _), (x, used)) = (f[i], m[i], x[i]);
            assert!(
                (f.value - m.value).abs() <= f.error + m.error,
                "{acc:e}, {i}: {f:?} {m:?}"
            );
            assert!(
                (x.value - want).abs() <= x.error,
                "{acc:e}, {i}: {x:?} {want}"
            );
            for e in [f, m, x] {
                assert!(e.error <= 10.0 * acc * want, "{acc:e}, {i}: {e:?}");
            }
            // Five samples of a span on the sphere, each through few inner pieces, and five of
            // one on the disc (346 a span with seven).
            let span = used / 8192;
            assert!(acc < 1e-8 || span <= 300, "{i}: {span} evaluations a span");
        }
    }
}
