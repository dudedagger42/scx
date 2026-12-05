// Written for solidcorex. Apache-2.0.
//! Shape tests of a space curve (the pin's `crv_basic` predicates, `crv_nurb` type
//! recognition and linear segments) and the pin's `nlib.crv_nurb` goldens for `get_type`,
//! `linear_segs` and `degen_segs` whose curves are given inline.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp
)]

use scx_num::cert::Owed;
use scx_nurbs::{CurveShape, KnotVector, LinearRun, NurbsCurve, Planarity};

/// A curve from homogeneous points `(x w, y w, z w, w)`, or `(x, y, z, NOW)`.
fn homogeneous(p: usize, knots: &[f64], pts: &[[f64; 4]]) -> NurbsCurve<3> {
    built(p, knots, pts).unwrap()
}

/// [`homogeneous`], `None` where scx refuses the curve (a weight that is not positive).
fn built(p: usize, knots: &[f64], pts: &[[f64; 4]]) -> Option<NurbsCurve<3>> {
    // The pin's `NOZ` z, `f64::MAX`, marks a plane curve: z = 0.
    let pts: Vec<[f64; 4]> = pts
        .iter()
        .map(|&[x, y, z, w]| [x, y, if z == f64::MAX { 0.0 } else { z }, w])
        .collect();
    let kv = KnotVector::new(p, knots.to_vec()).ok()?;
    // The pin's `NOW` weight, `-f64::MAX`, marks a polynomial curve.
    if pts.iter().all(|q| q[3] == 1.0 || q[3] == -f64::MAX) {
        NurbsCurve::new(kv, pts.iter().map(|q| [q[0], q[1], q[2]]).collect(), None).ok()
    } else {
        NurbsCurve::from_homogeneous(
            kv,
            pts.iter().map(|q| [q[0], q[1], q[2]]).collect(),
            pts.iter().map(|q| q[3]).collect(),
        )
        .ok()
    }
}

fn line2() -> NurbsCurve<3> {
    homogeneous(
        2,
        &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        &[
            [0.0, 0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0, 1.0],
            [2.0, 0.0, 0.0, 1.0],
        ],
    )
}

/// The quarter of the unit circle in the xy plane.
fn quarter() -> NurbsCurve<3> {
    let w = std::f64::consts::FRAC_1_SQRT_2;
    homogeneous(
        2,
        &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        &[[1.0, 0.0, 0.0, 1.0], [w, w, 0.0, w], [0.0, 1.0, 0.0, 1.0]],
    )
}

/// The unit circle from four quarters.
fn full_circle() -> NurbsCurve<3> {
    let w = 0.5_f64.sqrt();
    let pts = [
        (1.0, 0.0, 1.0),
        (w, w, w),
        (0.0, 1.0, 1.0),
        (-w, w, w),
        (-1.0, 0.0, 1.0),
        (-w, -w, w),
        (0.0, -1.0, 1.0),
        (w, -w, w),
        (1.0, 0.0, 1.0),
    ];
    homogeneous(
        2,
        &[
            0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
        ],
        &pts.map(|(x, y, w)| [x, y, 0.0, w]),
    )
}

/// A cubic with collinear control points.
fn line3() -> NurbsCurve<3> {
    let pts: Vec<[f64; 4]> = (0..4)
        .map(|i| [f64::from(i), 2.0 * f64::from(i), 0.0, 1.0])
        .collect();
    homogeneous(3, &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0], &pts)
}

/// The pin's `crv_basic` `predicates`, the shape tests among them.
#[test]
fn predicates() {
    let c = line2();
    assert!(c.is_line(1e-6));
    assert!(!c.is_degenerate(1e-6));
    let a = quarter();
    assert!(!a.is_line(1e-6));
    match a.planarity(1e-6) {
        Planarity::Flat { point, normal } => {
            assert!(point[2].abs() < 1e-12);
            assert!((normal[2].abs() - 1.0).abs() < 1e-12);
        }
        other => panic!("{other:?}"),
    }
    // A line has no plane (the pin: not flat).
    assert_eq!(line2().planarity(1e-6), Planarity::NoPlane);
}

/// The pin's `type_recognition`.
#[test]
fn type_recognition() {
    assert!(matches!(
        full_circle().shape(1e-6),
        CurveShape::Circle { angle, .. } if angle == 360.0
    ));
    match quarter().shape(1e-6) {
        CurveShape::Circle { radius, angle, .. } => {
            assert!((radius - 1.0).abs() < 1e-9);
            assert!((angle - 90.0).abs() < 1e-9);
        }
        t => panic!("not a circle: {t:?}"),
    }
    assert!(matches!(
        line3().shape(1e-6),
        CurveShape::Line {
            owed: Some(Owed::ShapeSamples),
            ..
        }
    ));
    // Two control points are a segment, not sampled.
    let seg = homogeneous(
        1,
        &[0.0, 0.0, 1.0, 1.0],
        &[[0.0, 0.0, 0.0, 1.0], [1.0, 2.0, 3.0, 1.0]],
    );
    assert!(matches!(
        seg.shape(1e-6),
        CurveShape::Line { owed: None, .. }
    ));
}

/// The pin's `linear_segments`; a degree 1 curve, which the pin refuses, is answered.
#[test]
fn linear_segments() {
    assert_eq!(
        line3().linear_runs(1e-6).unwrap(),
        vec![LinearRun {
            range: [0.0, 1.0],
            linear: true
        }]
    );
    assert!(!quarter().linear_runs(1e-6).unwrap()[0].linear);
    let poly = homogeneous(
        1,
        &[0.0, 0.0, 1.0, 2.0, 3.0, 3.0],
        &[
            [0.0, 0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0, 1.0],
            [2.0, 0.0, 0.0, 1.0],
            [2.0, 1.0, 0.0, 1.0],
        ],
    );
    assert_eq!(
        poly.linear_runs(1e-6).unwrap(),
        vec![
            LinearRun {
                range: [0.0, 2.0],
                linear: true
            },
            LinearRun {
                range: [2.0, 3.0],
                linear: true
            }
        ]
    );
}

/// The pin's `degen_segments_need_arc_length`.
#[test]
fn degenerate_runs_need_the_length() {
    assert!(quarter().degenerate_runs(1e-6).unwrap().is_empty());
    let pt = homogeneous(
        3,
        &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        &[[1.0, 1.0, 1.0, 1.0]; 4],
    );
    assert_eq!(pt.degenerate_runs(1e-6).unwrap(), vec![[0.0, 1.0]]);
}

struct Golden {
    name: String,
    op: String,
    tol: f64,
    curve: NurbsCurve<3>,
    status: f64,
    answer: Vec<f64>,
}

fn goldens() -> Vec<Golden> {
    let text = include_str!("data/crv_nurb_shapes.txt");
    let nums = |s: &str| -> Vec<f64> { s.split_whitespace().map(|x| x.parse().unwrap()).collect() };
    text.lines()
        .filter(|l| !l.starts_with('#'))
        .filter_map(|l| {
            let f: Vec<&str> = l.split(" | ").collect();
            let pts: Vec<[f64; 4]> = nums(f[5])
                .chunks(4)
                .map(|c| [c[0], c[1], c[2], c[3]])
                .collect();
            Some(Golden {
                name: f[0].to_string(),
                op: f[1].to_string(),
                tol: f[2].parse().unwrap(),
                // The pin's fuzz curves with weights that are not positive are not curves here.
                curve: built(f[3].parse().unwrap(), &nums(f[4]), &pts)?,
                status: f[6].parse().unwrap(),
                answer: f.get(7).map(|s| nums(s)).unwrap_or_default(),
            })
        })
        .collect()
}

fn near(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-9 * a.abs().max(b.abs()).max(1.0)
}

/// Runs that touch merged into one.
fn merged(runs: &[[f64; 2]]) -> Vec<[f64; 2]> {
    let mut out: Vec<[f64; 2]> = Vec::new();
    for &r in runs {
        match out.last_mut() {
            Some(last) if last[1] == r[0] => last[1] = r[1],
            _ => out.push(r),
        }
    }
    out
}

/// Every inline golden: the same shape and geometry, the same straight runs, and the same
/// degenerate runs once runs that touch are merged (the pin may report a run in two touching
/// entries); a degree 1 curve the pin refuses is answered with runs over the domain.
#[test]
fn the_pins_goldens() {
    let goldens = goldens();
    assert!(goldens.len() >= 80, "{}", goldens.len());
    for g in &goldens {
        match g.op.as_str() {
            "get_type" => {
                let kind = g.answer[0];
                let geom = &g.answer[1..];
                match g.curve.shape(g.tol) {
                    CurveShape::Line {
                        start, direction, ..
                    } => {
                        assert_eq!(kind, 1.0, "{}", g.name);
                        let got: Vec<f64> = start.iter().chain(&direction).copied().collect();
                        assert!(
                            got.iter().zip(geom).all(|(a, b)| near(*a, *b)),
                            "{}: {got:?} {geom:?}",
                            g.name
                        );
                    }
                    CurveShape::Circle {
                        center,
                        normal,
                        x_axis,
                        y_axis,
                        radius,
                        angle,
                        owed,
                    } => {
                        assert_eq!(owed, Owed::ShapeSamples);
                        assert_eq!(kind, 2.0, "{}", g.name);
                        let mut got: Vec<f64> = [center, normal, x_axis, y_axis].concat();
                        got.extend([radius, angle]);
                        assert!(
                            got.iter()
                                .zip(geom)
                                .all(|(a, b)| (a - b).abs() <= 1e-7 * b.abs().max(1.0)),
                            "{}: {got:?} {geom:?}",
                            g.name
                        );
                    }
                    CurveShape::FreeForm => assert_eq!(kind, 11.0, "{}", g.name),
                }
            }
            "linear_segs" => {
                let runs = g.curve.linear_runs(g.tol).unwrap();
                if g.status != 0.0 {
                    assert_eq!(g.curve.degree(), 1, "{}", g.name);
                    let d = g.curve.domain();
                    assert_eq!(runs.first().unwrap().range[0], d.min(), "{}", g.name);
                    assert_eq!(runs.last().unwrap().range[1], d.max(), "{}", g.name);
                    continue;
                }
                let want: Vec<LinearRun> = g
                    .answer
                    .chunks(3)
                    .map(|c| LinearRun {
                        range: [c[0], c[1]],
                        linear: c[2] != 0.0,
                    })
                    .collect();
                assert_eq!(runs, want, "{}", g.name);
            }
            "degen_segs" => {
                let runs = g.curve.degenerate_runs(g.tol).unwrap();
                let want: Vec<[f64; 2]> = g.answer.chunks(2).map(|c| [c[0], c[1]]).collect();
                assert_eq!(merged(&runs), merged(&want), "{}", g.name);
            }
            op => panic!("{op}"),
        }
    }
}
