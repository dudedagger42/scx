// Written for solidcorex. Apache-2.0.
//! Interpolation on knots near a given knot vector, closed data with matching end derivatives,
//! and tangents scaled by the data polygon: the pin's `crv_fit::p3` tests and its
//! `nlib.crv_fit_p3` goldens for `knots_and_tangents`, `closed_conditions` and `first_derivs`.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic
)]

use std::collections::HashMap;

use scx_nurbs::fit::{
    End, FitError, Param, Spline, interpolate, interpolate_closed, interpolate_near_knots,
    interpolate_tangents, parameters, parameters_on, polygon_length, scaled_tangent,
};
use scx_nurbs::{Approach, NurbsCurve};

fn data() -> Vec<[f64; 3]> {
    [
        [-11.0, 2.0],
        [-11.0, 5.0],
        [-10.0, 7.0],
        [-6.0, 4.0],
        [-2.0, 7.0],
        [2.0, 6.0],
        [4.0, 6.0],
        [6.0, 7.0],
        [9.0, 8.0],
        [12.0, 6.0],
        [13.0, 4.0],
        [13.0, 2.0],
    ]
    .iter()
    .map(|&[x, y]| [x, y, 0.0])
    .collect()
}

fn dist(a: [f64; 3], b: [f64; 3]) -> f64 {
    (0..3)
        .map(|i| (a[i] - b[i]) * (a[i] - b[i]))
        .sum::<f64>()
        .sqrt()
}

/// The curve meets every point at its parameter.
fn through(c: &NurbsCurve<3>, data: &[[f64; 3]], t: &[f64]) {
    for (q, &u) in data.iter().zip(t) {
        let p = c.point(u, Approach::Above).unwrap();
        assert!(dist(p, *q) < 1e-9, "{u}: {p:?} {q:?}");
    }
}

fn first_derivative(c: &NurbsCurve<3>, u: f64) -> [f64; 3] {
    c.derivs::<2>(u, Approach::Above).unwrap()[1]
}

/// Knots taken from the given vector where they fall in the window, the rest ideal and merged
/// in.
#[test]
fn knots_are_taken_near_the_ideal_ones() {
    let a = data();
    let t = parameters(&a, Param::ChordLength).unwrap();
    let given = [0.0, 0.0, 0.0, 0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.0, 1.0, 1.0];
    // Window 0 takes no given knot: the ideal knots, all merged in.
    let none = interpolate_near_knots(&a, &t, 3, &End::Point, &End::Point, &given, 0.0).unwrap();
    let ideal = interpolate(&a, &t, 3, &End::Point, &End::Point).unwrap();
    assert_eq!(none.spline.knot_vector(), ideal.knot_vector());
    assert_eq!(
        none.knots.len(),
        given.len() + ideal.knot_vector().knots().len() - 8
    );
    through(&none.spline.clone().into_curve().unwrap(), &a, &t);
    // Window 1: some given knots are taken, and the fit still meets every point.
    let most = interpolate_near_knots(&a, &t, 3, &End::Point, &End::Point, &given, 1.0).unwrap();
    let taken = most
        .spline
        .knot_vector()
        .knots()
        .iter()
        .filter(|k| [0.2, 0.4, 0.6, 0.8].contains(k))
        .count();
    assert!(taken > 0);
    assert!(most.knots.len() < none.knots.len());
    through(&most.spline.into_curve().unwrap(), &a, &t);
}

#[test]
fn bad_requests_are_refused() {
    let a = data();
    let t = parameters(&a, Param::ChordLength).unwrap();
    let given = [0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0];
    let near = |p: usize, given: &[f64], w: f64| {
        interpolate_near_knots(&a, &t, p, &End::Point, &End::Point, given, w).unwrap_err()
    };
    assert_eq!(near(1, &given, 1.0), FitError::NearDegree { degree: 1 });
    assert_eq!(near(3, &given, 1.5), FitError::Window { window: 1.5 });
    assert!(matches!(near(3, &[0.5; 6], 1.0), FitError::Domain { .. }));
    assert_eq!(
        near(3, &[0.0, 0.0, 0.0, 0.0, 0.5, 2.0, 2.0, 2.0, 2.0], 1.0),
        FitError::EndsNotOnDomain
    );
    assert_eq!(scaled_tangent([0.0; 3], 2.0), Err(FitError::Direction));
    assert!(matches!(
        interpolate_closed(&a, &t, 2, None, 2),
        Err(FitError::DegreeTooLow { .. })
    ));
}

/// Parameters mapped onto a domain end exactly on it.
#[test]
fn parameters_map_onto_the_domain() {
    let a = data();
    let t = parameters_on(&a, Param::ChordLength, 2.0, 5.0).unwrap();
    assert_eq!((t[0], t[t.len() - 1]), (2.0, 5.0));
    let unit = parameters(&a, Param::ChordLength).unwrap();
    for (u, v) in t.iter().zip(&unit) {
        assert!((u - (2.0 + 3.0 * v)).abs() < 1e-12);
    }
    assert_eq!(
        parameters_on(&a, Param::ChordLength, 0.0, 1.0).unwrap(),
        unit
    );
}

/// A closed fit with its derivatives from the local interpolant matches them at both ends.
#[test]
fn closed_data_close_with_matching_derivatives() {
    let mut a = data();
    a.push(a[0]);
    let t = parameters(&a, Param::ChordLength).unwrap();
    for p in 2..=4 {
        for k in 0..p.min(4) {
            let s = interpolate_closed(&a, &t, p, None, k).unwrap();
            let c = s.into_curve().unwrap();
            through(&c, &a, &t);
            let d0 = c.derivs::<4>(0.0, Approach::Above).unwrap();
            let d1 = c.derivs::<4>(1.0, Approach::Below).unwrap();
            for j in 1..=k {
                assert!(
                    dist(d0[j], d1[j]) < 1e-7 * (1.0 + dist(d0[j], [0.0; 3])),
                    "{p} {k} {j}"
                );
            }
        }
    }
}

struct Case {
    name: String,
    op: String,
    input: HashMap<String, Vec<f64>>,
    output: HashMap<String, String>,
}

fn nums(s: &str) -> Vec<f64> {
    s.split_whitespace().map(|x| x.parse().unwrap()).collect()
}

fn cases() -> Vec<Case> {
    let text = include_str!("data/crv_fit_p3_conditions.txt");
    let groups = |s: &str| -> Vec<(String, String)> {
        s.split("; ")
            .map(|g| {
                let (k, v) = g.split_once(' ').unwrap_or((g, ""));
                (k.to_string(), v.to_string())
            })
            .collect()
    };
    text.lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| {
            let f: Vec<&str> = l.split(" | ").collect();
            Case {
                name: f[0].to_string(),
                op: f[1].to_string(),
                input: groups(f[2])
                    .into_iter()
                    .filter(|(_, v)| v != "none")
                    .map(|(k, v)| (k, if v == "empty" { vec![] } else { nums(&v) }))
                    .collect(),
                output: groups(f[3]).into_iter().collect(),
            }
        })
        .collect()
}

fn points(v: &[f64]) -> Vec<[f64; 3]> {
    v.chunks(3).map(|c| [c[0], c[1], c[2]]).collect()
}

fn near(a: f64, b: f64, scale: f64) -> bool {
    (a - b).abs() <= 1e-9 * scale.max(a.abs()).max(b.abs()).max(1.0)
}

/// `F` values in full, or `B count` then `sum, |sum|, sum (j + 1) x_j` per 256 entries.
fn same(name: &str, key: &str, field: &str, got: &[f64]) {
    let field = field.trim();
    let (tag, rest) = field.split_at(1.min(field.len()));
    let want = nums(rest);
    match tag {
        "F" => {
            assert_eq!(got.len(), want.len(), "{name} {key}: {got:?} {want:?}");
            for (a, b) in got.iter().zip(&want) {
                assert!(near(*a, *b, 0.0), "{name} {key}: {got:?} {want:?}");
            }
        }
        "B" => {
            assert_eq!(got.len(), want[0] as usize, "{name} {key}");
            for (block, sums) in got.chunks(256).zip(want[1..].chunks(3)) {
                let abs: f64 = block.iter().map(|x| x.abs()).sum();
                let sum: f64 = block.iter().sum();
                let weighted: f64 = block
                    .iter()
                    .enumerate()
                    .map(|(j, x)| (j + 1) as f64 * x)
                    .sum();
                assert!(
                    near(sum, sums[0], abs),
                    "{name} {key}: sum {sum} {}",
                    sums[0]
                );
                assert!(
                    near(abs, sums[1], abs),
                    "{name} {key}: abs {abs} {}",
                    sums[1]
                );
                assert!(
                    near(weighted, sums[2], abs * block.len() as f64),
                    "{name} {key}: weighted {weighted} {}",
                    sums[2]
                );
            }
        }
        _ => panic!("{name} {key}: {field}"),
    }
}

/// The pin's `NL_*_ERR` number for a refusal: a zero tangent is `NL_GEO_ERR` (17), a knot
/// vector that is not one or not clamped `NL_KNT_ERR` (4), a degree the first-derivative fit cannot take
/// `NL_DEG_ERR` (3), the rest `NL_INP_ERR` (14).
fn status(e: &FitError) -> f64 {
    match e {
        FitError::Direction => 17.0,
        FitError::Nurbs(_) | FitError::Unclamped => 4.0,
        FitError::HermiteDegree { .. } => 3.0,
        _ => 14.0,
    }
}

fn param(v: f64) -> Param {
    match v as i32 {
        1 => Param::Uniform,
        2 => Param::ChordLength,
        3 => Param::Centripetal,
        p => panic!("par {p}"),
    }
}

/// The curve's dims `[n, p, m]` and (where `knots`) knots against the golden, and the fit's
/// own truth: it meets every point at its parameter.
fn same_curve(c: &Case, s: &Spline<3>, a: &[[f64; 3]], t: &[f64]) -> NurbsCurve<3> {
    let kv = s.knot_vector();
    let dims = nums(&c.output["dims"]);
    assert_eq!(
        [s.points().len() - 1, kv.degree(), kv.knots().len() - 1],
        [dims[0] as usize, dims[1] as usize, dims[2] as usize],
        "{}",
        c.name
    );
    same(&c.name, "knots", &c.output["knots"], kv.knots());
    let curve = s.clone().into_curve().unwrap();
    through(&curve, a, t);
    curve
}

fn first_derivs(c: &Case) {
    let a = points(&c.input["pts"]);
    let mut d = points(&c.input["d"]);
    let p = c.input["p"][0] as usize;
    let want = nums(&c.output["status"])[0];
    let t = parameters(&a, param(c.input["par"][0])).unwrap();
    // The pin checks the degree before it scales the tangents, in place, stopping at the
    // first it cannot.
    let r = if !(2..=3).contains(&p) {
        Err(FitError::HermiteDegree { degree: p })
    } else if c.input["vec"][0] == 1.0 {
        let len = polygon_length(&a);
        d.iter_mut()
            .try_for_each(|di| scaled_tangent(*di, len).map(|s| *di = s))
            .and_then(|()| interpolate_tangents(&a, &d, &t, p))
    } else {
        interpolate_tangents(&a, &d, &t, p)
    };
    same(&c.name, "d", &c.output["d"], &d.concat());
    match r {
        Err(e) => assert_eq!(status(&e), want, "{}: {e}", c.name),
        Ok(s) => {
            assert_eq!(want, 0.0, "{}", c.name);
            let curve = same_curve(c, &s, &a, &t);
            for (di, &u) in d.iter().zip(&t) {
                let got = first_derivative(&curve, u);
                assert!(
                    dist(got, *di) < 1e-8 * (1.0 + dist(*di, [0.0; 3])),
                    "{}",
                    c.name
                );
            }
        }
    }
}

fn knots_and_tangents(c: &Case) {
    let a = points(&c.input["pts"]);
    let p = c.input["p"][0] as usize;
    let per = c.input["per"][0];
    let tan = c.input["tan"][0] as i32;
    let mut ts: [f64; 3] = points(&c.input["ts"])[0];
    let mut te: [f64; 3] = points(&c.input["te"])[0];
    let given = c.input.get("knots").cloned();
    let want = nums(&c.output["status"])[0];
    let k = a.len() - 1;
    // The pin's checks before it scales the tangents: the given knots, the degree, the window
    // and the parameters' ends. Each refusal here is one `interpolate_near_knots` makes too.
    let pre = || -> Result<Vec<f64>, FitError> {
        if let Some(g) = &given {
            if g.iter().all(|x| *x == g[0]) {
                return Err(FitError::Domain { lo: g[0], hi: g[0] });
            }
            let run = g.windows(2).position(|w| w[0] != w[1]).unwrap();
            if !scx_nurbs::KnotVector::new(run, g.clone())?.is_clamped() {
                return Err(FitError::Unclamped);
            }
        }
        if p < 2 {
            return Err(FitError::NearDegree { degree: p });
        }
        if !(0.0..=1.0).contains(&per) {
            return Err(FitError::Window { window: per });
        }
        Ok(match (c.input.get("u"), &given) {
            (Some(u), Some(g)) => {
                if u[0] != g[0] || u[k] != g[g.len() - 1] {
                    return Err(FitError::EndsNotOnDomain);
                }
                u.clone()
            }
            (Some(u), None) => u.clone(),
            (None, Some(g)) => parameters_on(&a, Param::ChordLength, g[0], g[g.len() - 1])?,
            (None, None) => parameters(&a, Param::ChordLength)?,
        })
    };
    let r = pre().and_then(|t| {
        if tan != 0 && c.input["der"][0] == 1.0 {
            let len = polygon_length(&a) * (t[k] - t[0]);
            match tan {
                1 => ts = scaled_tangent(ts, len)?,
                2 => te = scaled_tangent(te, len)?,
                _ => {
                    ts = scaled_tangent(ts, len)?;
                    if tan == 3 {
                        te = scaled_tangent(te, len)?;
                    }
                }
            }
        }
        let (start, end) = match tan {
            0 => (End::Point, End::Point),
            1 => (End::Tangent { d1: ts }, End::Point),
            2 => (End::Point, End::Tangent { d1: te }),
            3 => (End::Tangent { d1: ts }, End::Tangent { d1: te }),
            _ => (End::Tangent { d1: ts }, End::Tangent { d1: ts }),
        };
        let (s, knt) = match &given {
            Some(g) => {
                let near = interpolate_near_knots(&a, &t, p, &start, &end, g, per)?;
                (near.spline, near.knots)
            }
            None => {
                let s = interpolate(&a, &t, p, &start, &end)?;
                let knt = s.knot_vector().knots().to_vec();
                (s, knt)
            }
        };
        Ok((s, knt, t, start, end))
    });
    same(&c.name, "ts", &c.output["ts"], &ts);
    same(&c.name, "te", &c.output["te"], &te);
    match r {
        Err(e) => {
            assert_eq!(status(&e), want, "{}: {e}", c.name);
            let knt = given.unwrap_or_default();
            assert_eq!(
                nums(&c.output["knt_count"])[0] as usize,
                knt.len(),
                "{}",
                c.name
            );
        }
        Ok((s, knt, t, start, end)) => {
            assert_eq!(want, 0.0, "{}", c.name);
            assert_eq!(
                nums(&c.output["knt_count"])[0] as usize,
                knt.len(),
                "{}",
                c.name
            );
            same(&c.name, "knt", &c.output["knt"], &knt);
            let curve = same_curve(c, &s, &a, &t);
            for (cond, u) in [(start, t[0]), (end, t[k])] {
                if let End::Tangent { d1 } = cond {
                    let got = first_derivative(&curve, u);
                    assert!(
                        dist(got, d1) < 1e-8 * (1.0 + dist(d1, [0.0; 3])),
                        "{}",
                        c.name
                    );
                }
            }
        }
    }
}

fn closed_conditions(c: &Case) {
    let a = points(&c.input["pts"]);
    let p = c.input["p"][0] as usize;
    let k = c.input["k"][0] as usize;
    let d = c.input.get("d").map(|d| points(d));
    let want = nums(&c.output["status"])[0];
    let t = parameters(&a, param(c.input["par"][0])).unwrap();
    match interpolate_closed(&a, &t, p, d.as_deref(), k) {
        Err(e) => assert_eq!(status(&e), want, "{}: {e}", c.name),
        Ok(s) => {
            assert_eq!(want, 0.0, "{}", c.name);
            // The knots are the pin's for every order (`averaging` clips the end windows as
            // its `knots_high_end_derivs` does), and the conditions are met (below).
            let curve = same_curve(c, &s, &a, &t);
            let d0 = curve.derivs::<4>(t[0], Approach::Above).unwrap();
            let d1 = curve.derivs::<4>(t[t.len() - 1], Approach::Below).unwrap();
            for j in 1..=k {
                let scale = 1.0 + dist(d0[j], [0.0; 3]);
                assert!(dist(d0[j], d1[j]) < 1e-7 * scale, "{} {j}", c.name);
                if let Some(d) = &d {
                    assert!(dist(d0[j], d[j - 1]) < 1e-7 * scale, "{} {j}", c.name);
                }
            }
        }
    }
}

/// Every golden: status, the tangents and knot vector after the call, the curve's counts and
/// knots (to 1e-9 relative), and the fit's own conditions met. (The control points are
/// recorded only as block sums that the pin's polynomial weight marker overflows, so they are
/// checked by the conditions instead.)
#[test]
fn the_pins_goldens() {
    let cases = cases();
    assert_eq!(cases.len(), 138);
    for c in &cases {
        match c.op.as_str() {
            "first_derivs" => first_derivs(c),
            "knots_and_tangents" => knots_and_tangents(c),
            "closed_conditions" => closed_conditions(c),
            op => panic!("{}: {op}", c.name),
        }
    }
}
