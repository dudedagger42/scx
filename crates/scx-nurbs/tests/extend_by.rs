// Written for solidcorex. Apache-2.0.
//! Extending a curve past an end to a parameter or by an arc length, tangent, mirrored or
//! as the polynomial ([`NurbsCurve::extended_to_parameter`],
//! [`NurbsCurve::extended_by_length`]; the pin's `crv_adv::p1::Curve::extend_by_param_dist_at_depth`
//! and `extend_by_dist_at_depth`). The pin's `nlib.crv_adv_p2` extend goldens are compared on
//! knots (`the_pins_goldens`): exactly for a parameter; for a length within 2e-3 of the domain,
//! since scx measures arc length from a certified bracket where the pin estimates it (13 of
//! the 45 length cases differ, by at most 1e-3 of the domain, on rational and multi-span
//! curves), and the added length is checked against the reach. The rest check the old curve is kept, the new end is
//! reached and the continuity asked for holds at the joint.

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

use scx_num::extent1d::Extent1d;
use scx_nurbs::extend_by::{Continuation, ExtendError, Reach};
use scx_nurbs::proportion::CurveEnd;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};

struct Case {
    name: String,
    degree: usize,
    knots: Vec<f64>,
    points: Vec<Vec<f64>>,
    reach: String,
    end: CurveEnd,
    how: Continuation,
    expected: Vec<f64>,
}

fn nums(s: &str, sep: char) -> Vec<f64> {
    s.split(sep)
        .filter(|x| !x.trim().is_empty())
        .map(|x| x.trim().parse().unwrap())
        .collect()
}

fn cases() -> Vec<Case> {
    include_str!("data/crv_extend.txt")
        .lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
        .map(|l| {
            let f: Vec<&str> = l.split('|').collect();
            assert_eq!(f.len(), 9, "{l}");
            Case {
                name: f[0].to_string(),
                degree: f[2].parse().unwrap(),
                knots: nums(f[3], ' '),
                points: f[4].split(';').map(|p| nums(p, ',')).collect(),
                reach: f[5].to_string(),
                end: match f[6] {
                    "end" => CurveEnd::End,
                    "start" => CurveEnd::Start,
                    e => panic!("end {e}"),
                },
                how: match f[7] {
                    "g1" => Continuation::Tangent,
                    "g2" => Continuation::Mirrored,
                    "cmax" => Continuation::Polynomial,
                    c => panic!("continuity {c}"),
                },
                expected: nums(f[8], ' '),
            }
        })
        .collect()
}

fn curve(c: &Case) -> NurbsCurve<3> {
    let kv = KnotVector::new(c.degree, c.knots.clone()).unwrap();
    let xyz = |p: &Vec<f64>| [p[0], p[1], p[2]];
    if c.points.iter().any(|p| p.len() == 4) {
        let w: Vec<f64> = c.points.iter().map(|p| p[3]).collect();
        NurbsCurve::from_homogeneous(kv, c.points.iter().map(xyz).collect(), w).unwrap()
    } else {
        NurbsCurve::new(kv, c.points.iter().map(xyz).collect(), None).unwrap()
    }
}

fn run(c: &Case) -> Result<NurbsCurve<3>, ExtendError> {
    let src = curve(c);
    let (kind, value) = c.reach.split_once(' ').unwrap();
    let value: f64 = value.parse().unwrap();
    match kind {
        "par" => src.extended_to_parameter(value, c.end, c.how),
        "rel" => src.extended_by_length(Reach::Relative(value), c.end, c.how),
        k => panic!("reach {k}"),
    }
}

#[test]
fn the_pins_goldens() {
    let all = cases();
    assert_eq!(all.len(), 90);
    let mut bad = Vec::new();
    for c in &all {
        let got = match run(c) {
            Ok(g) => g,
            Err(e) => {
                bad.push(format!("{}: {e}", c.name));
                continue;
            }
        };
        if c.reach.starts_with("rel") {
            // Truth: about a fifth more length, within the pin's widest acceptance (5%).
            let whole = length(&curve(c));
            let added = length(&got) - whole;
            if (added - 0.2 * whole).abs() > 0.05 * 0.2 * whole {
                bad.push(format!("{}: added {added} of {whole}", c.name));
            }
        }
        let k = got.knots();
        let span = c.expected.last().unwrap() - c.expected.first().unwrap();
        let width = if c.reach.starts_with("par") {
            0.0
        } else {
            2e-3 * span.abs()
        };
        let same = k.len() == c.expected.len()
            && k.iter()
                .zip(&c.expected)
                .all(|(a, b)| (a - b).abs() <= width);
        if !same {
            bad.push(format!("{}: {k:?} vs {:?}", c.name, c.expected));
        }
    }
    assert!(
        bad.is_empty(),
        "{} of {}:\n{}",
        bad.len(),
        all.len(),
        bad.join("\n")
    );
}

fn dist(a: [f64; 3], b: [f64; 3]) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
}

fn length(c: &NurbsCurve<3>) -> f64 {
    let k = c.knots();
    let range = Extent1d::new(k[0], *k.last().unwrap()).unwrap();
    let b = c.length_bracket(range, 1e-9).unwrap();
    0.5 * (b.lower + b.upper)
}

fn cubic() -> NurbsCurve<3> {
    NurbsCurve::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![
            [0.0, 0.0, 0.0],
            [1.0, 2.0, 0.0],
            [2.0, -1.0, 1.0],
            [3.0, 3.0, 0.5],
            [4.0, 0.0, 2.0],
        ],
        None,
    )
    .unwrap()
}

#[test]
fn the_old_curve_is_kept() {
    let c = cubic();
    for how in [
        Continuation::Tangent,
        Continuation::Mirrored,
        Continuation::Polynomial,
    ] {
        let e = c.extended_to_parameter(1.3, CurveEnd::End, how).unwrap();
        assert_eq!(*e.knots().last().unwrap(), 1.3);
        for i in 0..=20 {
            let u = f64::from(i) / 20.0;
            let d = dist(
                c.point(u, Approach::Below).unwrap(),
                e.point(u, Approach::Below).unwrap(),
            );
            assert!(d < 1e-9, "{how:?} at {u}: {d}");
        }
        let s = c.extended_to_parameter(-0.3, CurveEnd::Start, how).unwrap();
        assert_eq!(s.knots()[0], -0.3);
        for i in 0..=20 {
            let u = f64::from(i) / 20.0;
            let d = dist(
                c.point(u, Approach::Above).unwrap(),
                s.point(u, Approach::Above).unwrap(),
            );
            assert!(d < 1e-9, "{how:?} start at {u}: {d}");
        }
    }
}

#[test]
fn tangent_and_polynomial_continue_smoothly() {
    let c = cubic();
    let d1: [[f64; 3]; 3] = c.derivs(1.0, Approach::Below).unwrap();
    let e = c
        .extended_to_parameter(1.2, CurveEnd::End, Continuation::Polynomial)
        .unwrap();
    let d2: [[f64; 3]; 3] = e.derivs(1.0, Approach::Below).unwrap();
    for k in 0..3 {
        assert!(dist(d1[k], d2[k]) < 1e-6, "derivative {k}");
    }
    let t = c
        .extended_to_parameter(1.2, CurveEnd::End, Continuation::Tangent)
        .unwrap();
    let dt: [[f64; 3]; 2] = t.derivs(1.0, Approach::Above).unwrap();
    let cross = [
        d1[1][1] * dt[1][2] - d1[1][2] * dt[1][1],
        d1[1][2] * dt[1][0] - d1[1][0] * dt[1][2],
        d1[1][0] * dt[1][1] - d1[1][1] * dt[1][0],
    ];
    assert!(dist(cross, [0.0; 3]) < 1e-6 * dist(d1[1], [0.0; 3]) * dist(dt[1], [0.0; 3]));
}

#[test]
fn a_length_is_about_the_reach() {
    let c = cubic();
    let whole = length(&c);
    for how in [
        Continuation::Tangent,
        Continuation::Mirrored,
        Continuation::Polynomial,
    ] {
        let e = c
            .extended_by_length(Reach::Absolute(1.0), CurveEnd::End, how)
            .unwrap();
        let added = length(&e) - whole;
        assert!((added - 1.0).abs() < 0.06, "{how:?}: {added}");
        let r = c
            .extended_by_length(Reach::Relative(0.2), CurveEnd::Start, how)
            .unwrap();
        let added = length(&r) - whole;
        assert!(
            (added - 0.2 * whole).abs() < 0.06 * 0.2 * whole,
            "{how:?} start: {added}"
        );
    }
}

#[test]
fn bad_requests_are_refused() {
    let c = cubic();
    assert!(matches!(
        c.extended_to_parameter(0.5, CurveEnd::End, Continuation::Tangent),
        Err(ExtendError::NotBeyond { .. })
    ));
    assert!(matches!(
        c.extended_to_parameter(0.5, CurveEnd::Start, Continuation::Tangent),
        Err(ExtendError::NotBeyond { .. })
    ));
    for d in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert!(matches!(
            c.extended_by_length(Reach::Absolute(d), CurveEnd::End, Continuation::Tangent),
            Err(ExtendError::Distance { .. })
        ));
    }
}

/// The pin's `line3(3)`: a straight cubic along x with knots at thirds.
fn line3() -> NurbsCurve<3> {
    let mut u = vec![0.0; 4];
    u.extend([1.0 / 3.0, 2.0 / 3.0]);
    u.extend([1.0; 4]);
    let points = (0..=5).map(|i| [f64::from(i), 0.0, 0.0]).collect();
    NurbsCurve::new(KnotVector::new(3, u).unwrap(), points, None).unwrap()
}

/// The pin's `extensions_keep_the_original_curve` (its depth-51 call has no public entry
/// here: the recursion depth is private).
#[test]
fn extensions_keep_the_original_curve() {
    let c = line3();
    for how in [
        Continuation::Tangent,
        Continuation::Mirrored,
        Continuation::Polynomial,
    ] {
        for end in [CurveEnd::Start, CurveEnd::End] {
            let q = c
                .extended_by_length(Reach::Relative(0.5), end, how)
                .unwrap();
            for u in [0.1, 0.5, 0.9] {
                let a = c.point(u, Approach::Below).unwrap();
                let b = q.point(u, Approach::Below).unwrap();
                assert!(dist(a, b) < 1e-6, "{how:?} {end:?} {u}");
            }
            let par = if end == CurveEnd::Start { -0.4 } else { 1.4 };
            let q = c.extended_to_parameter(par, end, how).unwrap();
            let k = q.knots();
            assert!(k[0] == par || *k.last().unwrap() == par, "{how:?} {end:?}");
        }
    }
}

/// The pin's `extensions_reject_huge_degree_and_vanishing_g2_distance`, its vanishing half
/// (a huge degree has no knot vector here). At the end the step search stalls at the
/// parameter 1, as in the pin. The start is searched on the reversed curve, whose end
/// parameter is 0, so a 1e-300 step still moves it and the search succeeds; the pin refuses
/// there too. Truth over the pin: the start's curve is kept and the extension is the pin's
/// smallest step (a millionth of the domain).
#[test]
fn a_vanishing_mirrored_length() {
    let c = line3();
    let r = c.extended_by_length(
        Reach::Relative(1e-300),
        CurveEnd::End,
        Continuation::Mirrored,
    );
    assert!(matches!(r, Err(ExtendError::Steps { .. })), "{r:?}");
    let s = c
        .extended_by_length(
            Reach::Relative(1e-300),
            CurveEnd::Start,
            Continuation::Mirrored,
        )
        .unwrap();
    assert_eq!(s.knots()[0], -1e-6);
    for u in [0.0, 0.5, 1.0] {
        let d = dist(
            c.point(u, Approach::Above).unwrap(),
            s.point(u, Approach::Above).unwrap(),
        );
        assert!(d < 1e-12, "{u}: {d}");
    }
}

/// An end leg with no length: the tangent pieces and the mirror plane by a length read the
/// leg from the point before it, the mirror plane by a parameter refuses (the pin's
/// `end_tangent` and its plain normalisation).
#[test]
fn an_end_leg_with_no_length() {
    let c = NurbsCurve::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![
            [0.0, 0.0, 0.0],
            [1.0, 2.0, 0.0],
            [2.0, 0.0, 1.0],
            [4.0, 0.0, 2.0],
            [4.0, 0.0, 2.0],
        ],
        None,
    )
    .unwrap();
    assert!(matches!(
        c.extended_to_parameter(1.2, CurveEnd::End, Continuation::Mirrored),
        Err(ExtendError::NoTangent)
    ));
    let t = c
        .extended_to_parameter(1.2, CurveEnd::End, Continuation::Tangent)
        .unwrap();
    let end = t.point(1.2, Approach::Below).unwrap();
    // Along the leg from the point before it, (2, 0, 1) to (4, 0, 2).
    let s = [end[0] - 4.0, end[1], end[2] - 2.0];
    assert!(
        s[0] > 0.0 && s[1].abs() < 1e-12 && (s[0] - 2.0 * s[2]).abs() < 1e-9,
        "{s:?}"
    );
    c.extended_by_length(Reach::Absolute(0.5), CurveEnd::End, Continuation::Mirrored)
        .unwrap();
}
