// Written for solidcorex. Apache-2.0.
//! Truth tests for [`skin_strips`] (the pin's boundary-continuity skin with derivative
//! strips): C1 takes the strip's derivative across the section as is, from any of its sides;
//! G1 keeps its direction with the magnitudes of the sections' end chords, by a constant or a
//! linear function (the latter raising the degree along the sections); rational strips are
//! met in homogeneous space; a flat G1 strip is refused; removal keeps the bound. With rails the
//! skin's first and last rows are the rails on one knot vector, a rational section is
//! reparametrised to its rails' weights, a G1 strip is made tangent to a single rail in
//! homogeneous space, and the pin's refusals (no parameters, a section off its rail, a C1
//! strip unlike its rail) are typed.

#![allow(
    missing_docs,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::panic,
    clippy::cast_precision_loss
)]

use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::skin::{Continuity, SkinError, Skinned, Strip, StripSkin, skin_strips};
use scx_nurbs_surface::{Boundary, Net, NurbsSurface, ParamAxis};

type P = [f64; 3];

const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];
const BELOW: [Approach; 2] = [Approach::Below, Approach::Below];

fn kv(degree: usize, knots: &[f64]) -> KnotVector {
    KnotVector::new(degree, knots.to_vec()).unwrap()
}

fn curve(points: &[P], weights: Option<&[f64]>) -> NurbsCurve<3> {
    let k = match points.len() {
        2 => kv(1, &[0.0, 0.0, 1.0, 1.0]),
        3 => kv(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
        _ => panic!("two or three points"),
    };
    NurbsCurve::new(k, points.to_vec(), weights.map(<[f64]>::to_vec)).unwrap()
}

/// The strip of degree 1 across whose `v = 1` side is `c` and whose `v = 0` side is `c` less
/// `d(i)` at control point `i`: its derivative across `v = 1` is `d(i)` (on `c`'s weights).
fn strip_below(c: &NurbsCurve<3>, d: impl Fn(usize) -> P) -> NurbsSurface<3> {
    let mut pts = Vec::new();
    for (i, p) in c.points().iter().enumerate() {
        let e = d(i);
        pts.push([p[0] - e[0], p[1] - e[1], p[2] - e[2]]);
        pts.push(*p);
    }
    let n = c.points().len();
    let w = c
        .weights()
        .map(|w| Net::new(n, 2, w.iter().flat_map(|&x| [x, x]).collect()).unwrap());
    NurbsSurface::new(
        c.knot_vector().clone(),
        kv(1, &[0.0, 0.0, 1.0, 1.0]),
        Net::new(n, 2, pts).unwrap(),
        w,
    )
    .unwrap()
}

fn dv(s: &NurbsSurface<3>, uv: [f64; 2], side: [Approach; 2]) -> P {
    s.jet::<1>(uv, side).unwrap().get(0, 1).unwrap()
}

fn du_strip(s: &NurbsSurface<3>, uv: [f64; 2], side: [Approach; 2]) -> P {
    s.jet::<1>(uv, side).unwrap().get(1, 0).unwrap()
}

fn close(a: P, b: P, tol: f64) -> bool {
    a.iter().zip(&b).all(|(x, y)| (x - y).abs() <= tol)
}

fn cross(a: P, b: P) -> P {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn len(a: P) -> f64 {
    a.iter().map(|x| x * x).sum::<f64>().sqrt()
}

fn how(degree: usize, strips: [Option<Strip<'_>>; 2]) -> StripSkin<'_> {
    StripSkin {
        degree,
        params: None,
        knots: None,
        strips,
        rails: [None, None],
        removal: None,
    }
}

fn sections() -> Vec<NurbsCurve<3>> {
    vec![
        curve(&[[0.0, 0.0, 0.0], [1.0, 0.4, 0.0], [2.0, 0.0, 0.0]], None),
        curve(&[[0.1, 0.0, 1.0], [1.0, 0.7, 1.1], [2.1, 0.1, 1.0]], None),
        curve(&[[0.0, 0.2, 2.0], [1.1, 0.5, 2.0], [1.9, 0.0, 2.2]], None),
    ]
}

#[test]
fn a_c1_strip_gives_the_skins_derivative_across_the_first_section() {
    let cs = sections();
    let strip = strip_below(&cs[0], |i| [0.2 * i as f64, 0.1, 1.5]);
    let s = Strip {
        surface: &strip,
        side: Boundary::VMax,
        continuity: Continuity::C1,
    };
    let Skinned { surface, through } = skin_strips(&cs, &how(3, [Some(s), None])).unwrap();
    assert!(through < 1e-12, "{through}");
    assert_eq!(surface.degree(ParamAxis::U), 2);
    for u in [0.0, 0.3, 0.7, 1.0] {
        let a = dv(&surface, [u, 0.0], ABOVE);
        let b = dv(&strip, [u, 1.0], BELOW);
        assert!(close(a, b, 1e-12), "{u}: {a:?} {b:?}");
    }
}

#[test]
fn a_strip_on_its_u_min_side_is_read_there() {
    let cs = sections();
    // The same strip turned and running the other way across: its u = 0 side on the last
    // section, its derivative along increasing u there the skin's.
    let last = &cs[2];
    let n = last.points().len();
    let mut pts = Vec::new();
    for p in last.points() {
        pts.push(*p);
    }
    for p in last.points() {
        pts.push([p[0] + 0.3, p[1], p[2] + 1.2]);
    }
    let strip = NurbsSurface::new(
        kv(1, &[0.0, 0.0, 1.0, 1.0]),
        last.knot_vector().clone(),
        Net::new(2, n, pts).unwrap(),
        None,
    )
    .unwrap();
    let s = Strip {
        surface: &strip,
        side: Boundary::UMin,
        continuity: Continuity::C1,
    };
    let Skinned { surface, .. } = skin_strips(&cs, &how(3, [None, Some(s)])).unwrap();
    for t in [0.0, 0.4, 1.0] {
        let a = dv(&surface, [t, 1.0], BELOW);
        let b = du_strip(&strip, [0.0, t], ABOVE);
        assert!(close(a, b, 1e-12), "{t}: {a:?} {b:?}");
        assert!(close(a, [0.3, 0.0, 1.2], 1e-12));
    }
}

#[test]
fn a_g1_strip_with_even_ends_is_scaled_by_a_constant() {
    let cs = sections();
    let strip = strip_below(&cs[0], |_| [0.0, 0.0, 0.5]);
    let s = Strip {
        surface: &strip,
        side: Boundary::VMax,
        continuity: Continuity::G1,
    };
    let Skinned { surface, .. } = skin_strips(&cs, &how(3, [Some(s), None])).unwrap();
    // The chords through the first and the last control points, and their mean against 0.5.
    let ends = |k: usize| -> Vec<P> { cs.iter().map(|c| c.points()[k]).collect() };
    let chord = |p: &[P]| {
        p.windows(2)
            .map(|w| len([w[1][0] - w[0][0], w[1][1] - w[0][1], w[1][2] - w[0][2]]))
            .sum::<f64>()
    };
    let (la, lb) = (chord(&ends(0)), chord(&ends(2)));
    assert!(la.min(lb) / la.max(lb) >= scx_nurbs_surface::skin::LPER);
    let alpha = 0.5 * (la / 0.5 + lb / 0.5);
    assert_eq!(surface.degree(ParamAxis::U), 2);
    for u in [0.0, 0.5, 1.0] {
        let a = dv(&surface, [u, 0.0], ABOVE);
        assert!(close(a, [0.0, 0.0, 0.5 * alpha], 1e-12), "{u}: {a:?}");
    }
}

#[test]
fn a_g1_strip_on_tapered_sections_is_scaled_linearly_and_raises_the_degree() {
    let cs = vec![
        curve(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]], None),
        curve(&[[0.0, 0.0, 1.0], [2.0, 0.0, 1.0]], None),
        curve(&[[0.0, 0.0, 2.0], [3.0, 0.0, 2.0]], None),
    ];
    let strip = strip_below(&cs[0], |i| [0.3 * i as f64, 0.0, 1.5]);
    let s = Strip {
        surface: &strip,
        side: Boundary::VMax,
        continuity: Continuity::G1,
    };
    let Skinned { surface, through } = skin_strips(&cs, &how(3, [Some(s), None])).unwrap();
    assert!(through < 1e-12, "{through}");
    assert_eq!(surface.degree(ParamAxis::U), 2);
    let (la, lb) = (2.0, 2.0 * 2.0_f64.sqrt());
    for u in [0.0, 0.25, 0.6, 1.0] {
        let a = dv(&surface, [u, 0.0], ABOVE);
        let d = dv(&strip, [u, 1.0], BELOW);
        let c = cross(a, d);
        assert!(len(c) <= 1e-12 * len(a) * len(d), "{u}: {a:?} {d:?}");
        assert!(a.iter().zip(&d).map(|(x, y)| x * y).sum::<f64>() > 0.0);
    }
    let m0 = len(dv(&surface, [0.0, 0.0], ABOVE));
    let m1 = len(dv(&surface, [1.0, 0.0], ABOVE));
    assert!(
        (m0 - la).abs() < 1e-12 && (m1 - lb).abs() < 1e-12,
        "{m0} {m1}"
    );
}

#[test]
fn a_rational_c1_strip_is_met_in_homogeneous_space() {
    let h = core::f64::consts::FRAC_1_SQRT_2;
    let w = [1.0, h, 1.0];
    let arc = |r: f64, z: f64| curve(&[[r, 0.0, z], [r, r, z], [0.0, r, z]], Some(&w));
    let cs = vec![arc(1.0, 0.0), arc(1.2, 1.0), arc(1.5, 2.0)];
    let strip = strip_below(&cs[0], |_| [0.0, 0.0, 1.0]);
    let s = Strip {
        surface: &strip,
        side: Boundary::VMax,
        continuity: Continuity::C1,
    };
    let Skinned { surface, through } = skin_strips(&cs, &how(3, [Some(s), None])).unwrap();
    assert!(surface.is_rational());
    assert!(through < 1e-12, "{through}");
    for u in [0.0, 0.3, 0.8, 1.0] {
        let a = dv(&surface, [u, 0.0], ABOVE);
        let b = dv(&strip, [u, 1.0], BELOW);
        assert!(close(a, b, 1e-12), "{u}: {a:?} {b:?}");
        let p = surface.point([u, 0.0], ABOVE).unwrap();
        assert!(((p[0] * p[0] + p[1] * p[1]).sqrt() - 1.0).abs() < 1e-12);
    }
}

#[test]
fn a_flat_g1_strip_is_refused() {
    let cs = sections();
    let strip = strip_below(&cs[0], |_| [0.0, 0.0, 0.0]);
    let s = Strip {
        surface: &strip,
        side: Boundary::VMax,
        continuity: Continuity::G1,
    };
    assert_eq!(
        skin_strips(&cs, &how(3, [None, Some(s)])).unwrap_err(),
        SkinError::FlatStrip { section: 2 }
    );
}

#[test]
fn removal_takes_the_knots_a_ruled_skin_does_not_need() {
    let cs: Vec<NurbsCurve<3>> = (0..4)
        .map(|k| {
            let z = f64::from(k);
            curve(&[[0.0, 0.0, z], [1.0, 0.5, z], [2.0, 0.0, z]], None)
        })
        .collect();
    // Across the sections the skin is z = 3 v: the derivative 3 along z.
    let strip = strip_below(&cs[0], |_| [0.0, 0.0, 3.0]);
    let s = Strip {
        surface: &strip,
        side: Boundary::VMax,
        continuity: Continuity::C1,
    };
    let mut h = how(3, [Some(s), None]);
    let full = skin_strips(&cs, &h).unwrap();
    h.removal = Some(1e-9);
    let removed = skin_strips(&cs, &h).unwrap();
    assert!(
        removed.surface.knots(ParamAxis::V).len() < full.surface.knots(ParamAxis::V).len(),
        "{:?}",
        removed.surface.knots(ParamAxis::V)
    );
    assert!(removed.through <= 1e-9 + 1e-12, "{}", removed.through);
    for v in [0.0, 0.37, 1.0] {
        let p = removed.surface.point([0.5, v], ABOVE).unwrap();
        assert!((p[2] - 3.0 * v).abs() < 1e-9, "{v}: {p:?}");
    }
}

fn pt(s: &NurbsSurface<3>, uv: [f64; 2]) -> P {
    s.jet::<1>(uv, BELOW).unwrap().get(0, 0).unwrap()
}

/// The quadratic Bezier rail from `a` to `b` through `m` at the middle.
fn rail_through(a: P, m: P, b: P, weights: Option<&[f64]>) -> NurbsCurve<3> {
    let mid = [
        2.0 * m[0] - 0.5 * (a[0] + b[0]),
        2.0 * m[1] - 0.5 * (a[1] + b[1]),
        2.0 * m[2] - 0.5 * (a[2] + b[2]),
    ];
    curve(&[a, mid, b], weights)
}

const TS: [f64; 3] = [0.0, 0.5, 1.0];

fn with_rails<'a>(
    strips: [Option<Strip<'a>>; 2],
    rails: [Option<&'a NurbsCurve<3>>; 2],
) -> StripSkin<'a> {
    StripSkin {
        params: Some(&TS),
        rails,
        ..how(3, strips)
    }
}

fn arcs(w: &[f64]) -> Vec<NurbsCurve<3>> {
    [(1.0, 0.0), (1.2, 1.0), (1.5, 2.0)]
        .iter()
        .map(|&(r, z)| curve(&[[r, 0.0, z], [r, r, z], [0.0, r, z]], Some(w)))
        .collect()
}

#[test]
fn rails_become_the_first_and_last_rows_on_one_knot_vector() {
    let cs = sections();
    let k = kv(2, &[0.0, 0.0, 0.0, 0.3, 1.0, 1.0, 1.0]);
    let r0 = NurbsCurve::new(
        k.clone(),
        vec![
            [0.0, 0.0, 0.0],
            [0.05, 0.0, 0.4],
            [0.1, 0.05, 1.2],
            [0.0, 0.2, 2.0],
        ],
        None,
    )
    .unwrap();
    let r1 = NurbsCurve::new(
        k,
        vec![
            [2.0, 0.0, 0.0],
            [2.05, 0.0, 0.3],
            [2.1, 0.1, 1.3],
            [1.9, 0.0, 2.2],
        ],
        None,
    )
    .unwrap();
    let Skinned { surface, through } =
        skin_strips(&cs, &with_rails([None, None], [Some(&r0), Some(&r1)])).unwrap();
    assert_eq!(
        surface.knot_vector(ParamAxis::V).knots(),
        &[0.0, 0.0, 0.0, 0.3, 1.0, 1.0, 1.0]
    );
    for v in [0.1, 0.3, 0.6, 0.9] {
        assert!(close(
            pt(&surface, [0.0, v]),
            r0.point(v, Approach::Below).unwrap(),
            1e-14
        ));
        assert!(close(
            pt(&surface, [1.0, v]),
            r1.point(v, Approach::Below).unwrap(),
            1e-14
        ));
    }
    // A polynomial section is not checked against its rails (as the pin): the bound reports
    // how far the rail misses the middle section's start.
    let miss = len({
        let (a, b) = (r0.point(0.5, Approach::Below).unwrap(), cs[1].points()[0]);
        [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
    });
    assert!(miss > 0.01 && through >= miss, "{miss} {through}");
    // Removal keeps the rails' knot.
    let removed = skin_strips(
        &cs,
        &StripSkin {
            removal: Some(1e-3),
            ..with_rails([None, None], [Some(&r0), Some(&r1)])
        },
    )
    .unwrap();
    assert!(
        removed
            .surface
            .knot_vector(ParamAxis::V)
            .knots()
            .contains(&0.3)
    );
}

#[test]
fn a_rational_section_is_reparametrised_to_its_rails_weights() {
    let h = core::f64::consts::FRAC_1_SQRT_2;
    let cs = arcs(&[1.0, h, 1.0]);
    // Through the sections' starts at 0, 1/2, 1 with weight 3/2 in the middle.
    let r0 = curve(
        &[[1.0, 0.0, 0.0], [1.175, 0.0, 1.0], [1.5, 0.0, 2.0]],
        Some(&[1.0, 2.0, 1.0]),
    );
    let r1 = rail_through([0.0, 1.0, 0.0], [0.0, 1.2, 1.0], [0.0, 1.5, 2.0], None);
    let Skinned { surface, through } =
        skin_strips(&cs, &with_rails([None, None], [Some(&r0), Some(&r1)])).unwrap();
    assert!(through < 1e-12, "{through}");
    let w = surface.weights().unwrap();
    assert_eq!(w.get(0, 1), Some(&2.0));
    // The middle section, as a point set: its quarter point reparametrised lies on the arc.
    for u in [0.25, 0.5, 0.75] {
        let p = pt(&surface, [u, 0.5]);
        assert!((len([p[0], p[1], 0.0]) - 1.2).abs() < 1e-12 && (p[2] - 1.0).abs() < 1e-12);
    }
}

#[test]
fn a_g1_strip_is_made_tangent_to_its_one_rail_in_homogeneous_space() {
    let h = core::f64::consts::FRAC_1_SQRT_2;
    let w = [1.0, h, 1.0];
    let cs = arcs(&w);
    let r0 = rail_through([1.0, 0.0, 0.0], [1.2, 0.0, 1.0], [1.5, 0.0, 2.0], None);
    let t = [0.15, 0.0, 1.0];
    let d = [
        [0.8 * t[0], 0.0, 0.8 * t[2]],
        [0.1, 0.1, 0.9],
        [0.0, 0.1, 1.2],
    ];
    // The strip's inner row weighs 1.3 at the rail, its boundary 1: G1 in space, not in
    // homogeneous space.
    let inner = [1.3, h, 1.0];
    let mut pts = Vec::new();
    let mut ws = Vec::new();
    for (i, p) in cs[0].points().iter().enumerate() {
        pts.push([p[0] - d[i][0], p[1] - d[i][1], p[2] - d[i][2]]);
        pts.push(*p);
        ws.extend([inner[i], w[i]]);
    }
    let strip = NurbsSurface::new(
        cs[0].knot_vector().clone(),
        kv(1, &[0.0, 0.0, 1.0, 1.0]),
        Net::new(3, 2, pts).unwrap(),
        Some(Net::new(3, 2, ws).unwrap()),
    )
    .unwrap();
    let s = Strip {
        surface: &strip,
        side: Boundary::VMax,
        continuity: Continuity::G1,
    };
    let Skinned { surface, through } =
        skin_strips(&cs, &with_rails([Some(s), None], [Some(&r0), None])).unwrap();
    assert!(through < 1e-12, "{through}");
    // Across the first section the skin leaves along the strip's direction, at the rail too.
    for u in [0.0, 0.5, 1.0] {
        let a = dv(&surface, [u, 0.0], ABOVE);
        let b = dv(&strip, [u, 1.0], BELOW);
        assert!(len(cross(a, b)) <= 1e-12 * len(a) * len(b), "{u}");
        assert!(a.iter().zip(&b).map(|(x, y)| x * y).sum::<f64>() > 0.0);
    }
}

#[test]
fn rails_need_the_sections_parameters() {
    let cs = sections();
    let r0 = rail_through([0.0; 3], [0.1, 0.0, 1.0], [0.0, 0.2, 2.0], None);
    let how = StripSkin {
        params: None,
        ..with_rails([None, None], [Some(&r0), None])
    };
    assert_eq!(
        skin_strips(&cs, &how).unwrap_err(),
        SkinError::RailsNeedParams
    );
}

#[test]
fn a_rational_section_off_its_rail_is_refused() {
    let cs = arcs(&[1.0, core::f64::consts::FRAC_1_SQRT_2, 1.0]);
    let r0 = rail_through([1.0, 0.0, 0.0], [1.3, 0.0, 1.0], [1.5, 0.0, 2.0], None);
    let e = skin_strips(&cs, &with_rails([None, None], [Some(&r0), None])).unwrap_err();
    assert!(
        matches!(e, SkinError::SectionOffRail { section: 1, rail: 0, distance } if (distance - 0.1).abs() < 1e-12),
        "{e:?}"
    );
}

#[test]
fn a_c1_strip_unlike_its_rail_is_refused() {
    let cs = sections();
    let r0 = rail_through([0.0; 3], [0.1, 0.0, 1.0], [0.0, 0.2, 2.0], None);
    // The rail leaves at (0.4, -0.2, 2); the strip's derivative there is (0.4, -0.2, 1.9).
    let strip = strip_below(&cs[0], |i| match i {
        0 => [0.4, -0.2, 1.9],
        _ => [0.3, 0.1, 1.8],
    });
    let s = Strip {
        surface: &strip,
        side: Boundary::VMax,
        continuity: Continuity::C1,
    };
    let e = skin_strips(&cs, &with_rails([Some(s), None], [Some(&r0), None])).unwrap_err();
    assert_eq!(
        e,
        SkinError::StripRailC1 {
            section: 0,
            rail: 0
        }
    );
    // Matching it, the skin follows both.
    let strip = strip_below(&cs[0], |i| match i {
        0 => [0.4, -0.2, 2.0],
        _ => [0.3, 0.1, 1.8],
    });
    let s = Strip {
        surface: &strip,
        ..s
    };
    let Skinned { surface, .. } =
        skin_strips(&cs, &with_rails([Some(s), None], [Some(&r0), None])).unwrap();
    assert!(close(
        dv(&surface, [0.0, 0.0], ABOVE),
        [0.4, -0.2, 2.0],
        1e-13
    ));
    assert!(close(
        dv(&surface, [1.0, 0.0], ABOVE),
        [0.3, 0.1, 1.8],
        1e-13
    ));
}
