// Written for solidcorex. Apache-2.0.
//! Capped lofts through sections given curve by curve (`loft_capped`, research 88,
//! make-primitives slice 4): the pin's skin primitive with `cap`, whose inside sections may be
//! closed wires in space. Volumes are held to closed forms of the construction: the skin of
//! degree `n` through `n + 1` sections is the Lagrange interpolation of their control points at
//! the sections' parameters, the chord lengths of each column of control points averaged over the
//! columns (the pin's `param_values`), so its volume is a polynomial integral, done here by
//! Gauss-Legendre rules exact for its degree.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{PI, TAU};

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_curve::{Circle, Curve, Line};
use scx_make::loft::{End, LoftCapped, LoftError, LoftRefusal, loft_capped, loft_capped_loops};
use scx_make::{Made, MakeError, PatchSide};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::Surface;

type P = [f64; 3];

fn p(a: P) -> Point3 {
    Point3::from_array(a)
}

fn line(a: P, b: P) -> PatchSide {
    let c = Line::new(p(a), p(b) - p(a)).unwrap();
    PatchSide::new(Curve::Line(c), Extent1d::new(0.0, 1.0).unwrap())
}

fn ring(at: &[P]) -> Vec<PatchSide> {
    (0..at.len())
        .map(|i| line(at[i], at[(i + 1) % at.len()]))
        .collect()
}

/// The circle of radius `r` about the z axis at `z`, counter-clockwise about +z or not.
fn circle(r: f64, z: f64, ccw: bool) -> Vec<PatchSide> {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let sense = if ccw { Sense::Forward } else { Sense::Reversed };
    let c = Circle::new(frame.unwrap(), Length::from_mm(r), sense).unwrap();
    vec![PatchSide::new(
        Curve::Circle(c),
        Extent1d::new(0.0, TAU).unwrap(),
    )]
}

fn dot(q: P) -> Vec<PatchSide> {
    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let c = NurbsCurve::new(knots, vec![q, q], None).unwrap();
    vec![PatchSide::new(
        Curve::Nurbs(c.into()),
        Extent1d::new(0.0, 1.0).unwrap(),
    )]
}

fn cx_doc() -> Document {
    Document::default()
}

#[track_caller]
fn built(sections: &[Vec<PatchSide>], degree: usize) -> Made<LoftCapped> {
    let m = loft_capped(sections, degree, &mut PlainCx::new().cx(&cx_doc())).unwrap();
    let found =
        scx_check::check(&m.body, &mut PlainCx::new().cx(&cx_doc()), Scope::Import).unwrap();
    assert!(found.is_clean(), "{found:?}");
    assert_eq!(found.class, Class::Solid);
    m
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

#[track_caller]
fn near(got: f64, want: f64) {
    assert!((got - want).abs() <= 1e-9 * want.abs(), "{got} vs {want}");
}

#[track_caller]
fn refused(sections: &[Vec<PatchSide>], degree: usize) -> LoftRefusal {
    match loft_capped(sections, degree, &mut PlainCx::new().cx(&cx_doc())) {
        Err(MakeError::Loft(LoftError::Refused(r))) => r,
        other => panic!("not refused: {other:?}"),
    }
}

/// Gauss-Legendre nodes and weights on `[0, 1]`, exact to degree 7.
const GAUSS: [(f64, f64); 4] = [
    (0.069_431_844_202_973_71, 0.173_927_422_568_726_93),
    (0.330_009_478_207_571_9, 0.326_072_577_431_273_07),
    (0.669_990_521_792_428_1, 0.326_072_577_431_273_07),
    (0.930_568_155_797_026_3, 0.173_927_422_568_726_93),
];

/// The quadratic through `(0, a)`, `(m, b)` and `(1, c)`, and its derivative, at `v`.
fn lagrange(m: f64, [a, b, c]: [Vec3; 3], v: f64) -> (Vec3, Vec3) {
    let l0 = (v - m) * (v - 1.0) / m;
    let l1 = v * (v - 1.0) / (m * (m - 1.0));
    let l2 = v * (v - m) / (1.0 - m);
    let d0 = (2.0 * v - m - 1.0) / m;
    let d1 = (2.0 * v - 1.0) / (m * (m - 1.0));
    let d2 = (2.0 * v - m) / (1.0 - m);
    (a * l0 + b * l1 + c * l2, a * d0 + b * d1 + c * d2)
}

/// A capped loft of degree 2 through three squares: the first at z 0, the last at z 2, and
/// between them one bent along its diagonals, its corners at z `1 + a` and `1 - a/3` by turns, so
/// it lies in no plane. Each wall is ruled between two corner columns; its volume by the
/// divergence theorem, `V = 1/3 ∮ x · n dA`, is the integral of a polynomial of degree 5 along
/// the loft and 2 across, plus the last cap's `1/3 · 2 · 4`.
#[test]
fn a_capped_loft_through_a_bent_square() {
    let a = 0.3;
    let corners = [[1.0, 1.0], [-1.0, 1.0], [-1.0, -1.0], [1.0, -1.0]];
    let lift = [a, -a / 3.0, a, -a / 3.0];
    let sq = |z: [f64; 4]| -> Vec<[f64; 3]> {
        corners
            .iter()
            .zip(z)
            .map(|(c, z)| [c[0], c[1], z])
            .collect()
    };
    let rows = [sq([0.0; 4]), sq(lift.map(|l| 1.0 + l)), sq([2.0; 4])];
    let sections: Vec<Vec<PatchSide>> = rows.iter().map(|r| ring(r)).collect();
    let m = built(&sections, 2);
    assert!(m.faces.caps[0].is_some() && m.faces.caps[1].is_some());
    // The middle parameter: each column's chord share, averaged over the five columns (the
    // closed ring's first corner again last).
    let share = |k: usize| {
        let (q0, q1, q2) = (p(rows[0][k]), p(rows[1][k]), p(rows[2][k]));
        let d1 = q0.distance(q1);
        d1 / (d1 + q1.distance(q2))
    };
    let m_v = ([0, 1, 2, 3, 0].map(share).iter().sum::<f64>()) / 5.0;
    let mut v3 = 0.0;
    for k in 0..4 {
        let j = (k + 1) % 4;
        let col = |k: usize| [0, 1, 2].map(|r| Vec3::from_array(rows[r][k]));
        let (ck, cj) = (col(k), col(j));
        for &(u, wu) in &GAUSS {
            for &(v, wv) in &GAUSS {
                let (pk, dk) = lagrange(m_v, ck, v);
                let (pj, dj) = lagrange(m_v, cj, v);
                let s = pk * (1.0 - u) + pj * u;
                let su = pj - pk;
                let sv = dk * (1.0 - u) + dj * u;
                v3 += wu * wv * s.dot(su.cross(sv));
            }
        }
    }
    near(volume(&m.body), (v3 + 2.0 * 4.0) / 3.0);
}

/// Circles of radius 1, 1.5 and 1 at z 0, 1 and 2, quadratic across: each column's middle
/// parameter is 1/2 by symmetry, so the section at `v` is the circle of radius
/// `1 + 2v - 2v^2` at `z = 2v`, and the volume is `2 pi ∫ r^2 dv`. Sections wound clockwise
/// are turned round together and give the same solid.
#[test]
fn a_capped_loft_through_circles_is_its_solid_of_revolution() {
    let want = 2.0
        * PI
        * GAUSS
            .iter()
            .map(|&(v, w)| {
                let r = 1.0 + 2.0 * v - 2.0 * v * v;
                w * r * r
            })
            .sum::<f64>();
    for ccw in [true, false] {
        let s = [
            circle(1.0, 0.0, ccw),
            circle(1.5, 1.0, ccw),
            circle(1.0, 2.0, ccw),
        ];
        let m = built(&s, 2);
        near(volume(&m.body), want);
        for cap in m.faces.caps {
            let f = m.body.face(cap.unwrap()).unwrap();
            assert!(matches!(f.surface(), Surface::Plane(_)));
        }
    }
}

/// A circle to a point is a cone, capped at the circle only.
#[test]
fn a_capped_loft_to_a_point_is_a_cone() {
    let m = built(&[circle(2.0, 0.0, true), dot([0.0, 0.0, 3.0])], 1);
    assert!(m.faces.caps[0].is_some() && m.faces.caps[1].is_none());
    near(volume(&m.body), PI * 4.0 * 3.0 / 3.0);
}

/// What has no cap is refused before any skin, by name.
#[test]
fn capped_lofts_without_caps_are_refused() {
    let open = vec![line([0.0, 0.0, 0.0], [1.0, 0.0, 0.0])];
    let open2 = vec![line([0.0, 0.0, 1.0], [1.0, 0.0, 1.0])];
    assert_eq!(refused(&[open, open2], 1), LoftRefusal::CapOpen);
    // the last section the first again
    let s = [
        circle(1.0, 0.0, true),
        circle(2.0, 1.0, true),
        circle(1.0, 0.0, true),
    ];
    assert_eq!(refused(&s, 2), LoftRefusal::CapOpen);
    // a bent last section
    let bent = ring(&[
        [1.0, 1.0, 1.3],
        [-1.0, 1.0, 0.7],
        [-1.0, -1.0, 1.3],
        [1.0, -1.0, 0.7],
    ]);
    let flat = ring(&[
        [1.0, 1.0, 0.0],
        [-1.0, 1.0, 0.0],
        [-1.0, -1.0, 0.0],
        [1.0, -1.0, 0.0],
    ]);
    assert_eq!(
        refused(&[flat.clone(), bent], 1),
        LoftRefusal::CapOffPlane { end: End::End }
    );
    // sections in one plane
    assert_eq!(
        refused(&[circle(1.0, 0.0, true), circle(2.0, 0.0, true)], 1),
        LoftRefusal::CapFlat
    );
}

/// The circle of radius `r` about `(x, 0, z)`, counter-clockwise about +z or not.
fn circle_at(x: f64, r: f64, z: f64, ccw: bool) -> Vec<PatchSide> {
    let frame = Frame::new(Point3::new(x, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    let sense = if ccw { Sense::Forward } else { Sense::Reversed };
    let c = Circle::new(frame, Length::from_mm(r), sense).unwrap();
    vec![PatchSide::new(
        Curve::Circle(c),
        Extent1d::new(0.0, TAU).unwrap(),
    )]
}

/// The square of half-width `h` about the z axis at `z`, counter-clockwise about +z.
fn square_at(h: f64, z: f64) -> Vec<PatchSide> {
    ring(&[[-h, -h, z], [h, -h, z], [h, h, z], [-h, h, z]])
}

#[track_caller]
fn built_loops(sections: &[Vec<Vec<PatchSide>>], degree: usize) -> Made<LoftCapped> {
    let m = loft_capped_loops(sections, degree, &mut PlainCx::new().cx(&cx_doc())).unwrap();
    let found =
        scx_check::check(&m.body, &mut PlainCx::new().cx(&cx_doc()), Scope::Import).unwrap();
    assert!(found.is_clean(), "{found:?}");
    assert_eq!(found.class, Class::Solid);
    m
}

#[track_caller]
fn refused_loops(sections: &[Vec<Vec<PatchSide>>]) -> LoftRefusal {
    match loft_capped_loops(sections, 1, &mut PlainCx::new().cx(&cx_doc())) {
        Err(MakeError::Loft(LoftError::Refused(r))) => r,
        other => panic!("not refused: {other:?}"),
    }
}

/// The app's tapered round passage (#2435): a ring of radii 20 and 12 at z = 0 lofted to one of
/// 14 and 8 at z = 30, the walls the cones between, so the solid is the outer frustum less the
/// inner, `pi h / 3 (R^2 + R r + r^2)` each. Either winding of either loop, either way along.
#[test]
fn a_loft_through_rings_keeps_its_passage() {
    let want = PI * 30.0 / 3.0 * ((400.0 + 280.0 + 196.0) - (144.0 + 96.0 + 64.0));
    for (outer_ccw, hole_ccw) in [(true, true), (true, false), (false, true)] {
        let a = vec![circle(20.0, 0.0, outer_ccw), circle(12.0, 0.0, hole_ccw)];
        let b = vec![circle(14.0, 30.0, outer_ccw), circle(8.0, 30.0, hole_ccw)];
        for sections in [vec![a.clone(), b.clone()], vec![b, a]] {
            let m = built_loops(&sections, 1);
            near(volume(&m.body), want);
            assert_eq!(m.faces.holes.len(), 1);
            assert!(!m.faces.holes[0].faces.is_empty());
            for cap in m.faces.caps {
                let cap = cap.unwrap();
                assert_eq!(m.body.face(cap).unwrap().loops().count(), 2);
            }
        }
    }
}

/// A square passage through three sections, as the app's (#2435) but half-widths 20, 12, 20 at
/// z = 0, 20, 40 about a hole half as wide (the app's 20, 10, 20 puts the skin's middle control
/// row on the axis, a row `scx_check` flags as degenerate: coord test gaps). The sections are
/// evenly apart in every column, so the quadratic skin's half-width at `z = 40 t` is
/// `12 + 8 (2t - 1)^2` and its section `3 h^2`: `40 * 3 * (144 + 64 + 64 / 5)` = 26496.
#[test]
fn a_loft_through_square_rings_narrows_both_walls_together() {
    let sections: Vec<Vec<Vec<PatchSide>>> = [(20.0, 0.0), (12.0, 20.0), (20.0, 40.0)]
        .iter()
        .map(|&(h, z)| vec![square_at(h, z), square_at(h / 2.0, z)])
        .collect();
    let m = built_loops(&sections, 2);
    near(volume(&m.body), 26_496.0);
    assert_eq!(m.faces.walls.len(), 4);
    assert_eq!(m.faces.holes[0].faces.len(), 4);
}

/// Two holes, paired by order: a square of half-width 20 with circles of radius 3 at x = -8 and
/// 5 at x = 8, lofted straight up 20, is the prism `(1600 - 34 pi) 20`.
#[test]
fn holes_pair_by_order() {
    let at = |z| {
        vec![
            square_at(20.0, z),
            circle_at(-8.0, 3.0, z, true),
            circle_at(8.0, 5.0, z, false),
        ]
    };
    let m = built_loops(&[at(0.0), at(20.0)], 1);
    near(volume(&m.body), (1600.0 - 34.0 * PI) * 20.0);
    assert_eq!(m.faces.holes.len(), 2);
}

/// What a loft with holes refuses, before any skin: sections without as many loops, a hole off
/// its end's cap plane, and a hole that closes to a point.
#[test]
fn lofts_with_holes_are_refused_up_front() {
    let ring_at = |z| vec![circle(20.0, z, true), circle(12.0, z, true)];
    assert_eq!(
        refused_loops(&[ring_at(0.0), vec![circle(14.0, 30.0, true)]]),
        LoftRefusal::Loops {
            section: 1,
            count: 1
        }
    );
    assert_eq!(
        refused_loops(&[Vec::new(), ring_at(30.0)]),
        LoftRefusal::Loops {
            section: 0,
            count: 0
        }
    );
    let tilted = vec![circle(20.0, 0.0, true), circle_at(0.0, 12.0, 1.0, true)];
    assert_eq!(
        refused_loops(&[tilted, ring_at(30.0)]),
        LoftRefusal::CapOffPlane { end: End::Start }
    );
    let pinched = vec![circle(20.0, 30.0, true), dot([0.0, 0.0, 30.0])];
    assert_eq!(
        refused_loops(&[ring_at(0.0), pinched]),
        LoftRefusal::CapOpen
    );
}
