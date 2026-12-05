// Written for solidcorex. Apache-2.0.
//! Row `SM6b` (research 73 §38): tangent contacts, against their closed forms.

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::print_stdout,
    clippy::float_cmp,
    clippy::indexing_slicing
)]

mod common;

use core::f64::consts::{PI, TAU};
use std::sync::Arc;

use common::{Side, cylinder, frame, p, plane_side, sphere, torus, v};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent2d::Extent2d;
use scx_num::fmath::hypot;
use scx_num::frame::Sense;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::Point3;
use scx_ssi::analytic::{Contact, Intersection};
use scx_ssi::general::{Branch, CurveBound, Ends, NodeKind, Traced};
use scx_ssi::{Answer, SsiError, intersect};
use scx_surface::Surface;

/// The tolerance: the coincidence of both surfaces.
const TOL: f64 = 1e-6;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn acc() -> [Accuracy; 2] {
    let a = Accuracy::new(mm(TOL)).unwrap();
    [a, a]
}

fn res() -> Resolution {
    Resolution::new(mm(1e-9)).unwrap()
}

fn nurbs(s: &Side) -> Nb {
    (
        Surface::Nurbs(Arc::new(s.surface.to_nurbs(&s.extent).unwrap())),
        s.extent,
    )
}

/// The forms one case is asked in: a closed form against the other's B-spline (each way
/// round, and with the operands swapped), so the field path meets both as the implicit.
fn forms<'a>(a: &'a Side, an: &'a Nb, b: &'a Side, bn: &'a Nb) -> [Form<'a>; 3] {
    [
        ("field", (&a.surface, a.extent), (&bn.0, bn.1)),
        ("net", (&an.0, an.1), (&b.surface, b.extent)),
        ("swapped", (&b.surface, b.extent), (&an.0, an.1)),
    ]
}

type Nb = (Surface, Extent2d);
type Form<'a> = (
    &'static str,
    (&'a Surface, Extent2d),
    (&'a Surface, Extent2d),
);

fn ask(f: &Form<'_>) -> (Result<Answer, SsiError>, u64) {
    let (_, (sa, ea), (sb, eb)) = f;
    let mut budget = Budget::new(2_000_000);
    let r = intersect(
        sa,
        ea,
        sb,
        eb,
        acc(),
        res(),
        scx_num::units::coincident(res(), acc()[0], acc()[1]),
        &mut budget,
        &Stop::new(),
    );
    (r, budget.used())
}

/// Asks every form, checks a second run answers the same bits, and hands each answer on.
fn each(name: &str, a: &Side, b: &Side, check: impl Fn(&str, &Traced)) {
    let (an, bn) = (nurbs(a), nurbs(b));
    for f in forms(a, &an, b, &bn) {
        let (r, used) = ask(&f);
        let (again, _) = ask(&f);
        assert_eq!(
            format!("{r:?}"),
            format!("{again:?}"),
            "{name} {}: not deterministic",
            f.0
        );
        println!("{name} {}: {used} units", f.0);
        match r {
            Ok(Answer::Traced(t)) => check(f.0, &t),
            other => panic!("{name} {}: {other:?}", f.0),
        }
    }
}

/// The vertices of a branch (its curve is of degree 1).
fn verts(b: &Branch) -> Vec<Point3> {
    b.curve
        .points()
        .iter()
        .map(|q| p(q[0], q[1], q[2]))
        .collect()
}

/// A tangent branch's vertices lie within its claim of the truth curve `off` (a distance),
/// and its claim, of the two surfaces and not of their intersection, is within the tolerance
/// and its own rounding.
fn on_truth(name: &str, b: &Branch, off: impl Fn(Point3) -> f64) {
    assert_eq!(b.contact(), Contact::Tangent, "{name}");
    let CurveBound::ToSurfaces(claim) = b.certificate.curve else {
        panic!("{name}: {:?}", b.certificate)
    };
    let claim = claim.mm();
    assert!(claim <= 2.0 * TOL, "{name}: claim {claim}");
    let worst = verts(b).iter().map(|q| off(*q)).fold(0.0_f64, f64::max);
    assert!(
        worst <= claim,
        "{name}: a vertex {worst} from the truth, claim {claim}"
    );
}

fn length(b: &Branch) -> f64 {
    verts(b).windows(2).map(|w| (w[1] - w[0]).length()).sum()
}

/// Sphere r = 2 on the plane z = 2: a touch at the pole.
#[test]
fn sphere_touches_a_plane_at_a_point() {
    let s = sphere(
        common::world(),
        2.0,
        Sense::Forward,
        [0.0, TAU],
        [-PI / 2.0, PI / 2.0],
    );
    let pl = plane_side(
        frame(p(0.1, 0.2, 2.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
        [-3.0, 3.0],
        [-3.0, 3.0],
    );
    each("sphere", &s, &pl, |f, t| {
        assert!(t.branches.is_empty() && t.nodes.is_empty(), "{f}: {t:?}");
        let [touch] = t.touches.as_slice() else {
            panic!("{f}: {:?}", t.touches)
        };
        let d = (touch.point - p(0.0, 0.0, 2.0)).length();
        assert!(d <= 1e-3, "{f}: touch {:?} off by {d}", touch.point);
    });
}

/// Cylinder r = 1 about x on the plane z = -1: a tangent line along the cylinder's length.
/// With the cylinder's `x` along `y` the line is on a knot line of its B-spline (a quarter
/// arc's end), so the `net` and `swapped` forms meet a floor along an edge shared by two
/// pieces; with it along `-z` the line is on the seam, the B-spline's two rims, and is
/// answered once.
#[test]
fn cylinder_is_tangent_to_a_plane_along_a_line() {
    let pl = plane_side(
        frame(p(0.0, 0.0, -1.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
        [-2.0, 2.0],
        [-2.0, 2.0],
    );
    for (name, x) in [("cylinder", v(0.0, 1.0, 0.0)), ("seam", v(0.0, 0.0, -1.0))] {
        let c = cylinder(
            frame(p(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0), x),
            1.0,
            Sense::Forward,
            [0.0, TAU],
            [-0.7, 1.3],
        );
        // A B-spline cylinder or plane is an extrusion along the axis, so the swept closed
        // form answers it ([`scx_ssi::analytic`]): one exact tangent line. The general method
        // answers the other forms.
        let (an, bn) = (nurbs(&c), nurbs(&pl));
        for f in forms(&c, &an, &pl, &bn) {
            let (r, _) = ask(&f);
            let f = f.0;
            match r {
                Ok(Answer::Closed(Intersection::Pieces { curves, points })) => {
                    let [k] = curves.as_slice() else {
                        panic!("{name} {f}: {curves:?}")
                    };
                    assert!(
                        points.is_empty() && k.contact == Contact::Tangent,
                        "{f}: {k:?}"
                    );
                    let ends = [k.span.min(), k.span.max()].map(|t| k.curve.point(t));
                    for q in ends {
                        assert!(hypot(q.y, q.z + 1.0) <= 1e-12, "{name} {f}: {q:?}");
                    }
                    let (lo, hi) = (ends[0].x.min(ends[1].x), ends[0].x.max(ends[1].x));
                    assert!(
                        (lo + 0.7).abs() <= 1e-9 && (hi - 1.3).abs() <= 1e-9,
                        "{name} {f}: [{lo}, {hi}]"
                    );
                }
                Ok(Answer::Traced(t)) => {
                    let [b] = t.branches.as_slice() else {
                        panic!("{name} {f}: {t:?}")
                    };
                    assert!(t.touches.is_empty() && t.nodes.is_empty(), "{f}: {t:?}");
                    on_truth(f, b, |q| hypot(q.y, q.z + 1.0));
                    let xs: Vec<f64> = verts(b).iter().map(|q| q.x).collect();
                    let (lo, hi) = xs
                        .iter()
                        .fold((f64::MAX, f64::MIN), |(a, z), &x| (a.min(x), z.max(x)));
                    assert!(
                        (lo + 0.7).abs() <= 1e-9 && (hi - 1.3).abs() <= 1e-9,
                        "{name} {f}: [{lo}, {hi}]"
                    );
                    assert!(matches!(b.ends, Ends::Open { .. }), "{name} {f}");
                }
                other => panic!("{name} {f}: {other:?}"),
            }
        }
    }
}

/// Torus R 3, r 1 on its tangent plane z = 1: the circle of radius 3, whole.
#[test]
fn torus_is_tangent_to_a_plane_along_a_circle() {
    let t = torus(
        common::world(),
        3.0,
        1.0,
        Sense::Forward,
        [0.0, TAU],
        [0.0, TAU],
    );
    let pl = plane_side(
        frame(p(0.1, 0.2, 1.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
        [-5.0, 5.0],
        [-5.0, 5.0],
    );
    each("torus", &t, &pl, |f, tr| {
        assert!(
            !tr.branches.is_empty() && tr.touches.is_empty(),
            "{f}: {tr:?}"
        );
        let mut total = 0.0;
        for b in &tr.branches {
            on_truth(f, b, |q| hypot(hypot(q.x, q.y) - 3.0, q.z - 1.0));
            total += length(b);
        }
        // The chords of a circle are short of it by at most their sag over the radius.
        assert!((total - 6.0 * PI).abs() <= 1e-4, "{f}: length {total}");
    });
}

/// A ring swept along an arc whose start is at the ring's centre (case 3897): the torus R 3,
/// r 2.5 over its first eighth turn, and the cylinder r 2.5 under its start, below the plane
/// z = 0. They touch along the start circle, the rim of both extents. Past the rim the torus
/// crosses the cylinder's surface, at z > 0, where the cylinder's extent is not: that crossing
/// is no part of the answer, and the circle is answered whole as tangent branches (cut at
/// the cylinder's seam).
#[test]
fn a_torus_touches_a_cylinder_along_their_common_rim() {
    let t = torus(
        frame(p(3.0, 0.0, 0.0), v(0.0, 1.0, 0.0), v(-1.0, 0.0, 0.0)),
        3.0,
        2.5,
        Sense::Forward,
        [0.0, PI / 8.0],
        [0.0, TAU],
    );
    let c = cylinder(
        common::world(),
        2.5,
        Sense::Forward,
        [0.0, TAU],
        [-0.4, 0.0],
    );
    each("rim", &t, &c, |f, tr| {
        assert!(
            !tr.branches.is_empty() && tr.nodes.iter().all(|n| n.kind == NodeKind::Seam),
            "{f}: {tr:?}"
        );
        let mut total = 0.0;
        for b in &tr.branches {
            on_truth(f, b, |q| hypot(hypot(q.x, q.y) - 2.5, q.z));
            total += length(b);
        }
        assert!((total - 5.0 * PI).abs() <= 1e-4, "{f}: length {total}");
    });
    // A half-circle branch's chord runs along the common normal at its ends, so the
    // refit halves it rather than refusing (row PT13g).
    let (tn, cn) = (nurbs(&t), nurbs(&c));
    for f in forms(&t, &tn, &c, &cn) {
        let Ok(Answer::Traced(tr)) = ask(&f).0 else {
            panic!("{}: not traced", f.0)
        };
        for b in &tr.branches {
            let out = scx_ssi::general::refit(
                &b.curve,
                &b.pcurves,
                b.contact(),
                [f.1.0, f.2.0],
                TOL,
                &mut Budget::new(2_000_000),
                &Stop::new(),
            );
            let Ok(Some((_, _, taken))) = out else {
                panic!("{}: refit {out:?}", f.0)
            };
            assert_eq!(taken.owed, Owed::TangentContact, "{}", f.0);
        }
    }
}

/// The refit places its span ends on a whole line of contact (row PF692): the crossing it
/// solves elsewhere is a double root there, so it solves the contact. Torus R 3, r 1 on its
/// tangent plane z = 1 and inside the cylinder r 4 about its axis: the refitted curve is
/// within its deviation of the circle, and owes the tangent proof.
#[test]
fn a_contact_line_is_refitted() {
    let t = torus(
        common::world(),
        3.0,
        1.0,
        Sense::Forward,
        [0.0, TAU],
        [0.0, TAU],
    );
    let pl = plane_side(
        frame(p(0.1, 0.2, 1.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
        [-5.0, 5.0],
        [-5.0, 5.0],
    );
    let c = cylinder(
        common::world(),
        4.0,
        Sense::Forward,
        [0.0, TAU],
        [-0.4, 0.5],
    );
    for (name, o, r, z) in [("plane", &pl, 3.0, 1.0), ("cylinder", &c, 4.0, 0.0)] {
        let (tn, on) = (nurbs(&t), nurbs(o));
        for f in forms(&t, &tn, o, &on) {
            let Ok(Answer::Traced(tr)) = ask(&f).0 else {
                panic!("{name} {}: not traced", f.0)
            };
            assert!(!tr.branches.is_empty(), "{name} {}", f.0);
            for b in &tr.branches {
                let out = scx_ssi::general::refit(
                    &b.curve,
                    &b.pcurves,
                    b.contact(),
                    [f.1.0, f.2.0],
                    TOL,
                    &mut Budget::new(2_000_000),
                    &Stop::new(),
                );
                let Ok(Some((curve, _, taken))) = out else {
                    panic!("{name} {}: refit {out:?}", f.0)
                };
                assert_eq!(taken.owed, Owed::TangentContact, "{name} {}", f.0);
                let d = curve.domain();
                let off = (0..=1000)
                    .map(|i| {
                        let t = d.min() + (d.max() - d.min()) * f64::from(i) / 1000.0;
                        let [x, y, w] = curve.point(t, scx_nurbs::Approach::Above).unwrap();
                        hypot(hypot(x, y) - r, w - z)
                    })
                    .fold(0.0_f64, f64::max);
                println!(
                    "{name} {}: {} spans, off {off}",
                    f.0,
                    (curve.points().len() - 1) / 3
                );
                assert!(off <= 2.0 * TOL, "{name} {}: {off} from the circle", f.0);
            }
        }
    }
}

/// Two equal cylinders with crossing axes meet in two ellipses through two nodes, and the
/// torus's bitangent plane in two Villarceau circles through two: nodes are open (research
/// 73 §38), so the field path refuses where it lies, the same way on a second run.
#[test]
fn nodes_are_refused_where_they_lie() {
    let c1 = cylinder(
        frame(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(0.955, 0.296, 0.0)),
        1.0,
        Sense::Forward,
        [0.0, TAU],
        [-2.9, 3.3],
    );
    let c2 = cylinder(
        frame(p(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0), v(0.0, 0.389, 0.921)),
        1.0,
        Sense::Forward,
        [0.0, TAU],
        [-3.1, 2.7],
    );
    let t = torus(
        common::world(),
        3.0,
        1.0,
        Sense::Forward,
        [0.0, TAU],
        [0.0, TAU],
    );
    let sa = 1.0 / 3.0_f64;
    let n = v(0.0, -sa, (1.0 - sa * sa).sqrt());
    let pl = plane_side(
        frame(p(0.0, 0.0, 0.0), n, v(1.0, 0.0, 0.0)),
        [-5.0, 5.0],
        [-5.0, 5.0],
    );
    // The nodes: (0, +-1, 0) on both cylinders; (0, +-8/3, +-2 sqrt2 / 3) on the torus.
    let cases: [(&Side, &Side, &[Point3]); 2] = [
        (&c1, &c2, &[p(0.0, 1.0, 0.0), p(0.0, -1.0, 0.0)]),
        (
            &t,
            &pl,
            &[
                p(0.0, 8.0 / 3.0, 8.0_f64.sqrt() / 3.0),
                p(0.0, -8.0 / 3.0, -(8.0_f64.sqrt()) / 3.0),
            ],
        ),
    ];
    for (a, b, nodes) in cases {
        let (an, bn) = (nurbs(a), nurbs(b));
        for f in forms(a, &an, b, &bn) {
            let (r, _) = ask(&f);
            let (again, _) = ask(&f);
            assert_eq!(format!("{r:?}"), format!("{again:?}"), "{}", f.0);
            let Err(SsiError::Unresolved { at, .. }) = r else {
                panic!("{}: {r:?}", f.0)
            };
            let d = nodes
                .iter()
                .map(|q| (at - *q).length())
                .fold(f64::MAX, f64::min);
            assert!(d <= 1e-3, "{}: refused at {at:?}, {d} from a node", f.0);
        }
    }
}

/// A wall tangent to the cylinder r 10 about z along the line x = 10, y = 0 inside its
/// patch, moved along x by `dx`: the parabola `x = 10 + bend y^2` extruded along z, over
/// `y = -3 + width u - 1.3 v` and `z = 20 v`, so the line is slanted in uv and on no square's
/// edge. Three pieces along v, the middle one touching no rim. The control points are the
/// polar form of `y^2`.
fn wall(bend: f64, width: f64, dx: f64) -> Nb {
    wall_by(bend, width, |_| dx)
}

/// [`wall`] moved along x by a quadratic in v, `dx` its polar form.
fn wall_by(bend: f64, width: f64, dx: impl Fn([f64; 2]) -> f64) -> Nb {
    let y = |u: f64, v: f64| -3.0 + width * u - 1.3 * v;
    let (s, t) = (1.0 / 3.0, 2.0 / 3.0);
    let knots = |inner: &[f64]| {
        let k = [&[0.0; 3][..], inner, &[1.0; 3][..]].concat();
        scx_nurbs::KnotVector::new(2, k).unwrap()
    };
    let along = [[0.0, 0.0], [0.0, s], [s, t], [t, 1.0], [1.0, 1.0]];
    let points = [[0.0, 0.0], [0.0, 1.0], [1.0, 1.0]]
        .iter()
        .flat_map(|&[a, b]| {
            along.map(|[c, d]| {
                let square = 0.5 * (y(a, c) * y(b, d) + y(a, d) * y(b, c));
                let (u, v) = (0.5 * (a + b), 0.5 * (c + d));
                [10.0 + dx([c, d]) + bend * square, y(u, v), 20.0 * v]
            })
        })
        .collect();
    let net = scx_nurbs_surface::Net::new(3, 5, points).unwrap();
    let n = scx_nurbs_surface::NurbsSurface::new(knots(&[]), knots(&[s, t]), net, None).unwrap();
    let e = n.domain();
    (Surface::Nurbs(Arc::new(n)), e)
}

/// The wall outside the cylinder (`bend`, `width`).
const OUTSIDE: (f64, f64) = (0.1, 7.1);

/// The wall inside it.
const INSIDE: (f64, f64) = (-0.1, 7.1);

/// The wall inside it, wide enough to cross the whole cylinder again at y = 10, outside the
/// window of [`bar`].
const INSIDE_WIDE: (f64, f64) = (-0.1, 15.0);

/// A flat wall.
const FLAT: (f64, f64) = (0.0, 7.1);

/// The cylinder the walls touch, one radian to each side of the line.
fn bar() -> Side {
    cylinder(
        common::world(),
        10.0,
        Sense::Forward,
        [-1.0, 1.0],
        [-1.0, 21.0],
    )
}

/// The branches of a wall and [`bar`], and the units they took.
fn walled(name: &'static str, w: &Nb) -> (Result<Vec<Branch>, SsiError>, u64) {
    let c = bar();
    let (r, used) = ask(&(name, (&w.0, w.1), (&c.surface, c.extent)));
    let r = r.map(|a| match a {
        Answer::Traced(t) => {
            assert!(t.touches.is_empty() && t.nodes.is_empty(), "{name}: {t:?}");
            t.branches
        }
        other @ Answer::Closed(_) => panic!("{name}: {other:?}"),
    });
    (r, used)
}

/// The one branch is a tangency on the line x = 10, y = 0.
fn on_the_line(name: &str, r: &Result<Vec<Branch>, SsiError>) {
    let Ok([b]) = r.as_deref() else {
        panic!("{name}: {r:?}")
    };
    on_truth(name, b, |q: Point3| hypot(q.x - 10.0, q.y));
    assert!((length(b) - 20.0).abs() <= 1e-6, "{name}: {}", length(b));
}

/// Two crossings along z, `y` to each side of the line.
fn crosses_at(name: &str, r: &Result<Vec<Branch>, SsiError>, y: f64) {
    let Ok([a, b]) = r.as_deref() else {
        panic!("{name}: {r:?}")
    };
    let mut sides = [a, b].map(|b| {
        assert_eq!(b.contact(), Contact::Transversal, "{name}");
        assert!((length(b) - 20.0).abs() <= 1e-4, "{name}: {}", length(b));
        let vs = verts(b);
        for q in &vs {
            let d = (q.y.abs() - y).abs();
            assert!(d <= 2.0 * TOL, "{name}: a vertex {d} from its line");
        }
        vs[0].y.signum()
    });
    sides.sort_by(f64::total_cmp);
    assert_eq!(sides, [-1.0, 1.0], "{name}");
}

/// Walls touching a cylinder along a line inside their patches (row PF692): one tangent
/// branch, on the line.
#[test]
fn a_wall_touches_a_cylinder_along_a_line() {
    for (name, (bend, width)) in [("outside", OUTSIDE), ("inside", INSIDE), ("flat", FLAT)] {
        on_the_line(name, &walled(name, &wall(bend, width, 0.0)).0);
    }
    // Row PF815: a net piece of the wide wall also crosses the whole cylinder, outside the
    // cylinder's window, and the piece is refused for it. The truth is the same line.
    let (r, _) = walled("wide", &wall(INSIDE_WIDE.0, INSIDE_WIDE.1, 0.0));
    assert!(matches!(r, Err(SsiError::Unresolved { .. })), "{r:?}");
}

/// The wall moved five tolerances: clear of the cylinder it does not meet it, and pushed in
/// it crosses it in two lines, neither a tangency.
#[test]
fn a_wall_moved_off_its_tangency_is_clear_or_crosses_twice() {
    let out = 5.0 * TOL;
    let (clear, _) = walled("clear", &wall(INSIDE_WIDE.0, INSIDE_WIDE.1, -out));
    assert!(matches!(clear.as_deref(), Ok([])), "{clear:?}");
    let (deep, _) = walled("deep", &wall(INSIDE_WIDE.0, INSIDE_WIDE.1, out));
    // (10 + out - y^2 / 10)^2 + y^2 = 100, by the quadratic in y^2.
    let (b, k) = (0.2 * (10.0 + out) - 1.0, out * (out + 20.0));
    let y = (2.0 * k / (b + (b * b - 0.04 * k).sqrt())).sqrt();
    crosses_at("deep", &deep, y);
}

/// A flat wall dipping into the cylinder by one depth: a contact just under the tolerance,
/// and just over it two crossings 9.4e-3 apart, never a contact.
#[test]
fn a_dip_is_a_contact_only_within_the_tolerance() {
    let dip = |k: f64| walled("dip", &wall(FLAT.0, FLAT.1, -k * TOL)).0;
    let under = dip(0.99);
    on_the_line("under", &under);
    // The contact is within its bound of both surfaces. Their intersection, the two lines
    // where the wall crosses, is thousands of times further off (row PF816).
    let b = &under.unwrap()[0];
    let bound = b.certificate.curve.to_surfaces().mm();
    let d = 0.99 * TOL;
    let crossing = (d * (20.0 - d)).sqrt();
    for q in verts(b) {
        let on_wall = (q.x - (10.0 - d)).abs();
        let on_bar = (hypot(q.x, q.y) - 10.0).abs();
        assert!(on_wall.max(on_bar) <= bound, "{on_wall} {on_bar} {bound}");
        let off = hypot(q.x - (10.0 - d), q.y.abs() - crossing);
        assert!(off >= 1000.0 * bound, "{off} {bound}");
    }
    let just = dip(1.01);
    assert!(
        just.iter()
            .flatten()
            .all(|b| b.contact() != Contact::Tangent),
        "{just:?}"
    );
    let d = 1.1 * TOL;
    crosses_at("over", &dip(1.1), (d * (20.0 - d)).sqrt());
}

/// A flat wall whose dip grows from nothing at both ends of the line, so its two crossings
/// close there (row PF692): the trace follows them a long way and is refused at the ends,
/// after 26,000 to 103,000 units. Within the tolerance the floors answer it early; past it
/// they never do.
#[test]
fn a_dip_closing_at_its_ends_is_a_contact_found_early() {
    // `4 v (1 - v)`, deepest 1 at the middle.
    let dip = |k: f64| {
        let bow = |[c, d]: [f64; 2]| -k * TOL * (2.0 * (c + d) - 4.0 * c * d);
        walled("bow", &wall_by(FLAT.0, FLAT.1, bow))
    };
    for k in [0.01, 0.5, 0.99] {
        let (r, used) = dip(k);
        let Ok([b]) = r.as_deref() else {
            panic!("{k}: {r:?}")
        };
        assert_eq!(b.contact(), Contact::Tangent, "{k}");
        assert!((length(b) - 20.0).abs() <= 1e-6, "{k}: {}", length(b));
        // On both surfaces within the tolerance, and no further from the line than the
        // crossings are at the deepest point.
        let band = (20.0 * k * TOL).sqrt();
        for q in verts(b) {
            let v = q.z / 20.0;
            let on_wall = (q.x - (10.0 - k * TOL * 4.0 * v * (1.0 - v))).abs();
            let on_bar = (hypot(q.x, q.y) - 10.0).abs();
            assert!(on_wall.max(on_bar) <= 1.01 * TOL, "{k}: {on_wall} {on_bar}");
            assert!(q.y.abs() <= band, "{k}: {} from the line", q.y);
        }
        assert!(used <= 15_000, "{k}: {used} units");
    }
    for k in [1.01, 1.1, 2.0] {
        let (r, _) = dip(k);
        assert!(
            r.iter().flatten().all(|b| b.contact() != Contact::Tangent),
            "{k}: {r:?}"
        );
    }
}
