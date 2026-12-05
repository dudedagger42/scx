// Written for solidcorex. Apache-2.0.
//! The field path (73 §4.5, row SM6a): an analytic side's implicit form over the other
//! side's Bernstein net, traced in that side's uv.
//!
//! - the field's coefficients are within their bound of the exact rational computation
//!   (`scx_testkit::rat`), for every kind's form over plane and cylinder nets;
//! - the traced branches of SM0 truths (`scx_testkit::ssi_truth`) lie on both surfaces
//!   within their certificates, and every truth sample lies near a traced chord;
//! - a coincident patch (all-zero field) is told apart from a coplanar neighbour beside it
//!   and from a parallel plane just beyond the coincidence, and agrees with the closed forms;
//! - the answer is the same bits every run, and any budget that suffices gives it.

#![allow(clippy::unwrap_used, clippy::panic, clippy::float_cmp)]

use core::f64::consts::{FRAC_PI_2, TAU};
use std::sync::Arc;

use scx_algo::bernstein::Bernstein2;
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net as PointNet, NurbsSurface};
use scx_surface::{Closed, Cone, Cylinder, Plane, Sphere, Surface, Torus};
use scx_testkit::rat::Rat;
use scx_testkit::ssi_truth::{
    Surf, Truth, cylinders_parallel, cylinders_perpendicular, sphere_sphere, tiny_loop,
    torus_plane_parallel, viviani,
};

use super::{nurbs_sphere_and_plane, tpipe};
use crate::SsiError;
use crate::analytic::{self, Intersection, Overlap};
use crate::general::implicit::Implicit;
use crate::general::net::Net;
use crate::general::{NodeKind, OnSurface, SharedRegion, Traced, intersect};

/// The accuracy the traces run at: coarse, so a debug run stays quick.
const ACC: f64 = 1e-6;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn acc() -> [Accuracy; 2] {
    let a = Accuracy::new(mm(ACC)).unwrap();
    [a, a]
}

fn res() -> Resolution {
    Resolution::new(mm(1e-9)).unwrap()
}

/// The coincidence of `acc()` at `res()`: the bound the traces are asked for.
fn zone() -> Length {
    scx_num::units::coincident(res(), acc()[0], acc()[1])
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    let [ox, oy, oz] = o;
    let [zx, zy, zz] = z;
    let [xx, xy, xz] = x;
    Frame::new(
        Point3::new(ox, oy, oz),
        Vec3::new(zx, zy, zz),
        Vec3::new(xx, xy, xz),
    )
    .unwrap()
}

/// A frame turned off every axis: `z` along `(1, 2, 2) / 3`, `x` along `(2, 1, -2) / 3`.
fn tilted(o: [f64; 3]) -> Frame {
    let t = 1.0 / 3.0;
    frame(o, [t, 2.0 * t, 2.0 * t], [2.0 * t, t, -2.0 * t])
}

fn rect(u0: f64, v0: f64, u1: f64, v1: f64) -> Extent2d {
    Extent2d::from_bounds(u0, v0, u1, v1).unwrap()
}

fn nurbs(s: &Surface, e: Extent2d) -> (Surface, Extent2d) {
    (Surface::Nurbs(Arc::new(s.to_nurbs(&e).unwrap())), e)
}

fn trace(pair: &[(Surface, Extent2d); 2], budget: &mut Budget) -> Result<Traced, SsiError> {
    let [(a, ae), (b, be)] = pair;
    intersect(a, ae, b, be, acc(), res(), zone(), budget, &Stop::new())
}

fn p3(p: [f64; 3]) -> Point3 {
    let [x, y, z] = p;
    Point3::new(x, y, z)
}

fn dist(a: Point3, b: Point3) -> f64 {
    (a - b).length()
}

fn point_segment(p: Point3, a: Point3, b: Point3) -> f64 {
    let ab = b - a;
    let l2 = ab.dot(ab);
    let t = if l2 > 0.0 {
        ((p - a).dot(ab) / l2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    dist(p, a + ab * t)
}

// --- the Bernstein field against exact rationals ----------------------------------------

fn rat(x: f64) -> Rat {
    Rat::from_f64(x).unwrap()
}

/// `sum c_i B_i(t)` exactly (de Casteljau in rationals).
fn casteljau(c: &[Rat], t: &Rat) -> Rat {
    let one_minus = &Rat::one() - t;
    let mut c = c.to_vec();
    for k in (1..c.len()).rev() {
        for i in 0..k {
            c[i] = &(&c[i] * &one_minus) + &(&c[i + 1] * t);
        }
    }
    c.swap_remove(0)
}

/// A tensor polynomial's value at `(s, t)`, exactly: its coefficients `c[i (dv + 1) + j]`
/// read as exact rationals.
fn exact_value(f: &Bernstein2, s: &Rat, t: &Rat) -> Rat {
    let (_, dv) = f.degrees();
    let rows: Vec<Rat> = f
        .coefficients()
        .chunks(dv + 1)
        .map(|row| casteljau(&row.iter().map(|&x| rat(x)).collect::<Vec<_>>(), t))
        .collect();
    casteljau(&rows, s)
}

/// The kinds' shapes, as the reference reads them.
#[derive(Clone, Copy)]
enum Shape {
    Plane,
    Cylinder(f64),
    Cone(f64, f64),
    Sphere(f64),
    Torus(f64, f64),
}

/// `W^k f0(M (H - O W) / W)` at `(s, t)` over `net`, in exact rationals from the stored
/// doubles: the frame's axes (z times the sense), its origin and the shape's constants.
fn exact_field(net: &Net, f: &Frame, sign: f64, shape: Shape, s: &Rat, t: &Rat) -> Rat {
    let w = exact_value(&net.w, s, t);
    let o = f.origin();
    let d: Vec<Rat> = net
        .h
        .iter()
        .zip([o.x, o.y, o.z])
        .map(|(h, o)| &exact_value(h, s, t) - &(&rat(o) * &w))
        .collect();
    let (x, y, z) = (*f.x(), *f.y(), *f.z() * sign);
    let local = |m: Vec3| &(&(&rat(m.x) * &d[0]) + &(&rat(m.y) * &d[1])) + &(&rat(m.z) * &d[2]);
    let (lx, ly, lz) = (local(x), local(y), local(z));
    let sq = |a: &Rat| a * a;
    let radial = &sq(&lx) + &sq(&ly);
    let w2 = sq(&w);
    match shape {
        Shape::Plane => lz,
        Shape::Cylinder(r) => &radial - &(&sq(&rat(r)) * &w2),
        Shape::Cone(r, k) => &radial - &sq(&(&(&rat(r) * &w) + &(&rat(k) * &lz))),
        Shape::Sphere(r) => &(&radial + &sq(&lz)) - &(&sq(&rat(r)) * &w2),
        Shape::Torus(big, small) => {
            let c = &sq(&rat(big)) - &sq(&rat(small));
            let s = &(&radial + &sq(&lz)) + &(&c * &w2);
            let four = &rat(4.0) * &sq(&rat(big));
            &sq(&s) - &(&(&four * &radial) * &w2)
        }
    }
}

/// Every kind's form, in a tilted frame and both senses, over a tilted plane's net and a
/// cylinder's quarter-arc net: at 25 dyadic `(s, t)` the computed field is within its
/// bound of the exact one, and the bound is not vacuous.
#[test]
fn the_field_is_within_its_bound_of_the_exact_rationals() {
    let o = [0.25, -0.5, 0.75];
    let mut forms = Vec::new();
    for sense in [Sense::Forward, Sense::Reversed] {
        let sign = sense.sign();
        let f = tilted(o);
        forms.push((Surface::Plane(Plane::new(f)), f, 1.0, Shape::Plane));
        let c = Cylinder::new(f, mm(1.25), sense).unwrap();
        forms.push((Surface::Cylinder(c), f, sign, Shape::Cylinder(1.25)));
        let k = Cone::new(f, mm(0.75), 0.3, sense).unwrap();
        let slope = fmath::tan(0.3);
        forms.push((Surface::Cone(k), f, sign, Shape::Cone(0.75, slope)));
        let s = Sphere::new(f, mm(2.5), sense).unwrap();
        forms.push((Surface::Sphere(s), f, sign, Shape::Sphere(2.5)));
        let t = Torus::new(f, mm(3.0), mm(1.25), sense).unwrap();
        forms.push((Surface::Torus(t), f, sign, Shape::Torus(3.0, 1.25)));
    }
    let nets = [
        (
            Surface::Plane(Plane::new(frame(
                [0.5, 0.25, -1.0],
                [0.6, 0.0, 0.8],
                [0.0, 1.0, 0.0],
            ))),
            rect(-1.0, 0.5, 2.0, 3.0),
        ),
        (
            Surface::Cylinder(
                Cylinder::new(
                    frame([1.0, 0.0, 0.5], [0.0, 0.6, 0.8], [1.0, 0.0, 0.0]),
                    mm(2.0),
                    Sense::Forward,
                )
                .unwrap(),
            ),
            rect(0.25, -1.0, 2.0 * FRAC_PI_2 - 0.5, 2.0),
        ),
    ];
    let ts = [0.0, 0.25, 0.375, 0.8125, 1.0];
    for (ns, ne) in &nets {
        let net = Net::of(ns, ne).unwrap();
        for (fs, f, sign, shape) in &forms {
            let form = Implicit::of(fs).unwrap();
            let g = form.field(&net).unwrap();
            let size = g.f.max_abs_coefficient();
            assert!(g.err <= 1e-12 * size.max(1.0), "{} {size}", g.err);
            let bound = rat(g.err);
            for s in ts {
                for t in ts {
                    let (sr, tr) = (rat(s), rat(t));
                    let want = exact_field(&net, f, *sign, *shape, &sr, &tr);
                    let got = exact_value(&g.f, &sr, &tr);
                    let off = (&got - &want).abs();
                    assert!(off <= bound, "{} > {} at {s} {t}", off.to_f64(), g.err);
                }
            }
        }
    }
}

/// The public value and gradient over a box in space (row `BL7a`'s crossing test): at a
/// point on each kind's surface (tilted, both senses) the value is a rounding off zero; over
/// a small box about it the value holds the value at each corner and the gradient holds a
/// central difference of the value.
#[test]
fn the_value_and_gradient_over_a_box_hold_the_point_forms() {
    use scx_num::interval::Ivl;
    let f = tilted([0.25, -0.5, 0.75]);
    for sense in [Sense::Forward, Sense::Reversed] {
        let surfaces = [
            Surface::Plane(Plane::new(f)),
            Surface::Cylinder(Cylinder::new(f, mm(1.25), sense).unwrap()),
            Surface::Cone(Cone::new(f, mm(0.75), 0.3, sense).unwrap()),
            Surface::Sphere(Sphere::new(f, mm(2.5), sense).unwrap()),
            Surface::Torus(Torus::new(f, mm(3.0), mm(1.25), sense).unwrap()),
        ];
        for s in &surfaces {
            let form = Implicit::of(s).unwrap();
            let p = s.point(Point2::new(0.7, 0.4));
            let at = |q: Point3| Vec3::new(Ivl::from(q.x), Ivl::from(q.y), Ivl::from(q.z));
            let v = form.value(at(p));
            assert!(v.lo.abs().max(v.hi.abs()) <= 1e-12 * 100.0, "{s:?}: {v:?}");
            let r = 0.01;
            let bx = Vec3::new(
                Ivl::new(p.x - r, p.x + r),
                Ivl::new(p.y - r, p.y + r),
                Ivl::new(p.z - r, p.z + r),
            );
            let over = form.value(bx);
            for c in 0..8 {
                let pick = |bit: i32, x: f64| if c & (1 << bit) == 0 { x - r } else { x + r };
                let q = Point3::new(pick(0, p.x), pick(1, p.y), pick(2, p.z));
                let w = form.value(at(q));
                assert!(
                    over.lo <= w.lo && w.hi <= over.hi,
                    "{s:?}: {w:?} not in {over:?}"
                );
            }
            let g = form.grad(bx);
            let h = 1e-6;
            let axes = [
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
            ];
            for (i, e) in axes.into_iter().enumerate() {
                let d =
                    (form.value(at(p + e * h)).mid() - form.value(at(p - e * h)).mid()) / (2.0 * h);
                let gi = [g.x, g.y, g.z][i];
                assert!(
                    gi.lo - 1e-6 <= d && d <= gi.hi + 1e-6,
                    "{s:?} axis {i}: {d} not in {gi:?}"
                );
            }
        }
    }
}

// --- the SM0 truths ---------------------------------------------------------------------

/// A case: the pair, the two surfaces' distances, and points on the true curves.
struct Case {
    name: &'static str,
    pair: [(Surface, Extent2d); 2],
    surfs: [Surf; 2],
    samples: Vec<Point3>,
}

fn truth_case(
    name: &'static str,
    pair: [(Surface, Extent2d); 2],
    t: &Truth,
    keep: impl Fn(Point3) -> bool,
    to_pair: impl Fn([f64; 3]) -> [f64; 3],
) -> Case {
    Case {
        name,
        pair,
        surfs: [t.a, t.b],
        samples: t
            .curves
            .iter()
            .flat_map(|c| c.samples(400))
            .map(|p| p3(to_pair(p)))
            .filter(|&p| keep(p))
            .collect(),
    }
}

fn cases() -> Vec<Case> {
    let mut out = Vec::new();
    let z = |o: [f64; 3]| frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);

    // An analytic sphere of radius 3 against a NURBS plane at z = 1: the sphere's quadric.
    let sphere = Surface::Sphere(Sphere::new(z([0.0; 3]), mm(3.0), Sense::Forward).unwrap());
    let plane = Surface::Plane(Plane::new(z([0.0, 0.0, 1.0])));
    let r = 8.0_f64.sqrt();
    out.push(Case {
        name: "sphere vs nurbs plane",
        pair: [
            (sphere, rect(0.0, 0.0, 1.0, 1.0)),
            nurbs(&plane, rect(-5.0, -5.0, 5.0, 5.0)),
        ],
        surfs: [
            Surf::Sphere {
                centre: [0.0; 3],
                radius: 3.0,
            },
            Surf::Plane {
                point: [0.0, 0.0, 1.0],
                normal: [0.0, 0.0, 1.0],
            },
        ],
        samples: (0..400)
            .map(|i| {
                let (s, c) = fmath::sin_cos(TAU * f64::from(i) / 400.0);
                Point3::new(r * c, r * s, 1.0)
            })
            .collect(),
    });

    // A NURBS sphere against an analytic plane: the plane's form.
    let nsp = nurbs_sphere_and_plane();
    out.push(Case {
        name: "nurbs sphere vs plane",
        pair: nsp,
        surfs: [
            Surf::Sphere {
                centre: [0.0; 3],
                radius: 3.0,
            },
            Surf::Plane {
                point: [0.0, 0.0, 1.0],
                normal: [0.0, 0.0, 1.0],
            },
        ],
        samples: (0..400)
            .map(|i| {
                let (s, c) = fmath::sin_cos(TAU * f64::from(i) / 400.0);
                Point3::new(r * c, r * s, 1.0)
            })
            .collect(),
    });

    // The pin's tpipe: both analytic, no closed form. The truth's first cylinder (radius
    // 1.5, axis z) is the branch along y; its second (radius 2, axis x) the pipe along z:
    // truth (x, y, z) is tpipe (y, z, x), the surfaces given in tpipe's place. The branch
    // runs over y >= 0 only.
    let t = cylinders_perpendicular(1.5, 2.0, 0.0).unwrap();
    let mut case = truth_case("tpipe", tpipe(), &t, |p| p.y >= 0.0, |[x, y, z]| [y, z, x]);
    case.surfs = [
        Surf::Cylinder {
            point: [0.0; 3],
            axis: [0.0, 0.0, 1.0],
            radius: 2.0,
        },
        Surf::Cylinder {
            point: [0.0; 3],
            axis: [0.0, 1.0, 0.0],
            radius: 1.5,
        },
    ];
    out.push(case);

    // An analytic sphere against a NURBS sphere: one circle.
    let (c1, c2) = ([0.0; 3], [1.5, 0.5, 0.25]);
    let t = sphere_sphere(c1, 2.0, c2, 1.75).unwrap();
    let s1 = Surface::Sphere(Sphere::new(z(c1), mm(2.0), Sense::Forward).unwrap());
    let s2 = Surface::Sphere(Sphere::new(z(c2), mm(1.75), Sense::Forward).unwrap());
    out.push(truth_case(
        "sphere vs nurbs sphere",
        [
            (s1, rect(0.0, 0.0, 1.0, 1.0)),
            nurbs(&s2, rect(0.0, 0.0, 1.0, 1.0)),
        ],
        &t,
        |_| true,
        |p| p,
    ));

    // Parallel cylinders e = 1.2 apart, one a NURBS image: two lines.
    let t = cylinders_parallel(1.0, 1.0, 1.2, 2.0).unwrap();
    let c1 = Surface::Cylinder(Cylinder::new(z([0.0; 3]), mm(1.0), Sense::Forward).unwrap());
    let c2 = Surface::Cylinder(Cylinder::new(z([1.2, 0.0, 0.0]), mm(1.0), Sense::Forward).unwrap());
    out.push(truth_case(
        "cylinder vs nurbs cylinder",
        [
            (c1, rect(0.0, -2.0, TAU, 2.0)),
            nurbs(&c2, rect(0.0, -2.0, TAU, 2.0)),
        ],
        &t,
        |_| true,
        |p| p,
    ));

    // A torus against a NURBS plane parallel to its axis: two spiric ovals, the quartic form.
    let t = torus_plane_parallel(3.0, 1.0, 1.0).unwrap();
    let torus = Surface::Torus(Torus::new(z([0.0; 3]), mm(3.0), mm(1.0), Sense::Forward).unwrap());
    let plane = Surface::Plane(Plane::new(frame(
        [0.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [1.0, 0.0, 0.0],
    )));
    out.push(truth_case(
        "torus vs nurbs plane",
        [
            (torus, rect(0.0, 0.0, 1.0, 1.0)),
            nurbs(&plane, rect(-5.0, -2.0, 5.0, 2.0)),
        ],
        &t,
        |_| true,
        |p| p,
    ));
    out
}

/// Every branch's vertices lie on both surfaces within its certificate, its pcurves map
/// onto it within theirs, and every truth sample lies within the accuracy of a chord.
#[test]
fn the_field_path_traces_the_sm0_truths() {
    for case in cases() {
        let t = trace(&case.pair, &mut Budget::unlimited())
            .unwrap_or_else(|e| panic!("{}: {e:?}", case.name));
        assert!(
            t.nodes
                .iter()
                .all(|n| matches!(n.kind, NodeKind::Seam | NodeKind::Pole)),
            "{}",
            case.name
        );
        holds(&case, &t);
    }
}

/// The branches of `t` against the truth of `case`: on both surfaces within their
/// certificates, the pcurves within theirs, every truth sample within the accuracy of a
/// chord; no touch or coincident piece.
fn holds(case: &Case, t: &Traced) {
    assert!(!t.branches.is_empty(), "{}", case.name);
    assert!(
        t.touches.is_empty() && t.coincident.is_empty(),
        "{}",
        case.name
    );
    let mut chords = Vec::new();
    for b in &t.branches {
        let bound = b.certificate.curve.to_surfaces().mm();
        assert!(bound <= ACC, "{}: {bound}", case.name);
        let c = &b.curve;
        // A cubic through the vertices (a span may stay a chord): the vertices are at the
        // distinct knots; the curve is held at them and at each span's middle.
        assert_eq!(c.degree(), 3, "{}", case.name);
        let mut knots: Vec<f64> = c.knots().to_vec();
        knots.dedup();
        let mut at = Vec::new();
        for w in knots.windows(2) {
            at.push(w[0]);
            at.push(0.5 * (w[0] + w[1]));
        }
        at.extend(knots.last().copied());
        // The curve itself, 128 points a span (a chord's sag below the bar's rounding), for
        // the samples' distance.
        let mut pts: Vec<Point3> = Vec::new();
        for w in knots.windows(2) {
            for i in 0..128 {
                let t = w[0] + (w[1] - w[0]) * f64::from(i) / 128.0;
                pts.push(p3(c.point(t, Approach::Above).unwrap()));
            }
        }
        pts.extend(
            knots
                .last()
                .map(|&k| p3(c.point(k, Approach::Below).unwrap())),
        );
        for &k in &at {
            let p = p3(c.point(k, Approach::Above).unwrap());
            let r = case.surfs[0]
                .distance([p.x, p.y, p.z])
                .abs()
                .max(case.surfs[1].distance([p.x, p.y, p.z]).abs());
            assert!(r <= bound + 1e-12, "{}: {r} > {bound}", case.name);
            for (side, pc) in b.pcurves.iter().enumerate() {
                let on = case.pair[side].0.point(pc.point(k));
                let within = match b.certificate.on_surface[side] {
                    OnSurface::Exact => 1e-12,
                    OnSurface::Within(l) => l.mm(),
                };
                assert!(
                    dist(on, p) <= within + 1e-12,
                    "{} side {side}: {} > {within}",
                    case.name,
                    dist(on, p)
                );
            }
        }
        chords.push(pts);
    }
    let far = case
        .samples
        .iter()
        .map(|&s| {
            chords
                .iter()
                .flat_map(|pl| pl.windows(2).map(|w| point_segment(s, w[0], w[1])))
                .fold(f64::INFINITY, f64::min)
        })
        .fold(0.0, f64::max);
    assert!(
        far <= 2.0 * ACC,
        "{}: a truth sample {far} from the trace",
        case.name
    );
}

/// Two equal perpendicular cylinders with axes a hair apart (brep-bench's
/// `equal-cylinders-crossing-a-hair-apart`) at a Boolean's resolution and bar: the loop
/// crosses the first cylinder's seam twice, and each cut there lies on the chord it cuts,
/// so its branches keep the chord's bound and pass the bar (the cut placed on the surface
/// counted the sag twice: 5.018e-6 against 5e-6). The curve holds the exact cylinders
/// within its certificate, and every closed-form sample lies on the trace within the bar.
#[test]
fn a_seam_cut_keeps_its_chords_bound_at_a_booleans_bar() {
    let (r, e) = (3.5, 2e-4);
    let t = cylinders_perpendicular(r, r, e).unwrap();
    let a = Surface::Cylinder(
        Cylinder::new(
            frame([0.0, 0.0, -7.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            mm(r),
            Sense::Forward,
        )
        .unwrap(),
    );
    let b = Surface::Cylinder(
        Cylinder::new(
            frame([-7.0, e, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
            mm(r),
            Sense::Forward,
        )
        .unwrap(),
    );
    let ext = rect(0.0, 0.0, TAU * r, 14.0);
    let res = Resolution::new(mm(1e-5)).unwrap();
    let bar = res.approx().mm();
    let traced = intersect(
        &a,
        &ext,
        &b,
        &ext,
        [Accuracy::ZERO; 2],
        res,
        res.approx(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(
        traced.nodes.iter().any(|n| n.kind == NodeKind::Seam),
        "{traced:?}"
    );
    let mut pts = Vec::new();
    let mut lines: Vec<Vec<Point3>> = Vec::new();
    for br in &traced.branches {
        let bound = br.certificate.curve.to_surfaces().mm();
        assert!(bound <= bar, "{bound} > {bar}");
        let c = &br.curve;
        let mut knots: Vec<f64> = c.knots().to_vec();
        knots.dedup();
        for &k in &knots {
            let p = p3(c.point(k, Approach::Above).unwrap());
            let off =
                t.a.distance([p.x, p.y, p.z])
                    .abs()
                    .max(t.b.distance([p.x, p.y, p.z]).abs());
            assert!(off <= bound + 1e-12, "{off} > {bound}");
            pts.push(p);
        }
        // The curve itself, 16 chords to a knot span: far finer than its bend.
        let mut line = Vec::new();
        for w in knots.windows(2) {
            for i in 0..16 {
                let u = w[0] + (w[1] - w[0]) * f64::from(i) / 16.0;
                line.push(p3(c.point(u, Approach::Above).unwrap()));
            }
        }
        if let Some(&k) = knots.last() {
            line.push(p3(c.point(k, Approach::Below).unwrap()));
        }
        lines.push(line);
    }
    // Every closed-form sample lies on the trace within the bar, so no piece is missed.
    // The vertices need not be dense: QK3a spaces them by each arc's own bend, a chord
    // of up to a few millimetres where the loop is straight.
    let far = t
        .curves
        .iter()
        .flat_map(|cv| cv.samples(100))
        .map(|q| {
            lines
                .iter()
                .flat_map(|l| l.windows(2).map(|w| point_segment(p3(q), w[0], w[1])))
                .fold(f64::INFINITY, f64::min)
        })
        .fold(0.0, f64::max);
    assert!(far <= 2.0 * bar, "a truth sample {far} from the trace");
}

/// A flat patch that crosses both nappes of a cone's implicit form is traced on the cone's
/// own nappe, whichever way the cone opens and whichever way it runs along its frame (a
/// mirrored cone is the reversed kind). The check that drops the other nappe (#24728) must
/// not read the axis the wrong way and drop this one.
#[test]
fn a_cone_is_met_on_its_own_nappe_alone() {
    let patch = nurbs(&flat_x(1.0), rect(-5.0, -5.0, 5.0, 5.0));
    for sense in [Sense::Forward, Sense::Reversed] {
        for half in [0.7, -0.7] {
            let f = frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
            let c = Cone::new(f, mm(0.5), half, sense).unwrap();
            let pole = c.pole();
            // The way the surface runs from its apex.
            let up = half.signum() * sense.sign();
            let far = pole.v + 8.0 * half.signum();
            let e = rect(0.0, pole.v.min(far), 1.0, pole.v.max(far));
            let t = trace(
                &[patch.clone(), (Surface::Cone(c), e)],
                &mut Budget::unlimited(),
            )
            .unwrap();
            let mut pts = 0;
            for br in &t.branches {
                for &k in br.curve.knots() {
                    let p = p3(br.curve.point(k, Approach::Above).unwrap());
                    assert!((p.z - pole.point.z) * up > 1.0, "{sense:?} {half}: {p:?}");
                    pts += 1;
                }
            }
            assert!(pts > 2, "{sense:?} {half}: {t:?}");
        }
    }
}

/// The plane `x = at`.
fn flat_x(at: f64) -> Surface {
    Surface::Plane(Plane::new(frame(
        [at, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
    )))
}

// --- coincidence ------------------------------------------------------------------------

fn flat(o: [f64; 3]) -> Surface {
    Surface::Plane(Plane::new(frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])))
}

/// The closed forms' answer for the same two analytic planes.
fn closed(a: &Surface, ae: &Extent2d, b: &Surface, be: &Extent2d) -> Vec<Overlap> {
    match analytic::intersect(a, ae, b, be, acc(), res()) {
        Closed::Solved(Intersection::Coincident(o)) => o,
        Closed::Solved(Intersection::Empty) => Vec::new(),
        other => panic!("{other:?}"),
    }
}

/// The polygon's vertices, rounded to a picometre and sorted: equal as sets.
fn corners(p: &[Point2]) -> Vec<[i64; 2]> {
    #[allow(clippy::cast_possible_truncation)]
    let r = |x: f64| (x * 1e9).round() as i64;
    let mut v: Vec<[i64; 2]> = p.iter().map(|q| [r(q.x), r(q.y)]).collect();
    v.sort_unstable();
    v.dedup();
    v
}

/// A NURBS plane on an analytic one: overlapping, the overlap is coincident and no curve,
/// as the closed forms give it for two analytic planes; abutting along an edge, or beside
/// it with a gap, they agree with the closed forms too (a zero-width overlap or nothing).
#[test]
fn a_coincident_patch_is_told_from_a_coplanar_neighbour() {
    let a = flat([0.0; 3]);
    let ae = rect(-1.0, -1.0, 1.0, 1.0);
    for (name, be, area) in [
        ("overlapping", rect(0.0, 0.0, 2.0, 2.0), true),
        ("abutting", rect(1.0, -1.0, 2.0, 1.0), false),
        ("beside", rect(1.5, -1.0, 3.0, 1.0), false),
    ] {
        let want = closed(&a, &ae, &a, &be);
        let pair = [(a.clone(), ae), nurbs(&a, be)];
        let t = trace(&pair, &mut Budget::unlimited()).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        assert!(
            t.branches.is_empty() && t.touches.is_empty(),
            "{name}: {t:?}"
        );
        assert_eq!(t.coincident.len(), want.len(), "{name}: {t:?}");
        for (got, want) in t.coincident.iter().map(polygon).zip(&want) {
            assert_eq!(corners(&got.on_a), corners(&want.on_a), "{name}");
            assert_eq!(corners(&got.on_b), corners(&want.on_b), "{name}");
        }
        if area {
            assert_eq!(
                corners(&polygon(&t.coincident[0]).on_a),
                corners(&[
                    Point2::new(0.0, 0.0),
                    Point2::new(1.0, 0.0),
                    Point2::new(1.0, 1.0),
                    Point2::new(0.0, 1.0),
                ]),
                "{name}"
            );
        }
    }
}

/// The polygon of a region a plane and a NURBS share.
fn polygon(r: &SharedRegion) -> &Overlap {
    match r {
        SharedRegion::Polygon(o) => o,
        SharedRegion::InBothFaces(_) => panic!("{r:?}"),
    }
}

/// A NURBS plane parallel to an analytic one: half the accuracy off, one surface (the
/// whole overlap coincident); three times it off, apart (nothing).
#[test]
fn a_parallel_plane_is_coincident_only_within_the_accuracy() {
    let a = flat([0.0; 3]);
    let ae = rect(-1.0, -1.0, 1.0, 1.0);
    let be = rect(-2.0, -2.0, 2.0, 2.0);
    let near = [(a.clone(), ae), nurbs(&flat([0.0, 0.0, 0.5 * ACC]), be)];
    let t = trace(&near, &mut Budget::unlimited()).unwrap();
    assert_eq!(t.coincident.len(), 1, "{t:?}");
    assert!(t.branches.is_empty());
    let far = [(a, ae), nurbs(&flat([0.0, 0.0, 3.0 * ACC]), be)];
    assert!(trace(&far, &mut Budget::unlimited()).unwrap().is_empty());
}

/// A patch of two spans along u and three along v, in the frame `f`: over `v` in `[1, 2]` it
/// lies in the frame's plane, and beside it rises by `rise` at its far rows.
fn part_in_plane(f: &Frame, rise: [f64; 2]) -> (Surface, Extent2d) {
    let z = [rise[0], 0.0, 0.0, rise[1]];
    let mut points = Vec::new();
    for u in [0.0, 1.0, 2.0] {
        for (v, z) in [0.0, 1.0, 2.0, 3.0].into_iter().zip(z) {
            let p = f.to_affine().apply(Point3::new(u, v, z));
            points.push([p.x, p.y, p.z]);
        }
    }
    let n = NurbsSurface::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 3.0]).unwrap(),
        PointNet::new(3, 4, points).unwrap(),
        None,
    )
    .unwrap();
    (Surface::Nurbs(Arc::new(n)), rect(0.0, 0.0, 2.0, 3.0))
}

/// A strip of the patch in the plane is the coincident region, one part to a piece, whatever
/// lies beside it: its pieces' fields are rounding alone and are read as computed, as are the
/// edges they share with their neighbours ([`super::super::flat`]).
#[test]
fn a_strip_of_the_patch_in_the_plane_is_the_region() {
    let axes = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    for f in [axes, tilted([0.3, -0.7, 1.1])] {
        for rise in [[1.0, 1.0], [1.0, -1.0], [-0.5, -1.0]] {
            let plane = (Surface::Plane(Plane::new(f)), rect(-9.0, -9.0, 9.0, 9.0));
            let t = trace(&[plane, part_in_plane(&f, rise)], &mut Budget::unlimited())
                .unwrap_or_else(|e| panic!("{rise:?}: {e:?}"));
            let got: Vec<_> = t
                .coincident
                .iter()
                .map(|o| corners(&polygon(o).on_b))
                .collect();
            let piece = |u: f64| {
                let at = [(u, 1.0), (u + 1.0, 1.0), (u + 1.0, 2.0), (u, 2.0)];
                corners(&at.map(|(u, v)| Point2::new(u, v)))
            };
            assert_eq!(got, [piece(0.0), piece(1.0)], "{rise:?}");
        }
    }
}

// --- a patch beside the plane's extent --------------------------------------------------

/// A one-span patch in the plane `z = 0` with control points `rows[i][j]` (`i` along u) and
/// their weights, over `[0, 1]^2`.
fn in_plane<const M: usize>(rows: &[[[f64; 2]; M]], w: Option<Vec<f64>>) -> (Surface, Extent2d) {
    let knots = |n: usize| {
        let mut k = vec![0.0; n];
        k.resize(2 * n, 1.0);
        KnotVector::new(n - 1, k).unwrap()
    };
    let pts = rows.iter().flatten().map(|&[x, y]| [x, y, 0.0]).collect();
    let n = NurbsSurface::new(
        knots(rows.len()),
        knots(M),
        PointNet::new(rows.len(), M, pts).unwrap(),
        w.map(|w| PointNet::new(rows.len(), M, w).unwrap()),
    )
    .unwrap();
    (Surface::Nurbs(Arc::new(n)), rect(0.0, 0.0, 1.0, 1.0))
}

/// The coincident parts of the plane over `[-1, 1]^2` and the patch, each as the plane's
/// uv and the patch's, the same in both operand orders; `None` where both orders refuse.
fn parts(patch: &(Surface, Extent2d)) -> Option<Vec<[Vec<Point2>; 2]>> {
    let plane = (flat([0.0; 3]), rect(-1.0, -1.0, 1.0, 1.0));
    let run = |pair: [(Surface, Extent2d); 2]| match trace(&pair, &mut Budget::unlimited()) {
        Ok(t) => {
            assert!(t.branches.is_empty() && t.touches.is_empty(), "{t:?}");
            Some(
                t.coincident
                    .iter()
                    .map(|o| polygon(o).clone())
                    .collect::<Vec<_>>(),
            )
        }
        Err(SsiError::Unresolved { .. }) => None,
        Err(e) => panic!("{e:?}"),
    };
    let ab = run([plane.clone(), patch.clone()]);
    let ba = run([patch.clone(), plane]);
    let ab = ab.map(|v| v.into_iter().map(|o| [o.on_a, o.on_b]).collect::<Vec<_>>());
    let ba = ba.map(|v| v.into_iter().map(|o| [o.on_b, o.on_a]).collect::<Vec<_>>());
    assert_eq!(ab, ba, "the operand order");
    if let Some(v) = &ab {
        for [on_plane, on_patch] in v {
            assert_eq!(on_plane.len(), on_patch.len());
            for (p, q) in on_plane.iter().zip(on_patch) {
                let d = dist(Point3::new(p.x, p.y, 0.0), patch.0.point(*q));
                assert!(d <= zone().mm(), "{p:?} {q:?}: {d}");
            }
        }
    }
    ab
}

/// The quadrilateral with a side on `y = y0` from `x0` to `x1` and the other from `far[0]`
/// to `far[1]`, not affine in its uv.
fn quad(
    y0: f64,
    [x0, x1]: [f64; 2],
    far: [[f64; 2]; 2],
    w: Option<Vec<f64>>,
) -> (Surface, Extent2d) {
    let [f0, f1] = far;
    in_plane(&[[[x0, y0], f0], [[x1, y0], f1]], w)
}

const FAR: [[f64; 2]; 2] = [[-0.2, 2.0], [0.3, 2.2]];

fn one(v: Option<Vec<[Vec<Point2>; 2]>>) -> [Vec<Point2>; 2] {
    let v = v.expect("answered");
    let [p] = v.as_slice() else {
        panic!("one part: {v:?}")
    };
    p.clone()
}

/// A patch not affine in its uv that touches a side of the plane's extent: one part of no
/// width over the stretch they share, cut at the extent's corner where it runs past it.
#[test]
fn a_patch_touching_a_side_is_a_part_of_no_width() {
    let [on, uv] = one(parts(&quad(1.0, [-0.5, 0.5], FAR, None)));
    assert_eq!(
        corners(&on),
        corners(&[Point2::new(-0.5, 1.0), Point2::new(0.5, 1.0)])
    );
    assert_eq!(
        corners(&uv),
        corners(&[Point2::new(0.0, 0.0), Point2::new(1.0, 0.0)])
    );
    let [on, uv] = one(parts(&quad(1.0, [0.5, 1.5], FAR, None)));
    assert_eq!(
        corners(&on),
        corners(&[Point2::new(0.5, 1.0), Point2::new(1.0, 1.0)])
    );
    assert_eq!(uv[0], Point2::new(0.0, 0.0));
    assert!((uv[1] - Point2::new(0.5, 0.0)).length() < 1e-6, "{uv:?}");
}

/// A patch that touches the side with one corner: one part of one vertex.
#[test]
fn a_patch_touching_at_a_corner_is_one_point() {
    let kite = in_plane(&[[[0.0, 1.0], [-0.4, 2.0]], [[0.4, 2.1], [0.0, 3.0]]], None);
    let [on, uv] = one(parts(&kite));
    assert_eq!(corners(&on), corners(&[Point2::new(0.0, 1.0)]));
    assert_eq!(corners(&uv), corners(&[Point2::new(0.0, 0.0)]));
}

/// The slack is the coincidence in the plane's uv: a gap under it is a touch and one over it
/// nothing; a reach into the extent under it is a touch, and over it an overlap with width,
/// which a patch not affine in its uv shares in both faces (PF686; it was refused before).
#[test]
fn the_slack_tells_a_touch_from_a_gap_and_an_overlap() {
    let r = zone().mm();
    let at = |y: f64| parts(&quad(y, [-0.5, 0.5], FAR, None));
    assert_eq!(at(1.0 + 1.1 * r), Some(Vec::new()));
    assert_eq!(one(at(1.0 + 0.9 * r))[0].len(), 2);
    assert_eq!(one(at(1.0 - 0.9 * r))[0].len(), 2);
    let deeper = quad(1.0 - 1.1 * r, [-0.5, 0.5], FAR, None);
    let at = beside_region(&deeper, rect(-1.0, -1.0, 1.0, 1.0));
    assert!(at.iter().any(|[p, q]| q.y == 0.0 && p.y < 1.0), "{at:?}");
}

/// The patch within the slack of the side may run past the stretch of its own side by the
/// slack and no more: with far points 3.5 past it, 8 off the side is a touch and a hundredth
/// off it is refused.
#[test]
fn a_shallow_patch_that_spreads_along_the_side_is_refused() {
    let wide = |d: f64| {
        parts(&quad(
            1.0,
            [-0.5, 0.5],
            [[-4.0, 1.0 + d], [4.0, 1.0 + d]],
            None,
        ))
    };
    assert_eq!(one(wide(8.0))[0].len(), 2);
    for d in [1e-2, 1e-4, 1e-5] {
        assert_eq!(wide(d), None, "{d}");
    }
}

/// The stretch's bound carries the ratio of the weights: far points 0.3 past the side's ends
/// and 1 off it are a part with weights 1 and 2, and not with 1 and 8. The rim's own answer
/// then stands for the latter: the shared stretch as one curve, between its ends.
#[test]
fn uneven_weights_are_in_the_stretch() {
    let with = |w: f64| {
        let far = [[-0.8, 2.0], [0.8, 2.0]];
        quad(1.0, [-0.5, 0.5], far, Some(vec![1.0, w, 1.0, w]))
    };
    assert_eq!(one(parts(&with(2.0)))[0].len(), 2);
    let plane = (flat([0.0; 3]), rect(-1.0, -1.0, 1.0, 1.0));
    for pair in [[plane.clone(), with(8.0)], [with(8.0), plane]] {
        let t = trace(&pair, &mut Budget::unlimited()).unwrap();
        assert!(t.coincident.is_empty() && t.touches.is_empty());
        assert_eq!(t.branches.len(), 1);
        let pts = t.branches[0].curve.points();
        let (mut lo, mut hi) = (f64::MAX, f64::MIN);
        for &[x, y, z] in pts {
            assert!((y - 1.0).abs() <= ACC && z.abs() <= ACC, "{x} {y} {z}");
            (lo, hi) = (lo.min(x), hi.max(x));
        }
        assert!(
            (lo + 0.5).abs() <= ACC && (hi - 0.5).abs() <= ACC,
            "{lo} {hi}"
        );
    }
}

/// A weight that is not positive takes the patch out of its control points' hull: nothing is
/// read from them. (A `NurbsSurface` refuses such a weight, and `Net::of` one that comes from
/// the arithmetic, so the net is made by hand.)
#[test]
fn a_weight_not_positive_is_not_read_by_its_hull() {
    let (patch, uv) = quad(1.0, [-0.5, 0.5], FAR, None);
    let mut net = Net::of(&patch, &uv).unwrap();
    let plane = Implicit::of(&flat([0.0; 3])).unwrap();
    assert_eq!(plane.local_points(&net).unwrap().len(), 4);
    for w in [0.0, -0.1, f64::NAN] {
        net.w = Bernstein2::new(1, 1, vec![1.0, 1.0, 1.0, w]).unwrap_or_else(|_| panic!("{w}"));
        assert!(plane.local_points(&net).is_none(), "{w}");
    }
}

/// The points beside the region a patch in the plane `z = 0` shares with it over `fe`, each
/// on the plane and on the patch, the same bits in both operand orders.
fn beside_region(patch: &(Surface, Extent2d), fe: Extent2d) -> Vec<[Point2; 2]> {
    let plane = (flat([0.0; 3]), fe);
    let run = |pair: [(Surface, Extent2d); 2]| {
        let t = trace(&pair, &mut Budget::unlimited()).unwrap();
        assert!(t.branches.is_empty() && t.touches.is_empty(), "{t:?}");
        match t.coincident.as_slice() {
            [SharedRegion::InBothFaces(at)] => at.clone(),
            other => panic!("{other:?}"),
        }
    };
    let ab = run([plane.clone(), patch.clone()]);
    let ba: Vec<[Point2; 2]> = run([patch.clone(), plane])
        .into_iter()
        .map(|[a, b]| [b, a])
        .collect();
    assert_eq!(ab, ba, "the operand order");
    ab
}

/// A patch with a curved side that overlaps the extent with width lies in the plane over its
/// whole extent, so the two share every place inside both faces (PF686, the pin's
/// `coincide::boundary`): the answer names a point of each side that bounds the region, the
/// patch's bulged side (`v = 0`, inside the extent from `y = 0.5` to 1) and the extent's
/// side `y = 1` (across the patch from `x = -0.5` to 0.5), each within the slack. Before PF686 it was refused: its
/// overlap is no polygon.
#[test]
fn a_curved_patch_that_overlaps_shares_the_region_in_both_faces() {
    let bulged = in_plane(
        &[
            [[-0.5, 1.0], [-0.5, 2.0]],
            [[0.0, 0.0], [0.0, 2.0]],
            [[0.5, 1.0], [0.5, 2.0]],
        ],
        None,
    );
    let fe = rect(-1.0, -1.0, 1.0, 1.0);
    let at = beside_region(&bulged, fe);
    let (patch, ne) = &bulged;
    let plane = flat([0.0; 3]);
    let on_side = |q: Point2, e: &Extent2d| {
        [
            q.x - e.x_min(),
            e.x_max() - q.x,
            q.y - e.y_min(),
            e.y_max() - q.y,
        ]
        .iter()
        .any(|d| d.abs() <= 2.0 * zone().mm())
    };
    for &[on_plane, on_patch] in &at {
        assert!(fe.contains_point(on_plane, 1e-12) && ne.contains_point(on_patch, 1e-12));
        assert!(
            dist(plane.point(on_plane), patch.point(on_patch)) <= ACC,
            "{at:?}"
        );
        assert!(on_side(on_plane, &fe) || on_side(on_patch, ne), "{at:?}");
    }
    // The bulged side, at its middle sample, and the extent's side `y = 1` inside the patch
    // (within the slack of it, where a lattice line leaves the extent).
    let bulge = at
        .iter()
        .any(|[p, q]| q.y == 0.0 && (p.y - 0.5).abs() <= 1e-9);
    let top = at
        .iter()
        .any(|[p, _]| (p.y - 1.0).abs() <= 2.0 * zone().mm() && p.x.abs() < 0.5);
    assert!(bulge && top, "{at:?}");
}

/// The same patch clear of the extent by 0.3, where the hull of its control points still
/// reaches into it: no side's samples lie inside the other extent, so nothing is claimed and
/// the pair keeps its refusal (as before PF686).
#[test]
fn a_curved_patch_clear_of_an_extent_its_hull_reaches_is_still_refused() {
    let bulged = in_plane(
        &[
            [[-0.5, 1.0], [-0.5, 2.0]],
            [[0.0, 0.0], [0.0, 2.0]],
            [[0.5, 1.0], [0.5, 2.0]],
        ],
        None,
    );
    let plane = (flat([0.0; 3]), rect(-1.0, -1.0, 1.0, 0.2));
    for pair in [
        [plane.clone(), bulged.clone()],
        [bulged.clone(), plane.clone()],
    ] {
        let r = trace(&pair, &mut Budget::unlimited());
        assert!(matches!(r, Err(SsiError::Unresolved { .. })), "{r:?}");
    }
}

// --- the rim ----------------------------------------------------------------------------

/// A plane through the edge `u = 0` of a NURBS plane: the curve runs along the rim, where
/// the grid's signs cannot see it, and is answered as that edge (research 73 §34): one
/// branch from the corner `(0, 0)` to `(0, 2)`, every point on the wall within the
/// tolerance. The same plane a little inside crosses the patch and is traced. (Before `SM6e`
/// this pair was refused, research 73 §19; the refusal is replaced on purpose.)
#[test]
fn a_curve_along_the_rim_is_answered_as_the_edge() {
    let wall = |x: f64| {
        Surface::Plane(Plane::new(frame(
            [x, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
        )))
    };
    let be = rect(0.0, 0.0, 2.0, 2.0);
    let we = rect(-1.0, -1.0, 3.0, 3.0);
    let on = [(wall(0.0), we), nurbs(&flat([0.0; 3]), be)];
    let t = trace(&on, &mut Budget::unlimited()).unwrap();
    assert_eq!(t.branches.len(), 1, "{t:?}");
    let pts: Vec<Point3> = t.branches[0]
        .curve
        .points()
        .iter()
        .map(|&p| p3(p))
        .collect();
    assert!(
        pts.iter().all(|p| p.x.abs() <= ACC && p.z.abs() <= ACC),
        "{pts:?}"
    );
    let ys: Vec<f64> = pts.iter().map(|p| p.y).collect();
    let (lo, hi) = ys
        .iter()
        .fold((f64::MAX, f64::MIN), |(a, b), &y| (a.min(y), b.max(y)));
    assert!(lo.abs() <= ACC && (hi - 2.0).abs() <= ACC, "{lo} {hi}");
    let inside = [(wall(1e-3), we), nurbs(&flat([0.0; 3]), be)];
    let t = trace(&inside, &mut Budget::unlimited()).unwrap();
    assert_eq!(t.branches.len(), 1, "{t:?}");
}

/// A wall through the corner `(0, 0)` of a NURBS plane at a small angle to its edge
/// `u = 0`: the curve leaves the rim by a few tolerances at the far end, so it is not the
/// edge. Whatever squares near the corner answer as the rim, the result is never the
/// edge alone and never empty: one branch on the wall, or a refusal.
#[test]
fn a_wall_at_a_small_angle_to_the_rim_is_not_answered_as_the_edge() {
    let be = rect(0.0, 0.0, 2.0, 2.0);
    let we = rect(-1.0, -1.0, 3.0, 3.0);
    // The wall is `x = a y`: four tolerances off the edge at `y = 2`.
    let a = 2.0 * ACC;
    let wall = Surface::Plane(Plane::new(frame([0.0; 3], [1.0, -a, 0.0], [a, 1.0, 0.0])));
    let pair = [(wall, we), nurbs(&flat([0.0; 3]), be)];
    match trace(&pair, &mut Budget::unlimited()) {
        Err(SsiError::Unresolved { .. }) => {}
        Ok(t) => {
            assert_eq!(t.branches.len(), 1, "{t:?}");
            let pts: Vec<Point3> = t.branches[0]
                .curve
                .points()
                .iter()
                .map(|&p| p3(p))
                .collect();
            assert!(pts.iter().all(|p| (p.x - a * p.y).abs() <= ACC), "{pts:?}");
        }
        Err(other) => panic!("{other:?}"),
    }
}

// --- determinism ------------------------------------------------------------------------

/// Two runs give the same bits; the budget the first used gives them again, and one less
/// is exhausted, not a different answer.
#[test]
fn the_field_answer_is_the_same_bits_under_any_budget_that_suffices() {
    let cases = cases();
    for case in cases
        .iter()
        .filter(|c| c.name.starts_with("sphere vs nurbs plane"))
    {
        let mut b = Budget::unlimited();
        let first = trace(&case.pair, &mut b).unwrap();
        let used = b.used();
        assert_eq!(trace(&case.pair, &mut Budget::unlimited()).unwrap(), first);
        assert_eq!(trace(&case.pair, &mut Budget::new(used)).unwrap(), first);
        let short = trace(&case.pair, &mut Budget::new(used - 1)).unwrap_err();
        assert!(
            matches!(short, SsiError::Budget(Exhausted { .. })),
            "{short:?}"
        );
    }
}

/// A plane through a NURBS torus's equators, which lie on knot lines: each circle is traced
/// once, by the piece on whichever side the grid's signs see it. Over the whole torus the
/// outer circle lies on the rims `v = 0` and `v = 1` (one seam, not marked periodic in the
/// NURBS form): it is answered as the rim once, its copy on the high side dropped (research
/// 73 §34), so the answer is the two circles. (Before `SM6e` the whole torus was refused.)
#[test]
fn a_curve_along_a_knot_line_is_traced_once() {
    let torus = Surface::Torus(
        Torus::new(
            frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            mm(3.0),
            mm(1.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let plane = (flat([0.0; 3]), rect(-5.0, -5.0, 5.0, 5.0));
    for (v0, v1) in [(0.25, 0.75), (-0.25, 0.25), (0.3, 0.7), (-0.2, 0.3)] {
        let pair = [plane.clone(), nurbs(&torus, rect(0.0, v0, 1.0, v1))];
        let t = trace(&pair, &mut Budget::unlimited()).unwrap();
        assert_eq!(t.branches.len(), 1, "v in [{v0}, {v1}]: {t:?}");
    }
    let whole = [plane, nurbs(&torus, rect(0.0, 0.0, 1.0, 1.0))];
    let t = trace(&whole, &mut Budget::unlimited()).unwrap();
    let radii: Vec<f64> = t
        .branches
        .iter()
        .map(|b| {
            let p = p3(b.curve.points()[0]);
            fmath::hypot(p.x, p.y)
        })
        .collect();
    assert_eq!(radii.len(), 2, "{t:?}");
    assert!(radii.iter().any(|r| (r - 4.0).abs() <= ACC), "{radii:?}");
    assert!(radii.iter().any(|r| (r - 2.0).abs() <= ACC), "{radii:?}");
}

// --- critical cells ---------------------------------------------------------------------

/// A named pair and its touch point.
type TouchCase = (&'static str, [(Surface, Extent2d); 2], Point3);

/// The SM0 truths with one touch each, by the field path: an analytic sphere against a
/// NURBS sphere tangent outside it, a torus against a NURBS plane on its outer equator, and
/// a sphere against a NURBS plane at its pole.
fn touch_cases() -> Vec<TouchCase> {
    let z = |o: [f64; 3]| frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let mut out = Vec::new();

    let t = sphere_sphere([0.0; 3], 2.0, [3.75, 0.0, 0.0], 1.75).unwrap();
    let s1 = Surface::Sphere(Sphere::new(z([0.0; 3]), mm(2.0), Sense::Forward).unwrap());
    let s2 = Surface::Sphere(Sphere::new(z([3.75, 0.0, 0.0]), mm(1.75), Sense::Forward).unwrap());
    out.push((
        "spheres tangent",
        [
            (s1, rect(0.0, 0.0, 1.0, 1.0)),
            nurbs(&s2, rect(0.0, 0.0, 1.0, 1.0)),
        ],
        p3(t.touches[0]),
    ));

    let t = torus_plane_parallel(3.0, 1.0, 4.0).unwrap();
    let torus = Surface::Torus(Torus::new(z([0.0; 3]), mm(3.0), mm(1.0), Sense::Forward).unwrap());
    let plane = Surface::Plane(Plane::new(frame(
        [0.0, 4.0, 0.0],
        [0.0, 1.0, 0.0],
        [1.0, 0.0, 0.0],
    )));
    out.push((
        "torus on a plane",
        [
            (torus, rect(0.0, 0.0, 1.0, 1.0)),
            nurbs(&plane, rect(-5.0, -2.0, 5.0, 2.0)),
        ],
        p3(t.touches[0]),
    ));

    let t = tiny_loop(3.0, 0.0).unwrap();
    let sphere = Surface::Sphere(Sphere::new(z([0.0; 3]), mm(3.0), Sense::Forward).unwrap());
    let top = Surface::Plane(Plane::new(z([0.0, 0.0, 3.0])));
    out.push((
        "sphere on a plane",
        [
            (sphere, rect(0.0, 0.0, 1.0, 1.0)),
            nurbs(&top, rect(-2.0, -2.0, 2.5, 2.5)),
        ],
        p3(t.touches[0]),
    ));
    out
}

/// Each touch truth is one touch within the accuracy of the truth's point, its uv on both
/// sides on it, with no branch; either order of the operands gives the same point.
#[test]
fn the_field_path_answers_the_sm0_touches() {
    for (name, pair, at) in touch_cases() {
        let [(a, ae), (b, be)] = &pair;
        for swapped in [false, true] {
            let t = if swapped {
                intersect(
                    b,
                    be,
                    a,
                    ae,
                    acc(),
                    res(),
                    zone(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
            } else {
                trace(&pair, &mut Budget::unlimited())
            }
            .unwrap_or_else(|e| panic!("{name}: {e:?}"));
            assert!(t.branches.is_empty() && t.nodes.is_empty(), "{name}: {t:?}");
            assert_eq!(t.touches.len(), 1, "{name}: {:?}", t.touches);
            let touch = &t.touches[0];
            assert!(dist(touch.point, at) <= ACC, "{name}: {:?}", touch.point);
            let sides = if swapped { [b, a] } else { [a, b] };
            for (s, uv) in sides.iter().zip(touch.uv) {
                assert!(dist(s.point(uv), touch.point) <= ACC, "{name}");
            }
        }
    }
}

/// Spheres a gap apart: within the coincidence a touch at the gap, past it nothing.
#[test]
fn a_gap_within_the_coincidence_is_a_touch_and_past_it_nothing() {
    let z = |o: [f64; 3]| frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    for (gap, touches) in [(1e-7, 1), (1e-5, 0)] {
        let s1 = Surface::Sphere(Sphere::new(z([0.0; 3]), mm(2.0), Sense::Forward).unwrap());
        let c = 3.75 + gap;
        let s2 = Surface::Sphere(Sphere::new(z([c, 0.0, 0.0]), mm(1.75), Sense::Forward).unwrap());
        let pair = [
            (s1, rect(0.0, 0.0, 1.0, 1.0)),
            nurbs(&s2, rect(0.0, 0.0, 1.0, 1.0)),
        ];
        let t = trace(&pair, &mut Budget::unlimited()).unwrap_or_else(|e| panic!("{gap}: {e:?}"));
        assert!(t.branches.is_empty(), "{gap}");
        assert_eq!(t.touches.len(), touches, "{gap}: {:?}", t.touches);
        if let Some(p) = t.touches.first() {
            assert!(
                dist(p.point, Point3::new(2.0, 0.0, 0.0)) <= ACC,
                "{gap}: {:?}",
                p.point
            );
        }
    }
}

/// A loop wider than the accuracy where the surfaces run within the coincidence: a sphere
/// against a NURBS plane cutting a cap `1.6e-9` deep, a circle about `9.8e-5` across. Its
/// lens is no deeper than the coincidence, so it is a touch at the cap's middle, as the
/// closed forms answer it (04 11-30, SS4 thin lens); the same cap twice as deep as the
/// coincidence is a loop, traced.
#[test]
fn a_loop_within_the_coincidence_is_a_touch_and_one_past_it_is_traced() {
    let z = |o: [f64; 3]| frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let tol = zone().mm();
    for delta in [1.6e-9, 2.0 * tol] {
        let t = tiny_loop(3.0, delta).unwrap();
        let sphere = Surface::Sphere(Sphere::new(z([0.0; 3]), mm(3.0), Sense::Forward).unwrap());
        let top = Surface::Plane(Plane::new(z([0.0, 0.0, 3.0 - delta])));
        let case = truth_case(
            "tiny loop",
            [
                (sphere, rect(0.0, 0.0, 1.0, 1.0)),
                nurbs(&top, rect(-2.0, -2.0, 2.5, 2.5)),
            ],
            &t,
            |_| true,
            |p| p,
        );
        let traced =
            trace(&case.pair, &mut Budget::unlimited()).unwrap_or_else(|e| panic!("{e:?}"));
        if delta < tol {
            assert!(traced.branches.is_empty(), "{delta}: {traced:?}");
            assert_eq!(traced.touches.len(), 1, "{delta}: {traced:?}");
            let at = traced.touches.first().map(|t| t.point).unwrap();
            assert!(dist(at, p3([0.0, 0.0, 3.0])) <= tol, "{delta}: {at:?}");
        } else {
            assert_eq!(traced.branches.len(), 1, "{delta}: {traced:?}");
            holds(&case, &traced);
        }
    }
}

// --- nodes ------------------------------------------------------------------------------

/// The SM0 figure eights, each with its node: Viviani's curve (an analytic sphere and a
/// NURBS cylinder tangent to it at the node; the curve passes through the sphere's poles
/// too) and the torus's spiric figure eight (a plane at `big - small` from its axis and a
/// NURBS torus).
fn node_cases() -> Vec<(Case, Point3)> {
    let mut out = Vec::new();
    let t = viviani(1.0).unwrap();
    // Seams away from the node at (2, 0, 0).
    let sphere = Surface::Sphere(
        Sphere::new(
            frame([0.0; 3], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]),
            mm(2.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let cyl = Surface::Cylinder(
        Cylinder::new(
            frame([1.0, 0.0, 0.0], [0.0, 0.0, 1.0], [-1.0, 0.0, 0.0]),
            mm(1.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    out.push((
        truth_case(
            "viviani",
            [
                (sphere, rect(0.0, 0.0, 1.0, 1.0)),
                nurbs(&cyl, rect(0.0, -2.5, TAU, 2.5)),
            ],
            &t,
            |_| true,
            |p| p,
        ),
        p3(t.nodes[0].point),
    ));
    let t = torus_plane_parallel(3.0, 1.0, 2.0).unwrap();
    let torus = Surface::Torus(
        Torus::new(
            frame([0.0; 3], [0.0, 0.0, 1.0], [0.0, -1.0, 0.0]),
            mm(3.0),
            mm(1.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let plane = Surface::Plane(Plane::new(frame(
        [0.0, 2.0, 0.0],
        [0.0, 1.0, 0.0],
        [1.0, 0.0, 0.0],
    )));
    out.push((
        truth_case(
            "torus figure eight",
            [
                (plane, rect(-5.0, -2.0, 5.0, 2.0)),
                nurbs(&torus, rect(0.0, 0.0, 1.0, 1.0)),
            ],
            &t,
            |_| true,
            |p| p,
        ),
        p3(t.nodes[0].point),
    ));
    // The same with the node inside a piece: the torus turned so that the node is at
    // `u = 0.6`, and cut to `v` in [0.15, 0.9] so that its arcs are not split at the inner
    // equator.
    let (c, s) = fmath::sin_cos(0.6 * TAU);
    let torus = Surface::Torus(
        Torus::new(
            frame([0.0; 3], [0.0, 0.0, 1.0], [c, s, 0.0]),
            mm(3.0),
            mm(1.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let plane = Surface::Plane(Plane::new(frame(
        [0.0, 2.0, 0.0],
        [0.0, 1.0, 0.0],
        [1.0, 0.0, 0.0],
    )));
    let tube = |p: Point3| {
        let a = fmath::atan2(p.z, fmath::hypot(p.x, p.y) - 3.0) / TAU;
        a.rem_euclid(1.0)
    };
    out.push((
        truth_case(
            "torus figure eight, node inside a piece",
            [
                (plane, rect(-5.0, -2.0, 5.0, 2.0)),
                nurbs(&torus, rect(0.0, 0.15, 1.0, 0.9)),
            ],
            &t,
            |p| (0.15..=0.9).contains(&tube(p)),
            |p| p,
        ),
        p3(t.nodes[0].point),
    ));
    out
}

/// A figure eight is traced with a crossing node at its node, the branches meeting there
/// and holding to the truth as any branch does; or it is refused as unresolved at the node.
/// All three are refused for now (73 §26): `g`'s rounding is fixed while its signal near a
/// node shrinks as the square of the distance, so the saddle cells within reach of the
/// rounding span more than the coincidence (2.7e-6 for Viviani's, 1.2e-6 for the torus's
/// inside a piece); the torus's at the common corner of four pieces is refused where the
/// pieces' node ends are matched.
#[test]
fn the_field_path_answers_the_sm0_nodes_or_refuses_at_the_node() {
    for (case, at) in node_cases() {
        let t = match trace(&case.pair, &mut Budget::unlimited()) {
            Ok(t) => t,
            Err(SsiError::Unresolved { at: p, .. }) => {
                assert!(dist(p, at) <= 1e-5, "{}: refused at {p:?}", case.name);
                continue;
            }
            Err(e) => panic!("{}: {e:?}", case.name),
        };
        let crossings: Vec<_> = t
            .nodes
            .iter()
            .filter(|n| matches!(n.kind, NodeKind::Crossing))
            .collect();
        assert_eq!(crossings.len(), 1, "{}: {:?}", case.name, t.nodes);
        assert!(
            dist(crossings[0].point, at) <= ACC,
            "{}: {:?}",
            case.name,
            crossings[0].point
        );
        holds(&case, &t);
    }
}

/// A plane touching a torus's outside where its box's seam rim runs (`u = 0`, `v = 0`)
/// or at `u = 1/4` on the rim `v = 0`: the touch is certified as one isolated point at
/// the truth, in both operand orders and at two resolutions, with no branch. Before
/// `SM9c` the corner square stalled along the rim (73 §32): the critical test ran after the
/// rim check, and a rim edge strictly signed but within the coincidence was taken for a
/// curve along it.
#[test]
fn a_touch_on_a_seam_rim_is_certified() {
    let z = |o: [f64; 3]| frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    for (big, small) in [(3.0, 1.0), (5.0, 1.5)] {
        let d = big + small;
        let torus =
            Surface::Torus(Torus::new(z([0.0; 3]), mm(big), mm(small), Sense::Forward).unwrap());
        let planes = [
            (
                Surface::Plane(Plane::new(frame(
                    [0.0, d, 0.0],
                    [0.0, 1.0, 0.0],
                    [1.0, 0.0, 0.0],
                ))),
                Point3::new(0.0, d, 0.0),
            ),
            (
                Surface::Plane(Plane::new(frame(
                    [d, 0.0, 0.0],
                    [1.0, 0.0, 0.0],
                    [0.0, 1.0, 0.0],
                ))),
                Point3::new(d, 0.0, 0.0),
            ),
        ];
        let pe = rect(-3.0, -3.0, 3.0, 3.0);
        let te = rect(0.0, 0.0, 1.0, 1.0);
        for (plane, at) in planes {
            for r in [1e-9, 1e-5] {
                let res = Resolution::new(mm(r)).unwrap();
                let a = Accuracy::new(mm(ACC)).unwrap();
                let zone = scx_num::units::coincident(res, a, a);
                for swapped in [false, true] {
                    let ((s0, e0), (s1, e1)) = if swapped {
                        ((&plane, &pe), (&torus, &te))
                    } else {
                        ((&torus, &te), (&plane, &pe))
                    };
                    let t = intersect(
                        s0,
                        e0,
                        s1,
                        e1,
                        [a, a],
                        res,
                        zone,
                        &mut Budget::unlimited(),
                        &Stop::new(),
                    )
                    .unwrap_or_else(|e| panic!("{big} {at:?} res {r} swapped {swapped}: {e:?}"));
                    let case = format!("{big} {at:?} res {r} swapped {swapped}");
                    assert!(
                        t.branches.is_empty(),
                        "{case}: {} branches",
                        t.branches.len()
                    );
                    assert_eq!(t.touches.len(), 1, "{case}: {:?}", t.touches);
                    assert!(
                        dist(t.touches[0].point, at) <= ACC,
                        "{case}: {:?}",
                        t.touches
                    );
                }
            }
        }
    }
}

/// `MR1f` (74 §85.2): a near-tangent pair moved a million away certifies as tightly as in
/// place, its curves moved by the same offset. Before the local frame the grazing pair's
/// bound grew from 3.2e-6 to 3.2e-5 and the equal pair's from 2.5e-6 to 3.4e-4, past
/// `Resolution::approx` (5e-6), and both were refused `Uncertified` far out.
#[test]
fn a_far_pair_certifies_as_in_place() {
    let res = Resolution::new(mm(1e-5)).unwrap();
    let off = 1.0e6;
    for (ra, rb, zc) in [(5.0, 5.0, 9.99), (3.5, 3.5, 2e-4)] {
        let run = |o: f64| {
            let a = Surface::Cylinder(
                Cylinder::new(
                    frame([o - 15.0, -o, o], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
                    mm(ra),
                    Sense::Forward,
                )
                .unwrap(),
            );
            let b = Surface::Cylinder(
                Cylinder::new(
                    frame([o, -o - 15.0, o + zc], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]),
                    mm(rb),
                    Sense::Forward,
                )
                .unwrap(),
            );
            let (ea, eb) = (
                rect(0.0, 0.0, TAU * ra, 30.0),
                rect(0.0, 0.0, TAU * rb, 30.0),
            );
            let mut budget = Budget::unlimited();
            intersect(
                &a,
                &ea,
                &b,
                &eb,
                [Accuracy::ZERO; 2],
                res,
                res.approx(),
                &mut budget,
                &Stop::new(),
            )
            .unwrap()
        };
        let (here, far) = (run(0.0), run(off));
        assert!(!here.branches.is_empty());
        assert_eq!(here.branches.len(), far.branches.len());
        for (h, f) in here.branches.iter().zip(&far.branches) {
            let (bh, bf) = (
                h.certificate.curve.to_surfaces().mm(),
                f.certificate.curve.to_surfaces().mm(),
            );
            assert!(bf <= res.approx().mm(), "far bound {bf:e}");
            assert!(bf <= 1.05 * bh, "far bound {bf:e} against {bh:e} in place");
            let d = h.curve.domain();
            for k in 0..=8 {
                let t = d.min() + d.length() * f64::from(k) / 8.0;
                let ph = Point3::from(h.curve.point(t, Approach::Above).unwrap());
                let pf = Point3::from(f.curve.point(t, Approach::Above).unwrap());
                let moved = Point3::new(pf.x - off, pf.y + off, pf.z - off);
                assert!(moved.distance(ph) <= bh + bf, "{moved:?} against {ph:?}");
            }
        }
    }
}

/// `MR1f` (74 §85.3): two crossed cylinders overlapping by `5e-6`, under the coincidence, meet
/// in one touch at the lens's deepest point wherever they are turned or placed. Turned, the
/// pieces' world boxes took in the narrow cylinder's axis, where its gradient vanishes, so
/// the lens's depth proof had no coincidence bound and the loop stayed traced (bench
/// `crossed-cylinders-a-hair-deep-united`, turned, mirrored and far).
#[test]
fn a_turned_hair_deep_crossing_is_one_touch() {
    let res = Resolution::new(mm(1e-5)).unwrap();
    let a = Surface::Cylinder(
        Cylinder::new(
            frame([-13.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
            mm(2.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let b = Surface::Cylinder(
        Cylinder::new(
            frame([0.0, -13.0, 7.499_995], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
            mm(5.5),
            Sense::Forward,
        )
        .unwrap(),
    );
    let (ea, eb) = (
        rect(0.0, 0.0, TAU * 2.0, 26.0),
        rect(0.0, 0.0, TAU * 5.5, 26.0),
    );
    let turn =
        Affine::rotation(Point3::new(1.0, -2.0, 3.0), Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let away = Affine::translation(Vec3::new(1.0e6, -1.0e6, 1.0e6));
    for maps in [vec![], vec![turn], vec![turn, away]] {
        let place = |s: &Surface| {
            maps.iter()
                .fold(s.clone(), |s, m| s.transformed(m).unwrap().0)
        };
        let (sa, sb) = (place(&a), place(&b));
        let mut budget = Budget::unlimited();
        let t = intersect(
            &sa,
            &ea,
            &sb,
            &eb,
            [Accuracy::ZERO; 2],
            res,
            res.approx(),
            &mut budget,
            &Stop::new(),
        )
        .unwrap();
        assert!(t.branches.is_empty(), "{} branches", t.branches.len());
        assert_eq!(t.touches.len(), 1);
        let want = maps
            .iter()
            .fold(Point3::new(0.0, 0.0, 2.0 - 2.5e-6), |p, m| m.apply(p));
        let got = t.touches.first().unwrap().point;
        assert!(
            got.distance(want) <= res.zone().mm(),
            "{got:?} against {want:?}"
        );
    }
}

/// `MR1p` (research 74, seam loops): a plane `4e-11` inside a torus's outer equator cuts a real
/// loop about `3e-5` across, below the coincidence, so the pair is one touch at the
/// equator's point. Where the torus's seams pass through that point they cut the loop into
/// two or four chains, which the lens proof joins across the seams; the answer is the same
/// as where no seam cuts it, in place and turned a million out.
#[test]
fn a_shallow_loop_cut_by_the_seams_is_one_touch() {
    let res = Resolution::new(mm(1e-5)).unwrap();
    let plane = Surface::Plane(Plane::new(frame(
        [13.0 - 4e-11, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
    )));
    let pe = rect(-13.0, -1.0, 13.0, 1.0);
    let torus = |x: [f64; 3]| {
        Surface::Torus(
            Torus::new(
                frame([0.0; 3], [0.0, 0.0, 1.0], x),
                mm(10.0),
                mm(3.0),
                Sense::Forward,
            )
            .unwrap(),
        )
    };
    // Both seams through the touch, `u`'s only, and neither.
    let cases = [
        (torus([1.0, 0.0, 0.0]), rect(0.0, 0.0, 1.0, 1.0)),
        (torus([1.0, 0.0, 0.0]), rect(0.0, -0.5, 1.0, 0.5)),
        (torus([0.0, 1.0, 0.0]), rect(0.0, -0.5, 1.0, 0.5)),
    ];
    let turn =
        Affine::rotation(Point3::new(1.0, -2.0, 3.0), Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let away = Affine::translation(Vec3::new(1.0e6, -1.0e6, 1.0e6));
    for (k, (t, te)) in cases.iter().enumerate() {
        for maps in [vec![], vec![turn, away]] {
            let place = |s: &Surface| {
                maps.iter()
                    .fold(s.clone(), |s, m| s.transformed(m).unwrap().0)
            };
            let (st, sp) = (place(t), place(&plane));
            let got = intersect(
                &st,
                te,
                &sp,
                &pe,
                [Accuracy::ZERO; 2],
                res,
                res.approx(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap_or_else(|e| panic!("case {k}, {} maps: {e:?}", maps.len()));
            assert!(
                got.branches.is_empty(),
                "case {k}: {} branches",
                got.branches.len()
            );
            assert_eq!(got.touches.len(), 1, "case {k}");
            let want = maps
                .iter()
                .fold(Point3::new(13.0, 0.0, 0.0), |p, m| m.apply(p));
            let at = got.touches.first().unwrap().point;
            assert!(
                at.distance(want) <= res.zone().mm(),
                "case {k}: {at:?} against {want:?}"
            );
        }
    }
}

// --- cuts at the field side's rim --------------------------------------------------------

/// A round of radius 30 on a 100 block's edge, from its crest (`y` 30, `z` 100) down to the
/// side `y` 0, over `x` in `along`, and the radius 25 hole down through it with its axis at
/// `x` 50, `y`.
fn round_and_hole(y: f64, along: [f64; 2]) -> [(Surface, Extent2d); 2] {
    let round = Cylinder::new(
        frame([0.0, 30.0, 70.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        mm(30.0),
        Sense::Forward,
    )
    .unwrap();
    let hole = Cylinder::new(
        frame([50.0, y, -5.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        mm(25.0),
        Sense::Forward,
    )
    .unwrap();
    let [x0, x1] = along;
    [
        (
            Surface::Cylinder(round),
            rect(30.0 * FRAC_PI_2, x0, 60.0 * FRAC_PI_2, x1),
        ),
        (Surface::Cylinder(hole), rect(0.0, 0.0, TAU * 25.0, 110.0)),
    ]
}

/// The one branch of [`round_and_hole`] runs between the crest's points `half` either side of
/// `x` 50. Its ends lie on both surfaces and on the crest, and at every knot its tangent is
/// the surfaces' own: no span is bent by an end off the curve.
fn cut_on_the_crest(y: f64, half: f64, along: [f64; 2]) {
    let pair = round_and_hole(y, along);
    let t = trace(&pair, &mut Budget::unlimited()).unwrap();
    assert_eq!(t.branches.len(), 1, "y {y}");
    let b = &t.branches[0];
    let d = b.curve.domain();
    let mut ends = [d.min(), d.max()].map(|s| p3(b.curve.point(s, Approach::Above).unwrap()));
    ends.sort_by(|p, q| p.x.total_cmp(&q.x));
    for (p, x) in ends.into_iter().zip([50.0 - half, 50.0 + half]) {
        assert!(dist(p, p3([x, 30.0, 100.0])) < 1e-10, "y {y}: {p:?}");
        assert!((p.z - 100.0).abs() < 1e-13, "y {y}: {p:?}");
        let off = fmath::hypot(p.x - 50.0, p.y - y) - 25.0;
        assert!(off.abs() < 1e-13, "y {y}: {off:e}");
    }
    for &s in b.curve.knots() {
        let [p, c] = b.curve.derivs::<2>(s, Approach::Above).unwrap();
        let (p, [cx, cy, cz]) = (p3(p), c);
        let on_round = Vec3::new(0.0, p.y - 30.0, p.z - 70.0);
        let on_hole = Vec3::new(p.x - 50.0, p.y - y, 0.0);
        let way = on_round.cross(on_hole);
        let c = Vec3::new(cx, cy, cz);
        let turn = c.cross(way).length() / (c.length() * way.length());
        assert!(turn < 1e-6, "y {y} at {s}: {turn:e}");
    }
}

/// A branch cut at the field side's rim ends on the intersection, not on the chord that
/// crosses the rim (#24797). At `y` 45 the cut falls just past a vertex, and an end off the
/// round turns the tangent there.
#[test]
fn a_cut_at_the_rim_ends_on_both_surfaces() {
    cut_on_the_crest(45.0, 20.0, [0.0, 100.0]);
    cut_on_the_crest(40.0, 525_f64.sqrt(), [0.0, 100.0]);
}

/// The branch meets the rim at 1.6 degrees.
#[test]
fn a_cut_at_a_shallow_angle_to_the_rim_ends_on_both_surfaces() {
    cut_on_the_crest(54.99, 0.4999_f64.sqrt(), [0.0, 100.0]);
}

/// The branch leaves the field side's extent at its corners.
#[test]
fn a_cut_at_the_rims_corners_ends_on_both_surfaces() {
    cut_on_the_crest(45.0, 20.0, [30.0, 70.0]);
    cut_on_the_crest(45.0, 20.0, [30.0, 100.0]);
}

// --- a net's pole --------------------------------------------------------------------------

/// The circle a plane through the north pole of a NURBS sphere of radius 3 cuts, traced: the
/// plane's normal leans `lean` out of the equator's plane, toward `turn` radians from the seam.
/// On part of the net's pole side the curve runs to the pole and on the rest it does not.
fn through_the_pole(turn: f64, lean: f64) -> Case {
    let (sn, cs) = fmath::sin_cos(turn);
    let (up, flat) = fmath::sin_cos(lean);
    let n = Vec3::new(flat * cs, flat * sn, up);
    let pole = Point3::new(0.0, 0.0, 3.0);
    let sphere = Surface::Sphere(
        Sphere::new(
            frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            mm(3.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let side = Vec3::new(-sn, cs, 0.0);
    let plane = Surface::Plane(Plane::new(Frame::new(pole, n, side).unwrap()));
    let (c, across) = (Point3::ORIGIN + n * (3.0 * up), n.cross(side));
    let r = 3.0 * flat;
    Case {
        name: "a plane through the pole",
        pair: [
            nurbs(&sphere, rect(0.0, 0.0, 1.0, 1.0)),
            (plane, rect(-7.0, -7.0, 7.0, 7.0)),
        ],
        surfs: [
            Surf::Sphere {
                centre: [0.0; 3],
                radius: 3.0,
            },
            Surf::Plane {
                point: [pole.x, pole.y, pole.z],
                normal: [n.x, n.y, n.z],
            },
        ],
        samples: (0..400)
            .map(|i| {
                let (s, k) = fmath::sin_cos(TAU * f64::from(i) / 400.0);
                c + side * (r * k) + across * (r * s)
            })
            .collect(),
    }
}

/// A plane through a net's pole: the whole circle is traced, and it passes through the pole.
#[test]
fn a_curve_through_a_nets_pole_is_traced_to_it() {
    for turn in [0.3, 1.0, 2.5, 4.0] {
        for lean in [0.0, 0.2, -0.7, 1.2] {
            let case = through_the_pole(turn, lean);
            let t = trace(&case.pair, &mut Budget::unlimited())
                .unwrap_or_else(|e| panic!("{turn} {lean}: {e:?}"));
            holds(&case, &t);
        }
    }
}

/// A hole 0.12 across against a quarter of a thin ring 1000 across (solidcore's #25120). The
/// ring's piece is 800 long, so the field's gradient bound over it is thousands of times the
/// bound beside the hole, and a square 0.01 from the hole could not be told from a zero of the
/// field. Each square is judged by its own box too.
#[test]
fn a_small_hole_is_traced_on_a_long_thin_ring() {
    let z = |o: [f64; 3]| frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let res = Resolution::new(mm(1e-5)).unwrap();
    let (big, tube, r) = (500.0, 0.45, 0.06);
    let ring = Surface::Torus(Torus::new(z([0.0; 3]), mm(big), mm(tube), Sense::Forward).unwrap());
    for degrees in [0.0_f64, 0.0125] {
        let a = degrees.to_radians();
        let c = [500.5 * fmath::cos(a), 500.5 * fmath::sin(a)];
        let hole =
            Surface::Cylinder(Cylinder::new(z([c[0], c[1], 0.0]), mm(r), Sense::Forward).unwrap());
        let t = intersect(
            &hole,
            &rect(0.25 * TAU * r, 0.0, 0.75 * TAU * r, 0.2375),
            &ring,
            &rect(0.0, -0.0015, 1.0, 0.5),
            [Accuracy::ZERO; 2],
            res,
            res.approx(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap_or_else(|e| panic!("{degrees}: {e:?}"));
        assert!(!t.branches.is_empty() && t.touches.is_empty() && t.nodes.is_empty());
        for b in &t.branches {
            let d = b.curve.domain();
            for k in 0..=16 {
                let s = d.min() + d.length() * f64::from(k) / 16.0;
                let p = Point3::from(b.curve.point(s, Approach::Above).unwrap());
                let off_hole = fmath::hypot(p.x - c[0], p.y - c[1]) - r;
                let off_ring = fmath::hypot(fmath::hypot(p.x, p.y) - big, p.z) - tube;
                assert!(
                    off_hole.abs() <= 1e-5 && off_ring.abs() <= 1e-5,
                    "{degrees}: {p:?}"
                );
            }
        }
    }
}
