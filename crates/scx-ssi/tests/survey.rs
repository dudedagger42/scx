// Written for solidcorex. Apache-2.0.
//! Row SM5 against the SM0 truths: loop-free proofs, critical points and seeds
//! ([`Survey`]). A closed loop is never in a pair proved loop-free without a seed on it,
//! every seed lies on the truth curve, and every truth curve has a seed; the plans are the
//! same bits every run, the same seeds with the operands swapped, and bounded by the budget
//! and the stop.

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::float_cmp,
    clippy::indexing_slicing
)]

use core::f64::consts::TAU;
use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::SsiError;
use scx_ssi::general::{
    CriticalKind, Loops, Plan, Seed, Site, Survey, intersect, intersect_sampled,
};
use scx_surface::{Cylinder, Plane, Sphere, Surface};
use scx_testkit::ssi_truth::{self as truth, Truth};

/// How far a seed may lie from the truth: well inside the coincidence of 1e-9 mm (the
/// root's enclosure and the point's rounding).
const ON: f64 = 1e-9;

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    let v = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
    Frame::new(Point3::new(o[0], o[1], o[2]), v(z), v(x)).unwrap()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn acc() -> [Accuracy; 2] {
    let a = Accuracy::new(mm(1e-9)).unwrap();
    [a, a]
}

fn res() -> Resolution {
    Resolution::new(mm(1e-9)).unwrap()
}

fn ex(u0: f64, v0: f64, u1: f64, v1: f64) -> Extent2d {
    Extent2d::from_bounds(u0, v0, u1, v1).unwrap()
}

/// A tilted frame axis, so no pole or seam of a sphere's uv lies on a symmetry of the case.
const TILT: [f64; 3] = [0.3, -0.4, 0.866_025_403_784_438_6];

fn sphere(c: [f64; 3], r: f64) -> (Surface, Extent2d) {
    let s = Sphere::new(frame(c, TILT, [0.0, 0.908, 0.419]), mm(r), Sense::Forward).unwrap();
    (Surface::Sphere(s), ex(0.0, 0.0, 1.0, 1.0))
}

struct Case {
    name: &'static str,
    a: (Surface, Extent2d),
    b: (Surface, Extent2d),
    truth: Truth,
}

/// A plane at height `3 - delta` through a sphere of radius 3: a loop of radius
/// `sqrt(delta (6 - delta))`.
fn tiny_loop(delta: f64) -> Case {
    let h = 3.0 - delta;
    let p = Plane::new(frame([0.1, 0.2, h], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]));
    Case {
        name: "tiny_loop",
        a: sphere([0.0; 3], 3.0),
        b: (Surface::Plane(p), ex(-5.0, -5.0, 5.0, 5.0)),
        truth: truth::tiny_loop(3.0, delta).unwrap(),
    }
}

/// Two spheres crossing in a circle.
fn spheres() -> Case {
    let (c1, c2) = ([0.0; 3], [1.2, 0.7, -0.5]);
    Case {
        name: "sphere_sphere",
        a: sphere(c1, 2.0),
        b: sphere(c2, 1.5),
        truth: truth::sphere_sphere(c1, 2.0, c2, 1.5).unwrap(),
    }
}

/// Two perpendicular cylinders, radii `r` (axis z) and `big` (axis x, offset `e` in y):
/// two loops, a figure eight, one loop or the Steinmetz pair (`truth::cylinders_perpendicular`).
fn cylinders(r: f64, big: f64, e: f64) -> Case {
    let a = Cylinder::new(
        frame([0.0; 3], [0.0, 0.0, 1.0], [0.955, 0.296, 0.0]),
        mm(r),
        Sense::Forward,
    )
    .unwrap();
    let b = Cylinder::new(
        frame([0.0, e, 0.0], [1.0, 0.0, 0.0], [0.0, 0.389, 0.921]),
        mm(big),
        Sense::Forward,
    )
    .unwrap();
    Case {
        name: "cylinders_perpendicular",
        // Extents off the symmetric heights: an edge of a piece tangent to the other surface
        // (the Steinmetz case's z = r circle) is a double root its seed solve refuses.
        a: (Surface::Cylinder(a), ex(0.0, -2.9, TAU * r, 3.3)),
        b: (Surface::Cylinder(b), ex(0.0, -3.1, TAU * big, 2.7)),
        truth: truth::cylinders_perpendicular(r, big, e).unwrap(),
    }
}

/// The case's surfaces as NURBS: where a side has an implicit form, `intersect` takes the
/// field path (row `SM6a`), so the survey's answer is seen on NURBS against NURBS.
fn as_nurbs(c: &Case) -> [(Surface, Extent2d); 2] {
    [&c.a, &c.b].map(|(s, e)| (Surface::Nurbs(Arc::new(s.to_nurbs(e).unwrap())), *e))
}

fn plans_of(c: &Case, budget: &mut Budget, stop: &Stop) -> Result<Vec<Plan>, SsiError> {
    let ((a, ae), (b, be)) = (&c.a, &c.b);
    let survey = Survey::new(a, ae, b, be, acc(), res(), budget, stop)?;
    survey.plans(budget, stop)
}

fn swapped(c: &Case) -> Case {
    Case {
        name: c.name,
        a: c.b.clone(),
        b: c.a.clone(),
        truth: c.truth.clone(),
    }
}

fn near(a: Point2, b: Point2) -> bool {
    (a.x - b.x).abs().max((a.y - b.y).abs()) <= 1e-9
}

fn arr(p: Point3) -> [f64; 3] {
    [p.x, p.y, p.z]
}

/// Every seed of the plans, edges and rays, in order.
fn seeds(plans: &[Plan]) -> Vec<Seed> {
    let mut out = Vec::new();
    for p in plans {
        out.extend(p.seeds.iter().copied());
        if let Loops::Critical { points, .. } = &p.loops {
            for c in points {
                out.extend(c.ray.iter().copied());
            }
        }
    }
    out
}

fn general_cases() -> Vec<Case> {
    vec![
        tiny_loop(0.5),
        tiny_loop(1e-3),
        spheres(),
        cylinders(1.0, 2.0, 0.3),
        cylinders(1.0, 2.0, 1.6),
    ]
}

#[test]
fn every_seed_is_on_the_truth_and_every_truth_curve_has_one() {
    for c in general_cases() {
        let mut budget = Budget::unlimited();
        let plans = plans_of(&c, &mut budget, &Stop::new()).unwrap_or_else(|e| {
            panic!("{}: {e}", c.name);
        });
        let all = seeds(&plans);
        let mut seeded = vec![false; c.truth.curves.len()];
        for s in &all {
            let p = arr(s.point);
            let r = c.truth.residual(p);
            let (i, _, d) = c.truth.nearest(p).unwrap();
            assert!(
                r <= ON && d <= ON,
                "{}: {s:?} residual {r}, distance {d}",
                c.name
            );
            seeded[i] = true;
        }
        assert!(seeded.iter().all(|&b| b), "{}: {seeded:?}", c.name);
        // No two seeds are one root.
        for (i, s) in all.iter().enumerate() {
            assert!(
                !all[..i].iter().any(|o| o.same_as(s, 1e-9)),
                "{}: {s:?}",
                c.name
            );
        }
    }
}

#[test]
fn a_loop_inside_one_pair_is_never_proved_loop_free() {
    // The 1e-3 loop (radius 0.077) lies inside one pair of pieces: it has no edge seed, so
    // the pair holding it is not loop-free and its ray carries the seed.
    let c = tiny_loop(1e-3);
    let plans = plans_of(&c, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let held: Vec<&Plan> = plans.iter().filter(|p| !p.loops.loop_free()).collect();
    assert!(!held.is_empty());
    for p in &held {
        let Loops::Critical { points, .. } = &p.loops else {
            panic!("{p:?}");
        };
        assert!(points.iter().any(|c| c.may_surround() && !c.ray.is_empty()));
    }
    let rays = seeds(&plans)
        .into_iter()
        .filter(|s| s.site == Site::Ray)
        .count();
    let edges = plans.iter().map(|p| p.seeds.len()).sum::<usize>();
    assert!(rays + edges > 0);
    if edges == 0 {
        assert!(rays > 0);
    }
}

#[test]
fn the_plans_are_the_same_bits_every_run_and_under_any_budget_that_suffices() {
    for c in [tiny_loop(0.5), spheres()] {
        let mut used = Budget::unlimited();
        let first = plans_of(&c, &mut used, &Stop::new()).unwrap();
        assert_eq!(
            plans_of(&c, &mut Budget::unlimited(), &Stop::new()).unwrap(),
            first
        );
        let mut just = Budget::new(used.used());
        assert_eq!(plans_of(&c, &mut just, &Stop::new()).unwrap(), first);
        assert_eq!(just.used(), used.used());
    }
}

#[test]
fn swapping_the_operands_gives_the_same_seeds() {
    for c in [tiny_loop(0.5), spheres(), cylinders(1.0, 2.0, 0.3)] {
        let fwd = seeds(&plans_of(&c, &mut Budget::unlimited(), &Stop::new()).unwrap());
        let rev = seeds(&plans_of(&swapped(&c), &mut Budget::unlimited(), &Stop::new()).unwrap());
        // Rays depend on which surface is first; edge seeds do not.
        let edges = |v: &[Seed]| v.iter().filter(|s| s.site != Site::Ray).count();
        assert_eq!(edges(&fwd), edges(&rev), "{}", c.name);
        for s in fwd.iter().filter(|s| s.site != Site::Ray) {
            let hit = rev.iter().any(|o| {
                let d = o.point - s.point;
                d.dot(d).sqrt() <= ON && near(o.uv[0], s.uv[1]) && near(o.uv[1], s.uv[0])
            });
            assert!(hit, "{}: {s:?}", c.name);
        }
    }
}

#[test]
fn the_budget_and_the_stop_end_the_survey() {
    let c = spheres();
    let mut used = Budget::unlimited();
    plans_of(&c, &mut used, &Stop::new()).unwrap();
    let n = used.used();
    assert!(n > 2);
    for limit in [0, 1, n / 2, n - 1] {
        let r = plans_of(&c, &mut Budget::new(limit), &Stop::new());
        assert!(matches!(r, Err(SsiError::Budget(_))), "{limit}: {r:?}");
    }
    let stop = Stop::new();
    stop.set();
    let r = plans_of(&c, &mut Budget::new(n), &stop);
    assert_eq!(r, Err(SsiError::Stopped));
}

#[test]
fn contacts_are_classified_and_answered_by_kind() {
    // External spheres touching at one point: a touch, answered.
    let (c1, c2) = ([0.0; 3], [1.8, 2.4, 0.0]);
    let c = Case {
        name: "touch",
        a: sphere(c1, 1.0),
        b: sphere(c2, 2.0),
        truth: truth::sphere_sphere(c1, 1.0, c2, 2.0).unwrap(),
    };
    assert_eq!(c.truth.touches.len(), 1);
    let plans = plans_of(&c, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let kinds: Vec<CriticalKind> = plans
        .iter()
        .flat_map(|p| match &p.loops {
            Loops::Critical { points, .. } => points.iter().map(|c| c.kind).collect(),
            _ => Vec::new(),
        })
        .collect();
    assert_eq!(kinds, [CriticalKind::Touch]);
    assert!(seeds(&plans).is_empty());
    let [(a, ae), (b, be)] = &as_nurbs(&c);
    let traced = intersect(
        a,
        ae,
        b,
        be,
        acc(),
        res(),
        scx_num::units::coincident(res(), acc()[0], acc()[1]),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(traced.touches.len(), 1);
    let at = arr(traced.touches[0].point);
    let d = truth::dist(at, c.truth.touches[0]);
    assert!(d <= 1e-6, "{d}");
    // The Steinmetz pair crosses at two nodes.
    let c = cylinders(1.5, 1.5, 0.0);
    let plans = plans_of(&c, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let nodes: Vec<Point3> = plans
        .iter()
        .flat_map(|p| match &p.loops {
            Loops::Critical { points, .. } => points
                .iter()
                .filter(|c| c.kind == CriticalKind::Node)
                .map(|c| c.point)
                .collect(),
            _ => Vec::new(),
        })
        .collect();
    assert_eq!(nodes.len(), 2, "{plans:?}");
    for (n, t) in nodes.iter().zip(&c.truth.nodes) {
        let d = c
            .truth
            .nodes
            .iter()
            .map(|t| truth::dist(arr(*n), t.point))
            .fold(f64::MAX, f64::min);
        assert!(d <= 1e-6, "{n:?} {t:?}");
    }
    // Marched (row SM7): the arcs meet at the two nodes.
    let [(a, ae), (b, be)] = &as_nurbs(&c);
    let traced = intersect(
        a,
        ae,
        b,
        be,
        acc(),
        res(),
        scx_num::units::coincident(res(), acc()[0], acc()[1]),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let crossings = traced
        .nodes
        .iter()
        .filter(|n| n.kind == scx_ssi::general::NodeKind::Crossing)
        .count();
    assert_eq!(crossings, 2, "{traced:?}");
}

/// A NURBS patch of degrees `(du, 1)` with the control rows `rows` (each row two points, at
/// `v = 0` and `v = 1`), on Bezier knots.
fn bezier_strip(rows: &[[[f64; 3]; 2]]) -> (Surface, Extent2d) {
    let du = rows.len() - 1;
    let knots = |d: usize| {
        let mut k = vec![0.0; d + 1];
        k.extend(vec![1.0; d + 1]);
        scx_nurbs::KnotVector::new(d, k).unwrap()
    };
    let points: Vec<[f64; 3]> = rows.iter().flatten().copied().collect();
    let net = scx_nurbs_surface::Net::new(du + 1, 2, points).unwrap();
    let n = scx_nurbs_surface::NurbsSurface::new(knots(du), knots(1), net, None).unwrap();
    let e = n.domain();
    (Surface::Nurbs(Arc::new(n)), e)
}

/// The refusal of `intersect` on the pair, and on the pair swapped.
fn refusals(a: &(Surface, Extent2d), b: &(Surface, Extent2d)) -> [SsiError; 2] {
    let run = |(a, ae): &(Surface, Extent2d), (b, be): &(Surface, Extent2d)| {
        intersect(
            a,
            ae,
            b,
            be,
            acc(),
            res(),
            scx_num::units::coincident(res(), acc()[0], acc()[1]),
            &mut Budget::new(200_000),
            &Stop::new(),
        )
        .unwrap_err()
    };
    [run(a, b), run(b, a)]
}

fn refused_at(e: &SsiError) -> Point3 {
    match e {
        SsiError::Untraced { at } | SsiError::Singular { at, .. } => *at,
        e => panic!("{e:?}"),
    }
}

#[test]
fn a_contact_of_order_two_along_a_line_is_a_valley_refused_as_untraced() {
    // The cylinder y^2 + z^2 = 1 on the plane z = -1: they touch along the line y = 0,
    // z = -1, where the cylinder curves away across the line and not along it (73 §22).
    let cyl = Cylinder::new(
        // The x axis along +y: the line of contact is at u = 3 pi / 2, off the seam.
        frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        mm(1.0),
        Sense::Forward,
    )
    .unwrap();
    let plane = Plane::new(frame([0.0, 0.0, -1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]));
    let nurbs = |s: Surface, e: Extent2d| (Surface::Nurbs(Arc::new(s.to_nurbs(&e).unwrap())), e);
    let a = nurbs(Surface::Cylinder(cyl), ex(0.0, -0.7, TAU, 1.3));
    let b = nurbs(Surface::Plane(plane), ex(-2.0, -2.0, 2.0, 2.0));
    let survey = Survey::new(
        &a.0,
        &a.1,
        &b.0,
        &b.1,
        acc(),
        res(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    // The candidate pairs are too wide for a normal cone, so the valleys are found in their
    // halves, by the plans.
    let plans = survey
        .plans(&mut Budget::unlimited(), &Stop::new())
        .unwrap();
    let valleys: Vec<_> = plans
        .iter()
        .flat_map(|p| match &p.loops {
            Loops::Critical { points, .. } => points.clone(),
            _ => Vec::new(),
        })
        .filter(|c| matches!(c.kind, CriticalKind::Valley { .. }))
        .collect();
    assert!(!valleys.is_empty(), "{plans:?}");
    for v in &valleys {
        assert_eq!(v.kind, CriticalKind::Valley { flat: false });
        // On the line of contact, within the coincidence's reach.
        assert!(
            v.point.y.abs() <= 1e-6 && (v.point.z + 1.0).abs() <= 1e-6,
            "{v:?}"
        );
    }
    let [e, swapped] = refusals(&a, &b);
    assert_eq!(e.name(), "ssi_untraced");
    let (p, q) = (refused_at(&e), refused_at(&swapped));
    assert_eq!(arr(p).map(f64::to_bits), arr(q).map(f64::to_bits));
    assert!(p.y.abs() <= 1e-6 && (p.z + 1.0).abs() <= 1e-6, "{p:?}");
}

#[test]
fn a_contact_of_order_four_along_a_line_is_refused_certified_and_traced_sampled() {
    // z = (x - 1/2)^4 on the plane z = 0: they touch along x = 1/2, z = 0, where the
    // relative form vanishes (the Bernstein coefficients of (x - 1/2)^4 are +-1/16). The pin
    // answers two touches, at the line's ends on the strip's sides (bug:flat-contact-misread).
    let h = 1.0 / 16.0;
    let quartic = bezier_strip(&[0.0, 1.0, 2.0, 3.0, 4.0].map(|i: f64| {
        let z = if i % 2.0 == 0.0 { h } else { -h };
        [[i / 4.0, 0.0, z], [i / 4.0, 1.0, z]]
    }));
    let plane = bezier_strip(&[
        [[-0.5, -0.5, 0.0], [-0.5, 1.5, 0.0]],
        [[1.5, -0.5, 0.0], [1.5, 1.5, 0.0]],
    ]);
    let [e, swapped] = refusals(&quartic, &plane);
    assert_eq!(e.name(), "ssi_singular");
    assert!(
        matches!(
            e,
            SsiError::Singular {
                kind: scx_ssi::SingularKind::DegenerateForm,
                ..
            }
        ),
        "{e:?}"
    );
    let (p, q) = (refused_at(&e), refused_at(&swapped));
    assert_eq!(arr(p).map(f64::to_bits), arr(q).map(f64::to_bits));
    // On the line of contact: where the gap is within the coincidence, |x - 1/2| is at most
    // its fourth root.
    assert!((p.x - 0.5).abs() <= 1e-2 && p.z.abs() <= 1e-9, "{p:?}");
    // Sampled, the tangent pass traces the line from side to side (row PF1072): its probe's
    // circle is chosen past the band where the surfaces are within the coincidence.
    let mut ends: Vec<[u64; 3]> = Vec::new();
    for (a, b) in [(&quartic, &plane), (&plane, &quartic)] {
        let (got, owed) = intersect_sampled(
            &a.0,
            &a.1,
            &b.0,
            &b.1,
            acc(),
            res(),
            mm(5e-6),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap_or_else(|e| panic!("{e:?}"));
        assert_eq!(owed, Some(Owed::TangentTrace));
        assert!(got.touches.is_empty(), "{got:?}");
        let [br] = got.branches.as_slice() else {
            panic!("{got:?}");
        };
        let d = br.curve.domain();
        let mut ys = Vec::new();
        for i in 0..=16 {
            let t = d.min() + (d.max() - d.min()) * f64::from(i) / 16.0;
            let q = br.curve.point(t, scx_nurbs::Approach::Above).unwrap();
            assert!((q[0] - 0.5).abs() <= 1e-2 && q[2].abs() <= 1e-9, "{q:?}");
            ys.push(q[1]);
        }
        let (lo, hi) = ys
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), &y| {
                (l.min(y), h.max(y))
            });
        assert!(lo <= 1e-6 && hi >= 1.0 - 1e-6, "{ys:?}");
        ends.push([lo.to_bits(), hi.to_bits(), d.max().to_bits()]);
    }
    assert_eq!(ends[0], ends[1]);
}

#[test]
fn an_isolated_contact_of_order_four_is_a_touch() {
    // z = (x - 1/2)^4 + (y - 1/2)^4 on the plane z = 0: they touch at (1/2, 1/2, 0) alone,
    // where the relative form vanishes (a flat valley). The box of a touch's reach around it
    // is shallow and holds every critical point, so it is the touch (row PF1072). The pin
    // reads such a point as a touch when it meets one, but its search does not meet this one
    // and it answers nothing (bug:flat-contact-misread).
    let c = |i: usize| {
        if i.is_multiple_of(2) {
            1.0 / 16.0
        } else {
            -1.0 / 16.0
        }
    };
    let knots = || {
        scx_nurbs::KnotVector::new(4, vec![0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0])
            .unwrap()
    };
    let points: Vec<[f64; 3]> = (0..5)
        .flat_map(|i| (0..5).map(move |j| [i as f64 / 4.0, j as f64 / 4.0, c(i) + c(j)]))
        .collect();
    let net = scx_nurbs_surface::Net::new(5, 5, points).unwrap();
    let n = scx_nurbs_surface::NurbsSurface::new(knots(), knots(), net, None).unwrap();
    let bump = (Surface::Nurbs(Arc::new(n.clone())), n.domain());
    let plane = bezier_strip(&[
        [[-0.5, -0.5, 0.0], [-0.5, 1.5, 0.0]],
        [[1.5, -0.5, 0.0], [1.5, 1.5, 0.0]],
    ]);
    let run = |(a, ae): &(Surface, Extent2d), (b, be): &(Surface, Extent2d)| {
        intersect(
            a,
            ae,
            b,
            be,
            acc(),
            res(),
            scx_num::units::coincident(res(), acc()[0], acc()[1]),
            &mut Budget::new(200_000),
            &Stop::new(),
        )
        .unwrap()
    };
    let (t, swapped) = (run(&bump, &plane), run(&plane, &bump));
    assert!(t.branches.is_empty() && t.nodes.is_empty(), "{t:?}");
    assert_eq!(t.touches.len(), 1, "{t:?}");
    assert_eq!(swapped.touches.len(), 1, "{swapped:?}");
    let (p, q) = (t.touches[0].point, swapped.touches[0].point);
    assert_eq!(arr(p).map(f64::to_bits), arr(q).map(f64::to_bits));
    // Where the gap is within the coincidence, each of |x - 1/2| and |y - 1/2| is at most
    // its fourth root.
    assert!(
        (p.x - 0.5).abs() <= 1e-2 && (p.y - 0.5).abs() <= 1e-2 && p.z.abs() <= 1e-9,
        "{p:?}"
    );
    for (k, s) in [&bump, &plane].iter().enumerate() {
        let on = s.0.point(t.touches[0].uv[k]);
        assert!((on - p).length() <= 1e-9, "uv {k}: {on:?}");
    }
}

/// Two walls that leave the same straight side smoothly, `gap` apart across it, in a frame no
/// axis of which is a coordinate's: a flat one in `x <= -gap`, `z = 0`, and one whose section is the
/// parabola from the origin along `x` with the control points (0, 0), (2, 0), (2, 2), both over `y`
/// from 0 to 8. The second lies in `x >= 0`, so they are `gap` apart exactly, all along the side.
/// The second starts at the height `shift` beside the first, so no side or middle of one is
/// level with the other's.
fn beside(gap: f64, shift: f64) -> [(Surface, Extent2d); 2] {
    let x = Vec3::new(0.48, 0.6, 0.64);
    let y = Vec3::new(0.8, -0.6, 0.0) - x * x.dot(Vec3::new(0.8, -0.6, 0.0));
    let y = *y.normalized().unwrap();
    let z = x.cross(y);
    let at = |a: f64, b: f64, c: f64| {
        let p = x * a + y * b + z * c;
        [p.x, p.y, p.z]
    };
    let row = |a: f64, c: f64, y0: f64| [at(a, y0, c), at(a, y0 + 8.0, c)];
    [
        bezier_strip(&[
            row(-3.0, 0.0, 0.0),
            row(-1.0, 0.0, 0.0),
            row(-gap, 0.0, 0.0),
        ]),
        bezier_strip(&[
            row(0.0, 0.0, shift),
            row(2.0, 0.0, shift),
            row(2.0, 2.0, shift),
        ]),
    ]
}

/// The plans of the pair and the work they took, or the refusal.
fn planned(
    [(a, ae), (b, be)]: &[(Surface, Extent2d); 2],
    budget: u64,
) -> Result<(usize, u64), SsiError> {
    let (mut budget, stop) = (Budget::new(budget), Stop::new());
    let survey = Survey::new(a, ae, b, be, acc(), res(), &mut budget, &stop)?;
    let plans = survey.plans(&mut budget, &stop)?;
    Ok((plans.len(), budget.used()))
}

/// Walls that leave a straight side smoothly are proved apart at once where they are further
/// apart than the coincidence by a ten-thousandth of it (1e-13 mm, some fifty roundings of their
/// coordinates), and not where they are nearer by as much (row PF965). Main proved neither
/// below twice the coincidence.
#[test]
fn walls_beside_a_straight_side_are_apart_by_more_than_the_coincidence() {
    let tol = scx_num::units::coincident(res(), acc()[0], acc()[1]).mm();
    for shift in [0.0, 0.3, 5.0] {
        let far = beside(tol * (1.0 + 1e-4), shift);
        let [a, b] = far.clone();
        for pair in [far, [b, a]] {
            let (plans, used) = planned(&pair, 2_000).unwrap();
            assert_eq!(plans, 0, "{shift}");
            assert!(used < 100, "{shift}: {used}");
        }
        let near = beside(tol * (1.0 - 1e-4), shift);
        let [a, b] = near.clone();
        for pair in [near, [b, a]] {
            let got = planned(&pair, 2_000);
            assert!(!matches!(got, Ok((0, _))), "{shift}: {got:?}");
        }
    }
}
