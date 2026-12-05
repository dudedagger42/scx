// Written for solidcorex. Apache-2.0.
//! The nodal closed form against the research-73 truths: Viviani's curve at two scales and
//! the tangent tee (square cylinders), the class's exact tests, clipping and direction. And a
//! ring torus against the planes at and near its inner equator's touch (`PF895`), where the
//! near ones' distance from the true section is measured against what the curves state.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::TAU;

use scx_curve::Curve;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution, coincident};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Closed, Cylinder, Plane, Sphere, Surface, Torus};
use scx_testkit::ssi_truth::{Truth, cylinders_perpendicular, torus_plane_parallel, viviani};

use crate::analytic::{Intersection, IntersectionCurve, intersect, tangent_tee};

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

fn acc() -> [Accuracy; 2] {
    let a = Accuracy::new(Length::from_mm(1e-6)).unwrap();
    [a, a]
}

fn res() -> Resolution {
    Resolution::new(Length::from_mm(1e-6)).unwrap()
}

fn sphere(c: [f64; 3], r: f64) -> (Surface, Extent2d) {
    let s = Sphere::new(
        frame(c, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(r),
        Sense::Forward,
    )
    .unwrap();
    let h = core::f64::consts::FRAC_PI_2;
    let (lo, hi) = (
        s.from_step(Point2::new(0.0, -h)),
        s.from_step(Point2::new(TAU, h)),
    );
    (
        Surface::Sphere(s),
        Extent2d::from_bounds(lo.x, lo.y, hi.x, hi.y).unwrap(),
    )
}

fn cylinder(o: [f64; 3], z: [f64; 3], x: [f64; 3], r: f64, h: [f64; 2]) -> (Surface, Extent2d) {
    let c = Cylinder::new(frame(o, z, x), Length::from_mm(r), Sense::Forward).unwrap();
    let (lo, hi) = (
        c.from_step(Point2::new(0.0, h[0])),
        c.from_step(Point2::new(TAU, h[1])),
    );
    (
        Surface::Cylinder(c),
        Extent2d::from_bounds(lo.x, lo.y, hi.x, hi.y).unwrap(),
    )
}

fn solve(a: &(Surface, Extent2d), b: &(Surface, Extent2d)) -> Closed<Intersection> {
    intersect(&a.0, &a.1, &b.0, &b.1, acc(), res())
}

fn pieces(r: &Closed<Intersection>) -> (&[IntersectionCurve], Vec<Point3>) {
    match r.as_solved() {
        Some(Intersection::Pieces { curves, points }) => {
            (curves, points.iter().map(|p| p.point).collect())
        }
        other => panic!("{other:?}"),
    }
}

fn p3(p: Point3) -> [f64; 3] {
    [p.x, p.y, p.z]
}

/// Each curve is a NURBS on both surfaces (by the truth's exact distances), every sample
/// lies on the truth's curve, the truth's curve is covered, each curve runs along
/// `n_a x n_b` and the node is the one answer point.
fn check(r: &Closed<Intersection>, t: &Truth, scale: f64, lobes: usize) {
    let (curves, points) = pieces(r);
    assert_eq!(curves.len(), lobes, "{}", t.name);
    let mut polylines = Vec::new();
    for c in curves {
        assert!(matches!(c.curve, Curve::Nurbs(_)), "{:?}", c.curve);
        let (t0, t1) = (c.span.min(), c.span.max());
        let n = 4000;
        let mut line = Vec::with_capacity(n + 1);
        for i in 0..=n {
            let s = t0 + (t1 - t0) * i as f64 / n as f64;
            let p = c.curve.point(s);
            assert!(
                t.residual(p3(p)) <= 1e-12 * scale,
                "{}: off the surfaces by {}",
                t.name,
                t.residual(p3(p))
            );
            line.push(p3(p));
            if i % 50 == 25 {
                let h = 1e-6 * (t1 - t0);
                let d = c.curve.point(s + h) - c.curve.point(s - h);
                let (na, nb) = (t.a.normal(p3(p)).unwrap(), t.b.normal(p3(p)).unwrap());
                let n = Vec3::new(na[0], na[1], na[2]).cross(Vec3::new(nb[0], nb[1], nb[2]));
                assert!(d.dot(n) > 0.0, "{}: against n_a x n_b at {s}", t.name);
            }
        }
        polylines.push(line);
    }
    let to = t.to_truth(&polylines);
    assert!(to <= 1e-9 * scale, "{}: {to} from the truth", t.name);
    let from = t.from_truth(&polylines, 400);
    assert!(
        from <= 1e-5 * scale,
        "{}: the truth {from} from the curves",
        t.name
    );
    let node = t.nodes[0].point;
    assert_eq!(points.len(), 1, "{}: {points:?}", t.name);
    let d = Point3::new(node[0], node[1], node[2]).distance(points[0]);
    assert!(d <= 1e-12 * scale, "{}: node off by {d}", t.name);
    // Both lobes start and end at the node.
    for c in curves {
        for s in [c.span.min(), c.span.max()] {
            assert!(c.curve.point(s).distance(points[0]) <= 1e-12 * scale);
        }
        // A whole lobe is closed to the bit (the Boolean reads it as a loop).
        let [lo, hi] = [c.span.min(), c.span.max()].map(|s| c.curve.point(s));
        assert_eq!(lo, hi, "{}: a lobe's ends", t.name);
    }
}

/// Viviani's curve of `a`: the sphere of `2a` and the cylinder of `a` through its centre.
fn viviani_pair(a: f64, h: f64) -> [(Surface, Extent2d); 2] {
    [
        sphere([0.0; 3], 2.0 * a),
        cylinder([a, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], a, [-h, h]),
    ]
}

#[test]
fn viviani_at_two_scales_both_orders() {
    for a in [5.0, 5000.0] {
        let t = viviani(a).unwrap();
        let [s, c] = viviani_pair(a, 3.0 * a);
        check(&solve(&s, &c), &t, a, 2);
        let mut swapped = t.clone();
        core::mem::swap(&mut swapped.a, &mut swapped.b);
        check(&solve(&c, &s), &swapped, a, 2);
    }
}

/// The tangent tee: radii 3 (axis z) and 5 (axis x, 2 off in y), as the truth places them.
#[test]
fn square_cylinders_internally_tangent() {
    for k in [1.0, 1000.0] {
        let t = cylinders_perpendicular(3.0 * k, 5.0 * k, 2.0 * k).unwrap();
        let small = cylinder(
            [0.0; 3],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0],
            3.0 * k,
            [-10.0 * k, 10.0 * k],
        );
        let big = cylinder(
            [-10.0 * k, 2.0 * k, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            5.0 * k,
            [0.0, 20.0 * k],
        );
        check(&solve(&small, &big), &t, k, 2);
        let mut swapped = t.clone();
        core::mem::swap(&mut swapped.a, &mut swapped.b);
        check(&solve(&big, &small), &swapped, k, 2);
    }
}

/// [`tangent_tee`] decides the tee on the input doubles, in either order, as
/// [`intersect`] does (row `PF1004`): the pair it holds for is answered by the nodal
/// quartic; off the class by one rounding of the offset, one of the axis, or with equal
/// radii, it does not hold.
#[test]
fn the_tee_is_decided_before_asking() {
    let cyl = |s: &(Surface, Extent2d)| match s.0 {
        Surface::Cylinder(c) => c,
        _ => unreachable!(),
    };
    let small = cylinder([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 3.0, [-9.0, 9.0]);
    let at = |o: [f64; 3], z: [f64; 3], r: f64| cylinder(o, z, [0.0, 1.0, 0.0], r, [0.0, 20.0]);
    let big = at([-10.0, 2.0, 0.0], [1.0, 0.0, 0.0], 5.0);
    assert!(tangent_tee(&cyl(&small), &cyl(&big)));
    assert!(tangent_tee(&cyl(&big), &cyl(&small)));
    assert!(matches!(
        solve(&small, &big).as_solved(),
        Some(Intersection::Pieces { .. })
    ));
    let off = at([-10.0, 2.0 + f64::EPSILON * 2.0, 0.0], [1.0, 0.0, 0.0], 5.0);
    let tilted = at([-10.0, 2.0, 0.0], [1.0, 0.0, 1e-12], 5.0);
    let equal = at([-10.0, 0.0, 0.0], [1.0, 0.0, 0.0], 3.0);
    for other in [&off, &tilted, &equal] {
        assert!(!tangent_tee(&cyl(&small), &cyl(other)));
        assert!(!tangent_tee(&cyl(other), &cyl(&small)));
    }
}

/// Off the class by one rounding step: not this closed form (the general path traces it).
#[test]
fn off_by_a_rounding_is_not_the_class() {
    let a = 5.0;
    let s = sphere([0.0; 3], 2.0 * a);
    let c = cylinder(
        [a + 1e-15 * a, 0.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
        a,
        [-3.0 * a, 3.0 * a],
    );
    assert!(matches!(solve(&s, &c), Closed::General));
    let small = cylinder([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 3.0, [-9.0, 9.0]);
    let tilted = cylinder(
        [-10.0, 2.0, 0.0],
        [1.0, 0.0, 1e-12],
        [0.0, 1.0, 0.0],
        5.0,
        [0.0, 20.0],
    );
    assert!(matches!(solve(&small, &tilted), Closed::General));
}

/// A cylinder shorter than the curve's height: each lobe is cut at the cylinder's ends, the
/// pieces inside its extent only; the node stays.
#[test]
fn clipped_to_the_extents() {
    let a = 5.0;
    let t = viviani(a).unwrap();
    let [s, c] = viviani_pair(a, a);
    let r = solve(&s, &c);
    let (curves, points) = pieces(&r);
    assert_eq!(points.len(), 1);
    // Each lobe's middle (z = -+2a) is cut away: two pieces per lobe, from the node to
    // the height `+-a`.
    assert_eq!(curves.len(), 4);
    for c in curves {
        let (t0, t1) = (c.span.min(), c.span.max());
        for i in 0..=100 {
            let p = c.curve.point(t0 + (t1 - t0) * f64::from(i) / 100.0);
            assert!(p.z.abs() <= a + 1e-9, "{p:?}");
            assert!(t.residual(p3(p)) <= 1e-12 * a);
        }
        let ends = [c.curve.point(t0), c.curve.point(t1)];
        let at_node = ends
            .iter()
            .filter(|e| e.distance(points[0]) <= 1e-9)
            .count();
        let at_rim = ends
            .iter()
            .filter(|e| (e.z.abs() - a).abs() <= 1e-9)
            .count();
        assert_eq!((at_node, at_rim), (1, 1), "{ends:?}");
    }
}

/// The ring torus of radii `[big, small]` at `f`, whole, or its tube between the angles `tube`.
fn ring(f: Frame, [big, small]: [f64; 2], tube: [f64; 2]) -> (Surface, Extent2d) {
    let [big, small] = [big, small].map(Length::from_mm);
    let t = Torus::new(f, big, small, Sense::Forward).unwrap();
    let (lo, hi) = (
        t.from_step(Point2::new(0.0, tube[0])),
        t.from_step(Point2::new(TAU, tube[1])),
    );
    (
        Surface::Torus(t),
        Extent2d::from_bounds(lo.x, lo.y, hi.x, hi.y).unwrap(),
    )
}

const WHOLE: [f64; 2] = [0.0, TAU];

fn flat(f: Frame, half: f64) -> (Surface, Extent2d) {
    (
        Surface::Plane(Plane::new(f)),
        Extent2d::from_bounds(-half, -half, half, half).unwrap(),
    )
}

/// The plane `y = d` of the world, its normal along `+y`.
fn upright(d: f64, half: f64) -> (Surface, Extent2d) {
    flat(frame([0.0, d, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]), half)
}

/// A plane touching the inner equator to the bit, on both sides of the axis, both operand
/// orders, for a lemniscate (`R = 2r`), a slim and a fat tube: the figure of eight, exact.
#[test]
fn a_plane_touching_a_ring_toruss_inner_equator() {
    for k in [1.0, 1000.0] {
        for radii in [[10.0, 5.0], [23.0, 2.0], [10.0, 7.5]] {
            let [big, small] = radii.map(|r| r * k);
            let torus = ring(
                frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
                [big, small],
                WHOLE,
            );
            for d in [big - small, small - big] {
                let plane = upright(d, 4.0 * big);
                let t = torus_plane_parallel(big, small, d).unwrap();
                let mut swapped = t.clone();
                core::mem::swap(&mut swapped.a, &mut swapped.b);
                for (r, t) in [
                    (solve(&torus, &plane), &t),
                    (solve(&plane, &torus), &swapped),
                ] {
                    check(&r, t, big, 2);
                    let (curves, _) = pieces(&r);
                    assert!(curves.iter().all(|c| c.near == Length::ZERO));
                }
            }
        }
    }
}

/// A tube of which only a part is the face's: the eight is cut at the tube's two circles,
/// wherever they cross it, and what is left runs from the node to them.
#[test]
fn a_part_of_the_tube_cuts_the_eight() {
    let (big, small) = (10.0, 4.0);
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let plane = upright(big - small, 40.0);
    let pi = 0.5 * TAU;
    // The half turns of tube above the node's height and to either side of it.
    for (tube, lobes) in [
        ([pi, pi + 1.2], 2),
        ([pi, pi + 2.6], 2),
        ([pi - 0.4, pi + 2.0], 4),
    ] {
        let r = solve(&ring(f, [big, small], tube), &plane);
        let (curves, points) = pieces(&r);
        assert_eq!((curves.len(), points.len()), (lobes, 1), "{tube:?}");
        for c in curves {
            let (t0, t1) = (c.span.min(), c.span.max());
            let mut far = 0.0_f64;
            for i in 0..=200 {
                let p = c.curve.point(t0 + (t1 - t0) * f64::from(i) / 200.0);
                let out = fmath::hypot(p.x, p.y) - big;
                let turn = fmath::atan2(p.z, out).rem_euclid(TAU);
                // At the node the angle is read from rounding.
                if p.distance(points[0]) > 1e-6 {
                    assert!((tube[0] - 1e-7..=tube[1] + 1e-7).contains(&turn), "{turn}");
                }
                far = far.max((turn - pi).abs());
            }
            let side = [pi - tube[0], tube[1] - pi];
            assert!(
                side.iter().any(|s| (s - far).abs() <= 1e-6),
                "{tube:?}: a piece reaches {far}"
            );
        }
    }
}

/// A plane off a torus at the origin about `z` and the true section, in closed form: at the
/// tube angle `psi` the meridian circle's point at `theta` from the plane's side is on it where
/// `(R + r cos psi) s cos theta + r sin psi nz = at`.
struct Section {
    radii: [f64; 2],
    at: f64,
    nz: f64,
}

impl Section {
    fn normal(&self) -> Vec3 {
        Vec3::new(0.0, (1.0 - self.nz * self.nz).sqrt(), self.nz)
    }

    fn point(&self, psi: f64, side: f64) -> Option<Point3> {
        let [big, small] = self.radii;
        let (sn, cs) = fmath::sin_cos(psi);
        let (rho, z) = (big + small * cs, small * sn);
        let y = (self.at - z * self.nz) / self.normal().y;
        let x2 = (rho - y) * (rho + y);
        (x2 >= 0.0).then(|| Point3::new(side * x2.sqrt(), y, z))
    }

    /// The section's point near the node at `x` from it across the axis, above or below.
    fn beside(&self, x: f64, side: f64) -> Option<Point3> {
        let [big, small] = self.radii;
        let mut z = 0.0;
        for _ in 0..4 {
            let y = (self.at - z * self.nz) / self.normal().y;
            let out = fmath::hypot(x, y) - (big - small);
            z = side * (out * (2.0 * small - out)).max(0.0).sqrt();
            if out < 0.0 {
                return None;
            }
        }
        let y = (self.at - z * self.nz) / self.normal().y;
        Some(Point3::new(x, y, z))
    }

    /// The distance of `p` from the section away from the node: steps onto the plane and the
    /// torus together, by their gradients.
    fn off(&self, p: Point3) -> f64 {
        let ([big, small], n) = (self.radii, self.normal());
        let mut q = p;
        for _ in 0..6 {
            let rho = fmath::hypot(q.x, q.y);
            let tube = fmath::hypot(rho - big, q.z);
            let g = Vec3::new(
                q.x / rho * (rho - big) / tube,
                q.y / rho * (rho - big) / tube,
                q.z / tube,
            );
            let (a, b) = (small - tube, self.at - n.dot(q.to_vec()));
            let c = g.dot(n);
            let det = 1.0 - c * c;
            q = q + g * ((a - c * b) / det) + n * ((b - c * a) / det);
        }
        p.distance(q)
    }
}

/// Planes about the touch by less than the tolerance allows: the eight, its stated distance
/// holding the measured one and no more than a few times it; by more: the general path's.
/// Either side of the touch, leaning or not, both operand orders, in place and turned and
/// moved.
#[test]
fn a_plane_near_the_inner_equator_states_how_far() {
    let res = Resolution::new(Length::from_mm(1e-4)).unwrap();
    let none = [Accuracy::ZERO; 2];
    let tol = coincident(res, none[0], none[1]).mm();
    let placed = [
        frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        frame([31.0, -17.0, 5.5], [2.0, -1.0, 3.0], [1.0, 5.0, 1.0]),
    ];
    for radii in [[23.0_f64, 2.0], [10.0, 5.0], [10.0, 7.5]] {
        let [big, small] = radii;
        let inner = big - small;
        // The plane's distance past the touch whose opening is `part` of the tolerance.
        let gap = |part: f64| (part * tol) * (part * tol) / (2.0 * inner.max(small));
        for (side, part, lean) in [
            (1.0, 0.95, 0.0),
            (-1.0, 0.95, 0.0),
            (1.0, 0.3, 0.0),
            (-1.0, 0.3, 0.0),
            (1.0, 0.5, 0.2),
            (-1.0, 0.5, 0.2),
            (1.0, 0.0, 0.9),
            (1.0, 1.05, 0.0),
            (-1.0, 1.05, 0.0),
            (1.0, 0.0, 1.1),
        ] {
            let nz = lean * tol / (2.0 * small);
            let s = Section {
                radii,
                at: (1.0 - nz * nz).sqrt() * big - small + side * gap(part),
                nz,
            };
            let n = s.normal();
            for f in placed {
                let out = |v: Vec3| *f.x() * v.x + *f.y() * v.y + *f.z() * v.z;
                let x = out(Vec3::new(1.0, 0.0, 0.0));
                let own = Frame::new(f.origin() + out(n) * s.at, out(n), x).unwrap();
                let (torus, plane) = (ring(f, radii, WHOLE), flat(own, 4.0 * big));
                let what = format!("{radii:?} {side} {part} {lean}");
                for (a, b) in [(&torus, &plane), (&plane, &torus)] {
                    let r = intersect(&a.0, &a.1, &b.0, &b.1, none, res);
                    if part + lean > 1.0 {
                        assert!(matches!(r, Closed::General), "{what}: {r:?}");
                        continue;
                    }
                    let (curves, points) = pieces(&r);
                    assert_eq!((curves.len(), points.len()), (2, 1), "{what}");
                    let stated = curves[0].near.mm();
                    assert!(stated > 0.0 && stated <= tol, "{what}: {stated}");
                    let back = |p: Point3| {
                        let w = p - f.origin();
                        Point3::new(w.dot(*f.x()), w.dot(*f.y()), w.dot(*f.z()))
                    };
                    let node = back(points[0]);
                    let far = measured(&s, curves, &back, node);
                    // The dense points stand for the section to a thousandth of the opening.
                    assert!(far <= 1.002 * stated, "{what}: {far} past {stated}");
                    // Past the touch the branches open along the axis, short of it across; the
                    // bound is the wider of the two.
                    if lean == 0.0 {
                        let reach = if side > 0.0 { small } else { inner };
                        let opening = (2.0 * reach * gap(part)).sqrt();
                        assert!(far >= 0.99 * opening, "{what}: {far} of {opening}");
                        assert!(stated <= 1.01 * part * tol, "{what}: {stated}");
                    }
                }
            }
        }
    }
}

/// The most the curves stand off the section: within `NEAR` of the node against dense points of
/// it, and these against dense points of the curves; elsewhere by [`Section::off`].
fn measured(
    s: &Section,
    curves: &[IntersectionCurve],
    back: &dyn Fn(Point3) -> Point3,
    node: Point3,
) -> f64 {
    const NEAR: f64 = 1e-3;
    let small = s.radii[1];
    let (mut far, mut close) = (0.0_f64, Vec::new());
    for c in curves {
        let (t0, t1) = (c.span.min(), c.span.max());
        for i in 0..=2000 {
            let p = back(c.curve.point(t0 + (t1 - t0) * f64::from(i) / 2000.0));
            if p.distance(node) > NEAR {
                far = far.max(s.off(p));
            }
        }
        // Each end of a lobe, graded towards the node; the speed there is below 100 a unit.
        for (end, towards) in [(t0, 1.0), (t1, -1.0)] {
            for i in 0..=1500 {
                let p = back(c.curve.point(end + towards * 2e-7 * f64::from(i)));
                close.push(p);
            }
            let mut h = 3e-4;
            while back(c.curve.point(end + towards * h)).distance(node) < NEAR {
                close.push(back(c.curve.point(end + towards * h)));
                h += 2e-7;
            }
        }
    }
    let mut truth = Vec::new();
    for side in [-1.0, 1.0] {
        for i in -1000..=1000 {
            let psi = 0.5 * TAU + 2.0 * NEAR / small * f64::from(i) / 1000.0;
            truth.extend(s.point(psi, side));
            truth.extend(s.beside(2.0 * NEAR * f64::from(i) / 1000.0, side));
        }
    }
    let off = |from: &[Point3], to: &[Point3]| {
        from.iter()
            .filter(|p| p.distance(node) <= NEAR)
            .step_by(37)
            .map(|p| {
                to.iter()
                    .map(|q| p.distance(*q))
                    .fold(f64::INFINITY, f64::min)
            })
            .fold(0.0, f64::max)
    };
    far.max(off(&close, &truth)).max(off(&truth, &close))
}
