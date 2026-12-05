// Written for solidcorex. Apache-2.0.
//! Truth for pairs along one sweep: the rulings where a profile meets a circle or a line,
//! in closed form.

#![allow(clippy::unwrap_used, clippy::panic, clippy::float_cmp)]

use core::f64::consts::{FRAC_1_SQRT_2, TAU};

use scx_curve::Curve;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::Net;
use scx_nurbs_surface::NurbsSurface;
use scx_surface::{Cylinder, Plane, Surface};

use super::super::section::Order;
use super::super::{Contact, Intersection, IntersectionCurve};
use super::{cylinder, plane};

const TOL: f64 = 1e-5;
const RES: f64 = 1e-5;

fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Extent2d {
    Extent2d::from_bounds(x0, y0, x1, y1).unwrap()
}

/// The profile `points` (on `[0, 1]`, one Bezier span, weighted by `weights`) swept along
/// `z` over `[0, 5]` by a cubic in `u` (four rows): the sweep along `u`, the profile along
/// `v`.
fn swept(points: &[[f64; 3]], weights: Option<&[f64]>) -> NurbsSurface<3> {
    let q = points.len();
    let mut net = Vec::new();
    let mut ws = Vec::new();
    for i in 0..4 {
        let z = 5.0 * f64::from(i) / 3.0;
        for (j, p) in points.iter().enumerate() {
            net.push([p[0], p[1], p[2] + z]);
            ws.push(weights.map_or(1.0, |w| w[j]));
        }
    }
    let u = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let mut vk = vec![0.0; q];
    vk.extend(vec![1.0; q]);
    let v = KnotVector::new(q - 1, vk).unwrap();
    let weights = weights.map(|_| Net::new(4, q, ws).unwrap());
    NurbsSurface::new(u, v, Net::new(4, q, net).unwrap(), weights).unwrap()
}

/// The cylinder of radius `r` about the `z` axis, and its extent over heights `[-10, 10]`.
fn unit_cylinder(r: f64) -> (Surface, Cylinder, Extent2d) {
    let f = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let c = Cylinder::new(f, Length::from_mm(r), Sense::Forward).unwrap();
    (Surface::Cylinder(c), c, rect(0.0, -10.0, TAU * r, 10.0))
}

fn curves(x: Intersection) -> Vec<IntersectionCurve> {
    match x {
        Intersection::Pieces { curves, points } => {
            assert!(points.is_empty(), "{points:?}");
            curves
        }
        other => panic!("{other:?}"),
    }
}

/// The ruling's point at height 0 (`x`, `y`) and its span's length.
fn ruling(c: &IntersectionCurve) -> ([f64; 2], f64) {
    let Curve::Line(l) = &c.curve else {
        panic!("{:?}", c.curve)
    };
    let o = l.origin();
    let d = l.direction();
    let t = -o.z / d.z;
    let p = o + d * t;
    ([p.x, p.y], c.span.max() - c.span.min())
}

/// A straight profile across the unit circle at `y = 1/2`: two rulings where it crosses,
/// at `x = +- sqrt(3)/2`, the whole sweep long.
#[test]
fn a_profile_across_a_cylinder_meets_it_along_two_rulings() {
    let n = swept(
        &[
            [-2.0, 0.5, 0.0],
            [-2.0 / 3.0, 0.5, 0.0],
            [2.0 / 3.0, 0.5, 0.0],
            [2.0, 0.5, 0.0],
        ],
        None,
    );
    let (s, c, ce) = unit_cylinder(1.0);
    let x = cylinder(&n, &rect(0.0, 0.0, 1.0, 1.0), (&s, &c), &ce, TOL, RES, true).unwrap();
    let mut got: Vec<_> = curves(x)
        .iter()
        .map(|c| {
            assert_eq!(c.contact, Contact::Transversal);
            ruling(c)
        })
        .collect();
    got.sort_by(|a, b| a.0[0].total_cmp(&b.0[0]));
    let h = 3.0_f64.sqrt() / 2.0;
    assert_eq!(got.len(), 2);
    for (([x, y], len), want) in got.into_iter().zip([-h, h]) {
        assert!(
            (x - want).abs() < 1e-12 && (y - 0.5).abs() < 1e-12,
            "{x} {y}"
        );
        assert!((len - 5.0).abs() < 1e-12, "{len}");
    }
}

/// The profile `y = 1` touches the unit circle at `(0, 1)`: one tangent ruling there,
/// within the band the tolerance allows (`x^2 / 2 <= tol`).
#[test]
fn a_profile_touching_a_cylinder_meets_it_along_one_tangent_ruling() {
    let n = swept(
        &[
            [-2.0, 1.0, 0.0],
            [-2.0 / 3.0, 1.0, 0.0],
            [2.0 / 3.0, 1.0, 0.0],
            [2.0, 1.0, 0.0],
        ],
        None,
    );
    let (s, c, ce) = unit_cylinder(1.0);
    let x = cylinder(&n, &rect(0.0, 0.0, 1.0, 1.0), (&s, &c), &ce, TOL, RES, true).unwrap();
    let got = curves(x);
    assert_eq!(got.len(), 1);
    let one = got.first().unwrap();
    assert_eq!(one.contact, Contact::Tangent);
    let ([x, y], _) = ruling(one);
    assert!(
        x.abs() <= (2.0 * TOL).sqrt() && (y - 1.0).abs() <= TOL,
        "{x} {y}"
    );
}

/// The #18166 shape: a quarter of the circle of radius 1/2 about `(0, 3/2)` ends where it
/// touches the unit circle, at `(0, 1)`. The pair meets along that end ruling only, once.
#[test]
fn a_profile_ending_where_it_touches_a_cylinder_meets_it_along_its_end_ruling() {
    let n = swept(
        &[[0.5, 1.5, 0.0], [0.5, 1.0, 0.0], [0.0, 1.0, 0.0]],
        Some(&[1.0, FRAC_1_SQRT_2, 1.0]),
    );
    let (s, c, ce) = unit_cylinder(1.0);
    let x = cylinder(&n, &rect(0.0, 0.0, 1.0, 1.0), (&s, &c), &ce, TOL, RES, true).unwrap();
    let got = curves(x);
    assert_eq!(got.len(), 1, "{got:?}");
    let one = got.first().unwrap();
    assert_eq!(one.contact, Contact::Tangent);
    let ([x, y], len) = ruling(one);
    assert!(x.abs() <= 1e-12 && (y - 1.0).abs() <= 1e-12, "{x} {y}");
    assert!((len - 5.0).abs() < 1e-12, "{len}");
}

/// A profile apart from the cylinder by more than the tolerance: empty.
#[test]
fn a_profile_clear_of_a_cylinder_misses_it() {
    let n = swept(
        &[
            [-2.0, 1.1, 0.0],
            [-2.0 / 3.0, 1.1, 0.0],
            [2.0 / 3.0, 1.1, 0.0],
            [2.0, 1.1, 0.0],
        ],
        None,
    );
    let (s, c, ce) = unit_cylinder(1.0);
    let x = cylinder(&n, &rect(0.0, 0.0, 1.0, 1.0), (&s, &c), &ce, TOL, RES, true).unwrap();
    assert_eq!(x, Intersection::Empty);
}

/// A plane `x = 0.3` along the sweep crosses the straight profile along one ruling.
#[test]
fn a_plane_along_the_sweep_meets_the_profile_along_a_ruling() {
    let n = swept(
        &[
            [-2.0, 0.5, 0.0],
            [-2.0 / 3.0, 0.5, 0.0],
            [2.0 / 3.0, 0.5, 0.0],
            [2.0, 0.5, 0.0],
        ],
        None,
    );
    let p = Plane::new(Frame::new(Point3::new(0.3, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap());
    let pe = rect(-10.0, -10.0, 10.0, 10.0);
    let x = plane(
        &n,
        &rect(0.0, 0.0, 1.0, 1.0),
        &p,
        &pe,
        TOL,
        RES,
        Order::PlaneSecond,
    )
    .unwrap();
    let got = curves(x);
    assert_eq!(got.len(), 1);
    let one = got.first().unwrap();
    assert_eq!(one.contact, Contact::Transversal);
    let ([x, y], _) = ruling(one);
    assert!(
        (x - 0.3).abs() < 1e-12 && (y - 0.5).abs() < 1e-12,
        "{x} {y}"
    );
}

/// Rows that are not translates of the first (the last row turned): no extrusion, the pair
/// falls through.
#[test]
fn a_net_whose_rows_are_not_translates_falls_through() {
    let mut n = swept(
        &[
            [-2.0, 0.5, 0.0],
            [-2.0 / 3.0, 0.5, 0.0],
            [2.0 / 3.0, 0.5, 0.0],
            [2.0, 0.5, 0.0],
        ],
        None,
    );
    let mut pts = n.points().points().to_vec();
    if let Some(p) = pts.last_mut() {
        p[1] += 1e-3;
    }
    n = NurbsSurface::new(
        n.knot_vector(scx_nurbs_surface::ParamAxis::U).clone(),
        n.knot_vector(scx_nurbs_surface::ParamAxis::V).clone(),
        Net::new(4, 4, pts).unwrap(),
        None,
    )
    .unwrap();
    let (s, c, ce) = unit_cylinder(1.0);
    assert!(cylinder(&n, &rect(0.0, 0.0, 1.0, 1.0), (&s, &c), &ce, TOL, RES, true).is_none());
}
