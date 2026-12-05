// Written for solidcorex. Apache-2.0.
//! [`surface_shape`], the pin's `surface_type` (`N_SrfType`): every kind its goldens'
//! generator reaches (`nlib.srf_nurb`: planes, cylinders, cones, spheres, tori, general
//! revolutions, extrusions, ruled and free-form surfaces), built here from curves as the
//! generator builds them, and the pin's own `normal_and_type_of_plane`. The analytic kinds
//! come from [`scx_surface::recognize`], proved; the others from stations.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::panic
)]

use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::units::{Accuracy, Length};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{RevolvedShape, Rulings, Surface, SurfaceShape, surface_shape};

const TOL: f64 = 1e-6;
const S: f64 = core::f64::consts::FRAC_1_SQRT_2;

fn shape(s: &NurbsSurface<3>) -> SurfaceShape {
    let acc = Accuracy::new(Length::from_mm(TOL)).unwrap();
    surface_shape(s, acc, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

/// The analytic surface [`surface_shape`] proved, its deviation within the accuracy.
fn analytic(s: &NurbsSurface<3>) -> Surface {
    match shape(s) {
        SurfaceShape::Analytic(r) => {
            assert!(r.deviation.mm() <= TOL, "{:?}", r.deviation);
            r.surface
        }
        other => panic!("{other:?}"),
    }
}

fn kv(p: usize, k: &[f64]) -> KnotVector {
    KnotVector::new(p, k.to_vec()).unwrap()
}

fn curve2(p: usize, k: &[f64], pts: &[[f64; 2]], w: Option<&[f64]>) -> NurbsCurve<2> {
    NurbsCurve::new(kv(p, k), pts.to_vec(), w.map(<[f64]>::to_vec)).unwrap()
}

fn curve3(p: usize, k: &[f64], pts: &[[f64; 3]]) -> NurbsCurve<3> {
    NurbsCurve::new(kv(p, k), pts.to_vec(), None).unwrap()
}

const CIRCLE_KNOTS: [f64; 12] = [
    0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
];
const CIRCLE_WEIGHTS: [f64; 9] = [1.0, S, 1.0, S, 1.0, S, 1.0, S, 1.0];

/// The circle of `radius` about `center`, from its point at angle 0, of nine points.
fn circle(center: [f64; 2], radius: f64) -> NurbsCurve<2> {
    let unit = [
        [1.0, 0.0],
        [1.0, 1.0],
        [0.0, 1.0],
        [-1.0, 1.0],
        [-1.0, 0.0],
        [-1.0, -1.0],
        [0.0, -1.0],
        [1.0, -1.0],
        [1.0, 0.0],
    ];
    let pts: Vec<[f64; 2]> = unit
        .iter()
        .map(|&[x, y]| [center[0] + radius * x, center[1] + radius * y])
        .collect();
    curve2(2, &CIRCLE_KNOTS, &pts, Some(&CIRCLE_WEIGHTS))
}

/// `profile`, in `[x, z]`, revolved about z: circles along v.
fn revolved(profile: &NurbsCurve<2>) -> NurbsSurface<3> {
    NurbsSurface::swung(profile, &circle([0.0, 0.0], 1.0), 1.0).unwrap()
}

fn revolution(s: &NurbsSurface<3>) -> RevolvedShape {
    match shape(s) {
        SurfaceShape::Revolution(r) => {
            assert_eq!(r.circles_along, ParamAxis::V);
            assert_eq!(r.owed, Owed::SurfaceShapeSamples);
            assert!((r.angle - 360.0).abs() < TOL, "{}", r.angle);
            let a = r.axis;
            assert!(
                a[0].abs() < TOL && a[1].abs() < TOL && (a[2].abs() - 1.0).abs() < TOL,
                "{a:?}"
            );
            r
        }
        other => panic!("{other:?}"),
    }
}

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() < 1e-9
}

/// The pin's `normal_and_type_of_plane`: the bilinear `flat()` is a plane, its third corner
/// `(2, 1, 0)`.
#[test]
fn the_pins_flat_patch_is_a_plane() {
    let pts = vec![
        [0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [2.0, 0.0, 0.0],
        [2.0, 1.0, 0.0],
    ];
    let s = NurbsSurface::<3>::new(
        kv(1, &[0.0, 0.0, 1.0, 1.0]),
        kv(1, &[0.0, 0.0, 1.0, 1.0]),
        Net::new(2, 2, pts).unwrap(),
        None,
    )
    .unwrap();
    let Surface::Plane(p) = analytic(&s) else {
        panic!()
    };
    let z = p.frame().z().as_vec();
    assert!(z.x.abs() < 1e-12 && z.y.abs() < 1e-12, "{z:?}");
    assert!(p.frame().origin().z.abs() < 1e-12);
}

/// A flat net with a curved boundary is a plane here, proved: the pin also asks the
/// boundary rows to be straight and answers no plane (module docs of `surface_shape`).
#[test]
fn a_flat_net_with_a_bent_side_is_a_plane() {
    let mut pts = Vec::new();
    for i in 0..3 {
        for j in 0..3 {
            let bulge = if i == 0 && j == 1 { 0.3 } else { 0.0 };
            pts.push([i as f64 - bulge, j as f64, 0.0]);
        }
    }
    let k = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let s =
        NurbsSurface::<3>::new(kv(2, &k), kv(2, &k), Net::new(3, 3, pts).unwrap(), None).unwrap();
    assert!(matches!(analytic(&s), Surface::Plane(_)));
}

/// The axis of an analytic kind's frame, `z` up to sign.
fn on_z(z: scx_num::vector3d::Vec3) -> bool {
    z.x.abs() < 1e-9 && z.y.abs() < 1e-9 && (z.z.abs() - 1.0).abs() < 1e-9
}

#[test]
fn a_straight_profile_parallel_to_the_axis_is_a_cylinder() {
    let s = revolved(&curve2(
        1,
        &[0.0, 0.0, 1.0, 1.0],
        &[[2.0, 0.0], [2.0, 3.0]],
        None,
    ));
    let Surface::Cylinder(c) = analytic(&s) else {
        panic!()
    };
    assert!(close(c.radius().mm(), 2.0), "{:?}", c.radius());
    assert!(on_z(c.frame().z().as_vec()));
}

#[test]
fn a_slanted_profile_is_a_cone() {
    let s = revolved(&curve2(
        1,
        &[0.0, 0.0, 1.0, 1.0],
        &[[1.0, 0.0], [3.0, 3.0]],
        None,
    ));
    let Surface::Cone(c) = analytic(&s) else {
        panic!()
    };
    // radius 1 at z = 0, 3 at z = 3: the half-angle's tangent is 2/3
    assert!(
        close(c.half_angle().tan().abs(), 2.0 / 3.0),
        "{}",
        c.half_angle()
    );
    assert!(on_z(c.frame().z().as_vec()));
}

/// A half circle with its ends on the axis: a sphere, its poles included.
#[test]
fn a_half_circle_on_the_axis_is_a_sphere() {
    let half = curve2(
        2,
        &[0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0],
        &[[0.0, -2.0], [2.0, -2.0], [2.0, 0.0], [2.0, 2.0], [0.0, 2.0]],
        Some(&[1.0, S, 1.0, S, 1.0]),
    );
    let Surface::Sphere(c) = analytic(&revolved(&half)) else {
        panic!()
    };
    assert!(close(c.radius().mm(), 2.0), "{:?}", c.radius());
    let o = c.frame().origin();
    assert!(
        o.x.abs() < 1e-9 && o.y.abs() < 1e-9 && o.z.abs() < 1e-9,
        "{o:?}"
    );
}

#[test]
fn a_circle_off_the_axis_is_a_torus() {
    let Surface::Torus(t) = analytic(&revolved(&circle([5.0, 0.0], 1.0))) else {
        panic!()
    };
    assert!(
        close(t.minor().mm(), 1.0) && close(t.major().mm(), 5.0),
        "{t:?}"
    );
    assert!(on_z(t.frame().z().as_vec()));
}

#[test]
fn any_other_profile_is_a_general_revolution_in_its_plane() {
    let k = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    let profile = curve2(
        3,
        &k,
        &[[1.0, 0.0], [2.0, 1.0], [1.5, 2.0], [3.0, 3.0]],
        None,
    );
    let r = revolution(&revolved(&profile));
    let (profile, plane_normal) = (r.profile, r.plane_normal);
    assert_eq!(profile.points()[0], [1.0, 0.0, 0.0]);
    let n = plane_normal.unwrap();
    assert!(
        n[0].abs() < TOL && (n[1].abs() - 1.0).abs() < TOL && n[2].abs() < TOL,
        "{n:?}"
    );
}

/// A revolution turned off the coordinate axes keeps its kind; the axis follows.
#[test]
fn a_tilted_cylinder_is_still_one() {
    let s = revolved(&curve2(
        1,
        &[0.0, 0.0, 1.0, 1.0],
        &[[2.0, 0.0], [2.0, 3.0]],
        None,
    ));
    let (c, sn) = (0.6_f64, 0.8_f64);
    let pts = s
        .points()
        .map(|&[x, y, z]| [x, c * y - sn * z, sn * y + c * z]);
    let s = s.with_points(pts).unwrap();
    let Surface::Cylinder(k) = analytic(&s) else {
        panic!()
    };
    assert!(close(k.radius().mm(), 2.0));
    let a = k.frame().z().as_vec();
    assert!(
        a.x.abs() < 1e-9 && (a.y.abs() - sn).abs() < 1e-9 && (a.z.abs() - c).abs() < 1e-9,
        "{a:?}"
    );
}

#[test]
fn a_curve_moved_along_a_line_is_an_extrusion() {
    let k = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    let section = curve3(
        3,
        &k,
        &[[0.0; 3], [1.0, 2.0, 0.0], [2.0, -1.0, 0.0], [3.0, 0.0, 0.0]],
    );
    let path = curve3(1, &[0.0, 0.0, 1.0, 1.0], &[[0.0; 3], [0.0, 1.0, 4.0]]);
    let s = NurbsSurface::translational(&section, &path).unwrap();
    let SurfaceShape::Ruled(r) = shape(&s) else {
        panic!()
    };
    assert_eq!(r.rulings_along, ParamAxis::V);
    assert_eq!(r.owed, Owed::SurfaceShapeSamples);
    assert_eq!(r.first.points(), section.points());
    assert_eq!(
        r.rulings,
        Rulings::Extrusion {
            direction: [0.0, 1.0, 4.0]
        }
    );
}

#[test]
fn lines_between_two_unlike_curves_are_ruled() {
    let pts = vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [2.0, 0.0, 0.0],
        [0.0, 1.0, 1.0],
        [1.0, 1.0, 2.0],
        [2.0, 1.0, 1.0],
    ];
    let s = NurbsSurface::<3>::new(
        kv(1, &[0.0, 0.0, 1.0, 1.0]),
        kv(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
        Net::new(2, 3, pts).unwrap(),
        None,
    )
    .unwrap();
    let SurfaceShape::Ruled(r) = shape(&s) else {
        panic!()
    };
    assert_eq!(r.rulings_along, ParamAxis::U);
    assert_eq!(
        r.first.points(),
        &[[0.0; 3], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]]
    );
    let Rulings::Between { second } = r.rulings else {
        panic!()
    };
    assert_eq!(
        second.points(),
        &[[0.0, 1.0, 1.0], [1.0, 1.0, 2.0], [2.0, 1.0, 1.0]]
    );
}

#[test]
fn a_bump_is_free_form() {
    let mut pts = Vec::new();
    for i in 0..3 {
        for j in 0..3 {
            let z = if i == 1 && j == 1 {
                1.0
            } else {
                0.1 * (i * j) as f64
            };
            pts.push([i as f64, j as f64, z]);
        }
    }
    let k = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let s =
        NurbsSurface::<3>::new(kv(2, &k), kv(2, &k), Net::new(3, 3, pts).unwrap(), None).unwrap();
    assert_eq!(shape(&s), SurfaceShape::FreeForm);
}
