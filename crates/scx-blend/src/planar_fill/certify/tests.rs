// Written for solidcorex. Apache-2.0.
//! The convexity certificate (the pin's unit tests in `blend_setback/certify.rs`, #13775).
#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::{Point3, Vec3};

use super::{axis, certified_convex, sides_on_planes};
use crate::planar_fill::{FacePlane, FillSide, HomNet, Work};

fn worked<T>(f: impl FnOnce(&mut Work<'_>) -> T) -> T {
    f(&mut Work {
        budget: &mut Budget::new(1_000_000),
        stop: &Stop::new(),
    })
}

/// One side on the plane through `point` of normal `normal`; its section and direction are
/// not read by the certificate.
fn side(point: Point3, normal: Vec3) -> FillSide {
    FillSide {
        section: vec![[0.0, 0.0, 0.0, 1.0]; 3],
        toward: Vec3::new(1.0, 0.0, 0.0),
        face: FacePlane { point, normal },
    }
}

/// A saddle whose side `v = 0` stands `2^-42` times its slope off the plane z = 0 (and its
/// cross derivative more), once marked as on its plane by a reference tolerance and certified
/// that way, while against the parallel plane z = 1 it was refused: the mark now takes only
/// the construction's rounding, and the saddle is refused at either plane (#13775).
#[test]
fn a_side_only_near_its_plane_keeps_its_curvature() {
    let a = scx_num::fmath::powi(2.0, -42);
    let u = [0.0, 0.5, 2.0];
    let v = [0.0, 0.0, 1.0];
    let mut pts = Vec::new();
    for (i, &cu) in u.iter().enumerate() {
        for (j, &dv) in v.iter().enumerate() {
            let (x, y) = (i as f64 * 0.5, j as f64 * 0.5);
            pts.push([x, y, a * (cu * y + 128.0 * dv), 1.0]);
        }
    }
    let net = HomNet { p: 2, q: 2, pts };
    let e = Vec3::new(0.0, 0.0, 1.0);
    for z in [0.0, 1.0] {
        let sides = [side(Point3::new(0.0, 0.0, z), e)];
        let on = sides_on_planes(&sides, std::slice::from_ref(&net));
        assert_eq!(on, vec![false, false], "the saddle counts as on z = {z}");
        let certified = worked(|w| certified_convex(std::slice::from_ref(&net), &on, e, w));
        assert!(
            !certified.unwrap(),
            "the saddle was certified against z = {z}"
        );
    }
}

/// The construction's own sides stay marked: a patch whose first two columns lie on the plane
/// exactly and whose rest is convex (`z = v^2`) marks its side, and is certified through it,
/// `l = m = 0` there by the mark and not by rounding.
#[test]
fn a_side_exactly_on_its_plane_is_marked_and_certified() {
    let mut pts = Vec::new();
    for i in 0..3 {
        for j in 0..3 {
            let (x, y) = (f64::from(i) * 0.5, f64::from(j) * 0.5);
            pts.push([x, y, if j < 2 { 0.0 } else { 1.0 }, 1.0]);
        }
    }
    let net = HomNet { p: 2, q: 2, pts };
    let e = Vec3::new(0.0, 0.0, 1.0);
    let sides = [side(Point3::ORIGIN, e)];
    let on = sides_on_planes(&sides, std::slice::from_ref(&net));
    assert_eq!(on, vec![true, false]);
    let certified = worked(|w| certified_convex(std::slice::from_ref(&net), &on, e, w));
    assert!(certified.unwrap());
}

/// The same patch bent the other way (`z = -v^2`) is certified about `-e`, not about `e`: the
/// certificate is one-sided.
#[test]
fn a_patch_bending_the_other_way_is_certified_about_the_other_axis() {
    let mut pts = Vec::new();
    for i in 0..3 {
        for j in 0..3 {
            let (x, y) = (f64::from(i) * 0.5, f64::from(j) * 0.5);
            pts.push([x, y, if j < 2 { 0.0 } else { -1.0 }, 1.0]);
        }
    }
    let net = HomNet { p: 2, q: 2, pts };
    let e = Vec3::new(0.0, 0.0, 1.0);
    let on = [true, false];
    let nets = std::slice::from_ref(&net);
    assert!(!worked(|w| certified_convex(nets, &on, e, w)).unwrap());
    assert!(worked(|w| certified_convex(nets, &on, -e, w)).unwrap());
}

/// A box corner's rounds lie inside their faces: the axis is the faces' outward normals summed
/// and negated, into the material; the step corner of both convexities has none.
#[test]
fn the_axis_is_into_the_material_at_a_convex_corner_and_none_at_a_mixed_one() {
    // the box x, y, z < 0 rounded 1 at its corner, each section a quarter's chord control
    // polygon from one face to the next
    let section = |a: [f64; 3], b: [f64; 3]| {
        let m = [
            (a[0] + b[0]) * 0.5,
            (a[1] + b[1]) * 0.5,
            (a[2] + b[2]) * 0.5,
        ];
        vec![
            [a[0], a[1], a[2], 1.0],
            [m[0], m[1], m[2], 1.0],
            [b[0], b[1], b[2], 1.0],
        ]
    };
    let plane = |n: Vec3| FacePlane {
        point: Point3::ORIGIN,
        normal: n,
    };
    let (x, y, z) = (
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    );
    let sides = vec![
        FillSide {
            section: section([-3.0, 0.0, -1.0], [-3.0, -1.0, 0.0]),
            toward: x,
            face: plane(y),
        },
        FillSide {
            section: section([-1.0, -3.0, 0.0], [0.0, -3.0, -1.0]),
            toward: y,
            face: plane(z),
        },
        FillSide {
            section: section([0.0, -1.0, -3.0], [-1.0, 0.0, -3.0]),
            toward: z,
            face: plane(x),
        },
    ];
    let e = axis(&sides).unwrap();
    let want = -(y + z + x).normalized().unwrap().as_vec();
    assert!((e - want).length() < 1e-15, "{e:?}");
    let mut mixed = sides;
    mixed[1].face = plane(-z);
    assert!(axis(&mixed).is_none());
}
