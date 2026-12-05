// Written for solidcorex. Apache-2.0.
//! Truth tests of [`BSplineVolume`]: maps whose closed form is known (the identity, an
//! affine map), from the linear precision of B-splines (`sum N_i(t) g_i = t` for the Greville
//! abscissae `g_i`), never from the pin's output.

use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;

use super::{BSplineVolume, KnotJoin, VolumeAxis, VolumeError};

fn knots(degree: usize, interior: &[f64]) -> KnotVector {
    let mut k = vec![0.0; degree + 1];
    k.extend_from_slice(interior);
    k.extend(std::iter::repeat_n(1.0, degree + 1));
    KnotVector::new(degree, k).unwrap()
}

/// The Greville abscissae of `kv`.
fn greville(kv: &KnotVector) -> Vec<f64> {
    let p = kv.degree();
    #[allow(clippy::cast_precision_loss)]
    let g = |i: usize| kv.knots()[i + 1..=i + p].iter().sum::<f64>() / p as f64;
    (0..kv.point_count()).map(g).collect()
}

/// The volume over `kvs` whose control point `(i, j, k)` is `f` of the Greville point.
fn lattice(kvs: [KnotVector; 3], f: impl Fn(Point3) -> Point3) -> BSplineVolume {
    let [gu, gv, gw] = [&kvs[0], &kvs[1], &kvs[2]].map(greville);
    let mut points = Vec::new();
    for &u in &gu {
        for &v in &gv {
            for &w in &gw {
                points.push(f(Point3::new(u, v, w)));
            }
        }
    }
    BSplineVolume::new(kvs, points, None).unwrap()
}

/// Parameter points across the domain, dyadic where `dyadic`.
fn samples(dyadic: bool) -> Vec<[f64; 3]> {
    let ts: Vec<f64> = if dyadic {
        (0..=8).map(|k| f64::from(k) / 8.0).collect()
    } else {
        (0..=6)
            .map(|k| f64::from(k) / 6.0 + 0.0137 * f64::from(k % 2))
            .map(|t| t.min(1.0))
            .collect()
    };
    let mut out = Vec::new();
    for &u in &ts {
        for &v in &ts {
            for &w in &ts {
                out.push([u, v, w]);
            }
        }
    }
    out
}

#[test]
fn trilinear_identity_is_exact() {
    // degree 1 on the unit cube's corners: V(u, v, w) = (u, v, w), with every basis value
    // and product exact at dyadic parameters
    let vol = lattice([knots(1, &[]), knots(1, &[]), knots(1, &[])], |p| p);
    for uvw in samples(true) {
        assert_eq!(vol.map(uvw).unwrap(), Point3::from_array(uvw), "{uvw:?}");
    }
}

#[test]
fn higher_degree_identity_to_rounding() {
    // degrees 2, 3, 2 over interior knots, control points at the Greville points: linear
    // precision gives the identity, to the rounding of the sums
    let vol = lattice(
        [
            knots(2, &[0.3, 0.6]),
            knots(3, &[0.5]),
            knots(2, &[0.25, 0.25]),
        ],
        |p| p,
    );
    for uvw in samples(false) {
        let q = vol.map(uvw).unwrap();
        assert!(
            q.distance(Point3::from_array(uvw)) <= 64.0 * f64::EPSILON,
            "{uvw:?} {q:?}"
        );
    }
    assert_eq!(
        vol.map([0.0, 0.0, 0.0]).unwrap(),
        Point3::new(0.0, 0.0, 0.0)
    );
}

#[test]
fn affine_lattice_is_the_affine_map() {
    // control points A g + b give V = A uvw + b (affine precision)
    let a = Affine::from_axes(
        Vec3::new(2.0, 0.5, 0.0),
        Vec3::new(-0.25, 1.0, 0.75),
        Vec3::new(0.0, -1.0, 3.0),
        Point3::new(10.0, -4.0, 1.5),
    );
    let vol = lattice([knots(2, &[0.4]), knots(1, &[0.5]), knots(3, &[])], |p| {
        a.apply(p)
    });
    for uvw in samples(false) {
        let q = vol.map(uvw).unwrap();
        let want = a.apply(Point3::from_array(uvw));
        assert!(
            q.distance(want) <= 1e3 * f64::EPSILON,
            "{uvw:?} {q:?} {want:?}"
        );
    }
    // the transform of the identity volume is the same map
    let moved = lattice([knots(2, &[0.4]), knots(1, &[0.5]), knots(3, &[])], |p| p)
        .transformed(&a)
        .unwrap();
    for uvw in samples(true) {
        let q = moved.map(uvw).unwrap();
        assert!(q.distance(vol.map(uvw).unwrap()) <= 1e3 * f64::EPSILON);
    }
}

#[test]
fn rational_weights_cancel_on_a_flat_lattice() {
    // equal weights leave the map unchanged; unequal ones on the trilinear cube move the
    // interior but keep the corners
    let kvs = || [knots(1, &[]), knots(1, &[]), knots(1, &[])];
    let plain = lattice(kvs(), |p| p);
    let pts = plain.points().to_vec();
    let even = BSplineVolume::new(kvs(), pts.clone(), Some(vec![3.0; 8])).unwrap();
    for uvw in samples(true) {
        assert_eq!(even.map(uvw).unwrap(), plain.map(uvw).unwrap());
    }
    let mut w = vec![1.0; 8];
    w[7] = 4.0;
    let skew = BSplineVolume::new(kvs(), pts, Some(w)).unwrap();
    assert_eq!(
        skew.map([1.0, 1.0, 1.0]).unwrap(),
        Point3::new(1.0, 1.0, 1.0)
    );
    // at the centre every basis product is 1/8: x = (sum N w x) / (sum N w), the four
    // corners at x = 1 weighing 1 + 1 + 1 + 4 of 7 + 4, so x = 7 / 11
    let c = skew.map([0.5, 0.5, 0.5]).unwrap();
    assert!((c.x - 7.0 / 11.0).abs() <= 4.0 * f64::EPSILON, "{c:?}");
}

#[test]
fn bound_guess_joins() {
    let vol = lattice(
        [knots(2, &[0.5, 0.5]), knots(1, &[]), knots(3, &[0.5])],
        |p| p,
    );
    let b = vol.bound([(0.0, 1.0); 3]).unwrap();
    assert_eq!(
        (b.min(), b.max()),
        (Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 1.0, 1.0))
    );
    assert!(vol.bound([(0.0, 1.5), (0.0, 1.0), (0.0, 1.0)]).is_none());
    // the nearest control point's Greville point
    assert_eq!(vol.guess(Point3::new(0.49, 0.9, -1.0)), [0.5, 1.0, 0.0]);
    // U: the doubled knot of a quadratic is C0, a break below tangency; W: C2 at 1/2
    assert_eq!(
        vol.joins(VolumeAxis::U),
        vec![
            (0.0, KnotJoin::Broken),
            (0.5, KnotJoin::C(0)),
            (1.0, KnotJoin::Broken)
        ]
    );
    assert_eq!(vol.joins(VolumeAxis::W)[1], (0.5, KnotJoin::C(2)));
    assert!(vol.has_breaks());
    assert!(!lattice([knots(3, &[0.5]), knots(1, &[]), knots(2, &[0.5])], |p| p).has_breaks());
    assert_eq!(vol.domain_holds([(0.1, 0.9); 3]), Some(true));
    assert_eq!(
        vol.domain_holds([(2.0, 3.0), (0.1, 0.9), (0.1, 0.9)]),
        Some(false)
    );
    assert_eq!(vol.domain_holds([(0.5, 1.5), (0.1, 0.9), (0.1, 0.9)]), None);
}

#[test]
fn refusals_are_named() {
    let kvs = || [knots(1, &[]), knots(1, &[]), knots(1, &[])];
    let pts = vec![Point3::new(0.0, 0.0, 0.0); 8];
    assert_eq!(
        BSplineVolume::new(kvs(), pts[..7].to_vec(), None),
        Err(VolumeError::LatticeSize {
            expected: 8,
            got: 7
        })
    );
    let mut w = vec![1.0; 8];
    w[2] = 0.0;
    assert_eq!(
        BSplineVolume::new(kvs(), pts.clone(), Some(w)),
        Err(VolumeError::BadWeight { index: 2 })
    );
    let vol = BSplineVolume::new(kvs(), pts, None).unwrap();
    assert_eq!(
        vol.map([0.5, 1.5, 0.5]),
        Err(VolumeError::OutsideDomain {
            uvw: [0.5, 1.5, 0.5]
        })
    );
}

/// The pin's pseudo box (`EvaluateBoundingBoxSimple`): on a lattice turned 30 degrees about
/// z its axes are the lattice's U and V directions, so the box is the turned unit cube
/// itself, volume 1, where the axis-aligned box is larger; a lattice flat in U (its U
/// direction nothing) is boxed on the coordinate axes; a parameter box past the domain has
/// none.
#[test]
fn pseudo_bound_lies_on_the_lattice_directions() {
    let (s, c) = (0.5, 3.0_f64.sqrt() / 2.0);
    let turn = |p: Point3| Point3::new(c * p.x - s * p.y, s * p.x + c * p.y, p.z);
    let vol = lattice([knots(2, &[0.5]), knots(1, &[]), knots(1, &[])], turn);
    let b = vol.pseudo_bound([(0.0, 1.0); 3]).unwrap();
    let [x, y, _] = b.basis().vectors();
    assert!((x + Vec3::new(c, s, 0.0)).length() < 1e-15, "{x:?}");
    assert!((y + Vec3::new(-s, c, 0.0)).length() < 1e-15, "{y:?}");
    assert!((b.volume() - 1.0).abs() < 1e-12, "{}", b.volume());
    for corner in [0.0, 1.0].iter().flat_map(|&u| {
        [0.0, 1.0]
            .iter()
            .flat_map(move |&v| [0.0, 1.0].map(|w| Point3::new(u, v, w)))
    }) {
        assert!(b.contains_point(turn(corner), 1e-12), "{corner:?}");
    }
    let aligned = vol.bound([(0.0, 1.0); 3]).unwrap();
    let size = aligned.max() - aligned.min();
    assert!(size.x * size.y * size.z > 1.3, "{size:?}");
    let flat = lattice([knots(1, &[]), knots(1, &[]), knots(1, &[])], |p| {
        Point3::new(0.0, p.y, p.z)
    });
    let f = flat.pseudo_bound([(0.0, 1.0); 3]).unwrap();
    assert_eq!(f.basis().vectors(), [Vec3::X, Vec3::Y, Vec3::Z]);
    assert!(
        vol.pseudo_bound([(0.0, 1.5), (0.0, 1.0), (0.0, 1.0)])
            .is_none()
    );
}
