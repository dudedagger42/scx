// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-kernel/src/geom/affine_fit.rs` (pin
// 08ddd4cd09, #8877), which has no upstream.
// Changes: the map is scx's [`Affine`] (column images of the axes and a translation), points
// are [`Point3`]. The pin's `from_frame` is `Affine::from_axes`, and its `point` and `vector`
// are `Affine::apply` and `Affine::apply_vec`: `apply` adds the translation first where the
// pin added it last, a rounding of the last bit at most, which the residual test does not
// see. The determinant floor is the sign of an exact `Expansion`, where the pin summed its own
// expansion: the same test.
//! Corresponding point sets and the rigid or affine maps that carry one onto the other, every
//! pair within the residual; and the small frame helpers the Forms cage placements use.
//!
//! | Rust | solidcore (`geom::affine_fit`) |
//! |---|---|
//! | [`Fit`], [`between`] (`farthest`, `rigid`, `fit_pairs`) | `Fit`, `between` (and its helpers) |
//! | [`proper_axes`], [`frame`], [`mapped_axes`] | `proper_axes`, `frame`, `mapped_axes` |
//! | [`frame_vector`], [`frame_point`] | `frame_vector`, `frame_point` |
//! | [`rigid_motion`] | `rigid_motion` |
//! | `Affine::from_axes`, `Affine::apply`, `Affine::apply_vec` | `from_frame`, `point`, `vector` |

use crate::certified::Verdict;
use crate::expansion::Expansion;
use crate::math::Affine;
use crate::vector3d::{Point3, Vec3};

/// A fit of a whole point set: a map that keeps the distances between the points, or one
/// that also stretches them.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Fit {
    /// Every distance between the points is kept.
    Rigid(Affine),
    /// A map of positive determinant that stretches the points.
    Affine(Affine),
}

/// A direction at most this long has none (the pin's `DIRECTION_EPS`).
const DIRECTION_EPS: f64 = 1e-9;
/// The largest distance a fitted point may land from its partner (the pin's `RESIDUAL`).
const RESIDUAL: f64 = 1e-8;
/// Two shifts within this are one translation (the pin's).
const SAME_SHIFT: f64 = 1e-9;
/// The smallest determinant of an affine fit, against the product of its edges and alone
/// (the pin's).
const DETERMINANT_FLOOR: f64 = 1e-12;

fn unit(v: Vec3) -> Option<Vec3> {
    let len = v.length();
    (len > DIRECTION_EPS && len.is_finite()).then(|| v / len)
}

/// Whether `[x, y, z]` is a right-handed orthonormal frame to within `tolerance`, which must
/// be finite and in `[0, 1)`.
#[must_use]
pub fn proper_axes([x, y, z]: [Vec3; 3], tolerance: f64) -> bool {
    tolerance.is_finite()
        && (0.0..1.0).contains(&tolerance)
        && [x, y, z]
            .iter()
            .all(|&v| v.is_finite() && (v.length_squared() - 1.0).abs() <= tolerance)
        && x.dot(y).abs() <= tolerance
        && y.dot(z).abs() <= tolerance
        && z.dot(x).abs() <= tolerance
        && x.cross(y).dot(z) >= 1.0 - tolerance
}

/// The right-handed orthonormal frame whose first axis is along `x` and whose xy-plane holds
/// `xy`; `None` where either direction has no length or they are parallel.
#[must_use]
pub fn frame(x: Vec3, xy: Vec3) -> Option<[Vec3; 3]> {
    let x = unit(x)?;
    let z = unit(x.cross(xy))?;
    Some([x, z.cross(x), z])
}

/// The frame of the images under `map` of the first two axes of `axes`, by [`frame`].
#[must_use]
pub fn mapped_axes(map: &Affine, [x, y, _]: [Vec3; 3]) -> Option<[Vec3; 3]> {
    frame(map.apply_vec(x), map.apply_vec(y))
}

/// The components of `v` in the orthonormal frame `axes`.
#[must_use]
pub fn frame_vector([x, y, z]: [Vec3; 3], v: Vec3) -> Vec3 {
    Vec3::new(v.dot(x), v.dot(y), v.dot(z))
}

/// The coordinates of `point` in the orthonormal frame `axes` at `origin`.
#[must_use]
pub fn frame_point(origin: Point3, axes: [Vec3; 3], point: Point3) -> Vec3 {
    frame_vector(axes, point - origin)
}

/// The turn by `angle` about the line through `origin` along `axis`, then the move by
/// `translation`. A turn within `angle_tolerance` of zero is taken about z, so a zero axis
/// does not refuse it. `None` for an input not finite, a negative tolerance, an axis with no
/// direction under a real turn, or a map not finite.
#[must_use]
pub fn rigid_motion(
    translation: Vec3,
    origin: Point3,
    axis: Vec3,
    angle: f64,
    angle_tolerance: f64,
) -> Option<Affine> {
    if !translation.is_finite()
        || !origin.is_finite()
        || !angle.is_finite()
        || !angle_tolerance.is_finite()
        || angle_tolerance < 0.0
    {
        return None;
    }
    let axis = if angle.abs() > angle_tolerance {
        unit(axis)?
    } else {
        Vec3::Z
    };
    let turn = Affine::rotation(origin, axis, angle).ok()?;
    let map = Affine::translation(translation) * turn;
    map.is_finite().then_some(map)
}

/// The map that carries each `pairs.0` onto its `pairs.1`, every point within the residual:
/// a translation or a rigid motion where one fits, else a proper affine map. Points in one
/// plane say nothing of the stretch along its normal: the map takes the normal to the mapped
/// plane's normal, its length the geometric mean of the two stretches in the plane. `None`
/// for a point not finite, an empty set, a map that reverses or collapses, or a set no map
/// fits.
#[must_use]
pub fn between(pairs: impl Iterator<Item = (Point3, Point3)> + Clone) -> Option<Fit> {
    if pairs.clone().any(|(p, q)| !p.is_finite() || !q.is_finite()) {
        return None;
    }
    let (a, b) = pairs.clone().next()?;
    let shift = b - a;
    if pairs
        .clone()
        .all(|(p, q)| ((q - p) - shift).length() < SAME_SHIFT)
    {
        return Some(Fit::Rigid(Affine::translation(shift)));
    }

    let (second_from, second_to) = farthest(pairs.clone(), |p| p.distance(a))?;
    let e1 = second_from - a;
    let d1 = second_to - b;
    // The rigid fit tries the same farthest-point plane, with the first axis made unit
    // before measuring the distance from it.
    if let Some(map) = rigid(pairs.clone(), a, b, e1, d1) {
        return Some(Fit::Rigid(map));
    }
    let (third_from, third_to) = farthest(pairs.clone(), |p| (p - a).cross(e1).length_squared())?;
    let e2 = third_from - a;
    let d2 = third_to - b;
    let normal = unit(e1.cross(e2))?;
    let (fourth_from, fourth_to) = farthest(pairs.clone(), |p| (p - a).dot(normal).abs())?;
    let fourth_from = fourth_from - a;
    let (e3, d3) = if fourth_from.dot(normal).abs() > RESIDUAL {
        (fourth_from, fourth_to - b)
    } else {
        let cross = d1.cross(d2);
        (
            normal,
            unit(cross)? * (cross.length() / e1.cross(e2).length()).sqrt(),
        )
    };
    let determinant = e1.dot(e2.cross(e3));
    if !determinant.is_finite()
        || determinant.abs() < DETERMINANT_FLOOR * e1.length() * e2.length() * e3.length()
    {
        return None;
    }
    let [g1, g2, g3] = [e2.cross(e3), e3.cross(e1), e1.cross(e2)].map(|v| v / determinant);
    let vector = |v: Vec3| d1 * v.dot(g1) + d2 * v.dot(g2) + d3 * v.dot(g3);
    let [x, y, z] = [Vec3::X, Vec3::Y, Vec3::Z].map(vector);
    let map = Affine::from_axes(x, y, z, b - vector(a.to_vec()));
    if !map.is_finite()
        || !determinant_above(x, y, z, DETERMINANT_FLOOR)
        || map.is_regular(DETERMINANT_FLOOR) != Verdict::Yes
    {
        return None;
    }
    fit_pairs(pairs, map).map(Fit::Affine)
}

/// Whether `x · (y × z) > floor`, exactly (the inputs finite).
fn determinant_above(x: Vec3, y: Vec3, z: Vec3, floor: f64) -> bool {
    let term = |a: f64, b: f64, c: f64| {
        Expansion::of(a)
            .mul(&Expansion::of(b))
            .mul(&Expansion::of(c))
    };
    term(x.x, y.y, z.z)
        .sub(&term(x.x, y.z, z.y))
        .add(&term(x.y, y.z, z.x))
        .sub(&term(x.y, y.x, z.z))
        .add(&term(x.z, y.x, z.y))
        .sub(&term(x.z, y.y, z.x))
        .sub(&Expansion::of(floor))
        .sign()
        > 0
}

/// The pair whose first point is farthest by `distance` (the last of equals).
fn farthest(
    pairs: impl Iterator<Item = (Point3, Point3)>,
    distance: impl Fn(Point3) -> f64,
) -> Option<(Point3, Point3)> {
    pairs.max_by(|(p, _), (q, _)| distance(*p).total_cmp(&distance(*q)))
}

/// The rigid motion taking the frame of `a`, `e1` and the point farthest from that line to
/// the frame of `b`, `d1` and its partner, if it fits every pair.
fn rigid(
    pairs: impl Iterator<Item = (Point3, Point3)> + Clone,
    a: Point3,
    b: Point3,
    e1: Vec3,
    d1: Vec3,
) -> Option<Affine> {
    let x = unit(e1)?;
    let (third_from, third_to) = farthest(pairs.clone(), |p| (p - a).cross(x).length_squared())?;
    let e2 = third_from - a;
    let d2 = third_to - b;
    let z = unit(x.cross(e2))?;
    let u = unit(d1)?;
    let w = unit(u.cross(d2))?;
    let from_axes = [x, z.cross(x), z];
    let v = w.cross(u);
    let rotate = |p: Vec3| {
        let q = frame_vector(from_axes, p);
        u * q.x + v * q.y + w * q.z
    };
    let [x, y, z] = [Vec3::X, Vec3::Y, Vec3::Z].map(rotate);
    fit_pairs(pairs, Affine::from_axes(x, y, z, b - rotate(a.to_vec())))
}

/// `map` where it takes every pair's first point within the residual of its second.
fn fit_pairs(mut pairs: impl Iterator<Item = (Point3, Point3)>, map: Affine) -> Option<Affine> {
    pairs
        .all(|(p, q)| map.apply(p).distance(q) < RESIDUAL)
        .then_some(map)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn p(v: Vec3) -> Point3 {
        v.to_point()
    }

    fn fit(from: &[Point3], to: &[Point3]) -> Option<Fit> {
        between(from.iter().copied().zip(to.iter().copied()))
    }

    #[test]
    fn a_rounding_positive_determinant_does_not_make_a_collapsing_map_regular() {
        let source = [Vec3::ZERO, Vec3::X, Vec3::Y, Vec3::Z].map(p);
        let x = Vec3::new(100000003.0, 100000004.0, 100000006.0) / 4096.0;
        let y = Vec3::new(100000000.0, 100000001.0, 100000002.0) / 4096.0;
        assert!(fit(&source, &[Vec3::ZERO, x, y, x + y].map(p)).is_none());
    }

    #[test]
    fn rigid_and_affine_fits_keep_the_supplied_correspondence() {
        let from = [
            Vec3::ZERO,
            Vec3::X,
            Vec3::Y,
            Vec3::Z,
            Vec3::new(2.0, 3.0, 4.0),
        ]
        .map(p);
        let turn =
            Affine::rotation(Point3::new(4.0, -3.0, 1.0), Vec3::X + Vec3::Z, 0.7).expect("a turn");
        let to = from.map(|q| turn.apply(q));
        let Some(Fit::Rigid(rigid)) = fit(&from, &to) else {
            panic!("expected a rigid fit")
        };
        assert!(
            from.iter()
                .zip(to)
                .all(|(&a, b)| rigid.apply(a).distance(b) < 1e-12)
        );

        let stretch = Affine::from_axes(
            Vec3::new(2.0, 0.1, 0.0),
            Vec3::Y * 3.0,
            Vec3::Z * 4.0,
            Point3::new(1.0, 0.0, 0.0),
        );
        let mut to = from.map(|q| stretch.apply(q));
        let Some(Fit::Affine(affine)) = fit(&from, &to) else {
            panic!("expected an affine fit")
        };
        assert!(
            from.iter()
                .zip(to)
                .all(|(&a, b)| affine.apply(a).distance(b) < 1e-12)
        );
        to[4].x += 0.01;
        assert!(fit(&from, &to).is_none());
        assert!(fit(&from, &from.map(|q| Point3::new(-q.x, q.y, q.z))).is_none());
    }

    #[test]
    fn a_planar_fit_extends_to_a_proper_normal_and_rejects_a_collapsed_plane() {
        let from = [Vec3::ZERO, Vec3::X, Vec3::Y, Vec3::X + Vec3::Y].map(p);
        let to = from.map(|q| Point3::new(q.x * 2.0, 3.0, -q.y * 8.0));
        let Some(Fit::Affine(map)) = fit(&from, &to) else {
            panic!("expected a planar affine fit")
        };
        assert!((map.apply_vec(Vec3::Z) - Vec3::Y * 4.0).length() < 1e-12);
        assert!(
            from.iter()
                .zip(to)
                .all(|(&a, b)| map.apply(a).distance(b) < 1e-12)
        );
        assert!(fit(&from, &from.map(|q| Point3::new(q.x, 0.0, 0.0))).is_none());
        assert!(fit(&from, &[Point3::new(f64::NAN, 0.0, 0.0); 4]).is_none());
    }

    /// Not in the pin's tests: a translation is rigid, a frame resolves, a zero turn ignores
    /// its axis.
    #[test]
    fn translation_frame_and_rigid_motion() {
        let from = [Vec3::ZERO, Vec3::X].map(p);
        let to = from.map(|q| q + Vec3::new(1.0, 2.0, 3.0));
        assert_eq!(
            fit(&from, &to),
            Some(Fit::Rigid(Affine::translation(Vec3::new(1.0, 2.0, 3.0))))
        );
        let axes = frame(Vec3::X * 2.0, Vec3::new(1.0, 1.0, 0.0)).expect("a frame");
        assert!(proper_axes(axes, 1e-12));
        assert_eq!(axes, [Vec3::X, Vec3::Y, Vec3::Z]);
        assert!(frame(Vec3::X, Vec3::X).is_none());
        assert!(!proper_axes([Vec3::X, Vec3::Z, Vec3::Y], 1e-12));
        assert_eq!(
            frame_point(Point3::new(1.0, 1.0, 1.0), axes, Point3::new(2.0, 3.0, 4.0)),
            Vec3::new(1.0, 2.0, 3.0)
        );
        let still = rigid_motion(Vec3::X, Point3::ORIGIN, Vec3::ZERO, 0.0, 1e-12).expect("a move");
        assert_eq!(still.apply(Point3::ORIGIN), Point3::new(1.0, 0.0, 0.0));
        assert!(rigid_motion(Vec3::X, Point3::ORIGIN, Vec3::ZERO, 1.0, 1e-12).is_none());
        assert!(rigid_motion(Vec3::X, Point3::ORIGIN, Vec3::Z, 1.0, -1.0).is_none());
    }
}
