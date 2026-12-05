// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-kernel/src/eval/form_transform.rs` (pin
// 08ddd4cd09), which has no upstream.
// Changes: positions are `Point3` and directions `Vec3`; the pin's `Transform::rotation` is
// `Affine::rotation`; unit directions keep the pin's `1e-9` cut off
// (`curves::PinUnit`); the falloff choice is
// [`Falloff`], where the pin took a number `0..=2` and refused a larger one; refusals are
// `FormsError` (the pin's `WeightError`: `InvalidRadius` and `InvalidSource` are
// `FormsError::Invalid`, `Limit` is `FormsError::TooLarge`).
//! Weighted point transforms and displacement in constrained axes: the moves of a Forms edit,
//! each point taking its share `weight` of the move, and the soft-selection weights that
//! share it out along the cage's edges ([`weights`]).

use crate::curves::PinUnit as _;
use core::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet, BinaryHeap};

use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};

use crate::error::{FormsError, Result, invalid};

const OP: &str = "transform::weights";

/// Translate a point by a weighted displacement.
#[must_use]
pub fn translate(point: Point3, delta: Vec3, weight: f64) -> Point3 {
    point + delta * weight
}

/// Rotate a point about the line through `pivot` along `axis` by the weighted angle; `None`
/// where the turn has no axis or is not finite.
#[must_use]
pub fn rotate(point: Point3, pivot: Point3, axis: Vec3, angle: f64, weight: f64) -> Option<Point3> {
    let rotation = Affine::rotation(Point3::ORIGIN, axis, angle * weight).ok()?;
    Some(pivot + rotation.apply_vec(point - pivot))
}

/// Scale a point in an orthonormal frame about `pivot`, each factor taken from one by the
/// weight.
#[must_use]
pub fn scale(
    point: Point3,
    pivot: Point3,
    basis: [Vec3; 3],
    factors: [f64; 3],
    weight: f64,
) -> Point3 {
    let local = point - pivot;
    pivot
        + basis
            .into_iter()
            .zip(factors)
            .fold(Vec3::ZERO, |q, (axis, factor)| {
                #[allow(clippy::float_cmp)] // the pin's exact test: a whole weight keeps the factor
                let factor = if weight == 1.0 {
                    factor
                } else {
                    1.0 + (factor - 1.0) * weight
                };
                q + axis * (local.dot(axis) * factor)
            })
}

/// Scale, then turn about each of the frame's axes in order, then translate along them; `None`
/// where a turn fails or the result is not finite.
#[must_use]
pub fn numeric(
    point: Point3,
    pivot: Point3,
    basis: [Vec3; 3],
    lengths: [f64; 3],
    angles: [f64; 3],
    factors: [f64; 3],
    weight: f64,
) -> Option<Point3> {
    let scaled = scale(point, pivot, basis, factors, weight);
    let turned = basis
        .into_iter()
        .zip(angles)
        .try_fold(scaled, |p, (axis, angle)| {
            rotate(p, pivot, axis, angle, weight)
        })?;
    let delta = basis
        .into_iter()
        .zip(lengths)
        .fold(Vec3::ZERO, |v, (axis, length)| v + axis * length);
    let moved = translate(turned, delta, weight);
    moved.is_finite().then_some(moved)
}

/// Scale factors from a displacement along the three oriented axes.
#[must_use]
pub fn scale_factors(delta: Vec3, length: f64, basis: [Vec3; 3]) -> [f64; 3] {
    basis.map(|axis| factor(delta, length, axis))
}

/// A uniform scale from the displacement along the sum of screen right and up.
#[must_use]
pub fn uniform_factors(delta: Vec3, length: f64, right: Vec3, up: Vec3) -> [f64; 3] {
    [factor(delta, length, right + up); 3]
}

/// The length of a translation and its components in the frame.
#[must_use]
pub fn translation_measure(delta: Vec3, basis: [Vec3; 3]) -> (f64, [f64; 3]) {
    (delta.length(), basis.map(|axis| delta.dot(axis)))
}

/// The smallest scale factor a drag gives (the pin's `0.001`).
const MIN_FACTOR: f64 = 0.001;

fn factor(delta: Vec3, length: f64, direction: Vec3) -> f64 {
    (1.0 + delta.dot(direction) / length).max(MIN_FACTOR)
}

/// The most two plane axes may be from square, as the cosine of their angle (the pin's).
const PLANE_SQUARE: f64 = 1e-8;
/// Past `2^52` steps, neighbouring whole steps are not all representable (the pin's).
const MAX_STEPS: f64 = 4_503_599_627_370_496.0;

/// A displacement constraint: a line or a plane, its axes unit.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Frame(Axes);

#[derive(Debug, Clone, Copy, PartialEq)]
enum Axes {
    Axis(Vec3),
    Plane([Vec3; 2]),
}

impl Frame {
    /// A line constraint along `direction`; `None` where it has no direction.
    #[must_use]
    pub fn axis(direction: Vec3) -> Option<Self> {
        Some(Self(Axes::Axis(direction.pin_unit()?)))
    }

    /// A plane constraint along two square axes; `None` where one has no direction or they
    /// are not square.
    #[must_use]
    pub fn plane([x, y]: [Vec3; 2]) -> Option<Self> {
        let (x, y) = (x.pin_unit()?, y.pin_unit()?);
        (x.dot(y).abs() <= PLANE_SQUARE).then_some(Self(Axes::Plane([x, y])))
    }

    /// The displacement rounded to whole `step`s along each axis, kept in the constraint;
    /// `None` for a step not finite and positive, or a displacement of too many steps to
    /// round.
    #[must_use]
    pub fn quantise(&self, delta: Vec3, step: f64) -> Option<Vec3> {
        if !step.is_finite() || step <= 0.0 {
            return None;
        }
        let snap = |axis: Vec3| {
            let count = delta.dot(axis) / step;
            (count.abs() <= MAX_STEPS).then(|| axis * (count.round() * step))
        };
        let out = match self.0 {
            Axes::Axis(axis) => snap(axis)?,
            Axes::Plane([x, y]) => snap(x)? + snap(y)?,
        };
        out.is_finite().then_some(out)
    }
}

/// Square axes of the plane normal to a view ray, the first along screen right; `None` where
/// the ray has no direction or right is along it.
#[must_use]
pub fn view_plane_basis(direction: Vec3, right: Vec3) -> Option<[Vec3; 2]> {
    let normal = direction.pin_unit()?;
    let x = (right - normal * right.dot(normal)).pin_unit()?;
    Some([x, x.cross(normal)])
}

/// The most points a soft selection may have (the pin's).
pub const MAX_WEIGHT_POINTS: usize = 65_536;
/// The most faces, and face corners, a soft selection may have (the pin's).
pub const MAX_FACE_USES: usize = 262_144;
/// The radius range of a soft selection (the pin's, model units).
const RADIUS: core::ops::RangeInclusive<f64> = 0.000_001..=100_000.0;

/// Check a soft selection's size before its points are read.
///
/// # Errors
///
/// [`FormsError::TooLarge`] past [`MAX_WEIGHT_POINTS`] points or [`MAX_FACE_USES`] faces or
/// face corners.
pub fn check_weight_limits(points: usize, faces: &[Vec<usize>]) -> Result<()> {
    if points > MAX_WEIGHT_POINTS
        || faces.len() > MAX_FACE_USES
        || faces
            .iter()
            .try_fold(0_usize, |n, face| n.checked_add(face.len()))
            .is_none_or(|n| n > MAX_FACE_USES)
    {
        return Err(FormsError::TooLarge { op: OP });
    }
    Ok(())
}

/// A point's distance in the search, ordered nearest first and then by id.
#[derive(Clone, Copy, PartialEq)]
struct Queue {
    distance: f64,
    id: usize,
}

impl Eq for Queue {}

impl PartialOrd for Queue {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Queue {
    fn cmp(&self, other: &Self) -> Ordering {
        other
            .distance
            .total_cmp(&self.distance)
            .then_with(|| other.id.cmp(&self.id))
    }
}

/// How a soft selection's weight falls from one at a seed to zero at the radius.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Falloff {
    /// `1 - 3t² + 2t³`: flat at both ends (the pin's choice `0`).
    Smooth,
    /// `1 - t` (the pin's choice `1`).
    Linear,
    /// `(1 - t)²` (the pin's choice `2`).
    Sharp,
}

fn falloff(distance: f64, kind: Falloff) -> f64 {
    let t = distance.clamp(0.0, 1.0);
    match kind {
        Falloff::Linear => 1.0 - t,
        Falloff::Sharp => fmath::powi(1.0 - t, 2),
        Falloff::Smooth => 1.0 - t * t * (3.0 - 2.0 * t),
    }
}

/// The soft-selection weight of every editable, unlocked point within `radius` of an
/// editable, unlocked seed, the distance measured along the faces' edges: close points that
/// are not joined by edges do not move each other.
///
/// # Errors
///
/// [`FormsError::Invalid`] for a radius not finite or outside `1e-6..=1e5`, a point not finite,
/// an index past the points, or an edge whose length is not finite;
/// [`check_weight_limits`]'s.
pub fn weights(
    points: &[Point3],
    faces: &[Vec<usize>],
    seeds: &BTreeSet<usize>,
    editable: &BTreeSet<usize>,
    locked: &BTreeSet<usize>,
    radius: f64,
    kind: Falloff,
) -> Result<BTreeMap<usize, f64>> {
    let source = || invalid(OP, "a point is not finite or an index is past the points");
    if !radius.is_finite() || !RADIUS.contains(&radius) {
        return Err(invalid(
            OP,
            "the radius is not finite or outside 1e-6..=1e5",
        ));
    }
    check_weight_limits(points.len(), faces)?;
    if points.iter().any(|p| !p.is_finite())
        || seeds
            .iter()
            .chain(editable)
            .chain(locked)
            .any(|&i| i >= points.len())
    {
        return Err(source());
    }
    let mut graph = vec![Vec::new(); points.len()];
    for face in faces {
        for (&a, &b) in face
            .iter()
            .zip(face.iter().cycle().skip(1))
            .take(face.len())
        {
            let (Some(pa), Some(pb)) = (points.get(a), points.get(b)) else {
                return Err(source());
            };
            let length = pa.distance(*pb);
            if !length.is_finite() {
                return Err(source());
            }
            graph.get_mut(a).ok_or_else(source)?.push((b, length));
            graph.get_mut(b).ok_or_else(source)?.push((a, length));
        }
    }
    let mut distances = vec![f64::INFINITY; points.len()];
    let mut queue = BinaryHeap::new();
    for &id in seeds
        .intersection(editable)
        .filter(|id| !locked.contains(*id))
    {
        *distances.get_mut(id).ok_or_else(source)? = 0.0;
        queue.push(Queue { distance: 0.0, id });
    }
    while let Some(Queue { distance, id }) = queue.pop() {
        if distance > *distances.get(id).ok_or_else(source)? || distance >= radius {
            continue;
        }
        for &(next, length) in graph.get(id).ok_or_else(source)? {
            let candidate = distance + length;
            let old = distances.get_mut(next).ok_or_else(source)?;
            if candidate < radius && candidate < *old {
                *old = candidate;
                queue.push(Queue {
                    distance: candidate,
                    id: next,
                });
            }
        }
    }
    Ok(editable
        .iter()
        .filter(|id| !locked.contains(*id))
        .filter_map(|&id| {
            let d = *distances.get(id)?;
            (d < radius).then(|| (id, falloff(d / radius, kind)))
        })
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn weighted_transforms_preserve_the_requested_order_and_frame() {
        let basis = [Vec3::X, Vec3::Y, Vec3::Z];
        let pivot = Point3::new(4.0, 5.0, 6.0);
        let point = pivot + Vec3::X;
        assert_eq!(translate(point, Vec3::Y * 4.0, 0.25), point + Vec3::Y);
        assert_eq!(
            scale(point, pivot, basis, [3.0; 3], 0.5),
            pivot + Vec3::X * 2.0
        );
        let angle = std::f64::consts::FRAC_PI_2;
        let diagonal = 0.5_f64.sqrt();
        let turned = rotate(point, pivot, Vec3::Z, angle, 0.5).unwrap();
        assert!(turned.distance(pivot + Vec3::new(diagonal, diagonal, 0.0)) < 1e-12);
        assert_eq!(rotate(point, pivot, Vec3::Z, angle, 0.0), Some(point));
        let transformed = numeric(
            point,
            pivot,
            basis,
            [0.0, 0.0, 4.0],
            [0.0, 0.0, angle],
            [3.0; 3],
            0.5,
        )
        .unwrap();
        assert!(
            transformed.distance(pivot + Vec3::new(2.0 * diagonal, 2.0 * diagonal, 2.0)) < 1e-12
        );
    }

    #[test]
    fn a_snap_preserves_its_oriented_plane_and_refuses_unrepresentable_ticks() {
        let normal = Vec3::new(0.6, 0.8, 0.0);
        let axis = Vec3::new(0.8, -0.6, 0.0);
        let frame = Frame::plane([axis, Vec3::Z]).unwrap();
        let snapped = frame.quantise(axis * 1.4 + Vec3::Z * 0.6, 1.0).unwrap();
        assert!(snapped.dot(normal).abs() < 1e-12);
        assert!((snapped - (axis + Vec3::Z)).length() < 1e-12);
        assert!(frame.quantise(Vec3::Z * 1e20, 1.0).is_none());
        assert!(frame.quantise(Vec3::Z, f64::NAN).is_none());
        let axes = view_plane_basis(normal, Vec3::X).unwrap();
        assert!(axes.iter().all(|a| a.dot(normal).abs() < 1e-12));
        assert!(axes[0].dot(axes[1]).abs() < 1e-12);
    }

    #[test]
    fn soft_weights_follow_edges_and_leave_disconnected_points_unchanged() {
        let o = Point3::ORIGIN;
        let points = [o, o + Vec3::X, o + Vec3::X + Vec3::Y, o + Vec3::Y, o];
        let faces = vec![vec![0, 1, 2, 3]];
        let selected = BTreeSet::from([0]);
        let editable = (0..5).collect();
        let got = weights(
            &points,
            &faces,
            &selected,
            &editable,
            &BTreeSet::from([3]),
            3.0,
            Falloff::Smooth,
        )
        .unwrap();
        assert_eq!(got[&0], 1.0);
        assert!(got[&1] > got[&2] && got[&2] > 0.0);
        assert!(!got.contains_key(&3) && !got.contains_key(&4));
        assert!(matches!(
            weights(
                &points,
                &faces,
                &selected,
                &editable,
                &BTreeSet::new(),
                f64::NAN,
                Falloff::Smooth
            ),
            Err(FormsError::Invalid { .. })
        ));
    }

    #[test]
    fn the_falloffs_are_the_pins_choices() {
        assert_eq!(falloff(0.5, Falloff::Linear), 0.5);
        assert_eq!(falloff(0.5, Falloff::Sharp), 0.25);
        assert_eq!(falloff(0.5, Falloff::Smooth), 0.5);
        assert_eq!(falloff(2.0, Falloff::Smooth), 0.0);
        assert!(matches!(
            check_weight_limits(MAX_WEIGHT_POINTS + 1, &[]),
            Err(FormsError::TooLarge { .. })
        ));
    }
}
