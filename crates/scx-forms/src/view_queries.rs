// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-kernel/src/eval/forms_view_queries.rs`
// (pin 08ddd4cd09), which has no upstream.
// Changes: positions are `Point3` and directions `Vec3`; a curve's bounds are an `Extent3d`,
// whose invariant (finite, `min <= max`) is the pin's `Bounds::valid`, so the index refuses
// only too many curves; unit directions keep the pin's `1e-9` cut off
// (`curves::PinUnit`).
//! Geometry queries for picking a Form in a projected viewport: screen distances, a
//! watertight ray-triangle test ([`RayFrame`]), a bounding-volume index of curves pruned in
//! screen space ([`BoundsIndex`]), the projected nearest points of a segment or curve, and
//! the rays and biases that decide whether a picked point is visible.

use crate::curves::PinUnit as _;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::vector3d::{Axis, Point3, Vec3};

/// The distance between two projected positions, in display points.
#[must_use]
pub fn pixel_distance([ax, ay]: [f32; 2], [bx, by]: [f32; 2]) -> f32 {
    let (x, y) = (ax - bx, ay - by);
    (x * x + y * y).sqrt()
}

/// The signed pointer displacement along a screen direction.
#[must_use]
pub fn pixel_component([x, y]: [f32; 2], [dx, dy]: [f32; 2]) -> f32 {
    x * dx + y * dy
}

/// The smallest squared screen length a segment is divided by (the pin's).
const MIN_SEGMENT2: f32 = 1e-6;

/// The distance from a pointer to a finite screen segment.
#[must_use]
pub fn pixel_segment_distance(p: [f32; 2], a: [f32; 2], b: [f32; 2]) -> f32 {
    let ([px, py], [ax, ay], [bx, by]) = (p, a, b);
    let ab = [bx - ax, by - ay];
    let ap = [px - ax, py - ay];
    let t = (pixel_component(ap, ab) / pixel_component(ab, ab).max(MIN_SEGMENT2)).clamp(0.0, 1.0);
    let [dx, dy] = ab;
    pixel_distance(p, [ax + dx * t, ay + dy * t])
}

/// The angle of a displacement on an oriented manipulator ring with axes `x` and `y`.
#[must_use]
pub fn ring_angle(delta: Vec3, x: Vec3, y: Vec3) -> f64 {
    fmath::atan2(delta.dot(y), delta.dot(x))
}

/// A ray in the frame of a watertight triangle test: its dominant axis becomes z; x and y
/// follow it cyclically, swapped to keep the frame right-handed when the ray runs toward -z.
#[derive(Debug, Clone, Copy)]
pub struct RayFrame {
    o: Point3,
    kx: Axis,
    ky: Axis,
    kz: Axis,
    s: [f64; 3],
}

fn comp(v: Vec3, k: Axis) -> f64 {
    v[k]
}

/// The axis after `k`, cyclically.
const fn next(k: Axis) -> Axis {
    match k {
        Axis::X => Axis::Y,
        Axis::Y => Axis::Z,
        Axis::Z => Axis::X,
    }
}

/// The nearest hit a triangle counts for (the pin's, model units).
const MIN_HIT: f64 = 1e-9;

impl RayFrame {
    /// The frame of the ray from `o` along `dir`; `None` for a direction zero or not finite.
    #[must_use]
    pub fn new(o: Point3, dir: Vec3) -> Option<Self> {
        let a = [dir.x.abs(), dir.y.abs(), dir.z.abs()];
        let [ax, ay, az] = a;
        let kz = if ax >= ay && ax >= az {
            Axis::X
        } else if ay >= az {
            Axis::Y
        } else {
            Axis::Z
        };
        let dz = comp(dir, kz);
        if !(dz.is_finite() && dz != 0.0) {
            return None;
        }
        let (mut kx, mut ky) = (next(kz), next(next(kz)));
        if dz < 0.0 {
            core::mem::swap(&mut kx, &mut ky);
        }
        Some(Self {
            o,
            kx,
            ky,
            kz,
            s: [comp(dir, kx) / dz, comp(dir, ky) / dz, 1.0 / dz],
        })
    }

    /// A vertex in the ray's frame: `(x, y)` across the ray, `z` scaled along it.
    fn frame(&self, p: Point3) -> (f64, f64, f64) {
        let q = p - self.o;
        let z = comp(q, self.kz);
        let [sx, sy, sz] = self.s;
        (comp(q, self.kx) - sx * z, comp(q, self.ky) - sy * z, sz * z)
    }

    /// The foremost hit among `triangles` in their order, an absent triangle skipped, as its
    /// distance and index; the first wins a tie (the pin's ops `RayFrame::nearest`).
    pub fn nearest(
        &self,
        triangles: impl Iterator<Item = Option<[Point3; 3]>>,
    ) -> Option<(f64, usize)> {
        triangles
            .enumerate()
            .filter_map(|(i, triangle)| Some((self.hit(triangle?)?, i)))
            .min_by(|a, b| a.0.total_cmp(&b.0))
    }

    /// The distance along the ray to the triangle `[pa, pb, pc]`, in units of the direction's
    /// length; `None` where the ray misses it or it is not in front.
    #[must_use]
    pub fn hit(&self, [pa, pb, pc]: [Point3; 3]) -> Option<f64> {
        let ((ax, ay, az), (bx, by, bz), (cx, cy, cz)) =
            (self.frame(pa), self.frame(pb), self.frame(pc));
        let u = cx * by - cy * bx;
        let v = ax * cy - ay * cx;
        let w = bx * ay - by * ax;
        if (u < 0.0 || v < 0.0 || w < 0.0) && (u > 0.0 || v > 0.0 || w > 0.0) {
            return None;
        }
        let det = u + v + w;
        if det == 0.0 {
            return None;
        }
        let t = (u * az + v * bz + w * cz) / det;
        (t.is_finite() && t > MIN_HIT).then_some(t)
    }
}

/// A column-major homogeneous projection and its screen rectangle.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Projection {
    /// The world-to-clip transform, by columns.
    pub matrix: [[f64; 4]; 4],
    /// The left and top of the screen rectangle, in display points.
    pub origin: [f32; 2],
    /// The width and height of the screen rectangle, in display points.
    pub size: [f32; 2],
}

/// The smallest clip `w` a point in front of the eye has (the pin's).
const MIN_W: f64 = 1e-9;

impl Projection {
    fn clip(self, point: Point3) -> [f64; 4] {
        self.matrix
            .into_iter()
            .zip([point.x, point.y, point.z, 1.0])
            .fold([0.0; 4], |mut out, (col, v)| {
                for (result, value) in out.iter_mut().zip(col) {
                    *result += value * v;
                }
                out
            })
    }

    fn screen(self, point: Point3) -> Option<[f32; 2]> {
        self.clip_to_screen(self.clip(point))
    }

    #[allow(clippy::cast_possible_truncation)] // display points are `f32`, as the pin's
    fn clip_to_screen(self, [x, y, _, w]: [f64; 4]) -> Option<[f32; 2]> {
        if !w.is_finite() || w <= MIN_W {
            return None;
        }
        let [left, top] = self.origin;
        let [width, height] = self.size.map(f64::from);
        let point = [
            left + ((x / w + 1.0) * 0.5 * width) as f32,
            top + ((1.0 - y / w) * 0.5 * height) as f32,
        ];
        point.iter().all(|x| x.is_finite()).then_some(point)
    }

    fn near(self, bounds: Extent3d, [x, y]: [f32; 2], radius: f32) -> bool {
        let mut min = [f32::INFINITY; 2];
        let mut max = [f32::NEG_INFINITY; 2];
        let (lo, hi) = (bounds.min(), bounds.max());
        for a in [lo.x, hi.x] {
            for b in [lo.y, hi.y] {
                for c in [lo.z, hi.z] {
                    let Some([u, v]) = self.screen(Point3::new(a, b, c)) else {
                        // A box crossing the eye plane cannot be pruned safely.
                        return true;
                    };
                    let [left, top] = min;
                    let [right, bottom] = max;
                    min = [left.min(u), top.min(v)];
                    max = [right.max(u), bottom.max(v)];
                }
            }
        }
        let [left, top] = min;
        let [right, bottom] = max;
        left - radius <= x && x <= right + radius && top - radius <= y && y <= bottom + radius
    }
}

/// The centre of a box along `axis`, as the pin sorts by it (`a / 2 + b / 2`).
fn center(bounds: Extent3d, axis: Axis) -> f64 {
    bounds.min_at(axis) * 0.5 + bounds.max_at(axis) * 0.5
}

/// The most boxes in a leaf of the index (the pin's).
const LEAF: usize = 8;

#[derive(Debug)]
struct Node {
    bounds: Extent3d,
    children: Option<Box<[Self; 2]>>,
    leaves: Vec<(usize, Extent3d)>,
}

impl Node {
    fn build(entries: &mut [(usize, Extent3d)]) -> Option<Self> {
        let bounds = entries
            .iter()
            .map(|(_, bounds)| *bounds)
            .reduce(Extent3d::union)?;
        if entries.len() <= LEAF {
            return Some(Self {
                bounds,
                children: None,
                leaves: entries.to_vec(),
            });
        }
        let size = bounds.max() - bounds.min();
        let axis = Axis::ALL
            .into_iter()
            .rev()
            .max_by(|&a, &b| size[a].total_cmp(&size[b]))?;
        entries.sort_unstable_by(|(a, a_box), (b, b_box)| {
            center(*a_box, axis)
                .total_cmp(&center(*b_box, axis))
                .then(a.cmp(b))
        });
        let middle = entries.len() / 2;
        let (a, b) = entries.split_at_mut(middle);
        Some(Self {
            bounds,
            children: Some(Box::new([Self::build(a)?, Self::build(b)?])),
            leaves: Vec::new(),
        })
    }

    fn candidates(
        &self,
        projection: Projection,
        pixel: [f32; 2],
        radius: f32,
        limit: usize,
        output: &mut Vec<usize>,
    ) -> bool {
        if !projection.near(self.bounds, pixel, radius) {
            return true;
        }
        if let Some(children) = &self.children {
            return children
                .iter()
                .all(|child| child.candidates(projection, pixel, radius, limit, output));
        }
        for (id, bounds) in &self.leaves {
            if projection.near(*bounds, pixel, radius) {
                if output.len() == limit {
                    return false;
                }
                output.push(*id);
            }
        }
        true
    }
}

/// An index of conservative world-space curve bounds.
#[derive(Debug)]
pub struct BoundsIndex(Option<Node>);

/// The most curves in a projected pick index (the pin's).
pub const MAX_CURVES: usize = 65_536;

impl BoundsIndex {
    /// An index of curve bounds, each known by its place in `bounds`; `None` past
    /// [`MAX_CURVES`].
    #[must_use]
    pub fn new(bounds: Vec<Extent3d>) -> Option<Self> {
        if bounds.len() > MAX_CURVES {
            return None;
        }
        let mut entries: Vec<_> = bounds.into_iter().enumerate().collect();
        Some(Self(Node::build(&mut entries)))
    }

    /// Every curve whose bounds project within `radius` of the pointer, or `None` when there
    /// are more than `limit`.
    #[must_use]
    pub fn candidates(
        &self,
        projection: Projection,
        pixel: [f32; 2],
        radius: f32,
        limit: usize,
    ) -> Option<Vec<usize>> {
        let mut output = Vec::new();
        self.0
            .as_ref()
            .is_none_or(|node| node.candidates(projection, pixel, radius, limit, &mut output))
            .then_some(output)
    }
}

/// A projected point of a curve, with the fraction along it and its world point.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CurveHit {
    /// The squared screen distance from the pointer.
    pub distance2: f32,
    /// The fraction along the curve.
    pub fraction: f64,
    /// The world point at that fraction.
    pub point: Point3,
}

/// The nearest projected point of a segment in front of the camera, with its world point;
/// `None` where an end is not in front or the answer is not finite.
#[must_use]
pub fn segment_hit(
    projection: Projection,
    pixel: [f32; 2],
    [start, end]: [Point3; 2],
) -> Option<CurveHit> {
    let start_clip = projection.clip(start);
    let end_clip = projection.clip(end);
    let [x, y] = projection.clip_to_screen(start_clip)?;
    let [end_x, end_y] = projection.clip_to_screen(end_clip)?;
    let [px, py] = pixel;
    let [dx, dy] = [end_x - x, end_y - y];
    let size2 = dx * dx + dy * dy;
    let t = if size2 > MIN_SEGMENT2 {
        (((px - x) * dx + (py - y) * dy) / size2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let [ox, oy] = [x + dx * t - px, y + dy * t - py];
    let distance2 = ox * ox + oy * oy;
    let t = f64::from(t);
    let [.., start_w] = start_clip;
    let [.., end_w] = end_clip;
    // Interpolating in screen space mixes clip points weighted by inverse w.
    let end_weight = t * start_w;
    let fraction = end_weight / ((1.0 - t) * end_w + end_weight);
    let point = (start.to_vec() * (1.0 - fraction) + end.to_vec() * fraction).to_point();
    (distance2.is_finite() && point.is_finite()).then_some(CurveHit {
        distance2,
        fraction,
        point,
    })
}

/// The samples of a curve searched for projected local minima (the pin's).
const SAMPLES: usize = 64;
/// The ternary-search steps that refine each minimum (the pin's).
const REFINE: usize = 24;

#[allow(clippy::cast_precision_loss)] // sample indices are at most 64
fn sample_fraction(i: usize) -> f64 {
    i as f64 / SAMPLES as f64
}

/// The projected local minima of the curve `point` (of a fraction `0..=1`) within `radius`
/// of the pointer, nearest first: 65 samples, each local minimum refined by a ternary search
/// between its neighbours, and both ends.
#[must_use]
pub fn curve_hits(
    projection: Projection,
    [x, y]: [f32; 2],
    radius: f32,
    point: impl Fn(f64) -> Option<Point3>,
) -> Vec<CurveHit> {
    let evaluate = |fraction| {
        let point = point(fraction)?;
        let [u, v] = projection.screen(point)?;
        let (du, dv) = (u - x, v - y);
        let distance2 = du * du + dv * dv;
        distance2.is_finite().then_some(CurveHit {
            distance2,
            fraction,
            point,
        })
    };
    let sampled: Vec<_> = (0..=SAMPLES)
        .map(|i| evaluate(sample_fraction(i)))
        .collect();
    let mut hits = Vec::new();
    for (i, value) in sampled.iter().copied().enumerate() {
        let Some(value) = value else { continue };
        if i == 0 || i == SAMPLES {
            hits.push(value);
        }
        let distance = value.distance2;
        // Only adjacent sample distances are needed to qualify this search window.
        let before = i
            .checked_sub(1)
            .and_then(|j| sampled.get(j))
            .and_then(Option::as_ref);
        let after = sampled.get(i + 1).and_then(Option::as_ref);
        if before.is_some_and(|other| other.distance2 <= distance)
            || after.is_some_and(|other| other.distance2 < distance)
        {
            continue;
        }
        hits.push(value);
        let mut low = sample_fraction(i.saturating_sub(1));
        let mut high = sample_fraction((i + 1).min(SAMPLES));
        for _ in 0..REFINE {
            let a = low + (high - low) / 3.0;
            let b = high - (high - low) / 3.0;
            let (Some(va), Some(vb)) = (evaluate(a), evaluate(b)) else {
                break;
            };
            if va.distance2 <= vb.distance2 {
                high = b;
            } else {
                low = a;
            }
        }
        hits.extend(evaluate((low + high) * 0.5));
    }
    hits.retain(|value| value.distance2 <= radius * radius);
    hits.sort_by(|a, b| {
        a.distance2
            .total_cmp(&b.distance2)
            .then(a.fraction.total_cmp(&b.fraction))
    });
    hits
}

/// The rays and biases for the visibility of one picked point.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Visibility {
    /// The point's depth along its screen ray.
    pub depth: f64,
    /// The bias for its own display mesh, the fit tolerance included.
    pub tolerance: f64,
    /// The origin of the ray through the exact world point, for occlusion by other bodies.
    pub origin: Point3,
    /// The direction of that ray.
    pub direction: Vec3,
    /// The point's depth along that ray.
    pub context_depth: f64,
}

/// The smallest display fit tolerance a bias assumes (the pin's, model units).
const MIN_FIT: f64 = 0.05;
/// The bias, in fit tolerances (the pin's).
const FIT_BIAS: f64 = 3.0;

/// The visibility rays of `point` seen from `origin` along `direction`, `nearby` a point a
/// pixel away and `fit` the display tolerance: a separate exact-point ray for other bodies,
/// so projection rounding cannot hide a touching rim. `None` for a ray not finite.
#[must_use]
pub fn visibility(
    point: Point3,
    origin: Point3,
    direction: Vec3,
    nearby: Point3,
    fit: f64,
    perspective: bool,
) -> Option<Visibility> {
    let delta = point - origin;
    let depth = delta.dot(direction);
    if !origin.is_finite() || !direction.is_finite() || !depth.is_finite() {
        return None;
    }
    let tolerance = (nearby - origin).length().max(FIT_BIAS * fit.max(MIN_FIT));
    let (origin, direction, context_depth) = if perspective {
        (origin, delta.pin_unit()?, delta.length())
    } else {
        (point - direction * depth, direction, depth)
    };
    Some(Visibility {
        depth,
        tolerance,
        origin,
        direction,
        context_depth,
    })
}

/// The roundoff allowed at coincidence, in `eps` of the largest magnitude (the pin's).
const COINCIDENT_EPS: f64 = 64.0;

/// Whether a hit is strictly before a point, apart from roundoff at coincidence.
#[must_use]
pub fn occludes(origin: Point3, depth: f64, hit: f64) -> bool {
    let scale = origin
        .x
        .abs()
        .max(origin.y.abs())
        .max(origin.z.abs())
        .max(depth.abs())
        .max(hit.abs())
        .max(1.0);
    hit < depth - COINCIDENT_EPS * f64::EPSILON * scale
}

/// Whether the point stays visible with the bias allowed for its own display mesh.
#[must_use]
pub fn own_surface_visible(depth: f64, tolerance: f64, hit: Option<f64>) -> bool {
    hit.is_none_or(|hit| hit >= depth - tolerance)
}

/// The squared distance that breaks ties between projected points.
#[must_use]
pub fn distance2(point: Point3, eye: Point3) -> f64 {
    (point - eye).length_squared()
}

#[cfg(test)]
mod tests {
    use super::*;

    const ORTHO: Projection = Projection {
        matrix: [
            [1.0, 0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0, 0.0],
            [0.0, 0.0, 1.0, 0.0],
            [0.0, 0.0, 0.0, 1.0],
        ],
        origin: [10.0, 20.0],
        size: [800.0, 600.0],
    };

    fn bounds(min: [f64; 3], max: [f64; 3]) -> Extent3d {
        Extent3d::from_corners(Point3::from(min), Point3::from(max)).unwrap()
    }

    #[test]
    fn projected_curve_reports_its_source_fraction() {
        let line = |t: f64| Some(Point3::new(t - 0.5, 0.0, 0.0));
        let hits = curve_hits(ORTHO, [315.0, 320.0], 9.0, line);
        let hit = hits.first().unwrap();
        assert!((hit.fraction - 0.2625).abs() < 1e-6);
        assert!(hit.point.distance(Point3::new(-0.2375, 0.0, 0.0)) < 1e-6);
        assert!(curve_hits(ORTHO, [315.0, 340.0], 9.0, line).is_empty());
    }

    #[test]
    fn projected_segment_witness_uses_clip_weights() {
        let mut perspective = ORTHO;
        perspective.matrix[2][3] = 1.0;
        perspective.matrix[3][3] = 0.0;
        let [start, end] = [Point3::new(-1.0, 0.0, 2.0), Point3::new(5.0, 0.0, 10.0)];
        let screen_midpoint = [410.0, 320.0];
        let hit = segment_hit(perspective, screen_midpoint, [start, end]).unwrap();
        assert_eq!(hit.distance2, 0.0);
        assert!((hit.fraction - 1.0 / 6.0).abs() < 1e-12);
        assert_eq!(perspective.screen(hit.point), Some(screen_midpoint));
        let reverse = segment_hit(perspective, screen_midpoint, [end, start]).unwrap();
        assert!(reverse.point.distance(hit.point) < 1e-12);
        let orthographic = segment_hit(ORTHO, [1_210.0, 320.0], [start, end]).unwrap();
        assert_eq!(orthographic.fraction, 0.5);
        assert_eq!(orthographic.point, Point3::new(2.0, 0.0, 6.0));
    }

    #[test]
    fn projected_bounds_refuse_a_truncated_candidate_list() {
        let left = bounds([-0.8, -0.2, 0.0], [-0.4, 0.2, 0.0]);
        let right = bounds([0.4, -0.2, 0.0], [0.8, 0.2, 0.0]);
        let mut boxes = vec![right; 9];
        boxes.extend([left, left]);
        let index = BoundsIndex::new(boxes).unwrap();
        assert_eq!(index.candidates(ORTHO, [170.0, 320.0], 9.0, 1), None);
        assert_eq!(
            index.candidates(ORTHO, [170.0, 320.0], 9.0, 2),
            Some(vec![9, 10])
        );
        assert_eq!(
            index.candidates(ORTHO, [410.0, 320.0], 9.0, 1),
            Some(Vec::new())
        );
    }

    #[test]
    fn exact_context_ray_preserves_a_touching_support() {
        let point = Point3::new(1.0, 0.0, 10.0);
        let nearby = Point3::ORIGIN + Vec3::X * 0.01;
        let view = visibility(point, Point3::ORIGIN, Vec3::Z, nearby, 0.05, true).unwrap();
        assert!((view.origin + view.direction * view.context_depth).distance(point) < 1e-12);
        assert!(!occludes(
            view.origin,
            view.context_depth,
            view.context_depth
        ));
        assert!(occludes(
            view.origin,
            view.context_depth,
            view.context_depth - 1e-6
        ));
        assert!(own_surface_visible(view.depth, view.tolerance, Some(9.95)));
    }

    #[test]
    fn a_ray_hits_a_triangle_in_front_from_either_side() {
        let tri = [
            Point3::new(-1.0, -1.0, 5.0),
            Point3::new(2.0, -1.0, 5.0),
            Point3::new(-1.0, 2.0, 5.0),
        ];
        let up = RayFrame::new(Point3::ORIGIN, Vec3::Z).unwrap();
        assert_eq!(up.hit(tri), Some(5.0));
        let down = RayFrame::new(Point3::new(0.0, 0.0, 9.0), -Vec3::Z * 2.0).unwrap();
        assert_eq!(down.hit(tri), Some(2.0));
        assert_eq!(
            RayFrame::new(Point3::new(0.0, 0.0, 9.0), Vec3::Z)
                .unwrap()
                .hit(tri),
            None
        );
        assert!(RayFrame::new(Point3::ORIGIN, Vec3::ZERO).is_none());
        // The foremost of several, an absent one skipped, the first of a tie.
        let near = tri.map(|p| p - Vec3::Z * 2.0);
        assert_eq!(
            up.nearest([Some(tri), None, Some(near), Some(near)].into_iter()),
            Some((3.0, 2))
        );
        assert_eq!(up.nearest([None].into_iter()), None);
        assert!(
            (ring_angle(Vec3::Y, Vec3::X, Vec3::Y) - core::f64::consts::FRAC_PI_2).abs() < 1e-15
        );
        assert_eq!(
            pixel_segment_distance([0.0, 1.0], [-1.0, 0.0], [1.0, 0.0]),
            1.0
        );
    }
}
