// Written for solidcorex. Apache-2.0.
//! How a surface and a set of points lie about an axis (PF53, #23832; the pin's ops
//! `axial_section::turns_about`, `spread_about_axis` and `points_round_axis`, over the kernel's
//! `eval::surface::turns_about` and `geom::axial_section`).
//!
//! - [`turns_about`]: whether a surface's own axis, the one its parametrisation turns about
//!   (so the axis its seam is a profile about), is a given line within a tolerance over a
//!   reach. A whole-turn revolve reads it to tell a seam on its own axis from one on another.
//! - [`spread_about_axis`]: how points (with the normals of the surfaces they lie on) lie about
//!   a line: their least and greatest distance, the widest empty turn, the most a normal leans.
//! - [`points_round_axis`]: points evenly round a line, where to probe the material round a
//!   hole.
//!
//! The axis is a [`UnitVec3`], so the pin's "`false` or `None` for a direction of no length"
//! does not survive.

use core::f64::consts::TAU;

use scx_num::fmath::{atan2, sin_cos};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};

use crate::Surface;

/// The line a surface's parametrisation turns about: a cylinder's, cone's, sphere's or
/// torus's frame z through its origin, a revolution's axis. `None` for any other surface.
fn own_axis(surface: &Surface) -> Option<(Point3, Vec3)> {
    let axes = match surface {
        Surface::Cylinder(k) => k.axes(),
        Surface::Cone(k) => k.axes(),
        Surface::Sphere(k) => k.axes(),
        Surface::Torus(k) => k.axes(),
        Surface::Procedural(p) => {
            return match p.definition() {
                crate::Definition::Revolution(r) => Some((r.origin(), r.axis().as_vec())),
                _ => None,
            };
        }
        _ => return None,
    };
    Some((axes.o, axes.z))
}

/// The distance of `q` from the line through `p` along `v` (not zero).
fn off_line(p: Point3, v: Vec3, q: Point3) -> f64 {
    let w = q - p;
    w.cross(v).length() / v.length()
}

/// Whether `surface` turns about the line through `origin` along `axis`: its own axis
/// ([`own_axis`]: a cylinder's, cone's, sphere's or torus's frame z, a revolution's axis) and
/// the line each pass within `tol` of the other's origin and of the points `reach` either side
/// of it along the line (the pin's `Axis2Placement::are_coaxial`). `false` for any other
/// surface, and for an own axis of no length.
///
/// A sphere answers for its frame's z, the axis its seam turns about, as the pin does; it is
/// revolved about every line through its centre, but its seam is not.
#[must_use]
pub fn turns_about(
    surface: &Surface,
    origin: Point3,
    axis: UnitVec3,
    tol: Length,
    reach: Length,
) -> bool {
    let Some((own_o, own_z)) = own_axis(surface) else {
        return false;
    };
    let Some(own_z) = own_z.normalized() else {
        return false;
    };
    let (own_z, z) = (own_z.as_vec(), axis.as_vec());
    let (tol, reach) = (tol.mm().abs(), reach.mm());
    let far = |p: Point3, v: Vec3, q: Point3| off_line(p, v, q) > tol;
    !(far(own_o, own_z, origin)
        || far(origin, z, own_o)
        || far(own_o, own_z, origin + z * reach)
        || far(own_o, own_z, origin - z * reach)
        || far(origin, z, own_o + own_z * reach)
        || far(origin, z, own_o - own_z * reach))
}

/// How a set of points lies about an axis ([`spread_about_axis`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AxisSpread {
    /// The least distance of a point from the axis.
    pub near: f64,
    /// The greatest.
    pub far: f64,
    /// The widest turn about the axis with no point in it (radians; a full turn when no point
    /// stands off the axis or only one direction does).
    pub gap: f64,
    /// The most a normal leans along the axis: the greatest `|n . axis|` of the unit normals,
    /// 0 with none.
    pub lean: f64,
}

/// The pin's share of a point's distance from the origin below which it counts as on the axis
/// for its turn (`geom::axial_section::spread_about_axis`, `1e-12` of `max(|w|, 1)`).
const ON_AXIS: f64 = 1e-12;

/// How `points` lie about the line through `origin` along `axis`, with `normals` of the
/// surfaces they lie on ([`AxisSpread`]). A point within [`ON_AXIS`] of its scale from the line
/// counts for the distances only; a normal of no length is skipped. `None` for no points or a
/// point or normal that is not finite.
#[must_use]
pub fn spread_about_axis(
    origin: Point3,
    axis: UnitVec3,
    points: &[Point3],
    normals: &[Vec3],
) -> Option<AxisSpread> {
    if points.is_empty() || !origin.is_finite() {
        return None;
    }
    let [k, e1, e2] = axis.as_vec().make_unit_ortho_vectors(None).ok()?;
    let (k, e1, e2) = (k.as_vec(), e1.as_vec(), e2.as_vec());
    let (mut near, mut far) = (f64::INFINITY, f64::NEG_INFINITY);
    let mut angles = Vec::with_capacity(points.len());
    for &p in points {
        if !p.is_finite() {
            return None;
        }
        let w = p - origin;
        let r = k.cross(w).length();
        (near, far) = (near.min(r), far.max(r));
        if r > ON_AXIS * w.length().max(1.0) {
            angles.push(atan2(w.dot(e2), w.dot(e1)).rem_euclid(TAU));
        }
    }
    angles.sort_by(f64::total_cmp);
    let gap = match (angles.first(), angles.last()) {
        (Some(&a), Some(&b)) => angles
            .iter()
            .zip(angles.iter().skip(1))
            .map(|(x, y)| y - x)
            .fold(a + TAU - b, f64::max),
        _ => TAU,
    };
    let mut lean: f64 = 0.0;
    for &n in normals {
        if !n.is_finite() {
            return None;
        }
        if let Some(n) = n.normalized() {
            lean = lean.max(n.as_vec().dot(k).abs());
        }
    }
    Some(AxisSpread {
        near,
        far,
        gap,
        lean,
    })
}

/// `count` points `radius` from the line through `origin` along `axis`, at `level` along it
/// from `origin`, evenly round it from the axis's first square direction
/// (`make_unit_ortho_vectors`), turning right-handed about it. `None` for a level or radius
/// that is not finite.
#[must_use]
pub fn points_round_axis(
    origin: Point3,
    axis: UnitVec3,
    level: f64,
    radius: f64,
    count: usize,
) -> Option<Vec<Point3>> {
    if !(origin.is_finite() && level.is_finite() && radius.is_finite()) {
        return None;
    }
    let [k, e1, e2] = axis.as_vec().make_unit_ortho_vectors(None).ok()?;
    let centre = origin + k.as_vec() * level;
    // A count far below 2^53, so exact.
    #[allow(clippy::cast_precision_loss)]
    let n = count as f64;
    Some(
        (0..count)
            .map(|i| {
                #[allow(clippy::cast_precision_loss)]
                let (sin, cos) = sin_cos(TAU * i as f64 / n);
                centre + e1.as_vec() * (radius * cos) + e2.as_vec() * (radius * sin)
            })
            .collect(),
    )
}
