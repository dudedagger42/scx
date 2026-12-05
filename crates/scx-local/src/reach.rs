// Written for solidcorex. Apache-2.0.
//! How far a deletion may grow its neighbours (row `PT39`): the reach a caller gives
//! [`delete_faces_within`](crate::delete_faces_within) and, where the gap needs more, the
//! reach that is enough.
//!
//! The pin bounds each feature loop's support extension by a distance
//! (`Feature::set_base_ext_dists`, `blend/feature_executive/annular.rs`, `Closure::of`) and,
//! on a ring of two coaxial cylinders or cones, reports the reach that would close the gap
//! (`DefeatureFailure::InsufficientAnnularReach`). Here the reach is keyed by the support
//! face, not by loop order, and a face given none grows without bound (the default of
//! [`delete_faces`](crate::delete_faces), truth over the pin's twice-the-loop's-box default).
//!
//! **The ring** (research 78 `LO6`, `CO34b` split rings). Its two supports are cylinders or
//! cones on one axis line (exactly, as the fuse reads it). Each grows from its rim (the circle
//! of the gap edge) along its meridian, so a reach is measured along the meridian: an axial
//! run `h` on a slope `m` (the radius's rate along the axis) is a reach of `h * hypot(m, 1)`.
//! With `gap` the axial distance between the rims, the lower rim first:
//!
//! - **One surface** (the two supports fuse): any split of the gap closes it, so the reach
//!   is enough when the axial runs `a / s_lo + b / s_hi` cover `gap`. Where they fall short
//!   by `missing`, each support's reach is kept and half the shortfall added to each, the
//!   upper one rounded up where the sum would round below `gap` (the pin's split).
//! - **Two surfaces**: the meridians meet at the axial distance
//!   `t = (r_hi - r_lo - m_hi gap) / (m_lo - m_hi)` from the lower rim, bounded in interval
//!   arithmetic; the reach needed is `t s_lo` below and `(gap - t) s_hi` above, each the
//!   bound's far end. Equal slopes on different surfaces never meet:
//!   [`NoClosure::NoMeet`](crate::NoClosure::NoMeet).
//!
//! **The collapse** (`PT39`, blend-removal 9). Each neighbour of a collapse grows over its
//! spokes' added parts and the new edge between its runs; its reach bounds the distance of
//! every point of them from the gap edges it had (a branch and bound on their parameters, each
//! point's distance the certified foot on those edges). Where a neighbour grows past its
//! reach, the refusal names every neighbour with a reach, each with an upper bound of its
//! growth within the intersection tolerance.
//!
//! The other closures (the corner, the fused pair, the round ends, the band and the rim
//! round's mouths) measure their growth the same way, over the parts each face grows to; so
//! does a ring whose supports are not coaxial cylinders or cones meeting inside the gap (a rim
//! round's plane and cylinder: the pin's annular closure takes only the coaxial pair, and
//! extends any other ring's supports by the reach, `ext_surface_rebuild`), each support from
//! its rails to the new closed edge. A loop drop grows nothing and meets any reach; so does a
//! cap rim, whose face grows over a footprint inside its own outer loop (the pin extends no
//! surface there).
//!
//! **Cost.** Nothing when no reach is given; else, per ring with a reach, a few exact signs
//! and interval operations.

use std::collections::BTreeMap;

use scx_brep::FaceId;
use scx_num::fmath::hypot;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::Surface;

use crate::delete::{DeleteRefusal, NoClosure};
use crate::error::LocalError;

/// One support of a ring the reach given cannot close: how far it may grow, and how far is
/// enough (both along its meridian from its rim).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SupportReach {
    /// The support face.
    pub face: FaceId,
    /// The reach given; `None` where none was (unbounded).
    pub available: Option<Length>,
    /// A reach that, with the other support's, closes the gap.
    pub sufficient: Length,
}

/// A ring support read on the common axis.
#[derive(Clone, Copy, Debug)]
struct Side {
    face: FaceId,
    /// The rim's height along the axis.
    height: f64,
    /// The rim's radius.
    radius: f64,
    /// The radius's rate along the axis.
    slope: f64,
    /// The reach given, unbounded where none.
    available: f64,
}

/// Checks a ring's two supports, each with a point of its rim, against `reach`, as the pin's
/// annular closure does. `shared` is whether they lie on one surface (the fuse's exact test).
/// `Ok(true)` where neither support has a reach, or the reaches close the gap; `Ok(false)`
/// where the supports are not coaxial cylinders or cones meeting inside the gap, which the
/// caller measures over the closure it builds.
///
/// # Errors
///
/// [`DeleteRefusal::InsufficientReach`] with the reach that is enough;
/// [`NoClosure::NoMeet`] where two surfaces' meridians are parallel.
pub(crate) fn ring(
    supports: [(FaceId, &Surface, Point3); 2],
    shared: bool,
    faces: &[FaceId],
    reach: &BTreeMap<FaceId, Length>,
    tol: f64,
) -> Result<bool, LocalError> {
    if !supports.iter().any(|s| reach.contains_key(&s.0)) {
        return Ok(true);
    }
    let [(f0, s0, _), (f1, s1, _)] = supports;
    let frame = |s: &Surface| match s {
        Surface::Cylinder(c) => Some((*c.frame(), c.radius().mm(), 0.0)),
        Surface::Cone(c) => Some((*c.frame(), c.radius().mm(), c.slope())),
        _ => None,
    };
    let (Some(a), Some(b)) = (frame(s0), frame(s1)) else {
        return Ok(false);
    };
    if crate::delete::on_axis(&a.0, &b.0).is_none() {
        return Ok(false);
    }
    let (origin, axis) = (a.0.origin(), *a.0.z());
    let mut sides = Vec::with_capacity(2);
    for ((face, _, p), (fr, r, k)) in [(f0, s0, supports[0].2), (f1, s1, supports[1].2)]
        .into_iter()
        .zip([a, b])
    {
        let along = |o: Point3, z: scx_num::vector3d::Vec3| {
            z.x * (p.x - o.x) + z.y * (p.y - o.y) + z.z * (p.z - o.z)
        };
        let z = *fr.z();
        let same = z.x * axis.x + z.y * axis.y + z.z * axis.z > 0.0;
        sides.push(Side {
            face,
            height: along(origin, axis),
            radius: r + k * along(fr.origin(), z),
            slope: if same { k } else { -k },
            available: reach.get(&face).map_or(f64::INFINITY, |l| l.mm()),
        });
    }
    let [mut lo, mut hi] = sides[..] else {
        return Ok(false);
    };
    if hi.height < lo.height {
        core::mem::swap(&mut lo, &mut hi);
    }
    let gap = hi.height - lo.height;
    if !gap.is_finite() || !lo.radius.is_finite() || !hi.radius.is_finite() {
        return Ok(false);
    }
    if gap <= tol {
        // The rims meet: nothing grows.
        return Ok(true);
    }
    let [lo_scale, hi_scale] = [hypot(lo.slope, 1.0), hypot(hi.slope, 1.0)];
    let sufficient = if shared {
        let missing = gap - (lo.available / lo_scale + hi.available / hi_scale);
        if missing <= 0.0 {
            return Ok(true);
        }
        // The pin's split: each keeps its reach and takes half the shortfall.
        let a = lo.available + (0.5 * missing) * lo_scale;
        let mut b = hi.available + (0.5 * missing) * hi_scale;
        let axial = a / lo_scale;
        if axial + b / hi_scale < gap {
            // The upper bound of the remainder is representable, so `b / hi_scale` rounds
            // to at least it, and adding `axial` rounds to at least `gap`.
            let remaining = Ivl::from(gap).sub_ulp(Ivl::from(axial)).hi;
            b = Ivl::from(remaining).mul_ulp(Ivl::from(hi_scale)).hi;
        }
        if !a.is_finite() || !b.is_finite() {
            // One side unbounded and the other short cannot be: the sum would cover.
            return Ok(false);
        }
        [a, b]
    } else {
        if lo.slope == hi.slope {
            return Err(DeleteRefusal::GapDoesNotClose {
                faces: faces.to_vec(),
                why: NoClosure::NoMeet,
            }
            .into());
        }
        // r_lo + m_lo t = r_hi + m_hi (t - gap), the meet strictly inside the gap.
        let d = Ivl::from(gap);
        let t = (Ivl::from(hi.radius) - Ivl::from(lo.radius) - Ivl::from(hi.slope) * d)
            / (Ivl::from(lo.slope) - Ivl::from(hi.slope));
        let radius = Ivl::from(lo.radius) + Ivl::from(lo.slope) * t;
        if !(t.lo > 0.0 && t.hi < gap && radius.lo > 0.0) {
            return Ok(false);
        }
        let need = [t.hi * lo_scale, (gap - t.lo) * hi_scale];
        if need[0] <= lo.available && need[1] <= hi.available {
            return Ok(true);
        }
        need
    };
    let report = |s: &Side, need: f64| SupportReach {
        face: s.face,
        available: s
            .available
            .is_finite()
            .then(|| Length::from_mm(s.available)),
        sufficient: Length::from_mm(need),
    };
    let mut rims = [report(&lo, sufficient[0]), report(&hi, sufficient[1])];
    rims.sort_by_key(|r| r.face);
    Err(DeleteRefusal::InsufficientReach {
        faces: faces.to_vec(),
        supports: rims.to_vec(),
    }
    .into())
}
