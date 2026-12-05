// Written for solidcorex. Apache-2.0.
//! A complete round wall that a draft contracts, built as the body less the radial sweep
//! between its old and new surfaces (the pin's `local_operation::contract_complete_cone`,
//! with `complete_cylinder_boundary`, `coaxial_slab`, `radial_sweep`, `fixed_rim_plane` and
//! `rims_by_end`).
//!
//! The route is chosen by geometry before anything is built, as the pin chooses it, and an
//! error on it is the draft's error: nothing falls back to [`replace_faces`]. It is taken
//! where:
//!
//! 1. one face is drafted, a cylinder or a cone becoming a cylinder or a cone, on the old
//!    axis within the tolerance over the wall's extent (its origin's offset from the old
//!    axis plus its tilt times the extent);
//! 2. the face is the whole wall: one loop of seam uses and rim arcs, each arc on the old
//!    surface's circle at one of two end heights, the arcs at each end running a whole turn
//!    together, and every face across a rim a plane;
//! 3. the body is a solid, its material on the axis side of the wall (a pin, not a hole),
//!    with one material region, and, where the old wall is a cone, no cavity (the pin leaves
//!    a shelled cone to its local operation);
//! 4. at both end heights both radii are past the tolerance and the new one is nowhere past
//!    the old by more than the tolerance (the radii are affine in height, so this holds
//!    across the slab), and at one end at least the new one is below the old by more: an
//!    annular cap there.
//!
//! The sweep `r_new(h) <= rho <= r_old(h)` over the slab is the revolution of its meridian,
//! a trapezoid (a triangle where an end is the hinge), about the old axis, and the result is
//! the body less it ([`scx_boolean::boolean`]): a face inside the annulus, such as a cavity
//! beside the wall, is cut away with it, where [`replace_faces`] would leave it inside. The
//! sweep's inner wall is the drafted face in the result's lineage.
//!
//! [`replace_faces`]: crate::replace_faces

use scx_boolean::{BooleanError, BooleanOp};
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_make::Turn;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_planar::{Region, Segment};
use scx_surface::Surface;

use super::{Drafted, out_sign};
use crate::error::{LocalDefect, LocalError, LocalRefusal};
use crate::wedge::tool_faces_as;

/// A round surface's axis: origin and unit direction, and the radius as an affine function
/// of the height along it.
#[derive(Clone, Copy)]
struct Round {
    o: Point3,
    z: Vec3,
    /// The radius at height 0 and its growth per unit of height.
    r0: f64,
    k: f64,
}

impl Round {
    fn of(s: &Surface) -> Option<Self> {
        let (frame, cone) = match s {
            Surface::Cylinder(c) => (*c.frame(), false),
            Surface::Cone(c) => (*c.frame(), true),
            _ => return None,
        };
        let (o, z) = (frame.origin(), frame.z().as_vec());
        // Two points of one ruling give the radius law along `z`.
        let at = |v: f64| {
            let p = s.point(Point2::new(0.0, v));
            let h = (p - o).dot(z);
            (h, ((p - o) - z * h).length())
        };
        let ((h0, a), (h1, b)) = (at(0.0), at(1.0));
        let k = if cone { (b - a) / (h1 - h0) } else { 0.0 };
        let r0 = a - k * h0;
        (k.is_finite() && r0.is_finite()).then_some(Self { o, z, r0, k })
    }

    fn radius(self, h: f64) -> f64 {
        self.r0 + self.k * h
    }
}

/// The route, chosen: the face, the old axis, the end heights on it and the radii there.
pub(super) struct Contract {
    face: FaceId,
    axis: Round,
    heights: [f64; 2],
    /// The new radii at the end heights.
    new: [f64; 2],
    /// The sweep's meridian and the frame it turns in.
    meridian: Region,
    frame: Frame,
    /// The drafted surface, which the sweep's inner wall takes as it is.
    surface: Surface,
}

/// The route for drafting `face` onto `new` (module docs), or `None` where it is not taken.
pub(super) fn choose(
    body: &Brep,
    with: &[(FaceId, Surface)],
) -> Result<Option<Contract>, LocalError> {
    let [(f, new)] = with else {
        return Ok(None);
    };
    let tol = body.resolution().xsect().mm();
    let face = body.face(*f).ok_or(LocalRefusal::NoFace(*f))?;
    let (Some(was), Some(now)) = (Round::of(face.surface()), Round::of(new)) else {
        return Ok(None);
    };
    if face.loops().len() != 1 {
        return Ok(None);
    }
    // 2. The rims: each arc's height and radius on the old axis, and its share of a turn.
    let mut ends: Vec<(f64, f64)> = Vec::new();
    for u in face.uses() {
        let e = u.edge();
        if e.fins().all(|fin| fin.face == *f) {
            continue;
        }
        let EdgeShape::Curve {
            curve: Curve::Circle(c),
            interval,
        } = e.shape()
        else {
            return Ok(None);
        };
        for fin in e.fins() {
            if fin.face != *f
                && !body
                    .face(fin.face)
                    .is_some_and(|g| matches!(g.surface(), Surface::Plane(_)))
            {
                return Ok(None);
            }
        }
        let centre = c.frame().origin();
        let h = (centre - was.o).dot(was.z);
        let off = ((centre - was.o) - was.z * h).length();
        let tilt = c.frame().z().as_vec().cross(was.z).length();
        let r = c.radius().mm();
        if off > tol || tilt * r > tol || (r - was.radius(h)).abs() > tol {
            return Ok(None);
        }
        let Some(period) = c.domain().period() else {
            return Ok(None);
        };
        let share = (interval.max() - interval.min()) / period;
        match ends.iter_mut().find(|(at, _)| (at - h).abs() <= tol) {
            Some((_, s)) => *s += share,
            None => ends.push((h, share)),
        }
    }
    let [(h0, s0), (h1, s1)] = ends.as_slice() else {
        return Ok(None);
    };
    let whole = |s: f64, h: f64| (s - 1.0).abs() * core::f64::consts::TAU * was.radius(h) <= tol;
    if !whole(*s0, *h0) || !whole(*s1, *h1) {
        return Ok(None);
    }
    let heights = if h0 < h1 { [*h0, *h1] } else { [*h1, *h0] };
    // 1. The new axis on the old one over the extent.
    let extent = heights.iter().fold(0.0_f64, |m, h| m.max(h.abs()));
    let away = now.o - was.o;
    let off = (away - was.z * away.dot(was.z)).length();
    let tilt = was.z.cross(now.z).length();
    if off + tilt * extent > tol {
        return Ok(None);
    }
    // 3. A solid's pin, one material region, no cavity round a cone.
    let solid = body.regions().filter(|r| r.is_solid()).count();
    if solid != 1
        || (matches!(face.surface(), Surface::Cone(_)) && body.regions().len() != 2)
        || out_sign(body, *f)? * outward(face.surface(), was) <= 0.0
    {
        return Ok(None);
    }
    // 4. The radii at the ends, the new one on its own axis at the same plane.
    let along = |h: f64| {
        let p = was.o + was.z * h;
        (p - now.o).dot(now.z)
    };
    let old = heights.map(|h| was.radius(h));
    let inner = heights.map(|h| now.radius(along(h)));
    let mut cap = false;
    for (w, n) in old.iter().zip(&inner) {
        if !(*w > tol && *n > tol && n - w <= tol) {
            return Ok(None);
        }
        cap |= n - w < -tol;
    }
    if !cap {
        return Ok(None);
    }
    // The sweep's meridian, in the plane of the axis and the old frame's x: (radius, height),
    // an end at the hinge one corner. The revolve turns it about its frame's y axis: y along
    // the old axis, x the old frame's x.
    let [a, b] = heights;
    let mut corners = vec![
        Point2::new(inner[0], a),
        Point2::new(old[0], a),
        Point2::new(old[1], b),
        Point2::new(inner[1], b),
    ];
    corners.dedup_by(|p, q| p.distance(*q) <= tol);
    let segments: Vec<Segment> = corners
        .iter()
        .zip(corners.iter().cycle().skip(1))
        .map(|(&p, &q)| Segment::line(p, q))
        .collect();
    let Ok(meridian) = Region::new(segments, Vec::new(), body.resolution()) else {
        return Ok(None);
    };
    let x = match face.surface() {
        Surface::Cylinder(s) => s.frame().x().as_vec(),
        Surface::Cone(s) => s.frame().x().as_vec(),
        _ => return Ok(None),
    };
    let Some(frame) = Frame::new(was.o, x.cross(was.z), x) else {
        return Ok(None);
    };
    Ok(Some(Contract {
        face: *f,
        axis: was,
        heights,
        new: inner,
        meridian,
        frame,
        surface: new.clone(),
    }))
}

/// The sign of the old surface's natural normal along the radius away from the axis.
fn outward(s: &Surface, axis: Round) -> f64 {
    let uv = Point2::new(0.0, 0.0);
    let p = s.point(uv);
    let h = (p - axis.o).dot(axis.z);
    let radial = (p - axis.o) - axis.z * h;
    s.normal(uv, [scx_nurbs::Approach::Above; 2])
        .map_or(0.0, |n| n.as_vec().dot(radial).signum())
}

/// The body less the radial sweep of `c` (module docs).
///
/// # Errors
///
/// The Boolean's own error ([`LocalError::Boolean`], a cancelled one
/// [`LocalError::Stopped`]); [`LocalDefect::Make`] where the sweep, whose meridian the
/// choice made, cannot be revolved.
pub(super) fn build(
    body: &Brep,
    c: &Contract,
    cx: &mut Cx<'_>,
) -> Result<Done<Drafted>, LocalError> {
    let [h0, h1] = c.heights;
    let tol = body.resolution().xsect().mm();
    let sweep =
        scx_make::revolve(&c.meridian, &c.frame, Turn::Full, cx).map_err(LocalDefect::Make)?;
    // The sweep's inner wall: the wall on the new radii at both ends (the outer wall meets
    // it at a hinge, so one end alone does not tell them apart).
    let inner = sweep
        .body
        .faces()
        .find(|g| {
            Round::of(g.surface()).is_some_and(|r| {
                [(h0, c.new[0]), (h1, c.new[1])].iter().all(|&(h, want)| {
                    let p = c.axis.o + c.axis.z * h;
                    (r.radius((p - r.o).dot(r.z)) - want).abs() <= tol
                })
            })
        })
        .map(scx_brep::Face::id);
    // The inner wall takes the drafted surface itself, the same cone to rounding, run the
    // other way in `u` where its normal faces against the revolve's (an exact reversal, so
    // the result's wall is the draft's surface to the bit, turned as the Boolean turns it).
    let doc = cx.doc;
    let mut tool = sweep.body.edit();
    if let Some(g) = inner {
        let made = sweep.body.face(g).ok_or(LocalRefusal::NoFace(g))?.surface();
        let turned = outward(made, c.axis) * outward(&c.surface, c.axis) < 0.0;
        let rec = tool.face_mut(g).ok_or(LocalRefusal::NoFace(g))?;
        rec.surface = if turned {
            c.surface.reversed(ParamAxis::U).0
        } else {
            c.surface.clone()
        };
        tool.write_pcurves(g, doc).map_err(LocalDefect::Pcurves)?;
    }
    let (tool, _) = tool.finish(doc).map_err(|u| LocalDefect::Finish(u.cause))?;
    let done = match scx_boolean::boolean(body, &tool, BooleanOp::Subtract, cx) {
        Ok(done) => done,
        Err(BooleanError::Cancelled) => return Err(LocalError::Stopped),
        Err(e) => return Err(LocalError::Boolean(e)),
    };
    let mut changes = done.changes;
    tool_faces_as(&mut changes, |g| (Some(g) == inner).then_some(c.face));
    Ok(Done::new(
        done.body,
        changes,
        Report::empty(done.report.work),
    ))
}
