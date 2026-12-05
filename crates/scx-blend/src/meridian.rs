// Written for solidcorex. Apache-2.0.
//! A blend about a circle's axis between two supports whose meridian sections are lines (a
//! plane square to the axis, a coaxial cylinder or cone), read in the meridian half-plane in
//! closed form (#2546, the pin's `fillet_exact` `rail_below_resolution` with
//! its `meridian_line`, `meet` and `foot_on`).
//!
//! In the half-plane through a point of the circle each support is a line, and its offset by
//! the centre's distance off it is the parallel line that far along the normal toward the
//! centre. The centre is where the two offset lines meet, and each foot the centre's foot
//! on its support's line. Turned about the axis these are the swept point's circle and the
//! rails' circles, so one section is the whole run, at the rounding level.
//!
//! The section serves two callers:
//!
//! - **The chord's feet ([`crate::closed`]).** A chamfer's swept point about a circle spine
//!   is this meet; read from the station, its certified box widens as the rail nears the
//!   axis (the offset cylinder's curvature grows), so the closed form's bound left a
//!   chamfer nearly as wide as its round to the general march, which stalls.
//! - **A rail below the resolution ([`rail_below_resolution`]).** Each rail is an arc
//!   similar to the edge, of radius `r_i` where the edge's is `R_e`, so its ends are
//!   `C_e |r_i| / R_e` apart for the edge's chord `C_e`. A rail whose ends come within the
//!   resolution (two of the trace's tolerances: its two end vertices would be one) without
//!   closing to a point cannot be represented, and is refused naming the size that builds.
//!   Both points move linearly with the size `t`, so `r_i(t) = R_e + t (r_i - R_e) / d`
//!   for the asked offset `d`: the rail closes to a point at `t0 = -R_e / g` (`g` that
//!   slope) and leaves the resolution at `r_i(t) = 2 tol R_e / C_e`. A rail at a point to
//!   rounding (`|r_i| <= EFF_ZERO (1 + R_e)`: the centre on the axis, a chamfer as wide as
//!   the round it runs round) builds as the cone's apex. A rail on the far side of the axis
//!   (`r_i < 0`) is no blend of the edge whatever its length, named with `t0`, the largest
//!   size that keeps it on the edge's side.

#![allow(clippy::neg_cmp_op_on_partial_ord)]

use scx_brep::{Brep, EdgeId, EdgeShape};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::EFF_ZERO;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;
use scx_surface::blend::{Blend, Size as DefSize};

use crate::TraceError;

/// How square an axis must be to the spine's to count as it (a sine).
const ON_AXIS: f64 = 1e-9;

/// The least sine between the two supports' lines at which their offsets meet.
const LEAST_SINE: f64 = 1e-6;

const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

/// Whether surface `s` is turned about the axis `(o, a)` (a plane square to it, or a
/// coaxial cylinder or cone, an origin within `tol` of the axis): its meridian section is
/// a line.
pub(crate) fn coaxial(s: &Surface, o: Point3, a: Vec3, tol: f64) -> bool {
    let on_axis = |fr: &Frame| {
        let z: Vec3 = fr.z().into();
        let d = fr.origin() - o;
        z.cross(a).length() <= ON_AXIS && (d - a * d.dot(a)).length() <= tol
    };
    match s {
        Surface::Plane(p) => Vec3::from(p.frame().z()).cross(a).length() <= ON_AXIS,
        Surface::Cylinder(c) => on_axis(c.frame()),
        Surface::Cone(c) => on_axis(c.frame()),
        _ => false,
    }
}

/// A line in the meridian half-plane: a point `(ρ, h)` (distance from the axis, height
/// along it) and the unit normal toward the centre.
#[derive(Debug, Clone, Copy)]
struct Line2 {
    p: [f64; 2],
    n: [f64; 2],
}

/// The section of a blend about a circle spine in the meridian half-plane through the
/// spine's point at `t`.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Section {
    /// The swept point (the ball's centre).
    pub(crate) centre: Point3,
    /// The feet on the two supports.
    pub(crate) feet: [Point3; 2],
    /// Each foot's signed distance from the axis, positive on the edge's side.
    pub(crate) rho: [f64; 2],
    /// How far the centre stands off each support.
    pub(crate) offsets: [f64; 2],
}

/// The blend's section at spine parameter `t` in closed form (module docs), where its spine
/// is a circle, both supports' meridians are lines about its axis, and its size gives the
/// offsets (a constant radius, constant offsets, or setbacks held across the wedge); `None`
/// otherwise, or where the offset lines do not meet.
///
/// # Errors
///
/// The inversions' budget and stop.
pub(crate) fn section(
    blend: &Blend,
    t: f64,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Section>, TraceError> {
    let Curve::Circle(circle) = blend.spine() else {
        return Ok(None);
    };
    let f = circle.frame();
    let (o, z) = (f.origin(), f.z().as_vec());
    let at = blend.spine().point(t);
    let w = at - o;
    let Some(e) = (w - z * w.dot(z)).normalized().map(UnitVec3::as_vec) else {
        return Ok(None);
    };
    let mut lines = [Line2 {
        p: [0.0; 2],
        n: [0.0; 2],
    }; 2];
    for (s, slot) in blend.supports().iter().zip(&mut lines) {
        let surface = s.surface();
        if !coaxial(surface, o, z, tol) {
            return Ok(None);
        }
        budget.charge(1)?;
        let inv = match surface.invert(at, None, None, budget, stop) {
            Ok(inv) => inv,
            Err(e) => return crate::closed::surface_err(e).map_or(Ok(None), Err),
        };
        let uv = inv.foot().at;
        let p = surface.point(uv);
        let Some(n) = surface.normal(uv, ABOVE) else {
            return Ok(None);
        };
        let n = n.as_vec() * s.side().sign();
        // the point turned into the half-plane: its own radial way is `e`'s about the axis
        let q = p - o;
        let h = q.dot(z);
        let flat = q - z * h;
        let rho = flat.length();
        let Some(radial) = flat.normalized().map(UnitVec3::as_vec) else {
            return Ok(None);
        };
        *slot = Line2 {
            p: [rho, h],
            n: [n.dot(radial), n.dot(z)],
        };
    }
    let [a, b] = lines;
    let offsets = match blend.size() {
        DefSize::Constant(r) => [r.mm(), r.mm()],
        DefSize::Offsets([r1, r2]) => [r1.mm(), r2.mm()],
        DefSize::Setbacks([d1, d2]) => {
            // the offsets across the wedge (`scx_surface::blend::Size::Setbacks`)
            let q = a.n[0] * b.n[0] + a.n[1] * b.n[1];
            let s = (1.0 - q * q).max(0.0).sqrt();
            if !(s > LEAST_SINE) {
                return Ok(None);
            }
            let (d1, d2) = (d1.mm(), d2.mm());
            [(d2 + d1 * q) / s, (d1 + d2 * q) / s]
        }
        _ => return Ok(None),
    };
    // the centre: n_j . x = n_j . p_j + r_j for both lines
    let det = a.n[0] * b.n[1] - a.n[1] * b.n[0];
    if !(det.abs() > LEAST_SINE) {
        return Ok(None);
    }
    let [ra, rb] = offsets;
    let ca = a.n[0] * a.p[0] + a.n[1] * a.p[1] + ra;
    let cb = b.n[0] * b.p[0] + b.n[1] * b.p[1] + rb;
    let x = [
        (ca * b.n[1] - cb * a.n[1]) / det,
        (a.n[0] * cb - b.n[0] * ca) / det,
    ];
    let to3 = |v: [f64; 2]| o + e * v[0] + z * v[1];
    let foot = |l: &Line2, r: f64| [x[0] - r * l.n[0], x[1] - r * l.n[1]];
    let (fa, fb) = (foot(&a, ra), foot(&b, rb));
    Ok(Some(Section {
        centre: to3(x),
        feet: [to3(fa), to3(fb)],
        rho: [fa[0], fb[0]],
        offsets,
    }))
}

/// A rail that the part cannot resolve, or that lies past the axis (module docs).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct RailBelow {
    /// The distance between the rail's ends.
    pub(crate) chord: f64,
    /// The resolution: two of the trace's tolerances.
    pub(crate) resolution: f64,
    /// The largest size on this side of the collapse whose rail is longer than the
    /// resolution (an open bound); past the axis, the size at which the rail closes.
    pub(crate) fits: f64,
    /// The size at which the rail closes to a point on the axis.
    pub(crate) point_size: f64,
    /// The rail lies on the far side of the axis from the edge.
    pub(crate) past_axis: bool,
}

/// The rail of `blend` along `edge` that the part cannot resolve, or that lies past the
/// axis, with the least fit where both rails are (module docs); `None` for a closed edge, a
/// section not in closed form ([`section`]), and rails on the edge's side longer than the
/// resolution or at a point to rounding.
///
/// # Errors
///
/// The inversions' budget and stop.
pub(crate) fn rail_below_resolution(
    body: &Brep,
    edge: EdgeId,
    blend: &Blend,
    t: f64,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<RailBelow>, TraceError> {
    let Some(e) = body.edge(edge) else {
        return Ok(None);
    };
    if e.start().id() == e.end().id() {
        return Ok(None);
    }
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return Ok(None);
    };
    let Curve::Circle(circle) = blend.spine() else {
        return Ok(None);
    };
    let Some(sec) = section(blend, t, tol, budget, stop)? else {
        return Ok(None);
    };
    let d = sec.offsets[0].abs();
    if !(d > tol) {
        return Ok(None);
    }
    let f = circle.frame();
    let (o, z) = (f.origin(), f.z().as_vec());
    let across = |v: Vec3| v - z * v.dot(z);
    let edge_radius = across(curve.point(interval.mid()) - o).length();
    let edge_chord = across(curve.point(interval.max()) - curve.point(interval.min())).length();
    if !(edge_radius > tol && edge_chord > tol) {
        return Ok(None);
    }
    let resolution = 2.0 * tol;
    let point_zero = EFF_ZERO * (1.0 + edge_radius);
    let mut worst: Option<RailBelow> = None;
    for r in sec.rho {
        let chord = edge_chord * r.abs() / edge_radius;
        let past_axis = r < 0.0;
        if r.abs() <= point_zero || (!past_axis && chord > resolution) {
            continue;
        }
        let slope = (r - edge_radius) / d;
        if slope.abs() <= EFF_ZERO {
            continue;
        }
        let point_size = -edge_radius / slope;
        // on the edge's side: where the rail's ends come to the resolution, short of t0
        let fits = if past_axis {
            point_size
        } else {
            (resolution * edge_radius / edge_chord - edge_radius) / slope
        };
        let rail = RailBelow {
            chord,
            resolution,
            fits: fits.max(0.0),
            point_size,
            past_axis,
        };
        if worst.is_none_or(|w| rail.fits < w.fits) {
            worst = Some(rail);
        }
    }
    Ok(worst)
}
