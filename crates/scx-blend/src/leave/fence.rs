// Written for solidcorex. Apache-2.0.
//! A fence across a boundary edge whose crossing the NURBS system cannot prove (row `BL47`).
//!
//! Where a rail on a plane reaches a smooth (G1) seam onto a NURBS round, the round's
//! tangent plane along the edge is the support's own plane: the rail's tangent lies in it,
//! the columns of [`super::patch`]'s system are coplanar at the root (a double root), and
//! the Krawczyk test can never pass ([`crate::TraceError::Undecided`]). The edge is still a
//! curve on the support, and crossing it is crossing any surface that meets the support in
//! that curve. For a line or circle edge lying in a plane support there is one transversal
//! to the plane, analytic, so its sign along the rail is read as the analytic path reads a
//! face across:
//!
//! | support | edge | fence |
//! |---|---|---|
//! | plane | line in the plane | the plane through the line holding the plane's normal |
//! | plane | circle in the plane | the cylinder through the circle, about the plane's normal |
//! | torus | circle about its axis | the cylinder through the circle about the axis, or the plane square to the axis through it: whichever the torus's normal there is nearer square to |
//!
//! The fence meets the support exactly in the edge's line or circle, so a certified
//! crossing of the fence by the rail (which lies on the support) is a crossing of that line
//! or circle; the analytic path's step 4 then proves it lies on the edge's own span, to
//! the edge's accuracy, or passes it over. Nothing about the face across is assumed: the
//! fence is sound across a transversal seam too, and is tried only where the NURBS system
//! is undecided, so no other crossing changes.
//!
//! A cylinder support's ruling has the plane through the axis and the ruling for its fence
//! (row `BL16u`), where the caller reads such seams (`seams`; the plan before that row's
//! does not). The same double root comes where the faces meet tangentially folding back onto
//! each other (a cusp, the knife edge of a concave cylinder on a plane, row `BL63b`): the
//! caller reads such an edge across its fence too. A torus support's circle about its own axis
//! (a round's rim along a plane it is tangent to, #24995's notch through a rounded rim) has the
//! coaxial cylinder or plane through it for its fence, where the caller reads seams: each
//! meets the torus in that circle and at most one other about the axis, which step 4 passes
//! over as off the edge's span. Any other support or edge (another curved support, a NURBS or conic edge)
//! has no fence here and the crossing stays undecided.

use scx_curve::Curve;
use scx_num::frame::{Frame, Sense};
use scx_ssi::general::Implicit;
use scx_surface::{Cylinder, Plane, Surface, Torus};

use super::Candidate;

/// How far from square to the plane's normal (a sine) a line's direction, or from along
/// it a circle's axis, may be and the edge still lie in the plane. The edge's own accuracy
/// bounds its distance from the plane; this only keeps the fence's frame well formed.
const ALONG: f64 = 1e-9;

/// The fence of candidate `c`'s edge on `support` (module docs), or `None` where there is
/// none.
pub(super) fn fence(support: &Surface, c: &Candidate<'_>, seams: bool) -> Option<Implicit> {
    if let Surface::Cylinder(k) = support {
        return seams.then(|| ruling_fence(k, c)).flatten();
    }
    if let Surface::Torus(t) = support {
        return seams.then(|| parallel_fence(t, c)).flatten();
    }
    let Surface::Plane(p) = support else {
        return None;
    };
    let frame = p.frame();
    let n = frame.z().as_vec();
    let o = frame.origin();
    let off = |q: scx_num::vector3d::Point3| (q - o).dot(n).abs() <= c.accuracy;
    let surface = match c.curve {
        // a straight spline, as an import writes a line, is one (row PF898)
        Curve::Line(_) | Curve::Nurbs(_) => {
            let l = c.curve.as_line()?;
            let d = l.direction().normalized()?.as_vec();
            if d.dot(n).abs() > ALONG || !off(l.origin()) {
                return None;
            }
            // the plane through the line holding n: its normal is d x n
            let f = Frame::new(l.origin(), d.cross(n), n)?;
            Surface::Plane(Plane::new(f))
        }
        Curve::Circle(k) => {
            let f = k.frame();
            if f.z().as_vec().cross(n).length() > ALONG || !off(f.origin()) {
                return None;
            }
            Surface::Cylinder(Cylinder::new(*f, k.radius(), Sense::Forward).ok()?)
        }
        _ => return None,
    };
    Implicit::of(&surface)
}

/// The fence of a torus support's circle about the torus's own axis (a parallel): the
/// cylinder through it about the axis where the torus's normal there is nearer the axis than
/// square to it (as at the top or bottom of the tube), else the plane square to the axis
/// through it (as at the tube's outer or inner equator); each crosses the torus there, the
/// other may touch it. The circle off the axis, tilted to it, or off the torus has none.
fn parallel_fence(t: &Torus, c: &Candidate<'_>) -> Option<Implicit> {
    let Curve::Circle(k) = c.curve else {
        return None;
    };
    let f = t.frame();
    let (a, o) = (f.z().as_vec(), f.origin());
    if k.frame().z().as_vec().cross(a).length() > ALONG {
        return None;
    }
    let w = k.frame().origin() - o;
    let h = w.dot(a);
    if (w - a * h).length() > c.accuracy {
        return None;
    }
    // the circle's place in the tube's section: `rho - R` out from the tube's centre, `h` up
    let (rho, big, small) = (k.radius().mm(), t.major().mm(), t.minor().mm());
    let out = rho - big;
    if !((scx_num::fmath::hypot(out, h) - small).abs() <= c.accuracy) {
        return None;
    }
    let fence = if h.abs() >= out.abs() {
        Surface::Cylinder(Cylinder::new(*k.frame(), k.radius(), Sense::Forward).ok()?)
    } else {
        Surface::Plane(Plane::new(*k.frame()))
    };
    Implicit::of(&fence)
}

/// The fence of a ruling of a cylinder support (row `BL16u`): the plane through the axis
/// and the line. It meets the cylinder in the line and the ruling opposite, a diameter
/// away, which the analytic path's step 4 passes over as off the edge's span.
fn ruling_fence(k: &Cylinder, c: &Candidate<'_>) -> Option<Implicit> {
    let l = c.curve.as_line()?;
    let f = k.frame();
    let (a, o) = (f.z().as_vec(), f.origin());
    let d = l.direction().normalized()?.as_vec();
    if d.cross(a).length() > ALONG {
        return None;
    }
    // the line's distance from the axis is the radius, to the edge's accuracy
    let w = l.origin() - o;
    let radial = w - a * w.dot(a);
    let r = k.radius().mm();
    if !((radial.length() - r).abs() <= c.accuracy) || !(r > c.accuracy) {
        return None;
    }
    let n = a.cross(radial / radial.length());
    let plane = Frame::new(o, n, a)?;
    Implicit::of(&Surface::Plane(Plane::new(plane)))
}
