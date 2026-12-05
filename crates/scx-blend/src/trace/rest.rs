// Written for solidcorex. Apache-2.0.
//! A rail that rests on another edge of its face (row PF835): the round is exactly as wide
//! as the face there, so what is left of the face beyond the rail has no width.
//!
//! Which side of the edge such a rail's first foot falls on is rounding. Traced on, it draws
//! a second edge on top of the one it rests on, and the face keeps a strip of no width
//! between the two. So the round is read as off the face ([`TraceError::StartsOutside`]),
//! as it is where the foot falls outside, and the roll-over or the crease trim ends it on
//! the edge.
//!
//! A face that the rail uses up, with nothing left beside it either, is not read so: the
//! blend takes such a face whole. A face that runs on past the rail's ends along the edge is
//! not used up, however narrow across (row `PF989`: an L-shaped face, the wall's front above
//! the base's).
//!
//! Read for a straight edge and its rail on a plane, against the plane's other straight
//! edges, within the model's zone; a circular rail on a circular edge is not read.

use scx_brep::EdgeShape;
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::Point3;
use scx_surface::Surface;

use super::Tracer;
use crate::TraceError;
use crate::chain::{curve_of, read, tangent};
use crate::flat::line_of;

/// The support (0 or 1) whose rail, through `feet` at the edge's middle, lies within the
/// zone of another sharp straight edge of its face over a length more than the zone.
///
/// The stretch is the part of the rail that the other edge runs beside; past the end of either
/// there is nothing to rest on. Both are straight, so their distance over the stretch is
/// largest at one of its two ends, and the two ends decide it.
pub(super) fn rests(
    tracer: &Tracer<'_>,
    middle: &crate::chain::Reading,
    feet: [Point3; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<usize>, TraceError> {
    let body = tracer.body;
    let zone = body.resolution().zone().mm();
    let (curve, [ta, tb]) = curve_of(body, tracer.edge)?;
    let Some(edge) = body.edge(tracer.edge) else {
        return Ok(None);
    };
    let EdgeShape::Curve { interval, .. } = edge.shape() else {
        return Ok(None);
    };
    let Some((_, d)) = line_of(curve, *interval, tracer.tol) else {
        return Ok(None);
    };
    let [from, to] = [ta, tb].map(|t| (curve.point(t) - middle.p).dot(d));
    for (k, (face, foot)) in tracer.faces.iter().zip(feet).enumerate() {
        let Some(f) = body.face(*face) else {
            continue;
        };
        if tracer.past.get(k) != Some(&false) || !matches!(f.surface(), Surface::Plane(_)) {
            continue;
        }
        // a face that ends at the rail all over, across it and along it, is used up, and the blend takes it whole; its
        // edges are lines, so its vertices bound it (an arc between two of them may not be)
        let over = foot - middle.p;
        let width = over.length();
        let used_up = f.uses().all(|u| {
            body.edge(u.record().edge).is_some_and(|e| {
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return false;
                };
                line_of(curve, *interval, tracer.tol).is_some()
                    && [e.start(), e.end()].iter().all(|v| {
                        let h = (v.point() - middle.p).dot(over);
                        let s = (v.point() - middle.p).dot(d);
                        (-zone * width..=(width + zone) * width).contains(&h)
                            && (from - zone..=to + zone).contains(&s)
                    })
            })
        });
        if used_up {
            continue;
        }
        for u in f.uses() {
            let x = u.record().edge;
            let Some(EdgeShape::Curve { curve, interval }) =
                body.edge(x).map(scx_brep::Edge::shape)
            else {
                continue;
            };
            if x == tracer.edge {
                continue;
            }
            // where the two run side by side, along the rail from its foot
            let [a, b] = [interval.min(), interval.max()].map(|t| curve.point(t) - foot);
            let (p, q) = (a.dot(d), b.dot(d));
            let (lo, hi) = (p.min(q).max(from), p.max(q).min(to));
            if hi - lo <= zone {
                continue;
            }
            let off = |s: f64| (a + (b - a) * ((s - p) / (q - p)) - d * s).length();
            if off(lo).max(off(hi)) > zone || line_of(curve, *interval, tracer.tol).is_none() {
                continue;
            }
            // the rail is a line at that distance only where the wedge holds along the edge,
            // and across a smooth edge the round rolls on
            let mut holds = !tangent(body, x, tracer.scale, budget, stop)?;
            for t in [ta, tb] {
                budget.charge(1)?;
                let end = read(body, tracer.edge, t, budget, stop)?;
                for (n, m) in end.n.iter().zip(middle.n) {
                    holds &= n.cross(m).length() * (foot - middle.p).length()
                        <= zone * n.length() * m.length();
                }
            }
            if holds {
                return Ok(Some(k));
            }
        }
    }
    Ok(None)
}
