// Written for solidcorex. Apache-2.0.

//! The whole-length tangent roll-over (row `PF80`, the pin's `roll_over_tangent_edges`,
//! `rails_wholly_past`): a round whose ball touches the surface of one of its edge's faces
//! `F` past a smooth far edge `T` of `F` rolls on the face `B` beyond `T` along the whole
//! edge. The pin replaces that side's offset surface with `B`'s before the trace, so the rail
//! is traced, classified and trimmed on `B`; `F` is consumed. Here the plan does the same:
//! [`decide`] reads the ball's contact at the edge's middle on the faces' surfaces
//! ([`crate::trace::contact`], the pin's section there) and, where it lies off `F` and `F`
//! has a smooth edge `T` away from the asked edge, names `B` the face the rail rolls onto.
//! The trace then puts that side's support on `B`'s surface ([`crate::closed::Rims`]'s
//! `onto`), and the leaves read after the trace proves the rail on `B` (the pin's
//! `rail_within_face`): a rail that leaves `B` (across `T`, as where only part of the edge
//! rolls over) is an overflow the plan refuses as before. Where the face beyond is an earlier
//! round, its support is that round's net, which is its points exactly at the same `uv`
//! ([`crate::geom::exact_net`]); the net carries a knot line at each of its own stations, so
//! the rails on it are the pin's sampled trace (`Owed::TraceOnRound`). The insert consumes
//! the face rolled off as an overflow's strip ([`crate::overflow`]'s traced [`crate::Roll`]):
//! the rail takes its far edge's place on `B`.
//!
//! The face beyond carries the ball only where its offset by the ball does not fold
//! anywhere on the face ([`offset_unfolded`], the pin's `offset_proved_regular` and
//! `nurb_offset_unfolded`): a side whose face beyond is not proved so is not rolled (a convex
//! ball larger than the cylinder it would roll inside).
//!
//! The pin solves the section at a number of points along the edge and rolls a side over
//! only where every one is off its face and carried by the face beyond. The one section here
//! is the proposal; the certified trace on `B` and its leaves are the proof, so a proposal
//! that only some sections would make is refused by the rail leaving `B`, where the pin's
//! sections would not have proposed it (and its recovery after the trace would roll part of
//! the edge, not built here either). The pin tries the face's tangent edges in order until
//! one carries the ball; here an edge with an end at the asked edge's ends (a side edge,
//! which never carries it) is not a candidate, and of the rest the one nearest the contact
//! is taken.
//!
//! A chamfer of fixed offsets rolls over the same way (the pin's #3465): its section joins
//! the feet of the point a fixed offset from each face, so that point rolls on the face
//! beyond as the ball's centre does, at that side's offset.

use scx_brep::{Brep, EdgeId, FaceId, FaceSide, UvSide};
use scx_curve::CurveError;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_surface::patch::Patch;

use crate::chain::curve_of;
use crate::plan::{Character, character};
use crate::{PlanError, Size, TraceError};

/// A side of an asked edge that rolls over: the face it rolls off, the face beyond it rolls
/// onto, and the smooth far edge between them.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct RolledOver {
    pub(crate) edge: EdgeId,
    pub(crate) off: FaceId,
    pub(crate) onto: FaceId,
    pub(crate) far: EdgeId,
}

/// [`decide`]'s answer: the sides that roll over, and those whose ball is off its face past
/// a smooth far edge but whose face beyond is not proved to carry it (its offset by the ball
/// folds, or is not proved unfolded): no ball of the asked size rolls on there (the pin
/// refuses the size as without the roll-over).
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(crate) struct Decided {
    pub(crate) rolled: Vec<RolledOver>,
    pub(crate) folded: Vec<RolledOver>,
}

/// The sides of edge `e`, rounded at `size`, that roll over (module docs); none where neither
/// face has a smooth edge away from `e`, without reading the contact.
///
/// # Errors
///
/// The budget's and the stop's.
pub(crate) fn decide(
    body: &Brep,
    e: EdgeId,
    size: &Size,
    section: Section,
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Decided, PlanError> {
    let mut out = Decided::default();
    // a constant round rolls, and a chamfer of fixed offsets the same way (pin #3465: its
    // section joins the feet of the point a fixed offset from each face, so it rolls as the
    // ball does); a law's round keeps its faces
    let chamfer = matches!(size, Size::Chamfer(_)) && section == Section::Chord;
    if !(chamfer || matches!(size, Size::Radius(_)) && section == Section::Circle) {
        return Ok(out);
    }
    let Some(edge) = body.edge(e) else {
        return Ok(out);
    };
    let ends = [edge.start().id(), edge.end().id()];
    let faces: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
    let r = size.scale().mm();
    // each face's smooth edges away from `e`, with the face beyond
    let mut candidates: Vec<Vec<(EdgeId, FaceId)>> = Vec::with_capacity(2);
    for &f in &faces {
        let mut found = Vec::new();
        let Some(face) = body.face(f) else {
            candidates.push(found);
            continue;
        };
        for x in face.uses().map(|u| u.edge().id()) {
            let Some(xe) = body.edge(x) else {
                continue;
            };
            if x == e || ends.contains(&xe.start().id()) || ends.contains(&xe.end().id()) {
                continue;
            }
            let beyond: Vec<FaceId> = xe.fins().map(|fin| fin.face).filter(|g| *g != f).collect();
            let &[b] = beyond.as_slice() else {
                continue;
            };
            if faces.contains(&b) || found.iter().any(|(y, _)| *y == x) {
                continue;
            }
            if character(body, x, r, budget, stop)? == Character::Smooth {
                found.push((x, b));
            }
        }
        candidates.push(found);
    }
    if candidates.iter().all(Vec::is_empty) {
        return Ok(out);
    }
    let read_err = |cause: TraceError| match cause {
        TraceError::Exhausted(x) => PlanError::Exhausted(x),
        TraceError::Stopped => PlanError::Stopped,
        cause => PlanError::Read { edge: e, cause },
    };
    let Some(contact) =
        crate::trace::contact(body, e, size, section, tolerance, budget, stop).map_err(read_err)?
    else {
        return Ok(out);
    };
    for (k, f) in contact.faces.iter().enumerate() {
        let Some(found) = faces
            .iter()
            .position(|g| g == f)
            .and_then(|i| candidates.get(i))
        else {
            continue;
        };
        let (Some(&uv), Some(&foot), Some(face)) = (
            contact.station.uv().get(k),
            contact.station.feet().get(k),
            body.face(*f),
        ) else {
            continue;
        };
        if found.is_empty()
            || crate::trace::side_on(face, uv, None).map_err(read_err)? != UvSide::Outside
        {
            continue;
        }
        // the smooth edge nearest the contact
        let mut best: Option<(f64, EdgeId, FaceId)> = None;
        for &(x, b) in found {
            let (curve, [a, z]) = curve_of(body, x).map_err(read_err)?;
            budget.charge(1)?;
            let d = match curve.invert_within(foot, Extent1d::new(a, z).as_ref(), budget, stop) {
                Ok(inv) => inv.foot().distance,
                Err(CurveError::Exhausted(x)) => return Err(PlanError::Exhausted(x)),
                Err(CurveError::Stopped) => return Err(PlanError::Stopped),
                Err(_) => continue,
            };
            if best.is_none_or(|(m, ..)| d < m) {
                best = Some((d, x, b));
            }
        }
        let Some((_, far, onto)) = best else {
            continue;
        };
        // the ball's side of the face beyond's surface: the side it is on of the face it
        // rolls off, turned where the two surfaces face the material oppositely
        let (Some(beyond), Some(n)) = (body.face(onto), face.surface().normal(uv, ABOVE)) else {
            continue;
        };
        let along = (contact.station.centre() - foot).dot(n.as_vec());
        let solid_front = |x: scx_brep::Face<'_>| x.shell(FaceSide::Front).region().is_solid();
        let flip = solid_front(face) != solid_front(beyond);
        // a round's offset is its radius; a chamfer's is that side's, the centre's distance
        // from its foot (its sizes turned into offsets at the edge's wedge)
        let offset = if chamfer {
            (contact.station.centre() - foot).length()
        } else {
            r
        };
        let d = if (along > 0.0) == flip {
            -offset
        } else {
            offset
        };
        let Some(uv_box) = beyond.uv_box() else {
            continue;
        };
        let surface = crate::geom::exact_net(beyond.surface())
            .map_or_else(|| beyond.surface().clone(), |(net, _)| net);
        let side = RolledOver {
            edge: e,
            off: *f,
            onto,
            far,
        };
        if offset_unfolded(&surface, d, uv_box, budget, stop)? {
            out.rolled.push(side);
        } else {
            out.folded.push(side);
        }
    }
    Ok(out)
}

/// Both directions read from above a knot line.
const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

/// The most boxes [`offset_unfolded`] encloses for one face: the pin's `FOLD_BOXES`.
const FOLD_BOXES: usize = 131_072;

/// The most times one of [`offset_unfolded`]'s boxes is halved: the pin's `FOLD_DEPTH`.
const FOLD_DEPTH: u32 = 32;

/// Whether the offset of `surface` by `d` along its normal `S_u x S_v` is proved regular and
/// not inside out at every point of `uv` (the pin's `nurb_offset_unfolded`): both factors
/// `1 - k_i d` positive, `k_i` the principal curvatures along that normal, which holds at a
/// point exactly where `A = X I - d II'` is positive definite (`X = |S_u x S_v|`, `II'` the
/// second partials dotted with `S_u x S_v`): `A11 > 0` and `det A > 0`. Both are proved on
/// boxes by interval arithmetic over the patch's enclosed jets, each box within one
/// polynomial piece of a NURBS surface (cut first at the knot lines inside it), so no point
/// is sampled and no sign is carried across a knot. A box neither proved nor refused is
/// halved across `u` or `v`, whichever leaves its halves nearer to proved; a box where
/// `A11` or `det A` is proved negative refuses. Past [`FOLD_BOXES`] boxes or
/// [`FOLD_DEPTH`] halvings nothing is proved. The pin turns an analytic surface into its
/// NURBS form first; here its own closed-form jets are enclosed.
///
/// # Errors
///
/// The budget's and the stop's.
pub(crate) fn offset_unfolded(
    surface: &Surface,
    d: f64,
    uv: Extent2d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    if !d.is_finite() {
        return Ok(false);
    }
    let (u0, u1, v0, v1) = (uv.x_min(), uv.x_max(), uv.y_min(), uv.y_max());
    if !(u0 < u1 && v0 < v1) {
        return Ok(false);
    }
    // the box cut at the knot lines and arc breaks inside it: each cell on one formula (the
    // pin cuts its NURBS form at the knots, which are an analytic kind's arc breaks)
    let cuts = |axis: ParamAxis, lo: f64, hi: f64| -> Option<Vec<f64>> {
        let mut at = vec![lo];
        for x in surface.piece_breaks(axis, lo, hi)? {
            if at.last() != Some(&x) {
                at.push(x);
            }
        }
        at.push(hi);
        Some(at)
    };
    let (Some(us), Some(vs)) = (cuts(ParamAxis::U, u0, u1), cuts(ParamAxis::V, v0, v1)) else {
        return Ok(false);
    };
    let mut examined = 0usize;
    let mut stack: Vec<([f64; 4], u32, Open)> = Vec::new();
    for (&a, &b) in us.iter().zip(us.iter().skip(1)) {
        for (&c, &e) in vs.iter().zip(vs.iter().skip(1)) {
            examined += 1;
            if examined > FOLD_BOXES {
                return Ok(false);
            }
            budget.charge(1)?;
            stop.check()?;
            let cell = [a, b, c, e];
            match unfolded_on(surface, d, cell) {
                Unfolded::Proved => {}
                Unfolded::Refused => return Ok(false),
                Unfolded::Open(open) => stack.push((cell, 0, open)),
            }
        }
    }
    while let Some((cell, depth, open)) = stack.pop() {
        if depth >= FOLD_DEPTH {
            return Ok(false);
        }
        stop.check()?;
        let [a, b, c, e] = cell;
        let (mu, mv) = (0.5 * (a + b), 0.5 * (c + e));
        let mut best: Option<((f64, f64), Halves)> = None;
        let across = [
            ([[a, mu, c, e], [mu, b, c, e]], open.u_extent),
            ([[a, b, c, mv], [a, b, mv, e]], open.v_extent),
        ];
        for (halves, extent) in across {
            examined += 2;
            if examined > FOLD_BOXES {
                return Ok(false);
            }
            budget.charge(2)?;
            let judged = halves.map(|half| (half, unfolded_on(surface, d, half)));
            let mut least = f64::INFINITY;
            for (_, verdict) in &judged {
                match verdict {
                    Unfolded::Proved => {}
                    Unfolded::Refused => return Ok(false),
                    Unfolded::Open(o) => least = least.min(o.score),
                }
            }
            let better = best.as_ref().is_none_or(|((score, longest), _)| {
                least > *score || (least == *score && extent > *longest)
            });
            if better {
                best = Some(((least, extent), judged));
            }
        }
        if let Some((_, judged)) = best {
            for (half, verdict) in judged {
                if let Unfolded::Open(o) = verdict {
                    stack.push((half, depth + 1, o));
                }
            }
        }
    }
    Ok(true)
}

/// A box's two halves, each with [`unfolded_on`]'s answer.
type Halves = [([f64; 4], Unfolded); 2];

/// [`unfolded_on`]'s answer for one box.
enum Unfolded {
    /// Regular and not inside out at every point of the box.
    Proved,
    /// Proved to fold or turn inside out somewhere in the box, or not enclosed.
    Refused,
    /// Neither, with what chooses how to halve the box.
    Open(Open),
}

/// An open box of [`offset_unfolded`]: what chooses how to halve it.
#[derive(Debug, Clone, Copy)]
struct Open {
    /// The lesser of the two lower bounds (`A11`, `det A`; minus infinity where the normal is
    /// not proved non-zero).
    score: f64,
    /// Its extent across `u`: its side times the largest magnitude of `S_u` over it.
    u_extent: f64,
    /// Its extent across `v`.
    v_extent: f64,
}

/// [`offset_unfolded`]'s test on the box `[ua, ub] x [va, vb]` (the pin's `unfolded_on`).
fn unfolded_on(surface: &Surface, d: f64, [ua, ub, va, vb]: [f64; 4]) -> Unfolded {
    let mid = scx_num::vector2d::Point2::new(0.5 * (ua + ub), 0.5 * (va + vb));
    let (Some(patch), Ok(u), Ok(v)) = (
        Patch::at_from(surface, mid, ABOVE),
        Ok::<_, ()>(Ivl::new(ua, ub)),
        Ok::<_, ()>(Ivl::new(va, vb)),
    ) else {
        return Unfolded::Refused;
    };
    let Some(j) = patch.jet(u, v) else {
        return Unfolded::Refused;
    };
    let size = |a: Vec3<Ivl>| a.x.mag().max(a.y.mag()).max(a.z.mag());
    let open = |score: f64| {
        Unfolded::Open(Open {
            score,
            u_extent: (ub - ua) * size(j.su),
            v_extent: (vb - va) * size(j.sv),
        })
    };
    let normal = j.normal();
    let x2 = normal.dot(normal);
    if !x2.is_positive() {
        return open(f64::NEG_INFINITY);
    }
    let x = x2.sqrt();
    let di = Ivl::from(d);
    let a11 = x * j.su.dot(j.su) - di * j.suu.dot(normal);
    let a12 = x * j.su.dot(j.sv) - di * j.suv.dot(normal);
    let a22 = x * j.sv.dot(j.sv) - di * j.svv.dot(normal);
    let det = a11 * a22 - a12 * a12;
    if a11.hi < 0.0 || det.hi < 0.0 {
        return Unfolded::Refused;
    }
    if a11.is_positive() && det.is_positive() {
        Unfolded::Proved
    } else if a11.lo.is_nan() || det.lo.is_nan() {
        open(f64::NEG_INFINITY)
    } else {
        open(a11.lo.min(det.lo))
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;
    use core::f64::consts::PI;
    use scx_num::frame::{Frame, Sense};
    use scx_num::vector2d::Point2;
    use scx_surface::Cylinder;

    /// PF1118: a cylinder of radius 18 over a whole turn of its arc-length `u`, centred on its
    /// seam (as a boss's face is), and over one quarter arc. Its offset outward by 26 never
    /// folds, inward by 10 does not, and inward by 26 does, over either box. The whole turn
    /// was refused before: its one box read a quarter arc's rational quadratic round the
    /// whole circle, whose weight vanishes there, so the box was not enclosed.
    #[test]
    fn a_cylinders_offset_is_decided_over_a_whole_turn_as_over_one_arc() {
        let r = 18.0;
        let cyl: Surface = Cylinder::new(Frame::WORLD, Length::from_mm(r), Sense::Forward)
            .unwrap()
            .into();
        let whole =
            Extent2d::from_corners(Point2::new(-PI * r, 0.0), Point2::new(PI * r, 20.0)).unwrap();
        let arc =
            Extent2d::from_corners(Point2::new(0.0, 0.0), Point2::new(PI * r / 2.0, 20.0)).unwrap();
        let decide = |d: f64, uv: Extent2d| {
            offset_unfolded(&cyl, d, uv, &mut Budget::unlimited(), &Stop::new()).unwrap()
        };
        for uv in [whole, arc] {
            assert!(decide(26.0, uv), "{uv:?} out 26");
            assert!(decide(-10.0, uv), "{uv:?} in 10");
            assert!(!decide(-26.0, uv), "{uv:?} in 26");
        }
    }
}
