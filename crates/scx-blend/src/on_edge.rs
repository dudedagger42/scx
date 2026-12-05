// Written for solidcorex. Apache-2.0.
//! The edge roll (row `LP1-NG2`, the pin's edge support, its commit series): a
//! concave round wider than the face it rolls off, whose far edge is sharp and convex,
//! rolls on that edge. The ball keeps its offset from the kept face and moves along it until
//! it touches the far edge: the round is then the ball rolling between the kept face and the
//! edge (the pin's pipe over the edge's fan, offset by the ball), not the round continued
//! past the edge (the cliff overflow of [`crate::overflow`]).
//!
//! **Closed form.** In the section square to the edge (a line edge) or through its axis (a
//! circle edge), the kept face is a line through the edge's point `P` and the far edge is a
//! point `Q`. The centre `C` is on the kept face's offset by the ball, `|C - Q| = r` (the
//! larger root along the kept face, the first touch rolling in towards `P`). The round is the
//! cylinder (line edge) or the torus (circle edge) the ball's arc from its foot `F` on the
//! kept face to `Q` sweeps; its definition is the round between the kept face and the
//! surface tangent to the ball along the far edge (a plane, or a coaxial cone, cylinder or
//! plane), whose exact round is that surface.
//!
//! **Taken** (the pin's gates, `tangent_rollover`'s `own_edge_concave`, `sharp_far_edge`,
//! `convex_far_edge`, `in_fan`): one chain of one edge, concave, its round off a plane
//! face; the far edge of that face sharp and convex (the face across turns away from the
//! face's material side); the ball's direction from `Q` in the fan between the two faces'
//! outward normals; for a circle, the swept arc clear of the axis (the pin's `clip_at_fold`:
//! a fan past the pipe's fold has no support). A line edge's strip ends on planes square to
//! it; a circle edge is closed, its faces coaxial.
//!
//! **Built.** The section region `P F (arc) Q`, turned a whole turn about the axis (circle)
//! or extruded along the edge (line), is added to the body by one Boolean union, which
//! reaches only the kept face, the face rolled off, the face across and the strip's end
//! faces. A plan this does not match, or a union that reaches another face, is left to the
//! routed path (its answer unchanged).
//!
//! **Refused.** A ball whose foot is proved off the kept face (on its surface continued past
//! its boundary, the pin's `rolled_rails_on_their_faces`) touches no face there: the round of
//! that size does not exist, [`RollWhy::OffFace`].

use std::collections::BTreeSet;
use std::sync::Arc;

use scx_bodyq::{Lies, curve_lies_on_face};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, FaceSide, Origin};
use scx_curve::{Circle, Curve, Line};
use scx_make::{Span, Turn, extrude, revolve};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_planar::{Region, Segment};
use scx_surface::blend::{Blend, ExactRound, Section, Side, Size, Support};
use scx_surface::{Cone, Cylinder, Plane, Surface, pcurve_of};

use crate::carry_on::{stopped, stops};
use crate::chain::{decide_sides, read};
use crate::{Bend, BlendAsk, InsertError, MadeFace, MadeFill, Overflow, Plan, RollWhy};

/// What [`roll`] answers: the body, its changes, the made faces and fills (none).
type Rolled = (Brep, scx_brep::Changes, Vec<MadeFace>, Vec<MadeFill>);

const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

/// The angle (radians) the ball's direction must keep from each face's normal, and the most
/// its angles to the two may differ from the fan's: the edge is sharp past it.
const FAN: f64 = 1e-9;

/// Whether `to` lies strictly inside the fan between unit normals `n0` and `n1` (the pin's
/// `in_fan`): at least `tol` from each and on the short arc between them.
pub(crate) fn in_fan(to: Vec3, n0: Vec3, n1: Vec3, tol: f64) -> bool {
    let Some(d) = to.normalized() else {
        return false;
    };
    let d = *d;
    let angle = |a: Vec3, b: Vec3| fmath::acos(a.dot(b).clamp(-1.0, 1.0));
    let (a0, a1, a01) = (angle(d, n0), angle(d, n1), angle(n0, n1));
    a0 >= tol && a1 >= tol && (a0 + a1 - a01).abs() <= tol
}

/// The ball's centre in the section: on the line `p + m r + t k` (the kept face `p + t k`
/// offset by `r` along the unit `m`), at `r` from `q`, the larger root `t` (the first touch
/// rolling in towards `p`); `None` where the ball misses `q` or touches it only behind `p`.
pub(crate) fn centre_on_edge(p: Point2, k: Point2, m: Point2, q: Point2, r: f64) -> Option<Point2> {
    let b = Point2::new(p.x + m.x * r, p.y + m.y * r);
    let d = Point2::new(b.x - q.x, b.y - q.y);
    let dk = d.x * k.x + d.y * k.y;
    let disc = dk * dk - (d.x * d.x + d.y * d.y - r * r);
    if disc.is_nan() || disc < 0.0 {
        return None;
    }
    let t = -dk + disc.sqrt();
    (t > 0.0 && t.is_finite()).then(|| Point2::new(b.x + k.x * t, b.y + k.y * t))
}

/// Whether the ball's arc about `c` from `f` to `q` (the short one) reaches the axis `x = 0`
/// of a meridian within `tol` (the pin's fold: the swept round would turn through itself).
pub(crate) fn folds(c: Point2, f: Point2, q: Point2, r: f64, tol: f64) -> bool {
    if c.x - r > tol {
        return false;
    }
    let ang = |p: Point2| fmath::atan2(p.y - c.y, p.x - c.x);
    let (a, b) = (ang(f), ang(q));
    let tau = 2.0 * core::f64::consts::PI;
    let sweep = (b - a) - tau * ((b - a) / tau).round();
    // the arc's point nearest the axis is at angle pi from the centre; it is on the arc
    // where it lies between a and a + sweep, or the arc's ends come close
    let tau = 2.0 * core::f64::consts::PI;
    let to_pi = {
        let s = core::f64::consts::PI - a;
        let s = s - tau * (s / tau).floor();
        if sweep >= 0.0 { s } else { s - tau }
    };
    let on_arc = if sweep >= 0.0 {
        to_pi <= sweep
    } else {
        to_pi >= sweep
    };
    if on_arc {
        return true;
    }
    f.x <= tol || q.x <= tol
}

/// The unit outward normal of face `f` at its point `q` (away from the solid).
fn outward_at(body: &Brep, f: FaceId, q: Point3, budget: &mut Budget, stop: &Stop) -> Option<Vec3> {
    let face = body.face(f)?;
    let s = face.surface();
    budget.charge(1).ok()?;
    let foot = s.invert(q, None, None, budget, stop).ok()?.foot().at;
    let j = s.jet::<1>(foot, ABOVE);
    let n = j.get(1, 0)?.cross(j.get(0, 1)?);
    let n = *n.normalized()?;
    Some(if face.shell(FaceSide::Front).region().is_solid() {
        -n
    } else {
        n
    })
}

/// The edge's section: its frame (x, y in the section; z along a line edge, the circle's
/// axis turned to y), and how its points map in and out.
struct Sect {
    frame: Frame,
    circle: bool,
}

impl Sect {
    fn flat(&self, q: Point3) -> Point2 {
        let o = self.frame.origin();
        let (x, y): (Vec3, Vec3) = (self.frame.x().into(), self.frame.y().into());
        Point2::new((q - o).dot(x), (q - o).dot(y))
    }

    fn lift(&self, p: Point2) -> Point3 {
        let (x, y): (Vec3, Vec3) = (self.frame.x().into(), self.frame.y().into());
        self.frame.origin() + x * p.x + y * p.y
    }

    fn vec(&self, v: Vec3) -> Point2 {
        let (x, y): (Vec3, Vec3) = (self.frame.x().into(), self.frame.y().into());
        Point2::new(v.dot(x), v.dot(y))
    }
}

fn sub(a: Point2, b: Point2) -> Point2 {
    Point2::new(a.x - b.x, a.y - b.y)
}

fn cross2(a: Point2, b: Point2) -> f64 {
    a.x * b.y - a.y * b.x
}

fn faces_of(body: &Brep, e: EdgeId) -> Vec<FaceId> {
    let mut out: Vec<FaceId> = body
        .edge(e)
        .map_or_else(Vec::new, |x| x.fins().map(|f| f.face).collect());
    out.dedup();
    out
}

fn face_edges(body: &Brep, f: FaceId) -> Vec<EdgeId> {
    let mut out: Vec<EdgeId> = body.face(f).map_or_else(Vec::new, |face| {
        face.uses().map(|u| u.record().edge).collect()
    });
    out.sort_unstable();
    out.dedup();
    out
}

/// The ball's touch: the edge, its faces, the section, the points and the radius.
struct Touch {
    edge: EdgeId,
    kept: FaceId,
    off: FaceId,
    onto: FaceId,
    sect: Sect,
    spine: Curve,
    over: Extent1d,
    /// Line edges: the strip's end faces and the edge's length along z.
    ends: Vec<FaceId>,
    length: f64,
    p: Point2,
    f: Point2,
    c: Point2,
    q: Point2,
    r: f64,
    kept_side: Side,
}

/// The touch of `plan`'s one chain on its far edge, where the gates take it (module docs).
#[allow(clippy::too_many_lines)]
fn touch(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<Touch> {
    let (
        [planned],
        [
            Overflow::Off {
                chain: 0,
                edge,
                face: off,
            },
        ],
    ) = (plan.chains(), plan.overflows())
    else {
        return None;
    };
    let (e, off) = (*edge, *off);
    if planned.bend() != Bend::Concave || planned.chain().links().len() != 1 {
        return None;
    }
    let ask = asks.get(planned.ask())?;
    let (Some(r), Section::Circle) = (ask.size.radius(), ask.section) else {
        return None;
    };
    let r = r.mm();
    let ed = body.edge(e)?;
    let EdgeShape::Curve { curve, interval } = ed.shape() else {
        return None;
    };
    let (spine, over) = (curve.clone(), *interval);
    let kept = faces_of(body, e).into_iter().find(|f| *f != off)?;
    if !matches!(
        body.face(off).map(scx_brep::Face::surface),
        Some(Surface::Plane(_))
    ) {
        return None;
    }
    let s_kept = body.face(kept)?.surface().clone();
    let off_edges = face_edges(body, off);
    let p3 = ed.start().point();
    let circle = matches!(spine, Curve::Circle(_));
    let (sect, far, ends, length) = match &spine {
        Curve::Circle(c) => {
            if ed.start().id() != ed.end().id() {
                return None;
            }
            let (o, a): (Point3, Vec3) = (c.frame().origin(), c.frame().z().into());
            if !crate::meridian::coaxial(&s_kept, o, a, tol) {
                return None;
            }
            // the band: the edge and one coaxial circle
            let others: Vec<EdgeId> = off_edges.iter().copied().filter(|x| *x != e).collect();
            let [far] = others.as_slice() else {
                return None;
            };
            let Some(EdgeShape::Curve {
                curve: Curve::Circle(c2),
                ..
            }) = body.edge(*far).map(scx_brep::Edge::shape)
            else {
                return None;
            };
            if !crate::meridian::coaxial(&Surface::Plane(Plane::new(*c2.frame())), o, a, tol) {
                return None;
            }
            let d2 = c2.frame().origin() - o;
            if (d2 - a * d2.dot(a)).length() > tol {
                return None;
            }
            let radial = ((p3 - o) - a * (p3 - o).dot(a)).normalized()?;
            let radial = *radial;
            let frame = Frame::new(o, radial.cross(a), radial)?;
            (Sect { frame, circle }, *far, Vec::new(), 0.0)
        }
        Curve::Line(l) => {
            if !matches!(s_kept, Surface::Plane(_)) {
                return None;
            }
            let du = l.direction().normalized()?;
            let du = *du;
            // the strip: the edge, a far line along it, two sides on end planes square to it
            let others: Vec<EdgeId> = off_edges.iter().copied().filter(|x| *x != e).collect();
            if others.len() != 3 || body.face(off).is_none_or(|f| f.loops().len() != 1) {
                return None;
            }
            let mut far = None;
            let mut ends = Vec::new();
            for x in others {
                let Some(EdgeShape::Curve {
                    curve: Curve::Line(lx),
                    ..
                }) = body.edge(x).map(scx_brep::Edge::shape)
                else {
                    return None;
                };
                if lx.direction().cross(du).length() <= 1e-9 * lx.direction().length() {
                    far = Some(x);
                    continue;
                }
                let g = faces_of(body, x).into_iter().find(|f| *f != off);
                let Some(Surface::Plane(gp)) =
                    g.and_then(|g| body.face(g)).map(scx_brep::Face::surface)
                else {
                    return None;
                };
                if Vec3::from(gp.frame().z()).cross(du).length() > 1e-9 {
                    return None;
                }
                ends.extend(g);
            }
            let far = far?;
            let length = (ed.end().point() - p3).dot(du);
            if length.is_nan() || length <= tol {
                return None;
            }
            // x along the kept face's normal; y follows
            let rd = read(body, e, over.min(), budget, stop);
            let Ok(rd) = rd else {
                return None;
            };
            let x = (rd.n[0] - du * rd.n[0].dot(du)).normalized()?;
            let frame = Frame::new(p3, du, *x)?;
            (Sect { frame, circle }, far, ends, length)
        }
        _ => return None,
    };
    let onto = faces_of(body, far).into_iter().find(|f| *f != off);
    let onto = onto?;
    // the section at the edge's start: the kept face's way and the ball's side
    let Ok(rd) = read(body, e, over.min(), budget, stop) else {
        return None;
    };
    let Ok((sides, _)) = decide_sides(body, e, &rd, r) else {
        return None;
    };
    let kk = match rd.faces {
        [a, _] if a == kept => 0,
        [_, b] if b == kept => 1,
        _ => return None,
    };
    let (Some(n_k), Some(into_k), Some(side_k)) =
        (rd.n.get(kk), rd.into.get(kk), sides.get(kk).copied())
    else {
        return None;
    };
    let p = sect.flat(rd.p);
    let k = sect.vec(*into_k);
    let m = sect.vec(*n_k * side_k.sign());
    // the far edge's point in the section
    let q3 = match body.edge(far).map(scx_brep::Edge::shape) {
        Some(EdgeShape::Curve {
            curve: Curve::Circle(c2),
            ..
        }) => {
            let a: Vec3 = sect.frame.y().into();
            let x: Vec3 = sect.frame.x().into();
            let lvl = (c2.frame().origin() - sect.frame.origin()).dot(a);
            sect.frame.origin() + x * c2.radius().mm() + a * lvl
        }
        Some(EdgeShape::Curve {
            curve: Curve::Line(l2),
            ..
        }) => {
            let du: Vec3 = sect.frame.z().into();
            let o2 = l2.origin();
            o2 - du * (o2 - rd.p).dot(du)
        }
        _ => return None,
    };
    let q = sect.flat(q3);
    let c = centre_on_edge(p, k, m, q, r)?;
    let f = Point2::new(c.x - m.x * r, c.y - m.y * r);
    // the far edge sharp and convex, and the ball in its fan
    let c3 = sect.lift(c);
    let (Some(o_off), Some(o_onto)) = (
        outward_at(body, off, q3, budget, stop),
        outward_at(body, onto, q3, budget, stop),
    ) else {
        return None;
    };
    let d = (rd.p - q3).normalized()?;
    if d.dot(o_onto).is_nan() || d.dot(o_onto) >= -FAN || !in_fan(c3 - q3, o_off, o_onto, FAN) {
        return None;
    }
    if circle && folds(c, f, q, r, tol) {
        return None;
    }
    Some(Touch {
        edge: e,
        kept,
        off,
        onto,
        sect,
        spine,
        over,
        ends,
        length,
        p,
        f,
        c,
        q,
        r,
        kept_side: side_k,
    })
}

/// The round's definition: between the kept face and the surface tangent to the ball along
/// the far edge, checked to be the round built (its exact round about `C`); with it, the
/// ball's foot on the kept face, its rail there.
fn definition(
    body: &Brep,
    t: &Touch,
    res: Resolution,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<(Blend, Curve)> {
    let s_kept = body.face(t.kept)?.surface().clone();
    let nq = sub(t.c, t.q);
    let nq = Point2::new(nq.x / t.r, nq.y / t.r);
    let n3 = t.sect.lift(nq) - t.sect.frame.origin();
    let q3 = t.sect.lift(t.q);
    let f3 = t.sect.lift(t.f);
    let (rail_k, rail_t, tangent) = match &t.spine {
        Curve::Line(l) => {
            let du = l.direction();
            let p0 = l.origin();
            let on = |x: Point3| {
                let d = x - p0;
                Line::new(p0 + (d - du * (d.dot(du) / du.dot(du))), du).ok()
            };
            let plane = Plane::new(Frame::new(q3, n3, du)?);
            (
                Curve::Line(on(f3)?),
                Curve::Line(on(q3)?),
                Surface::Plane(plane),
            )
        }
        Curve::Circle(c) => {
            let a: Vec3 = t.sect.frame.y().into();
            let o = t.sect.frame.origin();
            let x0: Vec3 = c.frame().x().into();
            let ring = |p: Point2| {
                let fr = Frame::new(o + a * p.y, a, x0)?;
                Circle::new(fr, Length::from_mm(p.x), c.sense()).ok()
            };
            let base = Frame::new(o + a * t.q.y, a, x0)?;
            let tangent = if nq.y.abs() <= 1e-12 {
                Surface::Cylinder(Cylinder::new(base, Length::from_mm(t.q.x), Sense::Forward).ok()?)
            } else if nq.x.abs() <= 1e-12 {
                Surface::Plane(Plane::new(base))
            } else {
                let half = fmath::atan(-nq.y / nq.x);
                Surface::Cone(Cone::new(base, Length::from_mm(t.q.x), half, Sense::Forward).ok()?)
            };
            (
                Curve::Circle(ring(t.f)?),
                Curve::Circle(ring(t.q)?),
                tangent,
            )
        }
        _ => return None,
    };
    // the ball's side of the tangent surface: its natural normal at q against (c - q)
    let foot = tangent.invert(q3, None, None, budget, stop).ok()?.foot().at;
    let j = tangent.jet::<1>(foot, ABOVE);
    let nat = j.get(1, 0)?.cross(j.get(0, 1)?);
    let side_t = if nat.dot(n3) > 0.0 {
        Side::Front
    } else {
        Side::Back
    };
    let supports = [
        Support::new(
            Arc::new(s_kept.clone()),
            t.kept_side,
            pcurve_of(&rail_k, &s_kept, t.over, res).ok()?,
        ),
        Support::new(
            Arc::new(tangent.clone()),
            side_t,
            pcurve_of(&rail_t, &tangent, t.over, res).ok()?,
        ),
    ];
    let blend = Blend::new(
        supports,
        t.spine.clone(),
        Size::Constant(Length::from_mm(t.r)),
        Section::Circle,
    )
    .ok()?;
    let c3 = t.sect.lift(t.c);
    let ok = match blend.exact()? {
        ExactRound::Cylinder(cy) => {
            let za: Vec3 = cy.frame().z().into();
            let d = c3 - cy.frame().origin();
            (d - za * d.dot(za)).length() <= tol && (cy.radius().mm() - t.r).abs() <= tol
        }
        ExactRound::Torus(tor) => {
            let a: Vec3 = t.sect.frame.y().into();
            let d = tor.frame().origin() - t.sect.frame.origin();
            (d - a * t.c.y).length() <= tol
                && Vec3::from(tor.frame().z()).cross(a).length() <= 1e-9
                && (tor.major().mm() - t.c.x).abs() <= tol
                && (tor.minor().mm() - t.r).abs() <= tol
        }
        _ => false,
    };
    ok.then_some((blend, rail_k))
}

/// The edge roll of `plan`, where it is one (module docs); `None` leaves the plan to the
/// routed path.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn roll(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Rolled>, InsertError> {
    let doc = cx.doc;
    let res = doc.resolution();
    let tol = res.approx().mm();
    budget.charge(1)?;
    let Some(t) = touch(body, plan, asks, tol, budget, cx.stop) else {
        // a stop met inside the gates is the stop, not a refusal
        cx.stop.check()?;
        return Ok(None);
    };
    let Some(def_res) = Resolution::new(res.approx() * 2.0) else {
        return Ok(None);
    };
    let Some((blend, rail_k)) = definition(body, &t, def_res, tol, budget, cx.stop) else {
        return Ok(None);
    };
    // the ball's foot runs on the kept face (the pin's `rolled_rails_on_their_faces`): a foot
    // proved off that face's trim touches only the face's surface continued, so no ball of
    // the asked size touches the kept face and the far edge there (WR-631's concave round 8,
    // whose foot is above the wall's top). Refused by name; a trim the test cannot decide
    // keeps the roll.
    match curve_lies_on_face(body, t.kept, &rail_k, t.over, res.approx(), budget, cx.stop) {
        Ok(Lies::OutsideTrim) => {
            return Err(InsertError::Unrolled {
                overflow: Box::new(Overflow::Off {
                    chain: 0,
                    edge: t.edge,
                    face: t.off,
                }),
                why: RollWhy::OffFace { face: t.kept },
            });
        }
        Err(e) if stops(e.kind()) => return Err(stopped(e.kind(), cx)),
        Ok(_) | Err(_) => {}
    }
    // the section region P F (arc) Q, counter-clockwise
    let ccw = cross2(sub(t.f, t.p), sub(t.q, t.p)) > 0.0;
    let short = |a: Point2, b: Point2| {
        if cross2(sub(a, t.c), sub(b, t.c)) > 0.0 {
            Sense::Forward
        } else {
            Sense::Reversed
        }
    };
    let segs = if ccw {
        vec![
            Segment::line(t.p, t.f),
            Segment::arc(t.c, t.f, t.q, short(t.f, t.q)),
            Segment::line(t.q, t.p),
        ]
    } else {
        vec![
            Segment::line(t.p, t.q),
            Segment::arc(t.c, t.q, t.f, short(t.q, t.f)),
            Segment::line(t.f, t.p),
        ]
    };
    let Ok(section) = Region::new(segs, Vec::new(), res) else {
        return Ok(None);
    };
    budget.charge(1)?;
    let w = if t.sect.circle {
        revolve(&section, &t.sect.frame, Turn::Full, cx).map(|m| m.body)
    } else {
        let span = Span {
            start: Length::from_mm(0.0),
            end: Length::from_mm(t.length),
        };
        extrude(&section, &t.sect.frame, span, cx).map(|m| m.body)
    };
    let Ok(w) = w else {
        return Ok(None);
    };
    let round = w
        .faces()
        // the arc's sweep: a torus about the axis, or a cylinder along the strip (a kept
        // cylinder wall revolves to a cylinder too, so the kind is picked by the edge)
        .find(|f| match f.surface() {
            Surface::Torus(_) => t.sect.circle,
            Surface::Cylinder(_) => !t.sect.circle,
            _ => false,
        })
        .map(scx_brep::Face::id);
    let Some(round) = round else {
        return Ok(None);
    };
    budget.charge(1)?;
    cx.stop.check()?;
    let Ok(done) = boolean(body, &w, BooleanOp::Union, cx) else {
        cx.stop.check()?;
        return Ok(None);
    };
    // the union reaches only the kept face, the face rolled off, the face across and the ends
    let mut kept: BTreeSet<FaceId> = t.ends.iter().copied().collect();
    kept.extend([t.kept, t.off, t.onto]);
    let ch = &done.changes.faces;
    let touched = ch
        .replaced
        .iter()
        .map(|(f, _)| *f)
        .chain(ch.removed.iter().copied())
        .chain(ch.split.iter().map(|x| x.from))
        .chain(
            ch.merged
                .iter()
                .flat_map(|m| core::iter::once(m.survivor).chain(m.absorbed.iter().copied())),
        );
    for f in touched {
        if body.face(f).is_some() && !kept.contains(&f) {
            return Ok(None);
        }
    }
    let changes = crate::crease::own(done.changes, &[(round, t.edge)]);
    let made = changes
        .faces
        .created
        .iter()
        .filter(|(_, os)| os.iter().any(|o| *o == Origin::Edge(t.edge)))
        .map(|(face, _)| MadeFace {
            face: *face,
            edge: t.edge,
            chain: 0,
            ask: plan.chains().first().map_or(0, crate::Planned::ask),
            blend: blend.clone(),
        })
        .collect::<Vec<_>>();
    if made.is_empty() {
        return Ok(None);
    }
    Ok(Some((done.body, changes, made, Vec::new())))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn v(x: f64, y: f64, z: f64) -> Vec3 {
        Vec3::new(x, y, z)
    }

    #[test]
    fn a_direction_between_two_normals_is_in_their_fan() {
        let (n0, n1) = (v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0));
        assert!(in_fan(v(1.0, 1.0, 0.0), n0, n1, FAN));
        assert!(!in_fan(v(1.0, -0.1, 0.0), n0, n1, FAN));
        assert!(!in_fan(v(-1.0, -1.0, 0.0), n0, n1, FAN));
        // on a normal is not strictly inside
        assert!(!in_fan(n0, n0, n1, FAN));
        // a tangent edge has no fan
        assert!(!in_fan(v(1.0, 0.0, 0.0), n0, n0, FAN));
    }

    #[test]
    fn the_ball_on_a_step_s_rim_is_where_its_offset_meets_the_rim_circle() {
        // the floor y = 0 kept, the ball above it at 4; the step's rim at (0, 2): the centre
        // is at x = sqrt(16 - 4) = sqrt(12) (the larger root)
        let c = centre_on_edge(
            Point2::new(0.0, 0.0),
            Point2::new(1.0, 0.0),
            Point2::new(0.0, 1.0),
            Point2::new(0.0, 2.0),
            4.0,
        );
        let c = c.unwrap_or(Point2::new(f64::NAN, f64::NAN));
        assert!((c.x - 12.0_f64.sqrt()).abs() < 1e-15 && (c.y - 4.0).abs() < 1e-15);
        // the pin's step: the wall rho = 5.5 kept, ball outward at 10, the rim at (7, 10):
        // the centre at (15.5, 10 + sqrt(27.75))
        let c = centre_on_edge(
            Point2::new(5.5, 10.0),
            Point2::new(0.0, 1.0),
            Point2::new(1.0, 0.0),
            Point2::new(7.0, 10.0),
            10.0,
        )
        .unwrap_or(Point2::new(f64::NAN, f64::NAN));
        assert!((c.x - 15.5).abs() < 1e-14 && (c.y - (10.0 + 27.75_f64.sqrt())).abs() < 1e-14);
        // a rim farther than the ball reaches has no touch
        assert!(
            centre_on_edge(
                Point2::new(0.0, 0.0),
                Point2::new(1.0, 0.0),
                Point2::new(0.0, 1.0),
                Point2::new(0.0, 9.0),
                4.0,
            )
            .is_none()
        );
    }

    #[test]
    fn an_arc_through_the_axis_folds_and_one_clear_of_it_does_not() {
        // the pin's step: the centre at (15.5, 15.27), far from the axis
        let s = 27.75_f64.sqrt();
        let c = Point2::new(15.5, 10.0 + s);
        assert!(!folds(
            c,
            Point2::new(5.5, 10.0 + s),
            Point2::new(7.0, 10.0),
            10.0,
            1e-9
        ));
        // a ball about (3, 0) of radius 4 from (3, 4) to (3, -4) the short way round through
        // (-1, 0) crosses the axis
        let c = Point2::new(3.0, 0.0);
        assert!(folds(
            c,
            Point2::new(3.0, 4.0),
            Point2::new(-0.2, -2.4),
            4.0,
            1e-9
        ));
        // the same ball's arc on the far side, (7, 0) between its ends, does not
        assert!(!folds(
            c,
            Point2::new(3.0, -4.0),
            Point2::new(7.0, 0.0),
            4.0,
            1e-9
        ));
    }
}
