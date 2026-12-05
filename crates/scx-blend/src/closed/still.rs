// Written for solidcorex. Apache-2.0.

//! A ball that stands still along its edge (row `PF896`).
//!
//! Where one face is itself a round of the ball's radius on the ball's side (a cylinder or a
//! torus as wide as the ball), the ball touches it along a whole great circle, and the one
//! that touches the other face too is the same at every point of the edge
//! ([`Blend::still`]). The round is a piece of that ball: the triangle between its great
//! circle square to the collapsed face's axis or core circle, its foot on the other face (the
//! pole) and the sections of the links the run is joined to. It is a link of a chain of one
//! radius that crosses the end of an earlier round of that radius.
//!
//! A plane square to the edge need not hold the centre, so the edge is no spine for it. The
//! great circle is: every plane square to it holds the centre, and the rail on the collapsed
//! face is the circle itself. The run's limits are the circle's angles at the edge's two
//! vertices, each turned to the circle along the collapsed face. The centre's own conic
//! ([`crate::trace`]'s `centre`) is a spine the ball's centre moves along at the edge's
//! parameter; here the centre has no path, and the parameter is the circle's.
//!
//! The links beside it meet it in two of its arcs, so each ends where its own section holds
//! the centre ([`section`]), which is in general not at the vertex they join at: a plate's top
//! edge runs to the point above the foot of an earlier round, and its ball reaches that round
//! only further on. They are run again to there, on their faces continued past the edge.
//!
//! The pin builds the round so ([`classify_ball_on_collapsed_offset`],
//! `calc_ball_triangle_fillet_geom`). Like the pin's it needs one collapsed face, not two, an
//! arc of less than half a turn and a pole off the circle; and here both ends joined.
//!
//! A NURBS face is read as the cylinder or torus it is proved to be ([`recognize`]), as an
//! earlier round is after it is written and read. The proved distance and the difference
//! between its radius and the ball's count in the run's bound.
//!
//! [`classify_ball_on_collapsed_offset`]: Blend::still

use std::sync::Arc;

use scx_brep::{Brep, FaceId, UvSide, VertexId};
use scx_curve::{Circle, Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::blend::{Blend, Section, Size, Still, Support};
use scx_surface::{Recognized, Surface, recognize};

use super::{
    Ask, ON_RADIUS, Pole, ROUNDING, Rail3, SHARE, Shape, constant2, foot_on, held_on, pole_sphere,
    surface_err, up,
};
use crate::chain::curve_of;
use crate::{Run, TraceError};

/// The run along the ball's great circle: its blend on that spine, its limits and middle
/// there, and its shape.
pub(super) struct Turned {
    pub(super) centre: Point3,
    pub(super) blend: Blend,
    pub(super) lims: [f64; 2],
    pub(super) tm: f64,
    pub(super) shape: Shape,
}

/// The still ball's run (module docs), or `None` where the edge has none.
pub(super) fn turned(
    ask: &Ask<'_, '_>,
    side: &impl Fn(usize, Point2) -> Result<UvSide, TraceError>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Turned>, TraceError> {
    let (Section::Circle, Size::Constant(r)) = (ask.blend.section(), ask.blend.size()) else {
        return Ok(None);
    };
    if ask.joins.iter().any(Option::is_none) {
        return Ok(None);
    }
    let r = r.mm();
    let Some((still, off)) = read(ask, budget, stop)? else {
        return Ok(None);
    };
    let (c, axis, k) = (still.centre(), still.along(), still.collapsed());
    let pk = 1 - k;
    // the crossing must be one point to the tolerance (the pin's angle, `tol` over its reach)
    let supports = ask.blend.supports();
    let (Some(collapsed), Some(other)) = (supports.get(k), supports.get(pk)) else {
        return Ok(None);
    };
    if !(still.sine() > ask.tol / still.reach().max(ask.tol)) || !held_on(ask, pk) {
        return Ok(None);
    }

    // the great circle, from the edge's start to its end, its middle at half a turn
    let Some(edge) = ask.body.edge(ask.edge) else {
        return Ok(None);
    };
    let mid = still.towards(ask.blend.spine().point(ask.tm));
    let ends = [edge.start(), edge.end()].map(|v| still.towards(v.point()));
    let (Some(mid), [Some(e0), Some(e1)]) = (mid, ends) else {
        return Ok(None);
    };
    let angle = |z: Vec3, d: Vec3| fmath::atan2(z.dot(mid.cross(d)), mid.dot(d));
    let z = if angle(axis, e1) > 0.0 { axis } else { -axis };
    let [a0, a1] = [angle(z, e0), angle(z, e1)];
    let half = core::f64::consts::PI;
    if !(a0 < 0.0 && a1 > 0.0 && a1 - a0 < half) {
        return Ok(None);
    }
    let spine = Frame::new(c, z, -mid)
        .and_then(|f| Circle::new(f, Length::from_mm(r), Sense::Forward).ok())
        .map(Curve::Circle);
    let Some(spine) = spine else {
        return Ok(None);
    };
    let lims = [half + a0, half + a1];

    // the pole: the centre's foot on the other face, inside it
    let seed = |j: usize| ask.seeds.get(j).copied();
    let Some(tip) = foot_on(other.surface(), c, seed(pk), budget, stop)? else {
        return Ok(None);
    };
    let short = ((tip.1 - c).length() - r).abs();
    if !(short <= ON_RADIUS * (1.0 + r)) || side(pk, tip.0)? != UvSide::Inside {
        return Ok(None);
    }
    let Some(round) = pole_sphere(c, r, tip.1, still.sense()) else {
        return Ok(None);
    };

    // the rail on the collapsed face is the circle, met at both ends by the face's own edges
    let mut bound = short;
    let mut scale = c.to_vec().length() + r;
    for (i, t) in [lims[0], half, lims[1]].into_iter().enumerate() {
        let p = spine.point(t);
        let near = if i == 1 { seed(k) } else { None };
        let Some(foot) = foot_on(collapsed.surface(), p, near, budget, stop)? else {
            return Ok(None);
        };
        if i == 1 && side(k, foot.0)? != UvSide::Inside {
            return Ok(None);
        }
        bound = bound.max((p - foot.1).length());
        scale = scale.max(p.to_vec().length());
    }
    for (v, t) in [edge.start(), edge.end()].into_iter().zip(lims) {
        if !on_rim(ask, k, v.id(), spine.point(t), budget, stop)? {
            return Ok(None);
        }
    }

    let Ok(blend) = Blend::new(
        supports.clone(),
        spine.clone(),
        ask.blend.size(),
        ask.blend.section(),
    ) else {
        return Ok(None);
    };
    let mut rails = vec![Rail3::Curve(spine)];
    rails.insert(pk, Rail3::Point);
    Ok(Some(Turned {
        centre: c,
        blend,
        lims,
        tm: half,
        shape: Shape {
            rails,
            bound: up(2.0 * bound.max(off) + ROUNDING * (1.0 + scale)),
            round: Some(round),
            pole: Some(Pole {
                rail: pk,
                point: tip.1,
                uv: tip.0,
            }),
        },
    }))
}

/// The spine parameter at which the section of `run` at its `end` holds the centre `c` of the
/// ball the link beside it reaches there: the two blends meet in that ball's arc, as the pin's
/// Join puts it (the still ball beside it, row `PF896`; the other link's end ball at a joint
/// that turns, row `PF979`). Past the vertex the links join at, or short of it. `None` where
/// that is the vertex, to the run's bound, and where no section of the spine's, as far as it
/// goes, holds the centre: [`held`] tells the two apart.
pub(crate) fn section(
    body: &Brep,
    run: &Run,
    end: usize,
    c: Point3,
) -> Result<Option<f64>, TraceError> {
    Ok(match held(body, run, end, c)? {
        Some(Held::At(t)) => Some(t),
        Some(Held::Vertex) | None => None,
    })
}

/// Where the section of a run holding a centre lies ([`held`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Held {
    /// At this spine parameter, past the vertex or short of it.
    At(f64),
    /// At the vertex, to the run's bound: the run's end there holds it.
    Vertex,
}

/// The section of `run` at its `end` that holds the centre `c`, as [`section`]; `None` only
/// where no section of the spine's, as far as it goes, holds it.
pub(crate) fn held(
    body: &Brep,
    run: &Run,
    end: usize,
    c: Point3,
) -> Result<Option<Held>, TraceError> {
    let (_, over) = curve_of(body, run.edge())?;
    let curve = run.blend().spine();
    let (Some(&from), tm) = (over.get(end), 0.5 * (over[0] + over[1])) else {
        return Ok(None);
    };
    let mut t = from;
    for _ in 0..SECTION_STEPS {
        let jet = curve.jet::<2>(t, Approach::Above);
        let [d1, d2] = jet.d;
        let w = jet.point - c;
        let slope = d1.dot(d1) + w.dot(d2);
        if !(slope > 0.0) {
            return Ok(None);
        }
        let step = w.dot(d1) / slope;
        t -= step;
        let within = match curve.domain() {
            ParamDomain::Bounded(e) => e.min() <= t && t <= e.max(),
            _ => true,
        };
        if !(within && (t - tm) * (from - tm) > 0.0) {
            return Ok(None);
        }
        if step.abs() * d1.length() <= ROUNDING * (1.0 + c.to_vec().length()) {
            let moved = (curve.point(t) - curve.point(from)).length();
            return Ok(Some(if moved > run.tolerance() * SHARE {
                Held::At(t)
            } else {
                Held::Vertex
            }));
        }
    }
    Ok(None)
}

/// The pin's open zone of a still ball (`ball_zone_open_at_an_end`, row `PF952`): where the
/// ball stands still along an open edge ([`read`]) and its round is not built as its piece
/// ([`turned`]), the face as wide as the ball and the largest radius that fits, where an end
/// of the edge that no other asked edge leaves ([`Rims`](super::Rims)'s `runs_on`) is open.
/// An end is open where the edge ends on side faces it crosses (not tangent to them, the
/// pin's `side_faces_crossed`) that all hold the ball's one touch on the other face: the
/// round's end would run down to that point and take the whole face there (pin #18190, a
/// notch's floor rounded at the notch's radius). Otherwise it is open where the plane square
/// to the edge there misses the centre: the ball has no section at that end. The radius
/// named is the face's less the fit margin ([`crate::plan::FIT_MARGIN`] of the edge's
/// tolerances), open as below it the ball rolls.
///
/// The pin also reads a sphere's point offset and a B-spline face's focal curve, and lowers
/// the size named to where the ball first has a section between the ends (#14846); neither
/// is read here.
///
/// # Errors
///
/// The budget's and the stop's.
pub(super) fn open_zone(
    ask: &Ask<'_, '_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(FaceId, f64)>, TraceError> {
    let (Section::Circle, Size::Constant(r)) = (ask.blend.section(), ask.blend.size()) else {
        return Ok(None);
    };
    let Some(edge) = ask.body.edge(ask.edge) else {
        return Ok(None);
    };
    let ends = [edge.start(), edge.end()];
    if ends[0].id() == ends[1].id() {
        return Ok(None);
    }
    let Some((still, _)) = read(ask, budget, stop)? else {
        return Ok(None);
    };
    let (c, k) = (still.centre(), still.collapsed());
    let pk = 1 - k;
    let (Some(&face), Some(other)) = (ask.faces.get(k), ask.blend.supports().get(pk)) else {
        return Ok(None);
    };
    // the ball's one touch on the other face
    let Some((_, touch)) = foot_on(other.surface(), c, ask.seeds.get(pk).copied(), budget, stop)?
    else {
        return Ok(None);
    };
    let spine = ask.blend.spine();
    let (_, over) = curve_of(ask.body, ask.edge)?;
    let mut open = false;
    for (vertex, join) in ends.iter().zip(ask.joins) {
        let v = vertex.point();
        if join.is_some() || ask.rims.runs_on(vertex.id(), ask.edge) {
            continue;
        }
        // the edge's unit tangent at this end
        let Some(&t) = over.iter().min_by(|a, b| {
            (spine.point(**a) - v)
                .length()
                .total_cmp(&(spine.point(**b) - v).length())
        }) else {
            return Ok(None);
        };
        let Some(along) = spine.jet::<1>(t, Approach::Above).d[0].normalized() else {
            return Ok(None);
        };
        // the side faces the edge crosses at this end, each holding the touch or not
        let mut crossed = 0;
        let mut hold = true;
        let mut seen: Vec<FaceId> = Vec::new();
        for f in vertex.edges().flat_map(|e| e.fins().map(|fin| fin.face)) {
            if ask.faces.contains(&f) || seen.contains(&f) {
                continue;
            }
            seen.push(f);
            let Some(side) = ask.body.face(f) else {
                continue;
            };
            let s = side.surface();
            let Some((uv, _)) = foot_on(s, v, None, budget, stop)? else {
                continue;
            };
            let Some(n) = s.normal(uv, [Approach::Above; 2]) else {
                continue;
            };
            // the pin's `EFF_ZERO_SQRT`: a face square to the edge's tangent within it is
            // tangent to the edge, not crossed
            if n.dot(*along).abs() > EFF_ZERO_SQRT {
                crossed += 1;
                let held = foot_on(s, touch, None, budget, stop)?
                    .is_some_and(|(_, p)| (p - touch).length() <= ask.tol);
                hold &= held;
            }
        }
        let side_holds = crossed > 0 && hold;
        if side_holds || !((c - v).dot(*along).abs() <= ask.tol) {
            open = true;
            break;
        }
    }
    if !open {
        return Ok(None);
    }
    let margin = crate::plan::FIT_MARGIN * crate::chain::accuracy(ask.body, edge);
    Ok(Some((face, (r.mm() - still.gap() - margin).max(0.0))))
}

/// The pin's `EFF_ZERO_SQRT` (`solidcore-kernel` `math.rs`).
const EFF_ZERO_SQRT: f64 = 1.0e-6;

/// Newton steps at most to a section through a centre.
const SECTION_STEPS: usize = 50;

/// The still ball of the asked blend, with how far the collapsed face is from the surface it
/// was read as and that surface's radius from the ball's, summed.
fn read(
    ask: &Ask<'_, '_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Still, f64)>, TraceError> {
    let rounding = Length::from_mm(0.0);
    let [s0, s1] = ask.blend.supports();
    let quadric = |s: &Support| {
        matches!(
            s.surface(),
            Surface::Plane(_) | Surface::Sphere(_) | Surface::Cylinder(_) | Surface::Cone(_)
        )
    };
    let nurbs = |s: &Support| matches!(s.surface(), Surface::Nurbs(_));
    let k = match (nurbs(s0), nurbs(s1)) {
        (false, false) => return Ok(ask.blend.still(rounding).map(|s| (s, s.gap()))),
        (true, false) if quadric(s1) => 0,
        (false, true) if quadric(s0) => 1,
        _ => return Ok(None),
    };
    // the pole's face must carry the chain on at both ends, or the round is not built
    if !held_on(ask, 1 - k) {
        return Ok(None);
    }
    let own = if k == 0 { s0 } else { s1 };
    let (Some(&face), Some(&seed)) = (ask.faces.get(k), ask.seeds.get(k)) else {
        return Ok(None);
    };
    // once per face, for all the chains planned on the body
    let rim = ask.rims.rim(face);
    let read = if let Some(read) = rim.round.get() {
        read.clone()
    } else {
        let read = recognised(ask, face, budget, stop)?;
        rim.round.get_or_init(|| read).clone()
    };
    let Some((surface, deviation)) = read else {
        return Ok(None);
    };
    let Some((uv, _)) = foot_on(&surface, own.surface().point(seed), None, budget, stop)? else {
        return Ok(None);
    };
    let Some(rail) = constant2(uv) else {
        return Ok(None);
    };
    let as_read = Support::new(Arc::new(surface), own.side(), rail);
    let pair = if k == 0 {
        [as_read, s1.clone()]
    } else {
        [s0.clone(), as_read]
    };
    let Ok(blend) = Blend::new(
        pair,
        ask.blend.spine().clone(),
        ask.blend.size(),
        ask.blend.section(),
    ) else {
        return Ok(None);
    };
    Ok(blend
        .still(Length::from_mm(SHARE * ask.tol))
        .filter(|s| s.collapsed() == k)
        .map(|s| (s, deviation + s.gap())))
}

/// The cylinder or torus the NURBS `face` is, with the proved distance from it.
fn recognised(
    ask: &Ask<'_, '_>,
    face: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Surface, f64)>, TraceError> {
    let Some(f) = ask.body.face(face) else {
        return Ok(None);
    };
    let s = f.surface();
    let dom = s.domain();
    let clip = |lo: f64, hi: f64, d: ParamDomain| match d {
        ParamDomain::Bounded(e) => (lo.max(e.min()), hi.min(e.max())),
        _ => (lo, hi),
    };
    let over = f.uv_box().and_then(|b| {
        let (u0, u1) = clip(b.x_min(), b.x_max(), dom.u);
        let (v0, v1) = clip(b.y_min(), b.y_max(), dom.v);
        Extent2d::from_bounds(u0, v0, u1, v1)
    });
    let (Some(over), Some(acc)) = (over, Accuracy::new(Length::from_mm(SHARE * ask.tol))) else {
        return Ok(None);
    };
    match recognize(s, &over, acc, budget, stop) {
        Ok(Some(Recognized {
            surface: surface @ (Surface::Cylinder(_) | Surface::Torus(_)),
            deviation,
            ..
        })) => Ok(Some((surface, deviation.mm()))),
        Ok(_) => Ok(None),
        Err(e) => surface_err(e).map_or(Ok(None), Err),
    }
}

/// Whether the rail's end `p` is on an edge of the collapsed face out of the vertex `v`,
/// other than the asked one: the face is then trimmed along that edge to the rail.
fn on_rim(
    ask: &Ask<'_, '_>,
    k: usize,
    v: VertexId,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let Some(vertex) = ask.body.vertex(v) else {
        return Ok(false);
    };
    for e in vertex.edges() {
        let own = e.id() == ask.edge || !e.fins().any(|f| Some(&f.face) == ask.faces.get(k));
        let (false, Ok((curve, [a, b]))) = (own, curve_of(ask.body, e.id())) else {
            continue;
        };
        budget.charge(1)?;
        match curve.invert_within(p, Extent1d::new(a, b).as_ref(), budget, stop) {
            Ok(inv) if inv.foot().distance <= ask.tol => return Ok(true),
            Err(CurveError::Exhausted(x)) => return Err(TraceError::Exhausted(x)),
            Err(CurveError::Stopped) => return Err(TraceError::Stopped),
            Ok(_) | Err(_) => {}
        }
    }
    Ok(false)
}
