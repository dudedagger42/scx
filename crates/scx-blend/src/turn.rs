// Written for solidcorex. Apache-2.0.
//! The turn mitre of two chamfers or chords on curved supports (row `BL9n`; research 80,
//! `BL9n` as built): where neither face is a plane (so [`crate::corner`]'s line of two
//! planes does not hold), the two faces are their certified nets, and the mitre is the
//! curve the nets meet in, traced by the general intersector. Two net rounds turn the same
//! way (row `BL61`): where the intersector declines (the rounds touch, tangent, where they
//! meet the shared support, a region it cannot prove loop-free), the mitre is the pin's
//! march of the two nets, sampled ([`Owed::RibTrace`], or [`Owed::RibTangentEnd`] at a
//! tangent end).
//!
//! | pin (`fillet_geom/p4.rs`, `blend_corner`) | here |
//! |---|---|
//! | `calc_nx2_vert_fillet_x_fillet`: the two fillet surfaces marched (`srf_srf_intersection`), the `FilletXFillet` edge ending at the curve end nearer the vertex | [`net_mitre`]: [`scx_ssi::general::intersect`] of the two nets (each continued a little past its rims and ends, as its end pieces' polynomials), the branch's arc from the side point to where it crosses the shared support's rails, certified to the resolution's approximation tolerance; where it declines, the march ([`crate::rib_march`]) from the side point to the shared rails' crossing, closing on it as a tangent end (row `BL7s`), sampled |
//! | `blend_corner::exact_mitre_curve`, then the same march, for two chamfers whose faces are analytic | [`exact_mitre`] with [`section`] (row `PF901`): the closed form the two surfaces meet in, else the march |
//! | `calc_rail_limited_fillet_pair` (`fillet_geom/p5.rs`): two chamfers that share no support, each ending on the seam they share and on one of the other's supports | [`stepped_mitre`] (row `PF528`), where one is analytic and the other a net |
//! | a turn whose side rails reach the sharp edge apart: the `FilletXSideFace` edge, one fillet cut by the other's side face | [`exact_side_turn`] for two analytic rounds (row `NP1`), [`stepped_mitre`] for an analytic chamfer and a net whose side face is a plane (row `PF962`); else refused at the route ([`closes`]): row `BL22b`'s |
//!
//! **Why the nets.** A procedural blend face evaluates as its net (the face *is* the net, the
//! net's gap to the true blend being the face's own recorded bound), so a curve certified on
//! the two nets is certified on the two faces the inserter makes. Continuing each net past its rims
//! and ends (exactly, bit for bit inside: [`scx_nurbs_surface::NurbsSurface::extended`])
//! keeps the mitre's two ends, each on two rails and often at a run's end, off the corners
//! of both boxes at once, which no survey resolves; the rib is then the branch's arc between
//! the side point and its crossing of the shared rail's `v` row, inside both domains.
//!
//! **Closing.** Each side rail runs on until it leaves its support, across the sharp edge;
//! the turn closes where the two side rails leave at one point, within the reach the
//! corner step allows any rail end (four tolerances and the traces' bound). A turn that
//! does not close is the pin's `FilletXSideFace` shape, a later row's.

// `!(x <= bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use core::f64::consts::TAU;
use std::sync::Arc;

use scx_brep::{Brep, EdgeId, FaceId, VertexId};
use scx_curve::{Circle, Curve, Curve2, CurveError, Inversion};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::trig::Trig;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs::fit::{CurveFn, Ended, FitAim, FitError, fit_within};
use scx_ssi::SsiError;
use scx_ssi::analytic::{self, Intersection};
use scx_ssi::general::OnSurface;
use scx_surface::blend::{ExactRound, Section, Size};
use scx_surface::{
    Closed, CurveKind, CurveSurfaceHit, Cylinder, Definition, PcurveAim, PcurveError, PcurveFit,
    PcurveFitError, Plane, Surface, SurfaceError, SurfaceKind, Torus, fit_pcurve, pcurve_of,
};

use crate::corner::{At, CornerError};
use crate::rib_march::Miss;
use crate::{BlendFace, Corner, CornerKind, FaceEnd, FaceRail, Plan, Rib, Run};

/// The traced run of edge `e`.
fn run_of(plan: &Plan, e: EdgeId) -> Option<&Run> {
    plan.chains()
        .iter()
        .find(|c| c.chain().links().iter().any(|l| l.edge() == e))?
        .trace()?
        .runs()
        .iter()
        .find(|r| r.edge() == e)
}

/// Whether the turn at `corner` of two chamfers, chords or rounds on curved supports is
/// [`net_mitre`]'s: both runs are nets (no analytic round), and the two rails beside the
/// sharp edge leave their supports at one point, within four tolerances and the runs'
/// bound. Read at the route, off the plan's traces; the solve checks the same ends again.
pub(crate) fn closes(body: &Brep, plan: &Plan, corner: &Corner) -> bool {
    sides(body, plan, corner).is_some_and(|s| s.exact.iter().all(Option::is_none) && s.close)
}

/// Whether the turn at `corner` of two chamfers or chords with a curved support is solved
/// here: the two rails beside the sharp edge leave their supports at one point, and the two
/// faces are both nets ([`net_mitre`], as [`closes`] reads it), both analytic, one of them
/// a cone or a plane ([`exact_mitre`], row `PF901`), or a net and an analytic chamfer
/// ([`net_mitre`] on the analytic one's own surface, SolidCraft #19691: the pin's
/// `calc_nx2_vert_fillet_x_fillet` meets the two faces whatever they are). A net with an
/// analytic face whose side rails leave apart is [`stepped`]'s where they share none, or
/// share a curved one and the net's side face is a plane.
pub(crate) fn chord_turn(body: &Brep, plan: &Plan, corner: &Corner) -> bool {
    sides(body, plan, corner).is_some_and(|s| {
        s.close
            && match s.exact {
                [None, None] => true,
                [Some(a), Some(b)] => chamfered([&a, &b]),
                [Some(e), None] | [None, Some(e)] => chamfer(&e),
            }
    })
}

/// Whether one of two analytic faces is a cone or a plane: a chord's or a chamfer's. The one
/// circular round that is a cone is a varying one between two planes, and a turn it is at has
/// no curved support.
pub(crate) fn chamfered(faces: [&ExactRound; 2]) -> bool {
    faces.into_iter().any(chamfer)
}

/// Whether the turn at `corner` is a crossed one (row `PF35`, the pin's regular 4x2 bevel
/// corner, `make_nx2_corner_topology`): two rounds that share no support, at a vertex of
/// two other edges, each between one support of either round. Each rail then meets the
/// other round's across one of the other edges, and [`crate::corner::mitre`] pairs them so.
pub(crate) fn crossed(body: &Brep, corner: &Corner) -> bool {
    let faces = |e: EdgeId| -> Option<[FaceId; 2]> {
        let fs: Vec<FaceId> = body.edge(e)?.fins().map(|f| f.face).collect();
        fs.try_into().ok()
    };
    let ([a, b], [x, y]) = (corner.blended(), corner.others()) else {
        return false;
    };
    let (Some(fa), Some(fb)) = (faces(*a), faces(*b)) else {
        return false;
    };
    if fa.iter().any(|f| fb.contains(f)) {
        return false;
    }
    [*x, *y].into_iter().all(|e| {
        faces(e).is_some_and(|[p, q]| {
            (fa.contains(&p) && fb.contains(&q)) || (fa.contains(&q) && fb.contains(&p))
        })
    })
}

/// Whether the turn at `corner` is [`stepped_mitre`]'s: an analytic chamfer's and a net's,
/// whose supports beside one of the vertex's other edges are one surface and beside the other
/// are the net's plane (row `PF528`, a [`crossed`] turn), or which share a curved support and
/// whose rails leave apart across the one sharp edge, the net's side face a plane (row
/// `PF962`).
pub(crate) fn stepped(body: &Brep, plan: &Plan, corner: &Corner) -> bool {
    if let Some(s) = sides(body, plan, corner) {
        let plane = |f: &FaceId| {
            body.face(*f)
                .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
        };
        let net_side = match &s.exact {
            [Some(e), None] if chamfer(e) => &s.side[1],
            [None, Some(e)] if chamfer(e) => &s.side[0],
            _ => return false,
        };
        return !s.close && s.shared[0] == s.shared[1] && !plane(&s.shared[0]) && plane(net_side);
    }
    let [a, b] = corner.blended() else {
        return false;
    };
    if !crossed(body, corner) {
        return false;
    }
    let (Some(a), Some(b)) = (run_of(plan, *a), run_of(plan, *b)) else {
        return false;
    };
    let (exact, net) = match (a.exact(), b.exact()) {
        (Some(e), None) if chamfer(&e) => (a, b),
        (None, Some(e)) if chamfer(&e) => (b, a),
        _ => return false,
    };
    let Some([_, j]) = one_surface(body, exact.faces(), net.faces()) else {
        return false;
    };
    net.faces()
        .get(1 - j)
        .and_then(|f| body.face(*f))
        .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
}

/// Which of the supports `a` and which of `b` lie on one surface ([`on_one`]): the only such
/// pair, else `None`.
fn one_surface(body: &Brep, a: [FaceId; 2], b: [FaceId; 2]) -> Option<[usize; 2]> {
    let mut found = None;
    for (i, f) in a.into_iter().enumerate() {
        for (j, g) in b.into_iter().enumerate() {
            if on_one(body, f, g) && found.replace([i, j]).is_some() {
                return None;
            }
        }
    }
    found
}

/// Whether faces `f` and `g` are proved to lie on one surface: one record, or two cylinders
/// no further apart over both faces than the approximation tolerance.
fn on_one(body: &Brep, f: FaceId, g: FaceId) -> bool {
    let (Some(f), Some(g)) = (body.face(f), body.face(g)) else {
        return false;
    };
    if f.surface() == g.surface() {
        return true;
    }
    let (Surface::Cylinder(a), Surface::Cylinder(b)) = (f.surface(), g.surface()) else {
        return false;
    };
    let (Some(bf), Some(bg)) = (f.bounding_box(), g.bounding_box()) else {
        return false;
    };
    let corners = || bf.corners().into_iter().chain(bg.corners());
    a.sense() == b.sense() && cylinders_apart(a, b, corners()) <= body.resolution().approx().mm()
}

/// At least as far as a point of either cylinder stands from the other, over the heights that
/// `about` spans on the first's axis: the difference of the radii, and the furthest the axes
/// are apart across the first. That is at an end of the heights, a distance from a line having
/// no greatest value inside a span; the span is a radius longer each way, for the feet of the
/// points on the other axis.
fn cylinders_apart(a: &Cylinder, b: &Cylinder, about: impl Iterator<Item = Point3>) -> f64 {
    let (o, u) = (a.frame().origin(), a.frame().z().as_vec());
    let (p, w) = (b.frame().origin(), b.frame().z().as_vec());
    let cos = u.dot(w).abs();
    if !(cos > 0.8) {
        return f64::INFINITY;
    }
    let (lo, hi) = about.fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), q| {
        let h = u.dot(q - o);
        (lo.min(h), hi.max(h))
    });
    let r = a.radius().mm().max(b.radius().mm());
    let off = |h: f64| (o + u * h - p).cross(w).length() / cos;
    (a.radius().mm() - b.radius().mm()).abs() + off(lo - r).max(off(hi + r))
}

/// Whether the analytic face `f` is a chamfer's or a chord's: a cone or a plane.
const fn chamfer(f: &ExactRound) -> bool {
    matches!(f, ExactRound::Cone(_) | ExactRound::Plane(_))
}

/// Whether the turn at `corner` is [`exact_mitre`]'s (row `NP1`, the pin's
/// `calc_nx2_vert_fillet_x_fillet`): two analytic rounds on one curved support (not a
/// plane: [`plane_turn`]'s and [`side_face_turn`]'s there), whose rails beside the sharp
/// edge either leave their supports at one point, as [`closes`] reads it, or leave apart
/// where one round is a cylinder and the other's side face a plane, which cuts it
/// ([`exact_side_turn`]); or a cylinder and a torus on one plane support whose rails leave
/// apart, the torus cut by the cylinder's side face, a plane.
pub(crate) fn exact_turn(body: &Brep, plan: &Plan, corner: &Corner) -> bool {
    let Some(s) = sides(body, plan, corner) else {
        return false;
    };
    let [Some(ea), Some(eb)] = s.exact else {
        return false;
    };
    let curved = s.shared[0] == s.shared[1]
        && body
            .face(s.shared[0])
            .is_some_and(|f| !matches!(f.surface(), Surface::Plane(_)));
    let plane = |f: FaceId| {
        body.face(f)
            .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
    };
    let cut = (matches!(ea, ExactRound::Cylinder(_)) && plane(s.side[1]))
        || (matches!(eb, ExactRound::Cylinder(_)) && plane(s.side[0]));
    // on a plane support, a cylinder and a torus whose rails leave apart, the torus cut by
    // the cylinder's side face, a plane (the pin's D prism; equal ones meeting at one point
    // are [`plane_turn`]'s)
    let flat = s.shared[0] == s.shared[1] && plane(s.shared[0]);
    let torus_cut = match (ea, eb) {
        (ExactRound::Cylinder(_), ExactRound::Torus(_)) => plane(s.side[0]),
        (ExactRound::Torus(_), ExactRound::Cylinder(_)) => plane(s.side[1]),
        _ => false,
    };
    (curved && (s.close || cut)) || (flat && !s.close && torus_cut)
}

/// The two runs at a sharp-1 turn read beside its sharp edge: each run's analytic form,
/// the support it shares with the other and its side face (the one beside the sharp edge),
/// and whether their two side rails leave their supports at one point, within four
/// tolerances and the runs' bound.
struct Sides {
    exact: [Option<ExactRound>; 2],
    shared: [FaceId; 2],
    side: [FaceId; 2],
    close: bool,
}

fn sides(body: &Brep, plan: &Plan, corner: &Corner) -> Option<Sides> {
    let v = corner.vertex();
    let ([a, b], [s]) = (corner.blended(), corner.others()) else {
        return None;
    };
    let at = body.vertex(v).map(scx_brep::Vertex::point)?;
    let sharp = body.edge(*s)?;
    let beside: Vec<_> = sharp.fins().map(|f| f.face).collect();
    let mut bound = 0.0_f64;
    let mut read = Vec::with_capacity(2);
    for e in [*a, *b] {
        let run = run_of(plan, e)?;
        bound = bound.max(run.bound());
        let j = run.faces().iter().position(|f| beside.contains(f))?;
        let support = run.blend().supports().get(j)?;
        let t = run.rails().get(j).copied()?;
        let foot = |t: f64| support.surface().point(support.rail().point(t));
        // the rail's end at the vertex: the nearer of its run's two ends
        let [p0, p1] = [foot(t[0]), foot(t[1])];
        let end = if (p0 - at).length() <= (p1 - at).length() {
            p0
        } else {
            p1
        };
        read.push((
            end,
            run.exact(),
            *run.faces().get(1 - j)?,
            *run.faces().get(j)?,
        ));
    }
    let reach = 4.0 * body.resolution().approx().mm() + bound;
    let [(pa, ea, sa, fa), (pb, eb, sb, fb)] = read.as_slice() else {
        return None;
    };
    Some(Sides {
        exact: [*ea, *eb],
        shared: [*sa, *sb],
        side: [*fa, *fb],
        close: (*pa - *pb).length() <= reach,
    })
}

/// Whether the turn at `corner` is a mitre of two net rounds (row `BL61b`): a sharp-1 turn
/// of two circle-section nets, not every blended edge a line, whose side rails leave at one
/// point ([`closes`]). Both rounds touch the shared support along their shared rails, so
/// where those rails cross the two rounds are tangent to each other: the intersector cannot
/// prove that end and the rib is the march's, sampled ([`marched_mitre`]). The case is
/// sampled already, and its nets are built the pin's way, by its sampled fit
/// (`Blend::to_nurbs_sampled`, [`Owed::MitreNet`]).
pub(crate) fn round_mitre(body: &Brep, plan: &Plan, corner: &Corner) -> bool {
    let blended = corner.blended();
    matches!(corner.kind(), CornerKind::Turn)
        && corner.others().len() == 1
        && blended.len() == 2
        && blended.iter().all(|&e| {
            run_of(plan, e)
                .is_some_and(|r| r.exact().is_none() && r.blend().section() == Section::Circle)
        })
        && !crate::corner::all_lines(body, blended)
        && closes(body, plan, corner)
}

/// The surface the general intersector reads for a net face (its net, which the face
/// evaluates as) and its domain.
fn net_of(f: &BlendFace) -> Result<(Surface, Extent2d), CornerError> {
    let bad = CornerError::NotNet { edge: f.edge };
    let Surface::Procedural(p) = &f.surface else {
        return Err(bad);
    };
    let Definition::Blend(_) = p.definition() else {
        return Err(bad);
    };
    let net = p.net();
    Ok((Surface::Nurbs(Arc::new(net.clone())), net.domain()))
}

/// Net `s` continued over box `d`, each line past its end as its end piece's polynomial.
fn widen(s: &Surface, d: Extent2d) -> Option<Surface> {
    let Surface::Nurbs(n) = s else {
        return None;
    };
    n.extended(d).ok().map(|n| Surface::Nurbs(Arc::new(n)))
}

/// The `v` row of rail `r` on its net (its pcurve there is the line `v = const`).
fn row(r: &FaceRail) -> Option<f64> {
    match &r.on_blend {
        Curve2::Line(l) => Some(l.origin().y),
        _ => None,
    }
}

/// The box `d` widened by `k` of its `v` span past both rails' rows, and by `k / 8` of its
/// `u` span past both ends: the mitre's ends, each on two rails and often at a run's end,
/// are then no corner of both boxes at once, which no survey resolves. The two nets take
/// different `k`, so their boxes' rims do not cross the mitre at one point either.
fn beyond(d: &Extent2d, k: f64) -> Option<Extent2d> {
    let (u, v) = (d.x_interval(), d.y_interval());
    let (du, dv) = (0.125 * k * u.length(), k * v.length());
    Some(Extent2d::from_intervals(
        Extent1d::new(u.min() - du, u.max() + du)?,
        Extent1d::new(v.min() - dv, v.max() + dv)?,
    ))
}

/// The parameter in `[from, to]` of a branch where its pcurve `on` reaches row `v`, by
/// bisection from `from` (on one side of the row) toward `to` (on the other); `None` where
/// the two are on one side.
fn reach_row(on: &Curve2, v: f64, from: f64, to: f64) -> Option<f64> {
    let g = |t: f64| on.point(t).y - v;
    let (mut lo, mut hi) = (from, to);
    let s = g(lo);
    if !(s * g(hi) <= 0.0) {
        return None;
    }
    for _ in 0..64 {
        let mid = 0.5 * (lo + hi);
        if g(mid) * s > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    Some(0.5 * (lo + hi))
}

/// Face `f`'s rails as (on the support it shares with `g`, the other); `None` where it
/// shares none, or both.
fn pair<'f>(f: &'f BlendFace, g: &BlendFace) -> Option<(&'f FaceRail, &'f FaceRail)> {
    let [r0, r1] = &f.rails;
    let on = |r: &FaceRail| g.rails.iter().any(|q| q.face == r.face);
    match (on(r0), on(r1)) {
        (true, false) => Some((r0, r1)),
        (false, true) => Some((r1, r0)),
        _ => None,
    }
}

fn face(all: &[Vec<BlendFace>], at: At) -> Result<&BlendFace, CornerError> {
    all.get(at.0)
        .and_then(|f| f.get(at.1))
        .ok_or(CornerError::Faces)
}

/// The foot of `p` on `rail` within its run, and its distance.
fn rail_foot(
    rail: &FaceRail,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(f64, f64), CornerError> {
    match rail.curve.invert_within(p, Some(&rail.over), budget, stop) {
        Ok(Inversion::Inside(f) | Inversion::Outside(f)) => Ok((f.at, f.distance)),
        Err(CurveError::Exhausted(x)) => Err(CornerError::Exhausted(x)),
        Err(CurveError::Stopped) => Err(CornerError::Stopped),
        Err(_) => Err(CornerError::Shape),
    }
}

/// The foot of `p` on `curve`, and its distance.
fn curve_foot(
    curve: &Curve,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(f64, f64), CornerError> {
    match curve.invert_within(p, None, budget, stop) {
        Ok(Inversion::Inside(f) | Inversion::Outside(f)) => Ok((f.at, f.distance)),
        Err(CurveError::Exhausted(x)) => Err(CornerError::Exhausted(x)),
        Err(CurveError::Stopped) => Err(CornerError::Stopped),
        Err(_) => Err(CornerError::Shape),
    }
}

/// Moves rail end `k` of `rail` to spine parameter `t`, inside its run (a net's rail cannot
/// run past its trace), and rebuilds its pcurve on the support where that is closed-form.
/// The pcurve on the net is its `v` row whatever the run.
fn trim(
    body: &Brep,
    rail: &mut FaceRail,
    k: usize,
    t: f64,
    res: Resolution,
    edge: EdgeId,
) -> Result<(), CornerError> {
    let bad = CornerError::Trim { edge };
    let t = t.clamp(rail.over.min(), rail.over.max());
    let over = if k == 0 {
        Extent1d::new(t, rail.over.max())
    } else {
        Extent1d::new(rail.over.min(), t)
    }
    .filter(|x| x.length() > 0.0)
    .ok_or(bad)?;
    if rail.closed_form {
        let support = body.face(rail.face).ok_or(bad)?.surface();
        rail.on_support =
            pcurve_of(&rail.curve, support, over, res).map_err(CornerError::Pcurve)?;
    }
    rail.over = over;
    Ok(())
}

/// Trims rail end `k` of a net round's `rail` (no closed-form line, row `PT12`) to its foot
/// of `want`, a setback section's end on it, within `reach`; rebuilds its pcurves there. The
/// foot is the rail's own (a net's rail is its trace's), so the section's end and the rail's
/// agree to `reach` as a line rail's plane cut does; its pcurve on the net, the `v` row by
/// the same parameter, holds over the shorter run. Gives the rail's new end.
///
/// # Errors
///
/// [`CornerError::Apart`] where the foot is farther than `reach`; [`CornerError::Trim`],
/// [`CornerError::Shape`], [`CornerError::Pcurve`], [`CornerError::Exhausted`] and
/// [`CornerError::Stopped`].
#[allow(clippy::too_many_arguments)]
pub(crate) fn trim_net_to(
    body: &Brep,
    rail: &mut FaceRail,
    k: usize,
    want: Point3,
    reach: f64,
    res: Resolution,
    edge: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Point3, CornerError> {
    let (t, d) = rail_foot(rail, want, budget, stop)?;
    if !(d <= reach) {
        return Err(CornerError::Apart { gap: d });
    }
    // the pcurve on the net is its `v` row by the same parameter: the shorter run keeps it
    trim(body, rail, k, t, res, edge)?;
    Ok(rail.curve.point(t))
}

/// [`trim_net_to`] for a rail of an analytic round on its `surface` (row `PF898`): its foot of
/// `want` within its run, a circle's in the run's period, and its pcurves rebuilt there.
///
/// # Errors
///
/// As [`trim_net_to`].
#[allow(clippy::too_many_arguments)]
pub(crate) fn trim_exact_to(
    body: &Brep,
    surface: &Surface,
    rail: &mut FaceRail,
    k: usize,
    want: Point3,
    reach: f64,
    res: Resolution,
    edge: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), CornerError> {
    let (t, d) = rail_foot(rail, want, budget, stop)?;
    if !(d <= reach) {
        return Err(CornerError::Apart { gap: d });
    }
    trim(body, rail, k, in_run(rail, t), res, edge)?;
    rail.on_blend = pcurve_of(&rail.curve, surface, rail.over, res).map_err(CornerError::Pcurve)?;
    Ok(())
}

/// The rib of `curve` over `over` on net face `f` (row `PT12`): its pcurve on the net the
/// face evaluates as ([`net_of`]), the same points at the same `uv`, fitted within the
/// approximation tolerance and certified span by span where no closed form holds (a Gⁿ
/// section on a Gⁿ round's net), as the insert fits a net rib's use.
///
/// # Errors
///
/// [`CornerError::NotNet`] for a face that is not a net; [`CornerError::Pcurve`] where the
/// fit is refused; [`CornerError::Exhausted`] and [`CornerError::Stopped`].
pub(crate) fn rib_on_net(
    f: &BlendFace,
    curve: &Curve,
    over: Extent1d,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Rib, CornerError> {
    let (net, _) = net_of(f)?;
    let aim = PcurveAim::within(res.approx().mm());
    let on_blend = match fit_pcurve(curve, &net, over, aim, res, budget, stop) {
        Ok(fit) => fit.curve(),
        Err(PcurveFitError::Exhausted(x)) => return Err(CornerError::Exhausted(x)),
        Err(PcurveFitError::Stopped) => return Err(CornerError::Stopped),
        Err(_) => {
            return Err(CornerError::Pcurve(PcurveError::NoClosedForm {
                curve: CurveKind::of(curve),
                surface: SurfaceKind::of(&net),
            }));
        }
    };
    Ok(Rib {
        grown: None,
        curve: curve.clone(),
        over,
        on_blend,
        on_face: None,
        sampled: None,
    })
}

/// Solves the turn mitre at `v` of two net faces `[a, b]` (the module docs): the nets'
/// intersection, from the crossing of their rails on the shared support to the point where
/// their side rails leave across the sharp edge, ends both faces as their one rib; each
/// rail is trimmed to its end of it.
///
/// # Errors
///
/// [`CornerError::NotNet`] for a face that is not a net; [`CornerError::Apart`] where the
/// side rails end apart; [`CornerError::Trace`] where the intersector refuses or no branch
/// joins the two ends certified to the resolution's approximation tolerance, and the march
/// finds no rib between them either ([`marched_mitre`]); [`CornerError::Exhausted`] and
/// [`CornerError::Stopped`].
#[allow(clippy::too_many_arguments)]
pub(crate) fn net_mitre(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    [a, b]: [At; 2],
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), CornerError> {
    // the net first: the rib ends on its shared rail's row; an analytic chamfer beside it
    // is read on its own surface over its face's box (SolidCraft #19691)
    let [a, b] = if face(all, a)?.exact.is_some() {
        [b, a]
    } else {
        [a, b]
    };
    let (fa, fb) = (face(all, a)?, face(all, b)?);
    let (sa, da) = net_of(fa)?;
    // each face's rails as (shared support, beside the sharp edge)
    let (Some((a0, a1)), Some((b0, b1))) = (pair(fa, fb), pair(fb, fa)) else {
        return Err(CornerError::Faces);
    };
    let [xa, xb] = side_ends(all, [a, b])?;
    let gap = (xa - xb).length();
    if !(gap <= reach) {
        return Err(CornerError::Apart { gap });
    }
    let x = xa + (xb - xa) * 0.5;
    let da = beyond(&da, 0.25).ok_or(CornerError::NotNet { edge: fa.edge })?;
    let sa = widen(&sa, da).ok_or(CornerError::NotNet { edge: fa.edge })?;
    let (sb, db) = if fb.exact.is_some() {
        let db = face_box(fb).and_then(|d| beyond(&d, 0.375));
        (fb.surface.clone(), db.ok_or(CornerError::Shape)?)
    } else {
        let (sb, db) = net_of(fb)?;
        let db = beyond(&db, 0.375).ok_or(CornerError::NotNet { edge: fb.edge })?;
        (
            widen(&sb, db).ok_or(CornerError::NotNet { edge: fb.edge })?,
            db,
        )
    };
    let row_a = row(a0).ok_or(CornerError::NotNet { edge: fa.edge })?;
    let nets = Nets {
        s: [&sa, &sb],
        d: [da, db],
        rails: [[a0, a1], [b0, b1]],
        row_a,
        x,
    };
    let Mitre {
        curve,
        over,
        on: [on_a, on_b],
        ts: [ts_a, ts_b],
        sampled,
    } = match section_pair(body, [fa, fb], [a0, b0], x, budget, stop)? {
        // the pin's order: the section mitre first, proved; where it misses, the intersector
        Some((sections, from)) => {
            match section_mitre(&nets, &sections, from, reach, res, budget, stop)? {
                Ok(m) => m,
                // where the pin refuses, scx traces: truth over pin
                Err(SectionMiss::NoEnds | SectionMiss::NoStation | SectionMiss::NotProved) => {
                    traced_or_marched(&nets, reach, res, budget, stop)?
                }
            }
        }
        None => traced_or_marched(&nets, reach, res, budget, stop)?,
    };
    let first = |f: &BlendFace, g: &BlendFace| {
        let [r0, _] = &f.rails;
        g.rails.iter().any(|q| q.face == r0.face)
    };
    let (fa, fb) = (face(all, a)?, face(all, b)?);
    let (sh_a, sh_b) = (first(fa, fb), first(fb, fa));
    for (at, shared_first, ts, on_blend) in [(a, sh_a, ts_a, on_a), (b, sh_b, ts_b, on_b)] {
        let f = all
            .get_mut(at.0)
            .and_then(|f| f.get_mut(at.1))
            .ok_or(CornerError::Faces)?;
        let edge = f.edge;
        // an analytic face's rails: their pcurves on it rebuilt over the shorter run
        let exact = f.exact.is_some().then(|| f.surface.clone());
        let [r0, r1] = &mut f.rails;
        let (shared, side) = if shared_first { (r0, r1) } else { (r1, r0) };
        for (rail, t) in [(shared, ts[0]), (side, ts[1])] {
            match &exact {
                Some(surface) => {
                    trim(body, rail, at.2, in_run(rail, t), res, edge)?;
                    rail.on_blend = pcurve_of(&rail.curve, surface, rail.over, res)
                        .map_err(CornerError::Pcurve)?;
                }
                None => trim(body, rail, at.2, t, res, edge)?,
            }
        }
        if let Some(e) = f.ends.get_mut(at.2) {
            *e = FaceEnd::Rounded {
                vertex: v,
                slot: 0,
                rib: Rib {
                    grown: None,
                    curve: curve.clone(),
                    over,
                    on_blend,
                    on_face: None,
                    sampled: sampled.clone(),
                },
            };
        }
    }
    Ok(())
}

/// The ends at the turn of the rails beside the sharp edge of the faces at `a` and `b`
/// (each face's rail not on the support the two share).
///
/// # Errors
///
/// [`CornerError::Faces`] where a face is missing or the two share no one support.
pub(crate) fn side_ends(
    all: &[Vec<BlendFace>],
    [a, b]: [At; 2],
) -> Result<[Point3; 2], CornerError> {
    let (fa, fb) = (face(all, a)?, face(all, b)?);
    let (Some((_, a1)), Some((_, b1))) = (pair(fa, fb), pair(fb, fa)) else {
        return Err(CornerError::Faces);
    };
    let end = |r: &FaceRail, k: usize| {
        r.curve
            .point(if k == 0 { r.over.min() } else { r.over.max() })
    };
    Ok([end(a1, a.2), end(b1, b.2)])
}

/// [`traced_mitre`], or where the intersector declines, [`marched_mitre`].
fn traced_or_marched(
    n: &Nets<'_>,
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Mitre, CornerError> {
    match traced_mitre(n, reach, res, budget, stop) {
        Err(CornerError::Trace(cause)) => {
            marched_mitre(n, reach, res, budget, stop)?.ok_or(CornerError::Trace(cause))
        }
        found => found,
    }
}

/// The two continued nets of a turn mitre, with each face's rails as (shared support,
/// beside the sharp edge), the shared rail's row on the first net, and the side point.
struct Nets<'a> {
    s: [&'a Surface; 2],
    d: [Extent2d; 2],
    rails: [[&'a FaceRail; 2]; 2],
    row_a: f64,
    x: Point3,
}

/// A solved mitre: the rib, its pcurves on the two nets, each face's trims (shared rail,
/// side rail), and its record where it is sampled.
struct Mitre {
    curve: Curve,
    over: Extent1d,
    on: [Curve2; 2],
    ts: [[f64; 2]; 2],
    sampled: Option<Arc<Recorded>>,
}

/// [`net_mitre`]'s rib by the general intersector, certified to the resolution's
/// approximation tolerance.
fn traced_mitre(
    n: &Nets<'_>,
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Mitre, CornerError> {
    let within = res.approx();
    let traced = scx_ssi::general::intersect(
        n.s[0],
        &n.d[0],
        n.s[1],
        &n.d[1],
        [Accuracy::ZERO; 2],
        res,
        within,
        budget,
        stop,
    )
    .map_err(|cause| match cause {
        SsiError::Budget(x) => CornerError::Exhausted(x),
        SsiError::Stopped => CornerError::Stopped,
        cause => CornerError::Trace(cause),
    })?;
    // the branch through the side point with an end on both shared rails: the rib is its
    // arc between the two
    let mut found = None;
    for branch in traced.branches {
        let curve = Curve::Nurbs(branch.curve.clone());
        let ParamDomain::Bounded(dom) = curve.domain() else {
            continue;
        };
        let (tx, dx) = curve_foot(&curve, n.x, budget, stop)?;
        if !(dx <= reach) {
            continue;
        }
        let side = curve.point(tx);
        // the crossing of the shared rails: where the branch reaches A's shared row, toward
        // whichever end lies past it
        let [on_a, _] = &branch.pcurves;
        let Some(tc) = [dom.min(), dom.max()]
            .into_iter()
            .find_map(|end| reach_row(on_a, n.row_a, tx, end))
        else {
            continue;
        };
        let c = curve.point(tc);
        let (ta, da) = rail_foot(n.rails[0][0], c, budget, stop)?;
        let (tb, db) = rail_foot(n.rails[1][0], c, budget, stop)?;
        if !(da <= reach && db <= reach) {
            continue;
        }
        let Some(over) = Extent1d::new(tc.min(tx), tc.max(tx)).filter(|o| o.length() > 0.0) else {
            continue;
        };
        let cert = &branch.certificate;
        if !(cert.curve.to_surfaces() <= within)
            || cert
                .on_surface
                .iter()
                .any(|o| matches!(o, OnSurface::Within(w) if !(*w <= within)))
        {
            return Err(CornerError::Trace(SsiError::Uncertified { at: c }));
        }
        let (sa_t, _) = rail_foot(n.rails[0][1], side, budget, stop)?;
        let (sb_t, _) = rail_foot(n.rails[1][1], side, budget, stop)?;
        found = Some(Mitre {
            curve,
            over,
            on: branch.pcurves,
            ts: [[ta, sa_t], [tb, sb_t]],
            sampled: None,
        });
        break;
    }
    found.ok_or(CornerError::Trace(SsiError::Untraced { at: n.x }))
}

/// The crossing of shared rails `a` and `b` nearest `near`, by alternating feet from
/// `near`'s, then along their tangents where that runs out; with the gap left between the
/// last two feet. From the foot of `near` (the side point or the vertex), not from the
/// rail's end nearer it: a rail run on past the vertex can cross the other a second time
/// beyond it, as a rim's rail run on across a notch crosses the notch's at both of its ends
/// (SolidCraft #19691).
fn crossing(
    a: &FaceRail,
    b: &FaceRail,
    near: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Point3, f64), CornerError> {
    let mut p = near;
    let mut gap = f64::INFINITY;
    for _ in 0..64 {
        let (ta, _) = rail_foot(a, p, budget, stop)?;
        let pa = a.curve.point(ta);
        let (tb, _) = rail_foot(b, pa, budget, stop)?;
        let pb = b.curve.point(tb);
        let g = (pa - pb).length();
        p = pa + (pb - pa) * 0.5;
        if !(g < gap) {
            return Ok((p, gap));
        }
        gap = g;
    }
    // rails that cross at a shallow angle close slowly that way: on to where their tangents
    // pass, while that brings the feet nearer
    for _ in 0..16 {
        let (ta, _) = rail_foot(a, p, budget, stop)?;
        let (tb, _) = rail_foot(b, p, budget, stop)?;
        let [ja, jb] = [(a, ta), (b, tb)].map(|(r, t)| r.curve.jet::<1>(t, Approach::Above));
        let (u, w, d) = (ja.d[0], jb.d[0], jb.point - ja.point);
        let (uu, uw, ww) = (u.dot(u), u.dot(w), w.dot(w));
        let det = uu * ww - uw * uw;
        if !(det > 0.0) {
            break;
        }
        let (k, l) = (
            (d.dot(u) * ww - d.dot(w) * uw) / det,
            (d.dot(u) * uw - d.dot(w) * uu) / det,
        );
        let (qa, qb) = (ja.point + u * k, jb.point + w * l);
        let q = qa + (qb - qa) * 0.5;
        let (ta, _) = rail_foot(a, q, budget, stop)?;
        let (tb, _) = rail_foot(b, q, budget, stop)?;
        let (pa, pb) = (a.curve.point(ta), b.curve.point(tb));
        let g = (pa - pb).length();
        if !(g < gap) {
            break;
        }
        (p, gap) = (pa + (pb - pa) * 0.5, g);
    }
    Ok((p, gap))
}

/// [`net_mitre`]'s rib where the intersector declines: the pin's march of the two surfaces
/// (`srf_srf_intersection`, [`crate::rib_march`]) from the side point to the shared rails'
/// crossing, sampled and owed its certificate ([`Owed::RibTrace`], the pin's
/// `fillet_geom`; [`Owed::RibTangentEnd`] where the crossing is a tangent end, as
/// [`crate::rib_march`] closes on it). `None` where the rails do not cross within `reach` or the march finds
/// no rib between the two.
fn marched_mitre(
    n: &Nets<'_>,
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Mitre>, CornerError> {
    let [[a0, a1], [b0, b1]] = n.rails;
    let (c, gap) = crossing(a0, b0, n.x, budget, stop)?;
    if !(gap <= reach) {
        return Ok(None);
    }
    let origin = Point2::new(0.0, 0.0);
    // from the side point to the crossing, where the rounds touch on the shared support (a
    // tangent end, which the march closes on by a chord)
    let mut ends = [(n.x, [origin; 2]), (c, [origin; 2])];
    for (q, uv) in &mut ends {
        for (slot, (s, d)) in uv.iter_mut().zip(n.s.into_iter().zip(n.d)) {
            *slot = match s.invert(*q, None, Some(&d), budget, stop) {
                Ok(i) => i.into_foot().at,
                Err(SurfaceError::Exhausted(x)) => return Err(CornerError::Exhausted(x)),
                Err(SurfaceError::Stopped) => return Err(CornerError::Stopped),
                Err(_) => return Ok(None),
            };
        }
    }
    let tol = res.approx().mm();
    let m = match crate::rib_march::between(
        n.s[0],
        n.s[1],
        n.d.map(Some),
        ends,
        tol,
        reach,
        budget,
        stop,
    ) {
        Ok(m) => m,
        Err(Miss::Exhausted(x)) => return Err(CornerError::Exhausted(x)),
        Err(Miss::Stopped) => return Err(CornerError::Stopped),
        Err(Miss::Declined) => return Ok(None),
    };
    let (ta, _) = rail_foot(a0, c, budget, stop)?;
    let (tb, _) = rail_foot(b0, c, budget, stop)?;
    let (sa, _) = rail_foot(a1, n.x, budget, stop)?;
    let (sb, _) = rail_foot(b1, n.x, budget, stop)?;
    let acc = Accuracy::new(Length::from_mm(m.gap)).unwrap_or(Accuracy::ZERO);
    Ok(Some(Mitre {
        curve: m.curve,
        over: m.over,
        on: m.on,
        ts: [[ta, sa], [tb, sb]],
        sampled: Some(Arc::new(Recorded {
            acc,
            basis: if m.tangent_end {
                Basis::Sampled {
                    owed: Owed::RibTangentEnd,
                }
            } else {
                Basis::Sampled {
                    owed: Owed::RibTrace,
                }
            },
        })),
    }))
}

/// The section mitre's first station count and most ([`section_mitre`], the pin's
/// `section_mitre_curve`: 8 doubling to 256).
const SECTION_FIRST: usize = 8;
const SECTION_MOST: usize = 256;
/// The most Newton steps a station's solve takes ([`meet`], the pin's `STEPS`).
const SECTION_STEPS: usize = 40;

/// Why the section mitre does not give the rib (the pin's `section_mitre::refused`
/// reasons). The pin refuses the turn on these; here the turn goes on to the intersector
/// and the march ([`net_mitre`]), which build what they can certify or record as sampled.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum SectionMiss {
    /// The stations' ends do not meet the shared rails' crossing and the side point within
    /// the reach (the pin's `NO_ENDS`).
    NoEnds,
    /// A station's solve does not settle, or the rounds run parallel there (`NO_STATION`).
    NoStation,
    /// The rib is not proved on both nets within the tolerance at the most stations
    /// (`NOT_PROVED`).
    NotProved,
}

/// Two constant-radius circle-section rounds on one plane support (the pin's
/// `upright_round` and `section_pair`): their radius, the plane's unit normal toward the
/// balls, and each one's rail on the plane with the side (`±1`) its section turns to, off
/// the rail across `n × T`.
struct Sections<'a> {
    r: f64,
    n: Vec3,
    rails: [&'a FaceRail; 2],
    side: [f64; 2],
}

/// The radius of a net round of constant radius and a circle section; `None` otherwise.
fn circle_radius(f: &BlendFace) -> Option<f64> {
    let Surface::Procedural(p) = &f.surface else {
        return None;
    };
    let Definition::Blend(b) = p.definition() else {
        return None;
    };
    let blend = b.base().blend();
    match (blend.size(), blend.section()) {
        (Size::Constant(r), Section::Circle) if r.mm() > 0.0 => Some(r.mm()),
        _ => None,
    }
}

/// The pin's `section_pair`: the turn of two net rounds `fa`, `fb` of one radius and a
/// circle section whose shared support is a plane, read as [`Sections`] about the side
/// point `x` (where the side rails leave). The pin also asks each round's other face to
/// stand upright; the stations here are the balls' sections over the plane whatever the
/// other face, so only the side point's height enters (`SectionMiss`-free gate: `None`
/// where the pair is not such a turn).
fn section_pair<'a>(
    body: &Brep,
    [fa, fb]: [&BlendFace; 2],
    [a0, b0]: [&'a FaceRail; 2],
    x: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Sections<'a>, [f64; 2])>, CornerError> {
    let (Some(r), Some(rb)) = (circle_radius(fa), circle_radius(fb)) else {
        return Ok(None);
    };
    let Some(Surface::Plane(plane)) = body.face(a0.face).map(scx_brep::Face::surface) else {
        return Ok(None);
    };
    if r != rb || a0.face != b0.face {
        return Ok(None);
    }
    let up = plane.frame().z().as_vec();
    let (ta, _) = rail_foot(a0, x, budget, stop)?;
    let (tb, _) = rail_foot(b0, x, budget, stop)?;
    let h = (x - a0.curve.point(ta)).dot(up);
    let n = if h < 0.0 { -up } else { up };
    let side = |rail: &FaceRail, t: f64| {
        let j = rail.curve.jet::<1>(t, Approach::Above);
        let across = n.cross(j.d[0]);
        if (x - j.point).dot(across) < 0.0 {
            -1.0
        } else {
            1.0
        }
    };
    let sections = Sections {
        r,
        n,
        rails: [a0, b0],
        side: [side(a0, ta), side(b0, tb)],
    };
    Ok(Some((sections, [ta, tb])))
}

impl Sections<'_> {
    /// Round `k`'s section foot at spine parameter `t` offset `rho` across its rail (the
    /// station's point at angle `θ` is this, `rho = r sin θ`, raised `r (1 - cos θ)` along
    /// `n`), and its derivative in `t`.
    fn across(&self, k: usize, rho: f64, t: f64) -> Option<(Point3, Vec3)> {
        let j = self.rails.get(k)?.curve.jet::<2>(t, Approach::Above);
        let (d1, d2) = (j.d[0], j.d[1]);
        let speed = d1.length();
        if !(speed > 0.0) {
            return None;
        }
        let tan = d1 * (1.0 / speed);
        let dtan = (d2 - tan * d2.dot(tan)) * (1.0 / speed);
        let s = self.side.get(k)? * rho;
        Some((j.point + self.n.cross(tan) * s, d1 + self.n.cross(dtan) * s))
    }

    /// The pin's `meet`: the spine parameters where both rounds' sections at `rho` reach
    /// one point over the plane, by Newton from `t` (the station's two equations, the
    /// difference of the two feet in the plane, in the two parameters); with that point.
    /// `None` where the two run parallel there or the solve does not settle within
    /// [`SECTION_STEPS`] to `1e-12` of the size.
    fn meet(&self, rho: f64, mut t: [f64; 2]) -> Option<([f64; 2], Point3)> {
        for _ in 0..SECTION_STEPS {
            let (p, dp) = self.across(0, rho, t[0])?;
            let (q, dq) = self.across(1, rho, t[1])?;
            let f = p - q;
            let size = self.r + (p - Point3::new(0.0, 0.0, 0.0)).length();
            if f.length() <= 1e-12 * size {
                return Some((t, p + (q - p) * 0.5));
            }
            // f + dp δ0 - dq δ1 = 0 in the plane
            let det = dp.cross(dq).dot(self.n);
            if !(det.abs() > 1e-12 * dp.length() * dq.length()) {
                return None;
            }
            t[0] -= f.cross(dq).dot(self.n) / det;
            t[1] -= f.cross(dp).dot(self.n) / det;
            if !(t[0].is_finite() && t[1].is_finite()) {
                return None;
            }
        }
        None
    }

    /// The station at angle `a`: its spine parameters and its point, from `t`.
    fn station(&self, a: f64, t: [f64; 2]) -> Option<([f64; 2], Point3)> {
        let (sin, cos) = (fmath::sin(a), fmath::cos(a));
        let (t, p) = self.meet(self.r * sin, t)?;
        Some((t, p + self.n * (self.r * (1.0 - cos))))
    }
}

/// The pin's `section_mitre_curve` (#23151): the turn mitre of two net rounds of one radius
/// and a circle section on one plane support, station by station. Every point on both
/// balls' circles at one angle `θ` from the plane stands `r (1 - cos θ)` over it, so the
/// two circles meet at the same `θ`, where both sections' feet `rail + r sin θ (n × T)`
/// agree ([`Sections::meet`]): from the shared rails' crossing (`θ = 0`) to the side point.
/// The stations, 8 doubling to 256, are interpolated by a cubic in `θ`; once the stations
/// between agree with it within a quarter of the tolerance, its pcurves on both nets are
/// fitted and certified within the tolerance ([`fit_pcurve`], the pin's `lifted_trim` and
/// `proved_trim_gap`): the rib is proved on both faces, not sampled.
fn section_mitre(
    n: &Nets<'_>,
    sections: &Sections<'_>,
    from: [f64; 2],
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Result<Mitre, SectionMiss>, CornerError> {
    let tol = res.approx().mm();
    let r = sections.r;
    // the side point's angle, from its height over the plane
    let Some((t0, crossing)) = sections.meet(0.0, from) else {
        return Ok(Err(SectionMiss::NoStation));
    };
    let h = (n.x - crossing).dot(sections.n);
    let end = fmath::acos((1.0 - h / r).clamp(-1.0, 1.0));
    if !(end > 0.0) {
        return Ok(Err(SectionMiss::NoEnds));
    }
    let [[a0, a1], [b0, b1]] = n.rails;
    let (_, da) = rail_foot(a0, crossing, budget, stop)?;
    let (_, db) = rail_foot(b0, crossing, budget, stop)?;
    if !(da <= reach && db <= reach) {
        return Ok(Err(SectionMiss::NoEnds));
    }
    let over = Extent1d::new(0.0, end).ok_or(CornerError::Shape)?;
    let aim = PcurveAim::within(tol);
    let mut m = SECTION_FIRST;
    while m <= SECTION_MOST {
        // the stations at `2m` angles: the even ones interpolated, the odd ones checked
        let mut pts = Vec::with_capacity(m + 1);
        let mut mid = Vec::with_capacity(m);
        let mut t = t0;
        for k in 0..=2 * m {
            let a = end * k as f64 / (2 * m) as f64;
            let Some((tk, p)) = sections.station(a, t) else {
                return Ok(Err(SectionMiss::NoStation));
            };
            t = tk;
            if k % 2 == 0 {
                pts.push(([p.x, p.y, p.z], a));
            } else {
                mid.push((p, a));
            }
        }
        let Some(&(last, _)) = pts.last() else {
            return Ok(Err(SectionMiss::NoStation));
        };
        if !((Point3::new(last[0], last[1], last[2]) - n.x).length() <= reach) {
            return Ok(Err(SectionMiss::NoEnds));
        }
        let (data, at): (Vec<[f64; 3]>, Vec<f64>) = pts.into_iter().unzip();
        let Some(cubic) = crate::rib_march::cubic(&data, &at) else {
            return Ok(Err(SectionMiss::NoStation));
        };
        let curve = Curve::Nurbs(Arc::new(cubic));
        if mid
            .iter()
            .all(|(p, a)| (curve.point(*a) - *p).length() <= 0.25 * tol)
        {
            let mut on = Vec::with_capacity(2);
            for s in n.s {
                match fit_pcurve(&curve, s, over, aim, res, budget, stop) {
                    Ok(fit) => on.push(fit.curve()),
                    Err(PcurveFitError::Exhausted(x)) => return Err(CornerError::Exhausted(x)),
                    Err(PcurveFitError::Stopped) => return Err(CornerError::Stopped),
                    Err(_) => break,
                }
            }
            if let Ok(on) = <[Curve2; 2]>::try_from(on) {
                let side = curve.point(end);
                let (sa, _) = rail_foot(a1, side, budget, stop)?;
                let (sb, _) = rail_foot(b1, side, budget, stop)?;
                return Ok(Ok(Mitre {
                    curve,
                    over,
                    on,
                    ts: [[t0[0], sa], [t0[1], sb]],
                    sampled: None,
                }));
            }
        }
        m *= 2;
    }
    Ok(Err(SectionMiss::NotProved))
}

/// The plane both spines of a cylinder and a torus round lie in, where they share a plane
/// support at the radius `r` of both (row `BL54d`), as [`Lift`] reads it: everything but the
/// branch and its end.
#[derive(Debug, Clone, Copy)]
struct Spines {
    /// The cylinder's axis point: the origin of the spines' plane.
    origin: Point3,
    /// Along the cylinder's axis.
    x: Vec3,
    /// Across it, in the spines' plane.
    y: Vec3,
    /// Out of the spines' plane, toward the shared support.
    w: Vec3,
    /// Both rounds' radius.
    r: f64,
    /// The torus's spine: its centre in `(x, y)` and its radius.
    centre: (f64, f64),
    major: f64,
}

impl Spines {
    /// The spines of `cyl` and `tor` on the plane support `plane`, where both lie in the
    /// plane `r` off it on one side, within `tol` (a distance; an angle over the spines'
    /// size). `None` otherwise.
    fn of(cyl: &Cylinder, tor: &Torus, plane: &Plane, tol: f64) -> Option<Self> {
        let r = cyl.radius().mm();
        let major = tor.major().mm();
        let n = plane.frame().z().as_vec();
        let po = plane.frame().origin();
        let (co, d) = (cyl.frame().origin(), cyl.frame().z().as_vec());
        let (to, k) = (tor.frame().origin(), tor.frame().z().as_vec());
        let angle = tol / r.max(major).max(1.0);
        let (hc, ht) = ((co - po).dot(n), (to - po).dot(n));
        let fits = (tor.minor().mm() - r).abs() <= tol
            && d.dot(n).abs() <= angle
            && k.cross(n).length() <= angle
            && (hc - ht).abs() <= tol
            && (hc.abs() - r).abs() <= tol
            && major > r;
        if !fits {
            return None;
        }
        let y = n.cross(d).normalized()?.as_vec();
        let x = y.cross(n);
        let w = if hc > 0.0 { -n } else { n };
        let c = to - co;
        Some(Self {
            origin: co,
            x,
            y,
            w,
            r,
            centre: (c.dot(x), c.dot(y)),
            major,
        })
    }

    /// Where the spines cross nearest `near` (projected onto their plane), as `x`; `None`
    /// where they do not cross at an angle.
    fn crossing(&self, near: Point3) -> Option<f64> {
        let (cx, cy) = self.centre;
        let disc = self.major * self.major - cy * cy;
        if !(disc > 0.0) {
            return None;
        }
        let root = disc.sqrt();
        let at = (near - self.origin).dot(self.x);
        Some(if (at - (cx + root)).abs() <= (at - (cx - root)).abs() {
            cx + root
        } else {
            cx - root
        })
    }

    /// The mitre from the spines' crossing `xc` to the side point `p` (where both side rails
    /// leave), as a [`Lift`]; `None` where `p` is not on both rounds within `reach` or
    /// stands at the crossing.
    fn lift(&self, xc: f64, p: Point3, reach: f64) -> Option<Lift> {
        let q = p - self.origin;
        let (px, py, h) = (q.dot(self.x), q.dot(self.y), q.dot(self.w));
        let (cx, cy) = self.centre;
        let rho = fmath::hypot(px - cx, py - cy);
        let (da, db) = (py.abs(), (rho - self.major).abs());
        if !((da - db).abs() <= reach) {
            return None;
        }
        let delta = 0.5 * (da + db);
        if !((fmath::hypot(delta, h) - self.r).abs() <= reach) {
            return None;
        }
        let end = fmath::atan2(delta, h);
        if !(end > 0.0 && end < core::f64::consts::PI) {
            return None;
        }
        Some(Lift {
            spines: *self,
            sides: (py.signum(), (rho - self.major).signum()),
            branch: (xc - cx).signum(),
            domain: Extent1d::new(0.0, end)?,
        })
    }
}

/// The turn mitre of a cylinder and a torus round on one plane support (row `BL54d`), by
/// the angle `t` of the balls about their spines from the shared support: in the spines'
/// plane its foot is where both spines are `r sin t` off (on the sides `sides`), the
/// cylinder's offset line met by the torus's offset circle on the branch `branch` (the
/// crossing's side of the circle's centre), and it stands `r cos t` out toward the support.
/// Every point is at `r` from both spines: on both rounds.
#[derive(Debug, Clone, Copy)]
struct Lift {
    spines: Spines,
    sides: (f64, f64),
    branch: f64,
    domain: Extent1d,
}

impl CurveFn<3> for Lift {
    fn domain(&self) -> Extent1d {
        self.domain
    }

    fn breaks(&self) -> &[f64] {
        &[]
    }

    fn eval<T: Trig>(&self, t: T) -> [T; 3] {
        let s = &self.spines;
        let (sin, cos) = t.sin_cos();
        let delta = T::lift(s.r) * sin;
        let y = T::lift(self.sides.0) * delta;
        let rho = T::lift(s.major) + T::lift(self.sides.1) * delta;
        let dy = y - T::lift(s.centre.1);
        let x = T::lift(s.centre.0) + T::lift(self.branch) * (rho * rho - dy * dy).sqrt();
        let h = T::lift(s.r) * cos;
        let at = |o: f64, ex: f64, ey: f64, ew: f64| {
            T::lift(o) + x * T::lift(ex) + y * T::lift(ey) + h * T::lift(ew)
        };
        let (o, ex, ey, ew) = (s.origin, s.x, s.y, s.w);
        [
            at(o.x, ex.x, ey.x, ew.x),
            at(o.y, ex.y, ey.y, ew.y),
            at(o.z, ex.z, ey.z, ew.z),
        ]
    }
}

/// The cylinder, torus and plane of a turn of two rounds on one plane support (row
/// `BL54d`): `exact` the rounds' forms in the corner's order, `shared` the support both
/// rails reach; with the cylinder's index.
fn plane_pair(
    exact: [Option<ExactRound>; 2],
    shared: &Surface,
) -> Option<(Cylinder, Torus, Plane, usize)> {
    let Surface::Plane(plane) = shared else {
        return None;
    };
    match exact {
        [Some(ExactRound::Cylinder(c)), Some(ExactRound::Torus(t))] => Some((c, t, *plane, 0)),
        [Some(ExactRound::Torus(t)), Some(ExactRound::Cylinder(c))] => Some((c, t, *plane, 1)),
        _ => None,
    }
}

/// Whether the turn at `corner` is a side-face turn (row `BL64a`, the pin's
/// `FilletXSideFace`): two cylinder rounds off one plane support whose rails beside the
/// sharp edge leave their side faces (a plane and a plane or a cylinder) apart, beyond four
/// tolerances and the runs' bound. Read at the route, off the plan's traces; the solve
/// (`corner::side_turn`) checks the same ends again.
pub(crate) fn side_face_turn(body: &Brep, plan: &Plan, corner: &Corner) -> bool {
    let v = corner.vertex();
    let ([a, b], [s]) = (corner.blended(), corner.others()) else {
        return false;
    };
    let (Some(at), Some(sharp)) = (body.vertex(v).map(scx_brep::Vertex::point), body.edge(*s))
    else {
        return false;
    };
    let beside: Vec<_> = sharp.fins().map(|f| f.face).collect();
    let mut bound = 0.0_f64;
    let mut ends = Vec::with_capacity(2);
    let mut shared = Vec::with_capacity(2);
    for e in [*a, *b] {
        let Some(run) = run_of(plan, e) else {
            return false;
        };
        if !matches!(run.exact(), Some(ExactRound::Cylinder(_))) {
            return false;
        }
        bound = bound.max(run.bound());
        let Some(j) = run.faces().iter().position(|f| beside.contains(f)) else {
            return false;
        };
        let (Some(&side), Some(&other)) = (run.faces().get(j), run.faces().get(1 - j)) else {
            return false;
        };
        let curved = body
            .face(side)
            .is_none_or(|f| !matches!(f.surface(), Surface::Plane(_) | Surface::Cylinder(_)));
        if curved {
            return false;
        }
        let (Some(support), Some(t)) = (run.blend().supports().get(j), run.rails().get(j).copied())
        else {
            return false;
        };
        shared.push(other);
        let foot = |t: f64| support.surface().point(support.rail().point(t));
        let [p0, p1] = [foot(t[0]), foot(t[1])];
        ends.push(if (p0 - at).length() <= (p1 - at).length() {
            p0
        } else {
            p1
        });
    }
    let tol = body.resolution().approx().mm();
    let reach = 4.0 * tol + bound;
    let ([fa, fb], [pa, pb]) = (shared.as_slice(), ends.as_slice()) else {
        return false;
    };
    fa == fb
        && body
            .face(*fa)
            .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
        && (*pa - *pb).length() > reach
}

/// Whether the turn at `corner` is [`plane_mitre`]'s (row `BL54d`): a cylinder and a torus
/// round of one radius whose spines lie in one plane off a shared plane support, crossing
/// there, and whose two rails beside the sharp edge leave their supports at one point on
/// both rounds, within four tolerances and the runs' bound. Read at the route, off the
/// plan's traces; the solve checks the same ends again.
pub(crate) fn plane_turn(body: &Brep, plan: &Plan, corner: &Corner) -> bool {
    let v = corner.vertex();
    let ([a, b], [s]) = (corner.blended(), corner.others()) else {
        return false;
    };
    let (Some(at), Some(sharp)) = (body.vertex(v).map(scx_brep::Vertex::point), body.edge(*s))
    else {
        return false;
    };
    let beside: Vec<_> = sharp.fins().map(|f| f.face).collect();
    let mut bound = 0.0_f64;
    let mut ends = Vec::with_capacity(2);
    let mut exact = Vec::with_capacity(2);
    let mut shared = Vec::with_capacity(2);
    for e in [*a, *b] {
        let Some(run) = run_of(plan, e) else {
            return false;
        };
        exact.push(run.exact());
        bound = bound.max(run.bound());
        let Some(j) = run.faces().iter().position(|f| beside.contains(f)) else {
            return false;
        };
        let (Some(support), Some(t)) = (run.blend().supports().get(j), run.rails().get(j).copied())
        else {
            return false;
        };
        let Some(&other) = run.faces().get(1 - j) else {
            return false;
        };
        shared.push(other);
        let foot = |t: f64| support.surface().point(support.rail().point(t));
        let [p0, p1] = [foot(t[0]), foot(t[1])];
        ends.push(if (p0 - at).length() <= (p1 - at).length() {
            p0
        } else {
            p1
        });
    }
    let tol = body.resolution().approx().mm();
    let reach = 4.0 * tol + bound;
    let ([fa, fb], [pa, pb], &[ea, eb]) = (shared.as_slice(), ends.as_slice(), exact.as_slice())
    else {
        return false;
    };
    let Some(face) = body.face(*fa).filter(|_| fa == fb) else {
        return false;
    };
    let Some((cyl, tor, plane, _)) = plane_pair([ea, eb], face.surface()) else {
        return false;
    };
    let Some(spines) = Spines::of(&cyl, &tor, &plane, tol) else {
        return false;
    };
    let p = *pa + (*pb - *pa) * 0.5;
    (*pa - *pb).length() <= reach
        && spines
            .crossing(at)
            .and_then(|xc| spines.lift(xc, p, reach))
            .is_some()
}

/// Solves the turn mitre at `v` of a cylinder and a torus round on one plane support, `[a,
/// b]` (row `BL54d`; [`plane_turn`] routes it): the curve both rounds meet in, from their
/// rails' crossing on the shared support to the point where their side rails leave across
/// the sharp edge, ends both faces as their one rib; each rail is trimmed to its end of it.
///
/// The mitre is exact in closed form ([`Lift`]) but not rational: the rib is its cubic fit
/// ([`fit_within`]) with a certified same-parameter bound within half the resolution's
/// approximation tolerance, so the rib lies on both rounds within that bound.
///
/// # Errors
///
/// [`CornerError::Shape`] where the faces are not such a pair or the side point is not on
/// both; [`CornerError::Apart`] where the side rails end apart, or a rail end misses the
/// mitre's end; [`CornerError::Fit`] where the fit is not certified within the aim;
/// [`CornerError::Trim`] and [`CornerError::Pcurve`] for the rails and the rib;
/// [`CornerError::Exhausted`] and [`CornerError::Stopped`].
#[allow(clippy::too_many_arguments)]
pub(crate) fn plane_mitre(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    [a, b]: [At; 2],
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), CornerError> {
    let (fa, fb) = (face(all, a)?, face(all, b)?);
    let (Some((a0, a1)), Some((_, b1))) = (pair(fa, fb), pair(fb, fa)) else {
        return Err(CornerError::Faces);
    };
    let support = body.face(a0.face).ok_or(CornerError::Faces)?;
    let (cyl, tor, plane, _) =
        plane_pair([fa.exact, fb.exact], support.surface()).ok_or(CornerError::Shape)?;
    let tol = res.approx().mm();
    let spines = Spines::of(&cyl, &tor, &plane, tol).ok_or(CornerError::Shape)?;
    let end = |r: &FaceRail, k: usize| {
        r.curve
            .point(if k == 0 { r.over.min() } else { r.over.max() })
    };
    let (xa, xb) = (end(a1, a.2), end(b1, b.2));
    let gap = (xa - xb).length();
    if !(gap <= reach) {
        return Err(CornerError::Apart { gap });
    }
    let vertex = body.vertex(v).ok_or(CornerError::Faces)?.point();
    let lift = spines
        .crossing(vertex)
        .and_then(|xc| spines.lift(xc, xa + (xb - xa) * 0.5, reach))
        .ok_or(CornerError::Shape)?;
    let aim = FitAim {
        within: 0.5 * tol,
        degree: 3,
        start: None,
        end: None,
    };
    let fitted = fit_within(&lift, &aim, budget, stop).map_err(|e| match e {
        FitError::Exhausted(x) => CornerError::Exhausted(x),
        FitError::Stopped(_) => CornerError::Stopped,
        _ => CornerError::Fit {
            bound: f64::INFINITY,
        },
    })?;
    if fitted.ended != Ended::Within || !(fitted.bound <= aim.within) {
        return Err(CornerError::Fit {
            bound: fitted.bound,
        });
    }
    let over = lift.domain;
    let curve = Curve::Nurbs(Arc::new(fitted.curve));
    end_exact(
        body,
        all,
        v,
        [a, b],
        &curve,
        over,
        None,
        reach,
        res,
        budget,
        stop,
    )
}

/// Ends both analytic faces `[a, b]` of a turn at `v` on the mitre `curve` over `over`
/// (from the shared rails' crossing to the side point, either way): each rail trimmed to
/// its foot of its end of the mitre, within `reach`, its pcurves rebuilt there, and the
/// rib on both faces: where the mitre is `marched`, on its pcurves there and with its
/// record, else on its pcurves made here.
#[allow(clippy::too_many_arguments)]
fn end_exact(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    [a, b]: [At; 2],
    curve: &Curve,
    over: Extent1d,
    marched: Option<&([Curve2; 2], Arc<Recorded>)>,
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), CornerError> {
    let (fa, fb) = (face(all, a)?, face(all, b)?);
    let (Some((a0, a1)), Some((b0, b1))) = (pair(fa, fb), pair(fb, fa)) else {
        return Err(CornerError::Faces);
    };
    let vertex = body.vertex(v).ok_or(CornerError::Faces)?.point();
    let (p, q) = (curve.point(over.min()), curve.point(over.max()));
    // the side point: the mitre's end nearer the side rails' ends
    let side = |r: &FaceRail| {
        let (e0, e1) = (r.curve.point(r.over.min()), r.curve.point(r.over.max()));
        let near = if (e0 - vertex).length() <= (e1 - vertex).length() {
            e0
        } else {
            e1
        };
        (p - near).length() <= (q - near).length()
    };
    let (c, x) = if side(a1) { (q, p) } else { (p, q) };
    // each rail's end: the shared ones at the crossing, the side ones at the side point
    let mut ts = Vec::with_capacity(4);
    for (rail, p) in [(a0, c), (a1, x), (b0, c), (b1, x)] {
        let (t, d) = rail_foot(rail, p, budget, stop)?;
        if !(d <= reach) {
            return Err(CornerError::Apart { gap: d });
        }
        ts.push(in_run(rail, t));
    }
    let [ta0, ta1, tb0, tb1] = ts.as_slice() else {
        return Err(CornerError::Faces);
    };
    let first = |f: &BlendFace, g: &BlendFace| {
        let [r0, _] = &f.rails;
        g.rails.iter().any(|q| q.face == r0.face)
    };
    let (sh_a, sh_b) = (first(fa, fb), first(fb, fa));
    for (i, (at, shared_first, ts)) in [(a, sh_a, [*ta0, *ta1]), (b, sh_b, [*tb0, *tb1])]
        .into_iter()
        .enumerate()
    {
        let f = all
            .get_mut(at.0)
            .and_then(|f| f.get_mut(at.1))
            .ok_or(CornerError::Faces)?;
        let (edge, surface) = (f.edge, f.surface.clone());
        let [r0, r1] = &mut f.rails;
        let (shared, side) = if shared_first { (r0, r1) } else { (r1, r0) };
        for (rail, t) in [(shared, ts[0]), (side, ts[1])] {
            trim(body, rail, at.2, t, res, edge)?;
            rail.on_blend =
                pcurve_of(&rail.curve, &surface, rail.over, res).map_err(CornerError::Pcurve)?;
        }
        let rib = match marched {
            // the march's own pcurves, on the face's `uv`
            Some((on, rec)) => Rib {
                grown: None,
                curve: curve.clone(),
                over,
                on_blend: on.get(i).cloned().ok_or(CornerError::Faces)?,
                on_face: None,
                sampled: Some(Arc::clone(rec)),
            },
            None => crate::corner::rib_on(f, curve, over, res)?,
        };
        if let Some(e) = f.ends.get_mut(at.2) {
            *e = FaceEnd::Rounded {
                vertex: v,
                slot: 0,
                rib,
            };
        }
    }
    Ok(())
}

/// The closed-form section of chamfer faces `f` between `ends` (the side point and the shared
/// rails' crossing), and its run between them. `None` where the two surfaces have none.
///
/// Two surfaces can meet in several pieces (a cone's two nappes, two conics). The one taken
/// has both ends on it within `reach`, and is on the two faces between them, by what the
/// faces' rails are:
///
/// - *A cone or a cylinder on two circles* is its surface between two heights along its axis.
///   A height is a linear function along a conic: it turns once on a parabola or on a branch
///   of a hyperbola, and twice, half a turn apart, on an ellipse. So where the curve climbs
///   the same way at both ends of a run under half a turn, it climbs all along it, and is
///   between the two rails.
/// - *A plane on two lines* is a strip, from a straight edge, and the other face is one of
///   the kind above, whose edge is a circle on the shared support. On a shared plane that
///   axis is square to the support, so to the strip's rails: the strip is the plane between
///   two heights, and the climb settles it too. On a shared cylinder the straight edge is a
///   ruling, so the rails are along the axis and the plane is parallel to it: the curve's
///   height turns only where the plane is nearest the axis, and the way across the strip is
///   measured from there. So where the height climbs all along the run, the run goes across
///   the strip one way. A straight edge on a cone has no analytic chamfer.
/// - *A plane on two circles* is a flat ring, from a circle whose two setbacks end at one
///   height. The other face can be about another axis (two circles on one sphere), and its
///   climb says nothing of the ring: [`meets_ring`] looks for the rails along the run.
///
/// # Errors
///
/// [`CornerError::Leaves`] where the run leaves a flat ring between its ends (the march would
/// follow the same curve); [`CornerError::Shape`] where the ring is not decided;
/// [`CornerError::Exhausted`] and [`CornerError::Stopped`].
fn section(
    f: [&BlendFace; 2],
    ends: [Point3; 2],
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Curve, Extent1d)>, CornerError> {
    let Some((curve, over)) = climbing(f, ends, reach, res) else {
        return Ok(None);
    };
    for g in f {
        if matches!(g.surface, Surface::Plane(_))
            && meets_ring(g, (&curve, over), reach, res, budget, stop)?
        {
            return Err(CornerError::Leaves { edge: g.edge });
        }
    }
    Ok(Some((curve, over)))
}

/// Whether the run `over` of `curve`, in the plane of the chamfer face `f` and between its
/// rails at its two ends, meets a circular rail of it further than `reach` from both.
fn meets_ring(
    f: &BlendFace,
    (curve, over): (&Curve, Extent1d),
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, CornerError> {
    let ends = [over.min(), over.max()].map(|t| curve.point(t));
    for rail in &f.rails {
        let Curve::Circle(c) = &rail.curve else {
            continue;
        };
        // the plane's curve meets the circle where it meets the cylinder on it
        let wall = Cylinder::new(*c.frame(), c.radius(), Sense::Forward)
            .map_err(|_| CornerError::Shape)?;
        // a whole turn of its arc lengths, about the circle's height
        let turn = Extent2d::from_intervals(
            Extent1d::new(0.0, TAU * c.radius().mm()).ok_or(CornerError::Shape)?,
            Extent1d::new(-1.0, 1.0).ok_or(CornerError::Shape)?,
        );
        let hits = scx_surface::intersect_curve(
            curve,
            &over,
            &Surface::Cylinder(wall),
            &turn,
            res,
            budget,
            stop,
        )
        .map_err(|e| match e {
            SurfaceError::Exhausted(x) => CornerError::Exhausted(x),
            SurfaceError::Stopped => CornerError::Stopped,
            _ => CornerError::Shape,
        })?;
        let away = |h: &CurveSurfaceHit| match h {
            CurveSurfaceHit::Point { point, .. } => {
                ends.iter().all(|e| !((*point - *e).length() <= reach))
            }
            CurveSurfaceHit::Overlap { .. } => true,
        };
        if hits.iter().any(away) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The piece the chamfer faces `f` meet in with both `ends` on it within `reach`, and its run
/// between them, climbing all along it on each cone and cylinder ([`section`]).
fn climbing(
    f: [&BlendFace; 2],
    ends: [Point3; 2],
    reach: f64,
    res: Resolution,
) -> Option<(Curve, Extent1d)> {
    let [fa, fb] = f;
    climbing_on(
        [(&fa.surface, face_box(fa)?), (&fb.surface, face_box(fb)?)],
        ends,
        reach,
        res,
    )
}

/// [`climbing`] on the surfaces themselves, each over a box of its parameters.
fn climbing_on(
    s: [(&Surface, Extent2d); 2],
    ends: [Point3; 2],
    reach: f64,
    res: Resolution,
) -> Option<(Curve, Extent1d)> {
    let [(sa, da), (sb, db)] = s;
    let Closed::Solved(Intersection::Pieces { curves, .. }) =
        analytic::intersect(sa, &da, sb, &db, [Accuracy::ZERO; 2], res)
    else {
        return None;
    };
    let axes = s.map(|(s, _)| match s {
        Surface::Cone(c) => Some(c.frame().z().as_vec()),
        Surface::Cylinder(c) => Some(c.frame().z().as_vec()),
        _ => None,
    });
    curves
        .into_iter()
        .filter(|c| c.near == Length::ZERO)
        .find_map(|piece| {
            let curve = piece.curve;
            let mut at = [0.0; 2];
            for (t, p) in at.iter_mut().zip(ends) {
                let foot = *curve.invert(p, None).ok()?.foot();
                if !(foot.distance <= reach) {
                    return None;
                }
                *t = foot.at;
            }
            let [t0, t1] = at;
            let over = if curve.domain().period().is_some() {
                crate::corner::short_arc(t0, t1)?
            } else {
                Extent1d::new(t0.min(t1), t0.max(t1)).filter(|o| o.length() > 0.0)?
            };
            let [d0, d1] = [over.min(), over.max()].map(|t| curve.tangent_dir(t, Approach::Above));
            let (d0, d1) = (d0?.as_vec(), d1?.as_vec());
            axes.iter()
                .flatten()
                .all(|z| d0.dot(*z) * d1.dot(*z) > 0.0)
                .then_some((curve, over))
        })
}

/// Solves the turn mitre at `v` of two analytic faces, `[a, b]`: two chamfers
/// ([`chord_turn`], row `PF901`) on the closed form their surfaces meet in ([`section`]),
/// and where they have none, or the faces are two rounds on one curved support (row `NP1`;
/// [`exact_turn`] routes it), on the pin's `calc_nx2_vert_fillet_x_fillet`: the
/// two round surfaces marched (`srf_srf_intersection`, [`crate::rib_march`]) from the side
/// point, where both side rails leave across the sharp edge, to the shared rails' crossing,
/// where the rounds touch on the shared support (a tangent end, closed by a chord). The
/// faces stay analytic; the rib is sampled, owed its certificate ([`Owed::RibTangentEnd`],
/// or [`Owed::RibTrace`] where the march ends on no tangent end), as [`marched_mitre`]'s.
///
/// # Errors
///
/// [`CornerError::Apart`] where the side rails end apart, the shared rails do not cross,
/// or a rail end misses the mitre's end; [`CornerError::Leaves`] where the closed form
/// leaves a flat ring between its ends; [`CornerError::Trace`] where the march finds no
/// rib between the two ends; [`CornerError::Trim`] and [`CornerError::Pcurve`] for the
/// rails and the rib; [`CornerError::Exhausted`] and [`CornerError::Stopped`].
#[allow(clippy::too_many_arguments)]
pub(crate) fn exact_mitre(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    [a, b]: [At; 2],
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), CornerError> {
    let (fa, fb) = (face(all, a)?, face(all, b)?);
    let (Some((a0, a1)), Some((b0, b1))) = (pair(fa, fb), pair(fb, fa)) else {
        return Err(CornerError::Faces);
    };
    let end = |r: &FaceRail, k: usize| {
        r.curve
            .point(if k == 0 { r.over.min() } else { r.over.max() })
    };
    let (xa, xb) = (end(a1, a.2), end(b1, b.2));
    let gap = (xa - xb).length();
    if !(gap <= reach) {
        return exact_side_turn(body, all, v, [a, b], [xa, xb], reach, res, budget, stop);
    }
    let x = xa + (xb - xa) * 0.5;
    let (c, gap) = crossing(a0, b0, x, budget, stop)?;
    if !(gap <= reach) {
        return Err(CornerError::Apart { gap });
    }
    if let (Some(ea), Some(eb)) = (&fa.exact, &fb.exact)
        && chamfered([ea, eb])
        && let Some((curve, over)) = section([fa, fb], [x, c], reach, res, budget, stop)?
    {
        return end_exact(
            body,
            all,
            v,
            [a, b],
            &curve,
            over,
            None,
            reach,
            res,
            budget,
            stop,
        );
    }
    // two plane rounds of unequal radii (row `PF933`): their section in closed form, the
    // class decided before it is asked (row `PF1004`)
    if tee(body, [fa, fb]) {
        let (curve, over) = tee_section([fa, fb], [x, c], reach, res, budget, stop)?;
        return end_exact(
            body,
            all,
            v,
            [a, b],
            &curve,
            over,
            None,
            reach,
            res,
            budget,
            stop,
        );
    }
    let (m, sampled) = march_rounds([fa, fb], [x, c], reach, res, budget, stop)?;
    end_exact(
        body,
        all,
        v,
        [a, b],
        &m.curve,
        m.over,
        Some(&(m.on, sampled)),
        reach,
        res,
        budget,
        stop,
    )
}

/// Whether faces `f` are two plane rounds of unequal radii in the tangent tee (row
/// `PF1004`), decided on the input doubles before any section is asked: both surfaces are
/// cylinders, the faces share a rail on a plane support, and the cylinders' axes are exactly
/// square and exactly `R - r` apart ([`analytic::tangent_tee`]). Then [`tee_section`] is
/// their mitre's section and nothing else is; off the class by any rounding (turned bodies,
/// radii that are no doubles), the march is.
fn tee(body: &Brep, [fa, fb]: [&BlendFace; 2]) -> bool {
    let (Surface::Cylinder(ca), Surface::Cylinder(cb)) = (&fa.surface, &fb.surface) else {
        return false;
    };
    let on_plane = fa.rails.iter().any(|r| {
        fb.rails.iter().any(|q| q.face == r.face)
            && body
                .face(r.face)
                .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
    });
    on_plane && analytic::tangent_tee(ca, cb)
}

/// The section of two plane rounds of unequal radii turning on one support (row `PF933`),
/// in the tangent tee ([`tee`], row `PF1004`), from the side point `ends[0]` to the shared
/// rails' crossing `ends[1]`, where it closes in closed form. The pin marches the two
/// surfaces (`calc_nx2_vert_fillet_x_fillet`, `srf_srf_intersection`). Two cylinders of
/// radii `R > r` tangent to one plane, with square axes, stand `R - r` apart along that
/// plane's normal. The smaller touches the larger from inside where the shared rails cross.
/// That is the tangent tee, whose section is a nodal quartic through that point, exact and
/// certified ([`scx_ssi::analytic`], research 74 §82).
///
/// Each lobe runs from the node back to it, so the crossing is at either end of a lobe's
/// piece. The run taken has its other end at the side point, and its middle on both rounds
/// between their rails ([`between_rails`]). An end's tangent may lie square to an axis
/// (the side point's is in the side face's plane), so no climb is read from its signs.
///
/// # Errors
///
/// The pin refuses where its march finds no curve (`SurfIntFailure`); here the class is
/// decided, so a section that does not close is refused, never marched:
/// [`CornerError::TeeUnanswered`] where the closed form is not answered within a sixteenth
/// of the tolerance; [`CornerError::TeeRuns`] where not exactly one run qualifies;
/// [`CornerError::Exhausted`] and [`CornerError::Stopped`].
fn tee_section(
    f: [&BlendFace; 2],
    ends: [Point3; 2],
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Curve, Extent1d), CornerError> {
    let [fa, fb] = f;
    let (Some(da), Some(db)) = (face_box(fa), face_box(fb)) else {
        return Err(CornerError::TeeUnanswered);
    };
    let curves =
        match analytic::intersect(&fa.surface, &da, &fb.surface, &db, [Accuracy::ZERO; 2], res) {
            Closed::Solved(Intersection::Pieces { curves, .. }) => curves,
            // Partly one surface (an extrusion partly in a plane): no tee to read.
            Closed::Solved(Intersection::Mixed { .. }) => return Err(CornerError::TeeUnanswered),
            Closed::Solved(_) => Vec::new(),
            _ => return Err(CornerError::TeeUnanswered),
        };
    let [x, c] = ends;
    let mut found = Vec::with_capacity(1);
    for piece in curves
        .iter()
        .filter(|p| p.near == Length::ZERO && matches!(p.curve, Curve::Nurbs(_)))
    {
        let curve = &piece.curve;
        let foot = match curve.invert_within(x, Some(&piece.span), budget, stop) {
            Ok(Inversion::Inside(f)) => f,
            Err(CurveError::Exhausted(x)) => return Err(CornerError::Exhausted(x)),
            Err(CurveError::Stopped) => return Err(CornerError::Stopped),
            Ok(Inversion::Outside(_)) | Err(_) => continue,
        };
        if !(foot.distance <= reach) {
            continue;
        }
        for tc in [piece.span.min(), piece.span.max()] {
            if !((curve.point(tc) - c).length() <= reach) {
                continue;
            }
            let Some(over) =
                Extent1d::new(tc.min(foot.at), tc.max(foot.at)).filter(|o| o.length() > 0.0)
            else {
                continue;
            };
            let mid = curve.point(over.mid());
            if f.iter().all(|g| between_rails(g, mid, reach)) {
                found.push((curve.clone(), over));
            }
        }
    }
    let runs = found.len();
    match <[_; 1]>::try_from(found) {
        Ok([one]) => Ok(one),
        Err(_) => Err(CornerError::TeeRuns { runs }),
    }
}

/// The box in face `f`'s `uv` its rails' ends span, widened by half its size each way: the
/// period of a closed round's parameters the face is in, which the march keeps to, so its
/// pcurves are on the face's own `uv`.
pub(crate) fn face_box(f: &BlendFace) -> Option<Extent2d> {
    let ends = f
        .rails
        .iter()
        .flat_map(|r| [r.over.min(), r.over.max()].map(|t| r.on_blend.point(t)));
    let b = Extent2d::hull(ends)?;
    let (u, v) = (b.x_interval(), b.y_interval());
    let (du, dv) = (0.5 * u.length(), 0.5 * v.length());
    Some(Extent2d::from_intervals(
        Extent1d::new(u.min() - du, u.max() + du)?,
        Extent1d::new(v.min() - dv, v.max() + dv)?,
    ))
}

/// The pin's march (`srf_srf_intersection`, [`crate::rib_march`]) of two faces `f`, each on
/// its own surface where that is analytic and on its net where not, from the side point
/// `ends[0]` to `ends[1]`: the shared rails' crossing, where two rounds touch on their shared
/// support (a tangent end, closed by a chord), or a plain end ([`stepped_mitre`]'s); with its
/// record, owed its certificate ([`Owed::RibTangentEnd`], or [`Owed::RibTrace`] where the
/// march ends on no tangent end).
fn march_rounds(
    f: [&BlendFace; 2],
    ends: [Point3; 2],
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(crate::rib_march::Marched, Arc<Recorded>), CornerError> {
    let mut on = Vec::with_capacity(2);
    for f in f {
        on.push(if f.exact.is_some() {
            (f.surface.clone(), face_box(f))
        } else {
            let (net, d) = net_of(f)?;
            (net, Some(d))
        });
    }
    let [(sa, da), (sb, db)] = on.as_slice() else {
        return Err(CornerError::Faces);
    };
    let (s, dom) = ([sa, sb], [*da, *db]);
    let origin = Point2::new(0.0, 0.0);
    let mut at = ends.map(|p| (p, [origin; 2]));
    for (q, uv) in &mut at {
        for (slot, (surface, d)) in uv.iter_mut().zip(s.into_iter().zip(&dom)) {
            *slot = match surface.invert(*q, None, d.as_ref(), budget, stop) {
                Ok(i) => i.into_foot().at,
                Err(SurfaceError::Exhausted(x)) => return Err(CornerError::Exhausted(x)),
                Err(SurfaceError::Stopped) => return Err(CornerError::Stopped),
                Err(_) => return Err(CornerError::Shape),
            };
        }
    }
    let tol = res.approx().mm();
    let m = match crate::rib_march::between(s[0], s[1], dom, at, tol, reach, budget, stop) {
        Ok(m) => m,
        Err(Miss::Exhausted(x)) => return Err(CornerError::Exhausted(x)),
        Err(Miss::Stopped) => return Err(CornerError::Stopped),
        Err(Miss::Declined) => {
            return Err(CornerError::Trace(SsiError::Untraced { at: ends[0] }));
        }
    };
    let acc = Accuracy::new(Length::from_mm(m.gap)).unwrap_or(Accuracy::ZERO);
    let owed = if m.tangent_end {
        Owed::RibTangentEnd
    } else {
        Owed::RibTrace
    };
    let rec = Arc::new(Recorded {
        acc,
        basis: Basis::Sampled { owed },
    });
    Ok((m, rec))
}

/// How many equal steps [`rail_on_cylinder`] walks a rail's run in.
const WALK: u32 = 64;

/// The parameter where `rail` (a curve on its support) meets cylinder `cyl`, nearest its
/// end `k`: the first change of side of the cylinder walking in from that end over its run,
/// by bisection. `None` where the rail stays on one side. With it, whether it is proved the
/// run's only meeting: a line's squared distance from the axis has one least value, so a line
/// with its ends on different sides of the cylinder meets it once.
fn rail_on_cylinder(rail: &FaceRail, k: usize, cyl: &Cylinder) -> Option<(f64, bool)> {
    let (o, u, r) = (
        cyl.frame().origin(),
        cyl.frame().z().as_vec(),
        cyl.radius().mm(),
    );
    let g = |t: f64| {
        let w = rail.curve.point(t) - o;
        (w - u * u.dot(w)).length() - r
    };
    let (from, to) = if k == 0 {
        (rail.over.min(), rail.over.max())
    } else {
        (rail.over.max(), rail.over.min())
    };
    let s0 = g(from);
    let mut prev = from;
    for i in 1..=WALK {
        let t = from + (to - from) * f64::from(i) / f64::from(WALK);
        if !(g(t) * s0 > 0.0) {
            let (mut lo, mut hi) = (prev, t);
            for _ in 0..64 {
                let mid = 0.5 * (lo + hi);
                if g(mid) * s0 > 0.0 {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            let once = matches!(rail.curve, Curve::Line(_)) && g(to) * s0 < 0.0;
            return Some((0.5 * (lo + hi), once));
        }
        prev = t;
    }
    None
}

/// A circle's foot `t` on `rail`, in the period of its run.
fn in_run(rail: &FaceRail, t: f64) -> f64 {
    match rail.curve.domain().period() {
        Some(period) => t - period * ((t - rail.over.mid()) / period).round(),
        None => t,
    }
}

/// The direction of `p` across the tube of `round`, from its spine: a circular round's
/// section is the arc from one rail's direction to the other's.
fn tube_direction(round: &ExactRound, p: Point3) -> Option<Vec2> {
    let (f, spine) = match round {
        ExactRound::Cylinder(c) => (c.frame(), None),
        ExactRound::Torus(t) => (t.frame(), Some(t.major().mm())),
        _ => return None,
    };
    let w = p - f.origin();
    let (x, y) = (w.dot(f.x().as_vec()), w.dot(f.y().as_vec()));
    Some(match spine {
        None => Vec2::new(x, y),
        Some(major) => Vec2::new(fmath::hypot(x, y) - major, w.dot(f.z().as_vec())),
    })
}

/// Whether `p`, on the surface of the circular round `f`, is on the round itself, the arc
/// (less than a half turn) between its two rails, not on the surface past a rail. Past a
/// rail the surface leaves the face the rail is tangent to as `r (1 - cos)` of the angle:
/// where that is at most `within`, `p` is on that face as well as a vertex can be, and passes.
fn between_rails(f: &BlendFace, p: Point3, within: f64) -> bool {
    let Some(round) = &f.exact else {
        return false;
    };
    let at = |q: Point3| tube_direction(round, q);
    let [r0, r1] = f.rails.each_ref().map(|r| at(r.curve.point(r.over.mid())));
    let (Some(a), Some(b), Some(p)) = (r0, r1, at(p)) else {
        return false;
    };
    let turn = |v: Vec2, w: Vec2| v.x * w.y - v.y * w.x;
    let way = turn(a, b);
    let off = |rail: Vec2| {
        let r = fmath::hypot(rail.x, rail.y);
        r - (rail.x * p.x + rail.y * p.y) / r
    };
    (turn(a, p) * way > 0.0 || off(a) <= within) && (turn(p, b) * way > 0.0 || off(b) <= within)
}

/// The cut of the round `deep` by the shallower one's side face `plane`, beside `at`: a
/// cylinder's circle or ellipse, or a torus's meridian circle where the plane holds its axis
/// (within `tol` over the tube, as [`scx_ssi::analytic`] reads it). `None` for any other
/// plane: a torus's cut there has no closed form.
fn side_cut(deep: &ExactRound, plane: &Plane, at: Point3, tol: f64) -> Option<Curve> {
    let torus = match deep {
        ExactRound::Cylinder(c) => return crate::corner::cylinder_cut(c, plane),
        ExactRound::Torus(t) => t,
        _ => return None,
    };
    let (o, z) = (torus.frame().origin(), torus.frame().z().as_vec());
    let (n, r) = (plane.frame().z().as_vec(), torus.minor());
    let off = n.dot(plane.frame().origin() - o);
    if !(off.abs() + n.dot(z).abs() * r.mm() <= tol) {
        return None;
    }
    let out = n.cross(z).normalized()?;
    let side = if (at - o).dot(*out) < 0.0 { -1.0 } else { 1.0 };
    let centre = o + out * (side * torus.major().mm());
    let circle = Circle::new(Frame::new(centre, n, *out)?, r, Sense::Forward).ok()?;
    Some(Curve::Circle(circle))
}

/// The parameter where the line `rail` meets cylinder `cyl` past its end `k`, where that is
/// the line's meeting nearest the end (row `PF933`): beside a reflex angle the shallower
/// round's side rail reaches the sharp edge outside the deeper round and runs on, on its
/// side face's plane, to meet it. Both meetings are the roots of a quadratic, so the one
/// taken is proved the only one between the end and itself. `None` for a rail that is no
/// line, a line along the axis or missing the cylinder, or a nearest meeting inside the run
/// ([`rail_on_cylinder`]'s, walked as before).
fn past_end(rail: &FaceRail, k: usize, cyl: &Cylinder) -> Option<f64> {
    let Curve::Line(l) = &rail.curve else {
        return None;
    };
    let (o, u, r) = (
        cyl.frame().origin(),
        cyl.frame().z().as_vec(),
        cyl.radius().mm(),
    );
    // |a0 + a1 t|^2 = r^2, the parts of the line's offset and direction across the axis
    let w = l.origin() - o;
    let d = l.direction();
    let (a0, a1) = (w - u * u.dot(w), d - u * u.dot(d));
    let (a, b, c) = (a1.dot(a1), 2.0 * a0.dot(a1), a0.dot(a0) - r * r);
    let disc = b * b - 4.0 * a * c;
    if !(a > 0.0 && disc >= 0.0) {
        return None;
    }
    // the roots without cancellation
    let q = -0.5 * (b + b.signum() * disc.sqrt());
    let roots = [q / a, if q == 0.0 { q / a } else { c / q }];
    let end = if k == 0 {
        rail.over.min()
    } else {
        rail.over.max()
    };
    let t = if (roots[0] - end).abs() <= (roots[1] - end).abs() {
        roots[0]
    } else {
        roots[1]
    };
    let past = if k == 0 {
        t < rail.over.min()
    } else {
        t > rail.over.max()
    };
    past.then_some(t)
}

/// The crossing of the lines of shared rails `a` and `b` beyond their runs (row `PF933`):
/// the middle of their nearest points, and how far apart those are. `None` for a rail that is
/// no line, or two parallel lines.
fn line_crossing(a: &FaceRail, b: &FaceRail) -> Option<(Point3, f64)> {
    let (Curve::Line(la), Curve::Line(lb)) = (&a.curve, &b.curve) else {
        return None;
    };
    let (u, w) = (la.direction(), lb.direction());
    let d = lb.origin() - la.origin();
    let (uu, uw, ww) = (u.dot(u), u.dot(w), w.dot(w));
    let det = uu * ww - uw * uw;
    if !(det > 0.0) {
        return None;
    }
    let s = (d.dot(u) * ww - d.dot(w) * uw) / det;
    let t = (d.dot(u) * uw - d.dot(w) * uu) / det;
    let (p, q) = (la.origin() + u * s, lb.origin() + w * t);
    Some((p + (q - p) * 0.5, (q - p).length()))
}

/// The foot of `p` on the line of line rail `rail`, past its run as well: its parameter and
/// distance. `None` for a rail that is no line.
fn line_foot(rail: &FaceRail, p: Point3) -> Option<(f64, f64)> {
    let Curve::Line(l) = &rail.curve else {
        return None;
    };
    let f = *l.invert(p, None).foot();
    Some((f.at, f.distance))
}

/// The parameter where the shallower round's side rail `rail` first meets the deeper round
/// `fd` from its end `k`, where it left its support: on a cylinder by
/// [`rail_on_cylinder`]; on a torus where the rail, a line of the plane the torus is cut by,
/// meets the cut circle; on a torus cut off its axis, where the rail meets the torus
/// ([`first_meeting`], every meeting isolated). With it, whether that is proved and not read
/// at samples: the torus's line has both its meetings in closed form, and the meetings with
/// the torus are isolated.
#[allow(clippy::too_many_arguments)]
fn rail_stops(
    rail: &FaceRail,
    k: usize,
    fd: &BlendFace,
    deep: &ExactRound,
    cut: &Cut,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, bool)>, CornerError> {
    Ok(match (deep, cut) {
        (ExactRound::Cylinder(c), _) => match past_end(rail, k, c) {
            Some(t) => Some((t, true)),
            None => rail_on_cylinder(rail, k, c),
        },
        // the line meets the circle where it meets the cylinder through it
        (ExactRound::Torus(_), Cut::Closed(Curve::Circle(c))) => {
            let Ok(through) = Cylinder::new(*c.frame(), c.radius(), Sense::Forward) else {
                return Ok(None);
            };
            crate::corner::rail_meets(rail, k, &Surface::Cylinder(through)).map(|t| (t, true))
        }
        (ExactRound::Torus(_), Cut::Marched) => {
            let Some(domain) = face_box(fd) else {
                return Ok(None);
            };
            let from = if k == 0 {
                rail.over.min()
            } else {
                rail.over.max()
            };
            first_meeting(
                &rail.curve,
                rail.over,
                from,
                (&fd.surface, domain),
                res,
                budget,
                stop,
            )?
            .map(|(t, _, once)| (t, once))
        }
        _ => None,
    })
}

/// The deeper round's cut by the shallower one's side plane.
enum Cut {
    /// In closed form ([`side_cut`]).
    Closed(Curve),
    /// A torus's cut by a plane off its axis, which has no closed form: the pin's march of
    /// the torus and the plane between the cut's ends
    /// (`fillet_geom::calc_fillet_int_side_face`, [`crate::corner::side_march`]), sampled.
    Marched,
}

/// Where the shallower of two rounds stops on the deeper.
struct Turn {
    /// The shallower round's side face.
    plane: Plane,
    /// The deeper round's cut by it.
    cut: Cut,
    /// The shallower side rail's end on the deeper round: its parameter, whether it is proved
    /// the rail's only one, its point.
    ts: f64,
    once: bool,
    fv: Point3,
}

/// The turn at `vertex` with `fd` the deeper round, run on to the side face of `fs`, whose
/// side rail stops on it from its end `k`. `None` where that face is no plane, the cut has no
/// closed form ([`side_cut`]) and the round is no torus (whose cut is marched,
/// [`Cut::Marched`]), the rail misses the round, or it would end past one of the round's own
/// rails by more than `reach` ([`between_rails`]).
#[allow(clippy::too_many_arguments)]
fn runs_on(
    body: &Brep,
    fd: &BlendFace,
    fs: &BlendFace,
    k: usize,
    vertex: Point3,
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Turn>, CornerError> {
    let Some((_, s1)) = pair(fs, fd) else {
        return Ok(None);
    };
    let Some(Surface::Plane(plane)) = body.face(s1.face).map(scx_brep::Face::surface) else {
        return Ok(None);
    };
    let Some(round) = fd.exact.as_ref() else {
        return Ok(None);
    };
    let cut = match (side_cut(round, plane, vertex, res.zone().mm()), round) {
        (Some(c), _) => Cut::Closed(c),
        (None, ExactRound::Torus(_)) => Cut::Marched,
        (None, _) => return Ok(None),
    };
    let Some((ts, once)) = rail_stops(s1, k, fd, round, &cut, res, budget, stop)? else {
        return Ok(None);
    };
    let fv = s1.curve.point(ts);
    Ok(between_rails(fd, fv, reach).then_some(Turn {
        plane: *plane,
        cut,
        ts,
        once,
        fv,
    }))
}

/// Solves the turn at `v` of two analytic rounds on one curved support, `[a, b]`, whose
/// side rails leave apart, at `ends` (row `NP1`; the pin's `calc_nx2_vert_fillet_x_fillet`
/// with its `FilletXSideFace` edge, as row `BL64a`'s [`crate::corner`] side turn on a plane
/// support): the deeper round's side rail runs on to the shallower round's side face, a
/// plane. The shallower round's side rail ends where it meets the deeper round; the two
/// rounds meet in the mitre from there to the shared rails' crossing (marched, sampled,
/// [`march_rounds`]); the deeper round runs on past and is cut by the plane ([`side_cut`]),
/// from that point to its own side rail's end. The shallower round ends on the mitre alone,
/// the deeper on the mitre and the cut ([`FaceEnd::SideCut`]).
///
/// **Which is deeper** (row `PF821`): the round whose side rail reaches the sharp edge
/// further from the vertex. Each round takes the material between its section and the
/// vertex. On the shallower round's side face, the deeper round takes what lies between its
/// cut and the vertex, and the cut starts at the deeper rail's end on the sharp edge. The
/// shallower rail's end on that edge is nearer the vertex, so it is in the part taken, and
/// the rail, followed into the body, comes out through the cut: it ends there. The deeper
/// rail's end is outside what the shallower round takes, so its rail is not cut, and meets
/// only the shallower surface's continuation past its rail. Ends no further apart along the
/// edge than `reach` are neither order, and refused.
///
/// The other order is taken only where the right one has no cut, or a torus's marched cut
/// where the deeper round takes no more than `reach` of the shallower side rail (a sliver
/// under the zone), and is as right there: [`between_rails`] lets it pass only where what it
/// leaves out is within `reach`.
///
/// **The cut** is the deeper round's section by the shallower one's side plane: in closed
/// form where there is one ([`side_cut`]); a torus cut off its axis has none, and is the pin's
/// march of the torus and the plane (`calc_fillet_int_side_face`,
/// [`crate::corner::side_march`]), sampled and owed its certificate ([`Owed::SideFaceTurn`]).
///
/// # Errors
///
/// [`CornerError::Apart`] where neither round is the deeper by more than `reach`, the
/// shallower one's side face is no plane or cuts the deeper one, no torus, in no closed form
/// ([`side_cut`]), the torus's march finds no cut, a rail misses the other round or the side
/// face, the shallower rail would end past a rail of the deeper round ([`between_rails`]), or
/// the shared rails do not cross; [`CornerError::Trace`] where the march finds no mitre; [`CornerError::Shape`],
/// [`CornerError::Trim`], [`CornerError::Pcurve`], [`CornerError::Exhausted`] and
/// [`CornerError::Stopped`].
#[allow(clippy::too_many_arguments)]
fn exact_side_turn(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    [a, b]: [At; 2],
    ends: [Point3; 2],
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), CornerError> {
    let vertex = body.vertex(v).ok_or(CornerError::Faces)?.point();
    let [xa, xb] = ends;
    let apart = CornerError::Apart {
        gap: (xa - xb).length(),
    };
    let further = (xa - vertex).length() - (xb - vertex).length();
    let (deep, shallow) = if further > reach {
        (a, b)
    } else if further < -reach {
        (b, a)
    } else {
        return Err(apart);
    };
    let mut ordered = |deep: At, shallow: At| -> Result<Option<Turn>, CornerError> {
        let (fd, fs) = (face(all, deep)?, face(all, shallow)?);
        runs_on(body, fd, fs, shallow.2, vertex, reach, res, budget, stop)
    };
    // where the deeper round takes no more than the reach of the shallower side rail (its
    // end on the deeper round within the reach of its own end), the marched cut bounds a
    // sliver under the zone: there the other order, the shallower round run on, is the true
    // part within it, as where the right order has no cut at all
    let first = ordered(deep, shallow)?;
    let thin = match &first {
        Some(turn) if matches!(turn.cut, Cut::Marched) => side_ends(all, [deep, shallow])
            .is_ok_and(|[_, end]| !((turn.fv - end).length() > reach)),
        _ => false,
    };
    let (deep, shallow, turn) = match first {
        Some(turn) if !thin => (deep, shallow, turn),
        first => match ordered(shallow, deep)? {
            Some(other) => (shallow, deep, other),
            None => (deep, shallow, first.ok_or(apart)?),
        },
    };
    let (fd, fs) = (face(all, deep)?, face(all, shallow)?);
    let (Some((d0, d1)), Some((s0, s1))) = (pair(fd, fs), pair(fs, fd)) else {
        return Err(CornerError::Faces);
    };
    let Turn {
        plane,
        cut,
        ts,
        once,
        fv,
    } = turn;
    let [_, last] = &fd.rails;
    let i_deep = usize::from(d1.face == last.face);
    let side_face = s1.face;
    // beside a reflex angle the shallower side rail meets the deeper round past its end
    // ([`past_end`]): the rounds run on past the vertex, every rail a line on a plane, so
    // the shared rails cross past their runs too and every rail is run on to its end
    let past = !(s1.over.min() <= ts && ts <= s1.over.max());
    // the deep side rail's end on the plane: a line's, run on to it; a torus's circle meets
    // the plane at its own end
    let side = Surface::Plane(plane);
    let td = match &d1.curve {
        Curve::Line(_) => crate::corner::rail_meets(d1, deep.2, &side).ok_or(apart)?,
        _ if deep.2 == 0 => d1.over.min(),
        _ => d1.over.max(),
    };
    let low = d1.curve.point(td);
    let (c, cgap) = if past {
        line_crossing(s0, d0).ok_or(apart)?
    } else {
        crossing(s0, d0, vertex, budget, stop)?
    };
    if !(cgap <= reach) {
        return Err(CornerError::Apart { gap: cgap });
    }
    // the cut, from the mitre's end to the deep rail's: in closed form, its ends' feet on it
    // within the reach; else the torus and the plane marched between those ends
    let cut = match cut {
        Cut::Closed(cut) => {
            let (u0, d_fv) = curve_foot(&cut, fv, budget, stop)?;
            let (u1, d_low) = curve_foot(&cut, low, budget, stop)?;
            if !(d_fv <= reach && d_low <= reach) {
                return Err(CornerError::Apart {
                    gap: d_fv.max(d_low),
                });
            }
            let over = crate::corner::short_arc(u0, u1).ok_or(CornerError::Shape)?;
            Rib {
                grown: None,
                on_blend: pcurve_of(&cut, &fd.surface, over, res).map_err(CornerError::Pcurve)?,
                on_face: Some(pcurve_of(&cut, &side, over, res).map_err(CornerError::Pcurve)?),
                curve: cut,
                over,
                // it starts where the shallower round's rail meets the cylinder, which may be
                // read at samples only (row PF853)
                sampled: (!once).then(|| {
                    Arc::new(Recorded {
                        acc: Accuracy::new(Length::from_mm(d_fv.max(f64::EPSILON)))
                            .unwrap_or(Accuracy::ZERO),
                        basis: Basis::Sampled {
                            owed: Owed::RailEnd,
                        },
                    })
                }),
            }
        }
        Cut::Marched => {
            let m =
                crate::corner::side_march(&fd.surface, &side, [fv, low], reach, res, budget, stop)?
                    .ok_or(apart)?;
            let [on_blend, on_face] = m.on;
            Rib {
                grown: None,
                curve: m.curve,
                over: m.over,
                on_blend,
                on_face: Some(on_face),
                sampled: Some(Arc::new(Recorded {
                    acc: Accuracy::new(Length::from_mm(m.gap)).unwrap_or(Accuracy::ZERO),
                    basis: Basis::Sampled {
                        owed: Owed::SideFaceTurn,
                    },
                })),
            }
        }
    };
    // two plane rounds of unequal radii (row `PF933`): their section in closed form, its
    // pcurves on each round, the class decided before it is asked (row `PF1004`); else the
    // march, sampled
    let (curve, over, [on_s, on_d], sampled) = if tee(body, [fs, fd]) {
        let (curve, over) = tee_section([fs, fd], [fv, c], reach, res, budget, stop)?;
        let on =
            |f: &BlendFace| pcurve_of(&curve, &f.surface, over, res).map_err(CornerError::Pcurve);
        let on = [on(fs)?, on(fd)?];
        (curve, over, on, None)
    } else {
        let (m, sampled) = march_rounds([fs, fd], [fv, c], reach, res, budget, stop)?;
        (m.curve, m.over, m.on, Some(sampled))
    };
    // the shared rails at the crossing
    let ((t_s0, ds), (t_d0, dd)) = if past {
        (
            line_foot(s0, c).ok_or(CornerError::Faces)?,
            line_foot(d0, c).ok_or(CornerError::Faces)?,
        )
    } else {
        (
            rail_foot(s0, c, budget, stop)?,
            rail_foot(d0, c, budget, stop)?,
        )
    };
    if !(ds <= reach && dd <= reach) {
        return Err(CornerError::Apart { gap: ds.max(dd) });
    }
    let (t_s0, t_d0) = (in_run(s0, t_s0), in_run(d0, t_d0));
    let shared_first = |f: &BlendFace, g: &BlendFace| {
        let [r0, _] = &f.rails;
        g.rails.iter().any(|q| q.face == r0.face)
    };
    let (sh_s, sh_d) = (shared_first(fs, fd), shared_first(fd, fs));
    // the shallower round: both rails trimmed, ended on the mitre
    let f = face_mut(all, shallow)?;
    let (edge, surface) = (f.edge, f.surface.clone());
    let [r0, r1] = &mut f.rails;
    let (sh, sd) = if sh_s { (r0, r1) } else { (r1, r0) };
    for (rail, t) in [(sh, t_s0), (sd, ts)] {
        if past {
            crate::corner::trim_rail_at(body, &surface, rail, shallow.2, t, res, edge)?;
        } else {
            trim(body, rail, shallow.2, t, res, edge)?;
            rail.on_blend =
                pcurve_of(&rail.curve, &surface, rail.over, res).map_err(CornerError::Pcurve)?;
        }
    }
    let rib = Rib {
        grown: None,
        curve: curve.clone(),
        over,
        on_blend: on_s,
        on_face: None,
        sampled: sampled.clone(),
    };
    if let Some(e) = f.ends.get_mut(shallow.2) {
        *e = FaceEnd::Rounded {
            vertex: v,
            slot: 0,
            rib,
        };
    }
    // the deeper round: its shared rail trimmed at the crossing, its side rail run on to
    // the plane; ended on the mitre and the cut
    let f = face_mut(all, deep)?;
    let (edge, surface) = (f.edge, f.surface.clone());
    let [r0, r1] = &mut f.rails;
    let (sh, sd) = if sh_d { (r0, r1) } else { (r1, r0) };
    if past {
        crate::corner::trim_rail_at(body, &surface, sh, deep.2, t_d0, res, edge)?;
    } else {
        trim(body, sh, deep.2, t_d0, res, edge)?;
        sh.on_blend = pcurve_of(&sh.curve, &surface, sh.over, res).map_err(CornerError::Pcurve)?;
    }
    if matches!(sd.curve, Curve::Line(_)) {
        crate::corner::trim_rail_at(body, &surface, sd, deep.2, td, res, edge)?;
    }
    let shared = Rib {
        grown: None,
        curve,
        over,
        on_blend: on_d,
        on_face: None,
        sampled,
    };
    if let Some(e) = f.ends.get_mut(deep.2) {
        *e = FaceEnd::SideCut {
            vertex: v,
            slot: 0,
            face: side_face,
            ribs: Box::new([shared, cut]),
            cut_first: i_deep == 0,
            off: [None; 2],
        };
    }
    Ok(())
}

/// The parameter where the net's rail `curve` first meets `cut` over `over`, from its `from`
/// end, and whether it meets it there alone; every meeting is isolated
/// ([`scx_surface::intersect_curve`]), so both are proved. `None` where it meets none, or runs
/// along it.
#[allow(clippy::too_many_arguments)]
fn first_meeting(
    curve: &Curve,
    over: Extent1d,
    from: f64,
    cut: (&Surface, Extent2d),
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, Point3, bool)>, CornerError> {
    let hits = scx_surface::intersect_curve(curve, &over, cut.0, &cut.1, res, budget, stop)
        .map_err(|e| match e {
            SurfaceError::Exhausted(x) => CornerError::Exhausted(x),
            SurfaceError::Stopped => CornerError::Stopped,
            _ => CornerError::Shape,
        })?;
    let once = hits.len() == 1;
    let mut first: Option<(f64, Point3, bool)> = None;
    for h in hits {
        let CurveSurfaceHit::Point { t, point, .. } = h else {
            return Ok(None);
        };
        if first.is_none_or(|(u, ..)| (t - from).abs() < (u - from).abs()) {
            first = Some((t, point, once));
        }
    }
    Ok(first)
}

/// Solves the turn at `v` of an analytic chamfer and a net that share no support, `[a, b]`
/// ([`stepped`], row `PF528`; the pin's `calc_rail_limited_fillet_pair`, `fillet_geom/p5.rs`).
/// Beside one of the vertex's other edges their supports are one surface, beside the other
/// the net's is a plane. Each chamfer ends on two ribs ([`FaceEnd::SideCut`]), the seam the
/// two share and a cut of its own:
///
/// - on the one surface the net's rail runs on past its own support's edge, on its trace, to
///   the analytic chamfer: the analytic one's rail there ends where they cross (`p`), and the
///   piece run on is the net's cut, trimming the analytic one's support;
/// - on the plane the net's rail ends where it meets the analytic chamfer (`q`), and that
///   chamfer runs on to its own rail's end, cut by the plane;
/// - the seam is the two faces' march from `p` to `q` ([`march_rounds`]), sampled.
///
/// Where the two share their curved support and their side rails reach the sharp edge apart
/// (row `PF962`, the pin's `FilletXSideFace` end), the solve is the same but for `p`: the
/// rails on the shared face cross there once, within the zone (two crossings, or none, are
/// refused), and both end at `p`, so the net ends on the seam alone ([`FaceEnd::Rounded`]).
/// The analytic chamfer is cut by the net's side plane as above.
///
/// # Errors
///
/// [`CornerError::Apart`] where either rail of the net misses the analytic chamfer (within
/// the trace, for the one run on), meets it more than once on a shared support, the analytic
/// one's rail does not reach `p`, or its cut by
/// the plane has no closed form through its two ends; [`CornerError::Trace`] where the march
/// finds no seam; [`CornerError::Faces`], [`CornerError::NotNet`], [`CornerError::Shape`],
/// [`CornerError::Trim`], [`CornerError::Pcurve`], [`CornerError::Exhausted`] and
/// [`CornerError::Stopped`].
#[allow(clippy::too_many_arguments)]
pub(crate) fn stepped_mitre(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    [a, b]: [At; 2],
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), CornerError> {
    let (at_e, at_n) = if face(all, a)?.exact.is_some() {
        (a, b)
    } else {
        (b, a)
    };
    let (fe, fn_) = (face(all, at_e)?, face(all, at_n)?);
    let faces = |f: &BlendFace| f.rails.each_ref().map(|r| r.face);
    let [i, j] = one_surface(body, faces(fe), faces(fn_)).ok_or(CornerError::Faces)?;
    // each face's rail on the one surface, then its other
    let split = |f: &BlendFace, i: usize| {
        let [r0, r1] = f.rails.clone();
        if i == 0 { (r0, r1) } else { (r1, r0) }
    };
    let ((e_one, e_own), (n_one, n_plane)) = (split(fe, i), split(fn_, j));
    let end = |r: &FaceRail, k: usize| if k == 0 { r.over.min() } else { r.over.max() };
    let apart = |p: Point3, q: Point3| CornerError::Apart {
        gap: (p - q).length(),
    };
    let chamfer = (&fe.surface, face_box(fe).ok_or(CornerError::Shape)?);
    let (_, net_box) = net_of(fn_)?;
    // the net's rail run on, over the rest of its net's run
    let from = end(&n_one, at_n.2);
    let low = e_one.curve.point(end(&e_one, at_e.2));
    let far = if at_n.2 == 0 {
        net_box.x_min()
    } else {
        net_box.x_max()
    };
    // on a support they share (row `PF962`) the two rails cross on it, over the net rail's
    // run; else the net's rail runs on past its own support's edge
    let shared = e_one.face == n_one.face;
    let past = if shared {
        n_one.over
    } else {
        Extent1d::new(from.min(far), from.max(far))
            .filter(|o| o.length() > 0.0)
            .ok_or_else(|| apart(n_one.curve.point(from), low))?
    };
    let (tp, p, once) = first_meeting(&n_one.curve, past, from, chamfer, res, budget, stop)?
        .ok_or_else(|| apart(n_one.curve.point(from), low))?;
    if shared && !once {
        return Err(apart(n_one.curve.point(from), low));
    }
    let (te, d) = rail_foot(&e_one, p, budget, stop)?;
    if !(d <= if shared { res.zone().mm() } else { reach }) {
        return Err(CornerError::Apart { gap: d });
    }
    let te = in_run(&e_one, te);
    // the net's rail on the plane, back to the chamfer
    let start = end(&n_plane, at_n.2);
    let own = e_own.curve.point(end(&e_own, at_e.2));
    let (tq, q, _) = first_meeting(
        &n_plane.curve,
        n_plane.over,
        start,
        chamfer,
        res,
        budget,
        stop,
    )?
    .ok_or_else(|| apart(n_plane.curve.point(start), own))?;
    // the analytic chamfer's cut by the plane, from there to its own rail's end
    let side = body
        .face(n_plane.face)
        .ok_or(CornerError::Faces)?
        .surface()
        .clone();
    let Surface::Plane(plane) = &side else {
        return Err(CornerError::Faces);
    };
    // the plane about the two ends, as far each way as they are apart
    let (w, r) = (q - plane.frame().origin(), (own - q).length());
    let [x, y] = [plane.frame().x(), plane.frame().y()].map(|d| w.dot(d.as_vec()));
    let uv = Extent2d::from_bounds(x - 2.0 * r, y - 2.0 * r, x + 2.0 * r, y + 2.0 * r)
        .ok_or(CornerError::Shape)?;
    let (cut, cut_over) =
        climbing_on([chamfer, (&side, uv)], [q, own], reach, res).ok_or_else(|| apart(q, own))?;
    let (m, sampled) = march_rounds([fe, fn_], [p, q], reach, res, budget, stop)?;
    let [on_e, on_n] = m.on;
    let seam = |on_blend: Curve2| Rib {
        grown: None,
        curve: m.curve.clone(),
        over: m.over,
        on_blend,
        on_face: None,
        sampled: Some(Arc::clone(&sampled)),
    };
    let net_end = if shared {
        FaceEnd::Rounded {
            vertex: v,
            slot: 0,
            rib: seam(on_n),
        }
    } else {
        let run_on = Extent1d::new(from.min(tp), from.max(tp))
            .filter(|o| o.length() > 0.0)
            .ok_or(CornerError::Shape)?;
        // its piece run on, on the support it trims: proved to lie on it, the two being one
        // surface only within the tolerance
        let one = body
            .face(e_one.face)
            .ok_or(CornerError::Faces)?
            .surface()
            .clone();
        let (on_face, gap) =
            crate::geom::dropped(&n_one.curve, &one, run_on, reach, res, budget, stop)?;
        let run_on = Rib {
            grown: None,
            curve: n_one.curve.clone(),
            over: run_on,
            on_blend: n_one.on_blend.clone(),
            on_face: Some(on_face),
            sampled: None,
        };
        FaceEnd::SideCut {
            vertex: v,
            slot: 0,
            face: e_one.face,
            ribs: Box::new([seam(on_n), run_on]),
            cut_first: j == 0,
            off: [None, Some(gap)],
        }
    };
    let aim = PcurveAim::within(res.approx().mm());
    let (on_blend, fitted) = match fit_pcurve(&cut, &fe.surface, cut_over, aim, res, budget, stop) {
        Ok(PcurveFit::Fitted(fit)) => (fit.curve(), Some(fit.bound)),
        Ok(fit) => (fit.curve(), None),
        Err(PcurveFitError::Exhausted(x)) => return Err(CornerError::Exhausted(x)),
        Err(PcurveFitError::Stopped) => return Err(CornerError::Stopped),
        Err(_) => {
            return Err(CornerError::Pcurve(PcurveError::NoClosedForm {
                curve: CurveKind::of(&cut),
                surface: SurfaceKind::of(&fe.surface),
            }));
        }
    };
    let ribs_e = Box::new([
        seam(on_e),
        Rib {
            grown: None,
            on_blend,
            on_face: Some(pcurve_of(&cut, &side, cut_over, res).map_err(CornerError::Pcurve)?),
            curve: cut,
            over: cut_over,
            sampled: None,
        },
    ]);
    let f = face_mut(all, at_e)?;
    let (edge, surface) = (f.edge, f.surface.clone());
    let rail = f.rails.get_mut(i).ok_or(CornerError::Faces)?;
    trim(body, rail, at_e.2, te, res, edge)?;
    rail.on_blend =
        pcurve_of(&rail.curve, &surface, rail.over, res).map_err(CornerError::Pcurve)?;
    let slot = f.ends.get_mut(at_e.2).ok_or(CornerError::Faces)?;
    *slot = FaceEnd::SideCut {
        vertex: v,
        slot: 0,
        face: n_plane.face,
        ribs: ribs_e,
        cut_first: i == 1,
        off: [fitted, None],
    };
    let f = face_mut(all, at_n)?;
    let edge = f.edge;
    let rail = f.rails.get_mut(1 - j).ok_or(CornerError::Faces)?;
    trim(body, rail, at_n.2, tq, res, edge)?;
    if shared {
        let rail = f.rails.get_mut(j).ok_or(CornerError::Faces)?;
        trim(body, rail, at_n.2, tp, res, edge)?;
    }
    let slot = f.ends.get_mut(at_n.2).ok_or(CornerError::Faces)?;
    *slot = net_end;
    Ok(())
}

fn face_mut(all: &mut [Vec<BlendFace>], at: At) -> Result<&mut BlendFace, CornerError> {
    all.get_mut(at.0)
        .and_then(|f| f.get_mut(at.1))
        .ok_or(CornerError::Faces)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used, clippy::indexing_slicing)]
mod tests {
    //! Row `BL54d`'s truth: the mitre of a cylinder and a torus round on one plane is the
    //! curve at the radius from both spines; its fit is certified within the aim, and every
    //! point of the fit stands within the aim of both rounds.

    use scx_num::budget::{Budget, Stop};
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::{Length, Resolution};
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::fit::{CurveFn, Ended, FitAim, fit_within};
    use scx_surface::{Cylinder, Plane, Torus};

    use super::Spines;

    const R: f64 = 0.5;

    /// The rounds of a D-shaped top at `z = 10`: the flat side along `y = 0`, the arc of
    /// radius 5 about `(0, 3)`, meeting at `(4, 0, 10)`; both rounds of radius `R`.
    fn d_top() -> (Cylinder, Torus, Plane) {
        let x = Vec3::new(1.0, 0.0, 0.0);
        let z = Vec3::new(0.0, 0.0, 1.0);
        let cyl = Frame::new(Point3::new(0.0, R, 10.0 - R), x, Vec3::new(0.0, 1.0, 0.0)).unwrap();
        let tor = Frame::new(Point3::new(0.0, 3.0, 10.0 - R), z, x).unwrap();
        let top = Frame::new(Point3::new(0.0, 0.0, 10.0), z, x).unwrap();
        (
            Cylinder::new(cyl, Length::from_mm(R), Sense::Forward).unwrap(),
            Torus::new(
                tor,
                Length::from_mm(5.0 - R),
                Length::from_mm(R),
                Sense::Forward,
            )
            .unwrap(),
            Plane::new(top),
        )
    }

    /// The distances from `p` to the cylinder's axis and to the torus's spine circle.
    fn to_spines(p: Point3) -> (f64, f64) {
        let a = fmath::hypot(p.y - R, p.z - (10.0 - R));
        let rho = fmath::hypot(p.x, p.y - 3.0);
        (a, fmath::hypot(rho - (5.0 - R), p.z - (10.0 - R)))
    }

    #[test]
    fn the_mitre_is_at_the_radius_from_both_spines_and_its_fit_is_certified() {
        let (cyl, tor, plane) = d_top();
        let spines = Spines::of(&cyl, &tor, &plane, 1e-9).unwrap();
        let xc = spines.crossing(Point3::new(4.0, 0.0, 10.0)).unwrap();
        assert!((xc - 14.0_f64.sqrt()).abs() < 1e-12);
        let side = Point3::new(4.0, 0.0, 10.0 - R);
        let lift = spines.lift(xc, side, 1e-9).unwrap();
        let dom = lift.domain;
        let at = |t: f64| {
            let [x, y, z] = lift.eval(t);
            Point3::new(x, y, z)
        };
        assert!((at(dom.min()) - Point3::new(xc, R, 10.0)).length() < 1e-12);
        assert!((at(dom.max()) - side).length() < 1e-12);
        for k in 0..=64 {
            let (a, b) = to_spines(at(dom.min() + dom.length() * f64::from(k) / 64.0));
            assert!(
                (a - R).abs() < 1e-12 && (b - R).abs() < 1e-12,
                "{k}: {a} {b}"
            );
        }
        let within = 0.5 * Resolution::DEFAULT.approx().mm();
        let aim = FitAim {
            within,
            degree: 3,
            start: None,
            end: None,
        };
        let fit = fit_within(&lift, &aim, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert_eq!(fit.ended, Ended::Within);
        assert!(fit.bound <= within, "{}", fit.bound);
        let curve = scx_curve::Curve::Nurbs(std::sync::Arc::new(fit.curve));
        for k in 0..=256 {
            let t = dom.min() + dom.length() * f64::from(k) / 256.0;
            let (a, b) = to_spines(curve.point(t));
            assert!(
                (a - R).abs() <= within && (b - R).abs() <= within,
                "{k}: {a} {b}"
            );
        }
    }

    /// Two arcs of one outline, the second's circle `apart` off the first's: along the line of
    /// centres, or by the radius.
    fn two_arcs(shift: f64, grown: f64) -> scx_brep::Brep {
        use scx_testkit::bodies::made::{self, Region, Segment, Span};
        let on = |r: f64, a: f64, x: f64| Point2::new(x + r * fmath::cos(a), r * fmath::sin(a));
        let r = 5.0 + grown;
        let (a, b) = (on(5.0, 0.0, 0.0), on(5.0, 1.0, 0.0));
        let (c, d) = (on(r, 1.5, shift), on(r, 2.5, shift));
        let origin = Point2::new(0.0, 0.0);
        let notch = on(4.0, 1.25, 0.0);
        let segs = vec![
            Segment::arc(origin, a, b, Sense::Forward),
            Segment::line(b, notch),
            Segment::line(notch, c),
            Segment::arc(Point2::new(shift, 0.0), c, d, Sense::Forward),
            Segment::line(d, Point2::new(0.0, -2.0)),
            Segment::line(Point2::new(0.0, -2.0), a),
        ];
        let doc = scx_brep::Document::default();
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(3.0));
        made::extrude(&region, &Frame::WORLD, span, &doc)
            .unwrap()
            .body
    }

    /// Row `PF528`: two cylinders are one surface up to the approximation tolerance apart and
    /// not past it, in the place of their axes and in their radii.
    #[test]
    fn two_cylinders_are_one_surface_within_the_approximation_tolerance_only() {
        let within = Resolution::DEFAULT.approx().mm();
        let one = |body: &scx_brep::Brep| {
            let round: Vec<_> = body
                .faces()
                .filter(|f| matches!(f.surface(), scx_surface::Surface::Cylinder(_)))
                .map(scx_brep::Face::id)
                .collect();
            assert_eq!(round.len(), 2);
            super::on_one(body, round[0], round[1])
        };
        assert!(one(&two_arcs(0.0, 0.0)));
        for (shift, grown) in [(1.0, 0.0), (0.0, 1.0), (0.0, -1.0), (0.5, 0.5)] {
            let at = |k: f64| two_arcs(k * within * shift, k * within * grown);
            assert!(one(&at(0.999)), "{shift} {grown}");
            assert!(!one(&at(1.001)), "{shift} {grown}");
        }
    }

    #[test]
    fn spines_off_one_plane_are_not_the_rows() {
        let (cyl, _, plane) = d_top();
        let x = Vec3::new(1.0, 0.0, 0.0);
        let low = Frame::new(Point3::new(0.0, 3.0, 9.0), Vec3::new(0.0, 0.0, 1.0), x).unwrap();
        let tor = Torus::new(
            low,
            Length::from_mm(4.5),
            Length::from_mm(R),
            Sense::Forward,
        )
        .unwrap();
        assert!(Spines::of(&cyl, &tor, &plane, 1e-9).is_none());
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used, clippy::indexing_slicing)]
mod section_tests {
    //! Row `LP1-NG5`'s truth: two rounds of one radius on the plane `z = 0` along the lines
    //! through the origin at `±β` off `+x`, their walls outside, meet
    //! where both sections' feet agree: at angle `θ` the feet are `ρ = r sin θ` across both
    //! rails, which cross on the bisector at `x = -ρ / sin β`, and the mitre's point stands
    //! `r (1 - cos θ)` over the plane.

    use scx_brep::FaceId;
    use scx_curve::{Curve, Curve2, Line, Line2};
    use scx_num::extent1d::Extent1d;
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::{Point2, Vec2};
    use scx_num::vector3d::{Point3, Vec3};

    use super::{Cylinder, FaceRail, Sections, rail_on_cylinder};

    fn rail(dir: Vec3) -> FaceRail {
        let line2 = Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap();
        FaceRail {
            face: FaceId::from_raw(0),
            curve: Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), dir).unwrap()),
            over: Extent1d::new(-100.0, 100.0).unwrap(),
            on_blend: Curve2::Line(line2),
            on_support: Curve2::Line(line2),
            closed_form: true,
            bound: None,
            pole: false,
        }
    }

    /// The two rails at `±beta` off `+x`.
    fn pair(beta: f64) -> [FaceRail; 2] {
        let (s, c) = (fmath::sin(beta), fmath::cos(beta));
        [rail(Vec3::new(c, s, 0.0)), rail(Vec3::new(c, -s, 0.0))]
    }

    #[test]
    fn slightly_turned_rounds_meet_on_the_bisector_at_every_angle() {
        let r = 1.0;
        for beta in [1e-4, 1e-3, 0.01, 0.2] {
            let rails = pair(beta);
            let s = Sections {
                r,
                n: Vec3::new(0.0, 0.0, 1.0),
                rails: [&rails[0], &rails[1]],
                side: [1.0, -1.0],
            };
            let mut t = [0.0, 0.0];
            for k in 0..=8 {
                let theta = core::f64::consts::FRAC_PI_2 * f64::from(k) / 8.0;
                let rho = r * fmath::sin(theta);
                let (tk, p) = s.station(theta, t).expect("the station settles");
                t = tk;
                let want = Point3::new(-rho / fmath::sin(beta), 0.0, r * (1.0 - fmath::cos(theta)));
                assert!(
                    (p - want).length() <= 1e-9 * (1.0 + rho / beta),
                    "beta {beta} theta {theta}: {p:?} vs {want:?}"
                );
            }
        }
    }

    /// The line `y = 8` through the cylinder of radius 10 about z, at `x = -6` and `6`.
    #[test]
    fn a_line_s_one_way_out_of_a_cylinder_is_proved_and_one_of_two_is_not() {
        let mut r = rail(Vec3::new(1.0, 0.0, 0.0));
        r.curve =
            Curve::Line(Line::new(Point3::new(0.0, 8.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap());
        let cyl = Cylinder::new(Frame::WORLD, Length::from_mm(10.0), Sense::Forward).unwrap();
        for (lo, hi, want) in [
            (0.0, 20.0, Some((6.0, true))),
            (-20.0, 20.0, Some((-6.0, false))),
            (-5.0, 5.0, None),
        ] {
            r.over = Extent1d::new(lo, hi).unwrap();
            let got = rail_on_cylinder(&r, 0, &cyl);
            assert_eq!(got.map(|g| g.1), want.map(|w| w.1), "{lo} {hi}");
            if let (Some(g), Some(w)) = (got, want) {
                assert!((g.0 - w.0).abs() < 1e-9, "{g:?}");
            }
        }
    }

    #[test]
    fn parallel_rounds_have_no_station() {
        let r = 1.0;
        let rails = pair(0.0);
        let s = Sections {
            r,
            n: Vec3::new(0.0, 0.0, 1.0),
            rails: [&rails[0], &rails[1]],
            side: [1.0, -1.0],
        };
        assert!(s.meet(0.5, [0.0, 0.0]).is_none());
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used, clippy::indexing_slicing)]
mod tee_tests {
    //! Row `PF1004`: two rounds in the tangent tee, radius 1 along x and radius 2 along y, both
    //! on the plane `z = 0`, so their axes are square and 1 apart and the node is the origin.
    //! Once the class is decided, a section with no run between its ends is refused by name,
    //! not marched.

    use core::f64::consts::FRAC_PI_2;

    use scx_brep::{EdgeId, FaceId, VertexId};
    use scx_curve::{Curve, Curve2, Line, Line2};
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::{Length, Resolution};
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::blend::ExactRound;
    use scx_surface::{Cylinder, Surface};

    use super::{BlendFace, FaceEnd, FaceRail, tee_section};
    use crate::corner::CornerError;

    /// A round of radius `r` about the axis `z` at height `r` over the origin, its rails
    /// a quarter turn apart, the box of its parameters spanning `[-5, 5]` along the axis.
    fn round(r: f64, z: Vec3, x: Vec3) -> BlendFace {
        let frame = Frame::new(Point3::new(0.0, 0.0, r), z, x).unwrap();
        let c = Cylinder::new(frame, Length::from_mm(r), Sense::Forward).unwrap();
        let rail = |a: f64| {
            let (p, q) = (
                c.from_step(Point2::new(a, -5.0)),
                c.from_step(Point2::new(a, 5.0)),
            );
            FaceRail {
                face: FaceId::from_raw(0),
                curve: Curve::Line(Line::new(c.point(p), z).unwrap()),
                over: Extent1d::new(-5.0, 5.0).unwrap(),
                on_blend: Curve2::Line(Line2::new(p, (q - p) * 0.1).unwrap()),
                on_support: Curve2::Line(Line2::new(p, (q - p) * 0.1).unwrap()),
                closed_form: true,
                bound: None,
                pole: false,
            }
        };
        let end = FaceEnd::Corner {
            vertex: VertexId::from_raw(0),
        };
        BlendFace {
            edge: EdgeId::from_raw(0),
            surface: Surface::Cylinder(c),
            exact: Some(ExactRound::Cylinder(c)),
            proof: None,
            sampled: None,
            rails: [rail(0.0), rail(FRAC_PI_2)],
            ends: [end.clone(), end],
            turned: [None, None],
        }
    }

    #[test]
    fn a_tee_section_with_no_run_between_its_ends_is_refused_not_marched() {
        let small = round(1.0, Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
        let big = round(2.0, Vec3::new(0.0, 1.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
        let (Surface::Cylinder(a), Surface::Cylinder(b)) = (&small.surface, &big.surface) else {
            unreachable!()
        };
        assert!(scx_ssi::analytic::tangent_tee(a, b));
        let far = [Point3::new(50.0, 50.0, 50.0), Point3::ORIGIN];
        let got = tee_section(
            [&small, &big],
            far,
            1e-6,
            Resolution::DEFAULT,
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        assert!(
            matches!(got, Err(CornerError::TeeRuns { runs: 0 })),
            "{got:?}"
        );
    }
}
