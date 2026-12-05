// Written for solidcorex. Apache-2.0.

//! The roll-on past a smooth seam (row `BL47b`): where a run's rail crosses a G1 seam of
//! its support onto an earlier round and the ball rolls on across it (a certified smooth
//! leave, [`crate::Leave::smooth`]), the round between the crossing and the chain's join is
//! a second piece on the next link's supports, the shared face and the round.
//!
//! The pin's order of work (`ProcessRollOver`, `Recovery::segments`): split the run at the
//! crossing, keep the piece before it, swap the support across the seam for the face beyond
//! and retrace from the crossing. Here the piece is traced as its own run, on the run's own
//! spine (its stations are the run's), its first station solved at the crossing from the
//! run's feet there and marched to the join, where it must reach the next link's section
//! with both rails on their faces. Nothing is extended or guessed: a piece whose first ball
//! is not the run's ball at the crossing, or whose march leaves a face or runs out before the
//! join, is not built, and the plan refuses the call by name ([`TraceError::RollOn`]).
//!
//! The same march takes a piece to the run's own end where the chain ends past the seam
//! (row `PF1002`, [`Toward::End`]): the pin's rollover before an End at a smooth vertex
//! (`end_awaits_rollover`). The plan decides it from the body alone (the seam is at the end's
//! vertex, between two surfaces, short of the End's plane) and traces the piece once; the
//! piece runs to the edge's end, the End's plane, and the End's cap cuts it there.

use std::sync::Arc;

use super::neighbour::side_across;
use super::{FOCAL, Run, TraceEnd, Tracer, curvature_toward, placeholder};
use scx_brep::{Brep, EdgeId, FaceId, UvSide, VertexId};
use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_nurbs::Approach;
use scx_surface::blend::{Blend, RailSpan, Side, Size, Support, rail_curve};

use crate::TraceError;
use crate::chain::curve_of;

/// Where a run rolls on: the crossing's spine parameter `t`, the run's `end` (0 or 1) it
/// rolls on toward, the edge's `vertex` there, and the round `onto` past the seam.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Crossing {
    pub(crate) t: f64,
    pub(crate) end: usize,
    pub(crate) vertex: VertexId,
    pub(crate) onto: FaceId,
    /// The rail that crosses: its support is the one swapped for the round's.
    pub(crate) rail: usize,
    /// What the piece past the crossing runs to.
    pub(crate) to: Toward,
}

/// What a roll-on's piece runs to past its crossing, the one place its target is named.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Toward {
    /// The chain's join at the crossing's vertex (row `BL47b`): the piece is marched to the
    /// run's own end there, both rails on their faces, where the next link's section takes it on
    /// (at a turned joint the section of the run's spine that holds the next link's ball, row
    /// `PF1001`).
    Join,
    /// The run's own end past the crossing's vertex, where the chain ends (row `PF1002`: an
    /// End at a smooth vertex; a free end): the piece is marched to the edge's end there, the
    /// station square to the edge at the vertex (the End's plane), both rails on their faces,
    /// where the end's cap cuts it (the pin's rollover ends both rails on the plane again).
    End,
}

/// The piece of `run` past its smooth crossing `at`, on the supports of `next` (the chain's
/// link across `at.vertex`): its rail on the face the two runs share continues `run`'s
/// there, and its other rail runs on `at.onto` from the seam. `None` where the piece is not
/// the roll-on: the runs share no face, `next` is not on `at.onto`, the first ball is not
/// `run`'s at the crossing, a foot starts off its face, or the march does not reach the join
/// with both rails on their faces.
///
/// # Errors
///
/// The march's own ([`TraceError::Station`], [`TraceError::Rail`], [`TraceError::Folds`],
/// [`TraceError::Stalled`], [`TraceError::TooTight`]), the budget's and the stop's.
#[allow(clippy::too_many_arguments)]
pub(crate) fn piece(
    body: &Brep,
    run: &Run,
    next: &Run,
    at: Crossing,
    tol: f64,
    scale: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Run>, TraceError> {
    // the shared face keeps its slot; the other slot's support is the round's, as `next`
    // holds it
    let Some(keep) = (0..2).find(|&j| next.faces().contains(pick(&run.faces(), j))) else {
        return Ok(None);
    };
    let swap = 1 - keep;
    let Some(n) = next.faces().iter().position(|f| *f == at.onto) else {
        return Ok(None);
    };
    let kept = *pick(&run.faces(), keep);
    if *pick(&run.faces(), swap) == at.onto || *pick(&next.faces(), 1 - n) != kept {
        return Ok(None);
    }
    let round = pick(next.blend().supports(), n);
    // equal setbacks held at every station (80 "BL54c as built") are held on the piece too: a
    // run between planes keeps them by its offsets, which the round's wedge does not
    let size = match next.blend().size() {
        held @ Size::Setbacks(_) => held,
        _ => run.blend().size(),
    };
    let side = round.side();
    match march_piece(body, run, size, at, swap, side, tol, scale, budget, stop)? {
        Some(p) if p.whole => Ok(Some(p.run)),
        _ => Ok(None),
    }
}

/// A piece of a roll-on as marched: whole where both rails reach the join on their faces,
/// else its rolled-on rail leaves its face first (at a [`TraceEnd::Boundary`]), the kept
/// rail reaching the join.
pub(crate) struct Marched {
    pub(crate) run: Run,
    pub(crate) whole: bool,
}

/// The piece of `run` past `at` with slot `swap`'s support swapped for the face `at.onto`'s
/// surface on `side`, marched to the join (the module docs). `None` where it is not a
/// roll-on piece: `run`'s kept rail does not run on to the join, the first ball is not the
/// run's, a foot starts off its face, or the march leaves the faces otherwise than by the
/// rolled-on rail alone.
#[allow(clippy::too_many_arguments)]
fn march_piece(
    body: &Brep,
    run: &Run,
    size: Size,
    at: Crossing,
    swap: usize,
    side: Side,
    tol: f64,
    scale: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Marched>, TraceError> {
    let e = run.edge();
    let keep = 1 - swap;
    let kept = *pick(&run.faces(), keep);
    if kept == at.onto {
        return Ok(None);
    }
    let faces = if keep == 0 {
        [kept, at.onto]
    } else {
        [at.onto, kept]
    };
    let (_, edge_t) = curve_of(body, e)?;
    let kept_end = pick(&run.ends(), keep).get(at.end).copied();
    let limit = match at.to {
        // the run's rail on the shared face runs on to the join: the ball crosses there whole,
        // and the piece runs to the run's end, the join's section (row PF1001: at a turned joint
        // not the edge's end, but the section holding the next link's ball)
        Toward::Join if kept_end == Some(TraceEnd::Join { vertex: at.vertex }) => {
            run.lims.get(at.end).copied()
        }
        // the run's rail on the kept face ran on past the vertex: the piece runs to the
        // End's plane, square to the edge at its end, where the cap cuts both
        Toward::End if matches!(kept_end, Some(TraceEnd::RunsOut { .. })) => {
            edge_t.get(at.end).copied()
        }
        // a free end (row PF953): the run's rail on the kept face left it; the piece runs on
        // to the run's own limit there, until both rails leave their faces as the run's did,
        // for the end faces round the vertex to cut
        Toward::End if matches!(kept_end, Some(TraceEnd::Boundary { .. })) => {
            run.lims.get(at.end).copied()
        }
        _ => None,
    };
    let free = at.to == Toward::End && matches!(kept_end, Some(TraceEnd::Boundary { .. }));
    let Some(limit) = limit else {
        return Ok(None);
    };
    let join = (at.to == Toward::Join).then_some(at.vertex);
    let dir = if at.end == 1 { 1.0 } else { -1.0 };
    if !((limit - at.t) * dir > 0.0) {
        return Ok(None);
    }

    // the run's ball at the crossing, from its own rails' points there
    let own = run.blend();
    let [r0, r1] = own.supports();
    budget.charge(1)?;
    let Ok(before) = own.station_from(at.t, [r0.rail().point(at.t), r1.rail().point(at.t)]) else {
        return Ok(None);
    };
    // the seeds: the shared face's foot as it is, the seam foot found on the round
    let round = body.face(at.onto).ok_or(TraceError::NoFoot {
        edge: e,
        face: at.onto,
    })?;
    if !round.is_region_proved() {
        return Err(TraceError::RegionUnproved { face: at.onto });
    }
    budget.charge(1)?;
    let seam_foot = *pick(&before.feet(), swap);
    let Ok(inv) = round.surface().invert(seam_foot, None, None, budget, stop) else {
        return Ok(None);
    };
    let kept_uv = *pick(&before.uv(), keep);
    let seeds = if keep == 0 {
        [kept_uv, inv.foot().at]
    } else {
        [inv.foot().at, kept_uv]
    };
    let kept_s = pick(own.supports(), keep);
    let round_s = Support::new(
        Arc::new(round.surface().clone()),
        side,
        placeholder(*pick(&seeds, swap))?,
    );
    let kept_s = Support::new(
        kept_s.shared().clone(),
        kept_s.side(),
        placeholder(kept_uv)?,
    );
    let pair = if keep == 0 {
        [kept_s, round_s]
    } else {
        [round_s, kept_s]
    };
    let blend = Blend::new(pair, own.spine().clone(), size, own.section())
        .map_err(|cause| TraceError::Blend { cause })?;
    let tracer = Tracer {
        body,
        edge: e,
        faces,
        blend,
        edge_t,
        tol,
        scale,
        vanish: [None, None],
        zeros: [None, None],
        runs_out: [false; 2],
        unrolled: [None, None],
        swapped: [None, None],
        sampled: run.sampled(),
        entry: None,
        past: [false, false],
    };

    // the first station: the same ball as the run's (the round is tangent to the face it
    // leaves along the seam, so the ball touching both there is one ball), within the
    // tolerance and the two stations' bounds
    budget.charge(1)?;
    let Ok(first) = tracer.blend.station_from(at.t, seeds) else {
        return Ok(None);
    };
    let near = tol + before.bound() + first.bound();
    let same = (first.centre() - before.centre()).length() <= near
        && first
            .feet()
            .iter()
            .zip(before.feet())
            .all(|(p, q)| (*p - q).length() <= near);
    if !same {
        return Ok(None);
    }
    for (k, face) in faces.iter().enumerate() {
        let surface = tracer.face(k)?.surface();
        let uv = *pick(&first.uv(), k);
        let offset = *pick(&first.offsets(), k);
        let kk = curvature_toward(surface, uv, first.centre() - *pick(&first.feet(), k));
        if 1.0 - offset * kk < -FOCAL {
            return Err(TraceError::TooTight {
                edge: e,
                face: *face,
                offset,
                fits: 1.0 / kk,
            });
        }
        // the rolled-on foot is the run's at its certified crossing, on the seam: it may read
        // just off the round there, and the march decides whether it runs on onto it
        if k != swap && tracer.point_side(k, uv)? == UvSide::Outside {
            return Ok(None);
        }
    }
    budget.charge(1)?;
    let k0 = tracer
        .blend
        .rail_knot(&first, Approach::Above)
        .map_err(|cause| TraceError::Rail { edge: e, cause })?;
    let leg = tracer.march(&k0, dir, limit, join, budget, stop)?;
    // the kept rail reaches the join (or the End's plane) on its face; the rolled-on rail
    // does too (a whole piece), or leaves its face first (a piece that rolls on again, row
    // BL16u)
    // at a free end both rails leave their faces before the limit instead
    let left = leg.exits.iter().all(Option::is_some);
    let reached = leg.reached == limit && pick(&leg.exits, keep).is_none();
    if leg.out || (if free { !left } else { !reached }) {
        return Ok(None);
    }
    let exit = *pick(&leg.exits, swap);
    let mut spans: Vec<RailSpan> = leg.spans;
    let mut joints = leg.joints;
    if dir < 0.0 {
        spans.reverse();
        joints.reverse();
    }
    let lo_hi = |stop_at: f64| {
        if dir > 0.0 {
            [at.t, stop_at]
        } else {
            [stop_at, at.t]
        }
    };
    let mut rails = [lo_hi(limit); 2];
    let mut ends = [[TraceEnd::RunsOut { t: at.t }; 2]; 2];
    for (j, end) in ends.iter_mut().enumerate() {
        if let Some(slot) = end.get_mut(at.end) {
            *slot = match (leg.exits.get(j).copied().flatten(), at.to) {
                (Some(bracket), _) if j == swap || free => TraceEnd::Boundary { bracket },
                (_, Toward::Join) => TraceEnd::Join { vertex: at.vertex },
                (_, Toward::End) => TraceEnd::RunsOut { t: limit },
            };
        }
    }
    for (j, r) in rails.iter_mut().enumerate() {
        if let Some(bracket) = leg.exits.get(j).copied().flatten()
            && (j == swap || free)
        {
            *r = lo_hi(bracket[1]);
        }
    }
    let mut curves = Vec::with_capacity(2);
    for (j, seed) in seeds.iter().enumerate() {
        curves.push(match rail_curve(&spans, j) {
            Some(c) => c,
            None => placeholder(*seed)?,
        });
    }
    let [c0, c1] =
        <[Curve2; 2]>::try_from(curves).map_err(|_| TraceError::NotTwoFaces { edge: e })?;
    let [p0, p1] = tracer.blend.supports();
    let blend = Blend::new(
        [
            Support::new(p0.shared().clone(), p0.side(), c0),
            Support::new(p1.shared().clone(), p1.side(), c1),
        ],
        own.spine().clone(),
        size,
        own.section(),
    )
    .map_err(|cause| TraceError::Blend { cause })?;
    let exact = blend.exact();
    Ok(Some(Marched {
        run: Run {
            edge: e,
            faces,
            blend,
            spans,
            joints,
            rails,
            ends,
            exact,
            closed: None,
            closes: [None, None],
            past: [false; 2],
            sampled: tracer.sampled,
            // a roll-on piece runs from its seam to its target: nothing past either
            lims: lo_hi(limit),
            tol,
            swapped: [None; 2],
            stalls: [None; 2],
        },
        whole: free || exit.is_none(),
    }))
}

/// The most pieces one roll-on is chained through (row `BL16u`): each crosses one more
/// smooth seam before the join. The corpus chains two; a chain past this is refused.
const MOST_PIECES: usize = 8;

/// A chained roll-on (row `BL16u`): the pieces past run `k`'s smooth crossing `at` (over the
/// seam `boundary`), each but the last rolling on again across the next smooth seam of its
/// face before the join, with the crossing and seam each starts at; and the run of the
/// chain's other link at the join the last piece's section is on. `None` where it is not
/// such a roll-on: a piece is not built ([`march_piece`]), leaves its face otherwise than
/// across a smooth seam, or the last piece's faces are not a link's at the join.
///
/// # Errors
///
/// The march's own, the crossing's ([`crate::leaves`]), the budget's and the stop's.
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
pub(crate) fn chained(
    body: &Brep,
    runs: &[Run],
    k: usize,
    at: Crossing,
    boundary: EdgeId,
    tol: f64,
    scale: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Vec<(Crossing, EdgeId, Run)>, usize)>, TraceError> {
    let Some(first) = runs.get(k) else {
        return Ok(None);
    };
    let mut pieces: Vec<(Crossing, EdgeId, Run)> = Vec::new();
    let (mut at, mut boundary) = (at, boundary);
    for _ in 0..MOST_PIECES {
        let cur = pieces.last().map_or(first, |p| &p.2);
        let swap = at.rail;
        let from = *pick(&cur.faces(), swap);
        let Some(own) = cur.blend().supports().get(swap).map(Support::side) else {
            return Ok(None);
        };
        let Some(side) = side_across(body, boundary, from, at.onto, own, budget, stop)? else {
            return Ok(None);
        };
        let Some(m) = march_piece(
            body,
            cur,
            cur.blend().size(),
            at,
            swap,
            side,
            tol,
            scale,
            budget,
            stop,
        )?
        else {
            return Ok(None);
        };
        if m.whole {
            let faces = m.run.faces();
            let next = runs.iter().enumerate().position(|(i, r)| {
                i != k
                    && r.edge() != first.edge()
                    && r.faces() == faces
                    && body
                        .edge(r.edge())
                        .is_some_and(|x| x.ends().contains(&at.vertex))
            });
            pieces.push((at, boundary, m.run));
            return Ok(next.map(|n| (pieces, n)));
        }
        // the rolled-on rail leaves its face before the join: across a smooth seam, it
        // rolls on again from there
        let leaves = match crate::leave::leaves_in(body, &m.run, true, [false; 2], budget, stop) {
            Ok(ls) => ls,
            Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(e),
            Err(_) => return Ok(None),
        };
        let Some(l) = leaves
            .iter()
            .find(|l| l.rail() == swap && l.end() == at.end && l.smooth())
        else {
            return Ok(None);
        };
        let [a, b] = l.t();
        let next_at = Crossing {
            t: 0.5 * (a + b),
            end: at.end,
            vertex: at.vertex,
            onto: l.onto(),
            rail: swap,
            to: at.to,
        };
        pieces.push((at, boundary, m.run));
        (at, boundary) = (next_at, l.edge());
    }
    Ok(None)
}

/// The piece of `run` past its smooth crossing `at` (over the seam `boundary`) toward its own
/// end ([`Toward::End`], row `PF1002`): its rail on the face it keeps continues `run`'s, and
/// the crossing rail runs on `at.onto` from the seam on the support across it, both marched
/// as far as `run`'s kept rail ran on there. `None` where it is not such a piece
/// ([`march_piece`]) or a rail leaves its face before then.
///
/// # Errors
///
/// As [`piece`].
#[allow(clippy::too_many_arguments)]
pub(crate) fn to_end(
    body: &Brep,
    run: &Run,
    at: Crossing,
    boundary: EdgeId,
    tol: f64,
    scale: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Run>, TraceError> {
    if at.to != Toward::End {
        return Ok(None);
    }
    let swap = at.rail;
    let from = *pick(&run.faces(), swap);
    let Some(own) = run.blend().supports().get(swap).map(Support::side) else {
        return Ok(None);
    };
    let Some(side) = side_across(body, boundary, from, at.onto, own, budget, stop)? else {
        return Ok(None);
    };
    let size = run.blend().size();
    match march_piece(body, run, size, at, swap, side, tol, scale, budget, stop)? {
        Some(p) if p.whole => Ok(Some(p.run)),
        _ => Ok(None),
    }
}

/// The run of the chain's other link at `at.vertex` that lies on `at.onto`, the one
/// `runs[k]`'s piece past `at` rolls on to ([`piece`]); `None` where there is none. No
/// marching: the piece itself is traced only when the chain's own faces are built.
pub(crate) fn next_of(body: &Brep, runs: &[Run], k: usize, at: Crossing) -> Option<usize> {
    let run = runs.get(k)?;
    runs.iter().enumerate().position(|(i, r)| {
        i != k
            && r.edge() != run.edge()
            && r.faces().contains(&at.onto)
            && body
                .edge(r.edge())
                .is_some_and(|x| x.ends().contains(&at.vertex))
    })
}

/// Whether the roll-on of `runs[k]` past `at` has no piece (row `PF1029`, ruling 12-05):
/// `runs[next]`, the link it rolls on to, already joins at the crossing itself, its rails'
/// feet at the join `at.vertex` within `tol` of `runs[k]`'s at the crossing (the ball there
/// touching both runs' faces). The ground the piece would roll over is that link's own.
pub(crate) fn joins_at_crossing(
    runs: &[Run],
    k: usize,
    next: usize,
    at: Crossing,
    tol: f64,
) -> bool {
    let (Some(run), Some(nx)) = (runs.get(k), runs.get(next)) else {
        return false;
    };
    let join = TraceEnd::Join { vertex: at.vertex };
    let Some(e) = (0..2).find(|&e| nx.ends().iter().all(|r| r.get(e) == Some(&join))) else {
        return false;
    };
    let foot = |s: &Support, t: f64| s.shared().point(s.rail().point(t));
    let [r0, r1] = run.blend().supports();
    let here = [foot(r0, at.t), foot(r1, at.t)];
    let [n0, n1] = nx.blend().supports();
    let [[a0, a1], [b0, b1]] = nx.rails();
    let (ta, tb) = if e == 0 { (a0, b0) } else { (a1, b1) };
    let there = [foot(n0, ta), foot(n1, tb)];
    let near = |i: usize, j: usize| matches!((here.get(i), there.get(j)), (Some(p), Some(q)) if (*p - *q).length() <= tol);
    (near(0, 0) && near(1, 1)) || (near(0, 1) && near(1, 0))
}

/// Slot `j` of a pair: the first for 0, else the second.
fn pick<T>(pair: &[T; 2], j: usize) -> &T {
    let [a, b] = pair;
    if j == 0 { a } else { b }
}
