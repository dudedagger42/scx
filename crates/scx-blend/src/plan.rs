// Written for solidcorex. Apache-2.0.
//! The plan (row `BL8a`; research 80 §4.5): a read of `&Brep` that says, before anything is
//! built, which chains the asked edges form, how each is traced, where its rails leave their
//! faces, and what happens at every vertex a blend reaches. It is the only step of a blend
//! that may say no; it holds no session state and writes nothing.
//!
//! | pin (`fillet_executive/`) | here |
//! |---|---|
//! | `filleted_vertices`: vertices in the order the solvers load, `create_fillet_corners_*` in that order | [`Plan::corners`]: each vertex once, in the order the chains reach it |
//! | `process_smooth_edge_sequences` / `collect_tangent_edge_sequence`: walk back, then on, through the corners' tangent solvers | the chains: asked edges linked where exactly two meet, tangentially, of one convexity and one ask's size and section; walked back from the first asked edge, then on |
//! | `FilletCorner::create_noting_roll_overs`: a switch on the edge uses at a vertex, `Option<FilletCorner>` with `None` for "not implemented" | [`CornerKind`]: the event read from the vertex's geometry, total; which builder takes it is row `BL9`'s `classify` |
//! | `overflow_first`, `OVERFLOW_GOES_FIRST`: rounds that overflow built first on a copy | [`Overflow`]: each rail that leaves its face away from its corner, from the `Leave` records; the build order is row `BL16`'s |
//!
//! **Chains.** An asked edge is linked to another at a vertex where they are the only asked
//! edges, run on into each other without turning ([`crate::Chain::new`]'s test), are of one
//! convexity and were asked with the same size and section. Nothing is propagated to edges not
//! asked: the app's tangent-chain query is row `BL18`'s. A chain starts at the first asked edge
//! (in the order of the asks, then of each ask's edges) not yet in a chain, walked back to its
//! start and then on; chains are in that order.
//!
//! **Convexity** of an edge is the knife-edge rule's side of each face ([`crate::sides`], at
//! the edge's middle) against the side of that face its material is on: convex where the ball
//! lies in the material on both faces, concave where it lies in it on neither.
//!
//! **Corners.** At each vertex an asked edge ends, `n` asked edges meet (a closed edge once)
//! among others not asked:
//!
//! - `n = 1`, the edge closed: the chain closes on itself, a [`CornerKind::Join`].
//! - `n = 1`, open: an [`CornerKind::End`]: [`EndKind::AtSmooth`] where the edge runs on
//!   without turning into an edge not asked of its convexity, along a face of both (a fact of
//!   the body, so first),
//!   else [`EndKind::RunsOut`] where a rail runs out there, else [`EndKind::OnEndFace`].
//! - `n = 2`: linked, a [`CornerKind::Join`]; of opposite convexity, [`CornerKind::Mixed`]; of
//!   one convexity running on into each other but asked with different sizes or sections,
//!   [`JoinKind::Unequal`]; else a [`CornerKind::Turn`]. Edges running on into each other are
//!   neither linked nor unequal, but turn, where the one other edge there is sharp.
//! - `n >= 3`: a [`CornerKind::Meet`], with the convexity they share if they do.
//!
//! A join is [`JoinKind::Plain`] where every edge not asked there is smooth (its faces
//! continue each other), and [`JoinKind::Cliff`] where one is sharp.
//!
//! **Overflow.** A rail that leaves its face onto a face that does not hold the vertex at that
//! end of its edge leaves before its corner: an [`Overflow::Leaves`]. A rail whose first foot
//! is off its face ([`TraceError::StartsOutside`]) is an [`Overflow::Off`], and its chain has
//! no trace. A run whose leaves cannot be certified (a rail meeting its face's boundary
//! without a clean crossing, as across a smooth edge) is an [`Overflow::Unsettled`]; a smooth
//! edge the ball rolls on past onto a face of the chain's next link is settled, as one of the
//! run's [`Leave`]s ([`onto_links`], row `PF528`).

use core::fmt;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, FaceSide, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::fmath;
use scx_num::units::Length;
use scx_surface::blend::{Section, Side};

use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use crate::chain::{curve_of, read, rolls_on, runs_on};
use crate::trace::{
    Crossing, Toward, roll_on_chained, roll_on_next, trace_on_rims, trace_tried, traced_past,
};
use crate::{Chain, Leave, Run, Size, Trace, TraceEnd, TraceError, sides};

use crate::error::PlanError;

/// Edges to blend with one size and section.
#[derive(Debug, Clone, PartialEq)]
pub struct BlendAsk {
    /// The edges, in any order.
    pub edges: Vec<EdgeId>,
    /// The size: a ball's radius, a chord's width or a chamfer's distances (row BL17).
    pub size: Size,
    /// The cross-section.
    pub section: Section,
}

/// Whether an edge's faces meet at less (convex) or more (concave) than 180 degrees inside
/// the material.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Bend {
    /// The ball lies in the material: the round takes material away.
    Convex,
    /// The ball lies outside it: the round adds material.
    Concave,
}

/// How a chain ends at a vertex.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum EndKind {
    /// On the faces across the vertex (the pin's Nx1 corner).
    OnEndFace,
    /// A rail runs out of its reach there (WR-609; the pin's degenerate corner).
    RunsOut,
    /// The edge runs on without turning into `edge`, not asked, of its convexity, along a face
    /// of both (the pin's `end_at_smooth_vertex`).
    AtSmooth {
        /// The edge run on into.
        edge: EdgeId,
    },
    /// The faces meet tangentially at the vertex: each round run there vanishes, its rails
    /// meeting at the vertex ([`TraceEnd::Vanishes`], research 80 `BL52d`).
    Vanishes,
}

impl fmt::Display for EndKind {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::OnEndFace => "a chain ending on the faces across the vertex",
            Self::RunsOut => "a chain whose rail runs out of its reach",
            Self::AtSmooth { .. } => "a chain ending where its edge runs on smoothly",
            Self::Vanishes => "a chain whose round vanishes where the faces meet tangentially",
        })
    }
}

/// How two rounds of one convexity meet tangentially.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum JoinKind {
    /// Every edge not asked at the vertex is smooth: one section is shared.
    Plain,
    /// An edge not asked at the vertex is sharp: the shared section ends on a cliff.
    Cliff,
    /// The edges run on into each other, but were asked with different sizes or sections:
    /// two chains, not linked.
    Unequal,
}

impl fmt::Display for JoinKind {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Plain => "a plain join of two rounds",
            Self::Cliff => "a join of two rounds ending on a cliff",
            Self::Unequal => "a join of two rounds of unequal sizes",
        })
    }
}

/// What happens at a vertex an asked edge ends at (the module docs).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum CornerKind {
    /// One chain ends.
    End(EndKind),
    /// Two rounds of one convexity run on into each other.
    Join(JoinKind),
    /// Two rounds of one convexity meet at an angle.
    Turn,
    /// A convex and a concave round meet.
    Mixed,
    /// Three or more rounds meet.
    Meet {
        /// Their convexity, where they share one.
        bend: Option<Bend>,
    },
    /// A chain's round runs into a corner cylinder tighter than its ball, bridged by one
    /// patch to the arc's other end (row `PF102`; the `tight` module docs).
    Bridge,
}

impl fmt::Display for CornerKind {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::End(end) => write!(f, "{end}"),
            Self::Join(join) => write!(f, "{join}"),
            Self::Turn => f.write_str("a turn of two rounds"),
            Self::Mixed => f.write_str("a meeting of a convex and a concave round"),
            Self::Meet { .. } => f.write_str("a meeting of three or more rounds"),
            Self::Bridge => f.write_str("a round running into a tighter corner cylinder"),
        }
    }
}

/// The event at one vertex.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Corner {
    vertex: VertexId,
    kind: CornerKind,
    blended: Vec<EdgeId>,
    others: Vec<EdgeId>,
    /// At an [`EndKind::OnEndFace`] end of one round between two end faces (row `BL14h`'s
    /// corner): each support, with whether its side edge at the vertex is the same
    /// ([`same_sides`]).
    sides: Option<[(FaceId, bool); 2]>,
    /// At a closed edge's Join: the seams that lie inside the round's band, taken out of
    /// [`Corner::others`] (the pin's `seams_short_of_rails`, [`crate::short_seam`]).
    short_seams: Vec<crate::short_seam::ShortSeam>,
}

impl Corner {
    /// The vertex.
    #[must_use]
    pub const fn vertex(&self) -> VertexId {
        self.vertex
    }

    /// The event.
    #[must_use]
    pub const fn kind(&self) -> CornerKind {
        self.kind
    }

    /// The asked edges that end at the vertex, in the order they were asked.
    #[must_use]
    pub fn blended(&self) -> &[EdgeId] {
        &self.blended
    }

    /// The vertex's other edges, in the body's order.
    #[must_use]
    pub fn others(&self) -> &[EdgeId] {
        &self.others
    }

    /// The seams at a closed edge's Join that lie inside the round's band and go with it,
    /// not among [`Corner::others`] ([`crate::short_seam`]).
    pub(crate) fn short_seams(&self) -> &[crate::short_seam::ShortSeam] {
        &self.short_seams
    }

    /// Whether the side edge of `support` at an end between two end faces bends as the
    /// round's edge does, a smooth one counting as if it did ([`same_sides`]); `None` at any
    /// other corner, or where that was not read.
    pub(crate) fn same_side(&self, support: FaceId) -> Option<bool> {
        self.sides?
            .iter()
            .find_map(|&(f, same)| (f == support).then_some(same))
    }

    /// Whether both supports' side edges are the same ([`Corner::same_side`]): the round ends
    /// on the cut of both end faces, as the pin's (row `PF982`).
    pub(crate) fn both_sides_same(&self) -> bool {
        self.sides.is_some_and(|s| s.iter().all(|&(_, same)| same))
    }
}

/// A round that leaves its face before its corner.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Overflow {
    /// Rail [`Leave::rail`] of the chain's run `run` leaves its face onto [`Leave::onto`],
    /// which does not hold the vertex at that end of the run's edge.
    Leaves {
        /// The chain's index in [`Plan::chains`].
        chain: usize,
        /// The run's index in the chain's trace.
        run: usize,
        /// Where the rail leaves.
        leave: Leave,
    },
    /// The rail on `face` has its first foot at `edge`'s middle off the face: the round is
    /// wider than the face all across there.
    Off {
        /// The chain's index in [`Plan::chains`].
        chain: usize,
        /// The edge.
        edge: EdgeId,
        /// The face.
        face: FaceId,
    },
    /// The leaves of the chain's run `run` could not be certified: a rail meets its face's
    /// boundary without a clean crossing ([`TraceError::NoCrossing`] or
    /// [`TraceError::Grazing`]), as where a rail runs across a smooth edge onto a tangent
    /// face that no next link of the chain borders ([`onto_links`]). The run's other ends keep
    /// their leaves; settling it is the overflow rows' work.
    Unsettled {
        /// The chain's index in [`Plan::chains`].
        chain: usize,
        /// The run's index in the chain's trace.
        run: usize,
        /// Why the leaves were not certified.
        cause: TraceError,
    },
    /// The section the chain ends on at `vertex` does not lie on its end face: the face's
    /// boundary meets it, or stands in the corner it cuts off (row `PF819`). Not in a
    /// [`Plan`]: found once the ends are solved.
    End {
        /// The chain's index in [`Plan::chains`].
        chain: usize,
        /// The vertex.
        vertex: VertexId,
        /// The end face.
        face: FaceId,
        /// The edge of the end face the section meets; `None` where a whole loop of the face
        /// stands in the corner cut off.
        met: Option<EdgeId>,
    },
}

impl fmt::Display for Overflow {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Leaves { .. } => f.write_str(
                "a rail leaves its face onto a face that does not hold the vertex at the end of the run",
            ),
            Self::Off { .. } => f.write_str(
                "the round is wider than its face all across the first foot of the rail",
            ),
            Self::Unsettled { cause, .. } => {
                write!(f, "the leaves of a run are not certified: {cause}")
            }
            Self::End { .. } => {
                f.write_str("the section a blend ends on does not lie on its end face")
            }
        }
    }
}

/// One chain of the plan: the asked edges in order, the ask they came from, their convexity,
/// and the trace with its leaves.
#[derive(Debug, Clone, PartialEq)]
pub struct Planned {
    chain: Chain,
    ask: usize,
    bend: Bend,
    trace: Option<Trace>,
    leaves: Vec<Vec<Leave>>,
    seams: Vec<Seam>,
    /// Runs that end at a smooth crossing where the next link already joins (row `PF1029`):
    /// the run's index and the crossing, its section the join's; no piece rolls on from it.
    joined: Vec<(usize, Crossing)>,
    rolled: Vec<Run>,
    past_end: Option<PastEnd>,
    /// The leaves of each of `rolled` that runs to a free end (row `PF953`), where its rails
    /// leave their faces for the end faces' cut; none for the others.
    rolled_leaves: Vec<Vec<Leave>>,
}

/// An end of a run at a smooth crossing ([`Planned::seam_ends`]): the join vertex, the
/// crossing's spine parameter, and whether the next link joins there itself (row `PF1029`,
/// no piece: the end is the chain's join, on the crossing's section).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct SeamEnd {
    pub(crate) vertex: VertexId,
    pub(crate) t: f64,
    pub(crate) joined: bool,
}

/// Where a run rolls on across a smooth seam (row `BL47b`): run `run` ends at the crossing
/// `at`, and the piece (face `piece`, after the chain's runs) goes on from there to the join
/// on run `next`'s supports, or (no `next`, [`Toward::End`], row `PF1002`) to the run's own
/// end past the vertex, where the chain ends. The two share the section at the crossing. The piece is traced
/// with the chain's faces ([`crate::faces`]), after the runs', so a chain refused at one of
/// its own faces never traces it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Seam {
    pub(crate) run: usize,
    pub(crate) next: Option<usize>,
    pub(crate) piece: usize,
    pub(crate) at: Crossing,
    pub(crate) boundary: EdgeId,
    pub(crate) scale: f64,
    /// A chained roll-on's piece (row `BL16u`), traced with the plan to find where it rolls
    /// on again: its index in the chain's [`Planned::rolled`].
    pub(crate) traced: Option<usize>,
}

impl Planned {
    /// The chain.
    #[must_use]
    pub const fn chain(&self) -> &Chain {
        &self.chain
    }

    /// The index of the ask its edges came from.
    #[must_use]
    pub const fn ask(&self) -> usize {
        self.ask
    }

    /// The convexity of its edges.
    #[must_use]
    pub const fn bend(&self) -> Bend {
        self.bend
    }

    /// The trace; none where the round is off a face from the start ([`Overflow::Off`]).
    #[must_use]
    pub const fn trace(&self) -> Option<&Trace> {
        self.trace.as_ref()
    }

    /// Where each run's rails leave their faces, one list per run of the trace.
    #[must_use]
    pub fn leaves(&self) -> &[Vec<Leave>] {
        &self.leaves
    }

    /// Row `PF997`: the chain's end link traced past the chain's end, both its rails on their
    /// supports continued, where the run before it leaves across its supports' side edges at
    /// that end.
    pub(crate) const fn past_end(&self) -> Option<PastEnd> {
        self.past_end
    }

    /// Each end of run `i` that is a roll-on's section at a smooth seam (row `BL47b`): the
    /// join vertex it is made at and the crossing's spine parameter.
    pub(crate) fn seam_ends(&self, i: usize) -> [Option<SeamEnd>; 2] {
        let mut out = [None; 2];
        for s in &self.seams {
            let end = match i {
                _ if i == s.run => s.at.end,
                _ if i == s.piece => 1 - s.at.end,
                _ => continue,
            };
            if let Some(slot) = out.get_mut(end) {
                *slot = Some(SeamEnd {
                    vertex: s.at.vertex,
                    t: s.at.t,
                    joined: false,
                });
            }
        }
        for (run, at) in &self.joined {
            if *run == i
                && let Some(slot) = out.get_mut(at.end)
            {
                *slot = Some(SeamEnd {
                    vertex: at.vertex,
                    t: at.t,
                    joined: true,
                });
            }
        }
        out
    }

    /// The chain's roll-ons past smooth seams (row `BL47b`).
    pub(crate) fn seams(&self) -> &[Seam] {
        &self.seams
    }

    /// The run of `e` that ends at `v`, and the seam it rolled on over to get there: a
    /// roll-on's piece to the run's own end there ([`Toward::End`], row `PF1002`), else the
    /// chain's run of `e`, with none.
    pub(crate) fn run_ending(&self, e: EdgeId, v: VertexId) -> Option<(&Run, Option<EdgeId>)> {
        for s in &self.seams {
            if s.next.is_none()
                && s.at.vertex == v
                && let Some(r) = s.traced.and_then(|i| self.rolled.get(i))
                && r.edge() == e
            {
                return Some((r, Some(s.boundary)));
            }
        }
        let run = self.trace()?.runs().iter().find(|r| r.edge() == e)?;
        Some((run, None))
    }

    /// The pieces of chained roll-ons (row `BL16u`), traced with the plan.
    pub(crate) fn rolled(&self) -> &[Run] {
        &self.rolled
    }

    /// The seam a roll-on piece crossed to the free end at `v` (row `PF953`): the split of
    /// the support it rolled on over.
    pub(crate) fn free_seam_at(&self, v: VertexId) -> Option<EdgeId> {
        self.seams
            .iter()
            .find(|s| {
                s.next.is_none()
                    && s.at.vertex == v
                    && s.traced.is_some_and(|i| !self.rolled_leaves(i).is_empty())
            })
            .map(|s| s.boundary)
    }

    /// The leaves of roll-on piece `i` of [`Self::rolled`] (row `PF953`), none where it does
    /// not run to a free end.
    pub(crate) fn rolled_leaves(&self, i: usize) -> &[Leave] {
        self.rolled_leaves.get(i).map_or(&[][..], Vec::as_slice)
    }
}

/// The edge at `vertex`, traced by no run of `runs`, that `edge` runs on into smoothly
/// ([`runs_on`]), if any.
fn unasked_run_on(
    body: &Brep,
    runs: &[Run],
    edge: EdgeId,
    vertex: VertexId,
) -> Result<Option<EdgeId>, TraceError> {
    let Some(v) = body.vertex(vertex) else {
        return Ok(None);
    };
    for e in v.edges() {
        let n = e.id();
        if n == edge || runs.iter().any(|r| r.edge() == n) {
            continue;
        }
        if runs_on(body, edge, n, vertex)? {
            return Ok(Some(n));
        }
    }
    Ok(None)
}

/// The roll-on past the smooth leave `l` of run `k` of `t` (row `BL47b`) toward `to`: its
/// seam, its piece to be face `piece`, else [`TraceError::RollOn`] by name where no link of the chain
/// runs on from the join on the face across the seam. Where none does but the piece rolls
/// on again across the next smooth seam of its face (row `BL16u`, [`crate::trace`]'s
/// chained roll-on), one seam for each piece, the pieces traced into `rolled`.
#[allow(clippy::too_many_arguments)]
fn roll_on(
    body: &Brep,
    t: &Trace,
    k: usize,
    l: &Leave,
    piece: usize,
    scale: f64,
    tol: f64,
    chain_on: bool,
    to_end: Option<Run>,
    tried: &mut bool,
    rolled: &mut Vec<Run>,
    joined: &mut Vec<(usize, Crossing)>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Seam>, TraceError> {
    let refused = |edge| TraceError::RollOn {
        edge,
        boundary: l.edge(),
        face: l.onto(),
    };
    let edge = t
        .runs()
        .get(k)
        .map(Run::edge)
        .ok_or(TraceError::EmptyChain)?;
    let ends = body.edge(edge).ok_or(TraceError::NoEdge { edge })?.ends();
    let vertex = *ends.get(l.end()).ok_or_else(|| refused(edge))?;
    let [a, b] = l.t();
    let to = if to_end.is_some() {
        Toward::End
    } else {
        Toward::Join
    };
    let at = Crossing {
        t: 0.5 * (a + b),
        end: l.end(),
        vertex,
        onto: l.onto(),
        rail: l.rail(),
        to,
    };
    // a piece to the run's own end, traced with the plan ([`onto_ends`]): its cap is cut on it
    if let Some(traced) = to_end {
        rolled.push(traced);
        return Ok(vec![Seam {
            run: k,
            next: None,
            piece,
            at,
            boundary: l.edge(),
            scale,
            traced: Some(rolled.len() - 1),
        }]);
    }
    if let Some(next) = roll_on_next(body, t.runs(), k, at) {
        // the next link already joins at the crossing (row PF1029, ruling 12-05): the run
        // ends there, on the join's section, and no piece rolls over ground the link covers
        if crate::trace::roll_on_joins_at_crossing(t.runs(), k, next, at, tol) {
            joined.push((k, at));
            return Ok(Vec::new());
        }
        return Ok(vec![Seam {
            run: k,
            next: Some(next),
            piece,
            at,
            boundary: l.edge(),
            scale,
            traced: None,
        }]);
    }
    // a piece not built where the chain's edge runs on smoothly past the crossing's vertex
    // into an edge no run traces: the ball would run on along it, which no ask names (1207)
    let unbuilt = |edge| match unasked_run_on(body, t.runs(), edge, vertex) {
        Ok(Some(next)) => TraceError::ContinuesTangentially {
            edge,
            boundary: l.edge(),
            next,
        },
        Ok(None) => refused(edge),
        Err(e) => e,
    };
    if !chain_on {
        return Err(unbuilt(edge));
    }
    *tried = true;
    let (pieces, next) =
        roll_on_chained(body, t.runs(), k, at, l.edge(), tol, scale, budget, stop)?
            .ok_or_else(|| unbuilt(edge))?;
    let mut seams = Vec::with_capacity(pieces.len());
    let mut from = k;
    for (i, (at, boundary, run)) in pieces.into_iter().enumerate() {
        seams.push(Seam {
            run: from,
            next: Some(next),
            piece: piece + i,
            at,
            boundary,
            scale,
            traced: Some(rolled.len()),
        });
        rolled.push(run);
        from = piece + i;
    }
    Ok(seams)
}

/// The crossings of smooth seams read at the ends of run `k` of `t` that are in `open`, where
/// every such end meets no other link (row `PF1002`): the chain ends there, and the rail with
/// no crossing left its face across a seam it rolls on over before the end's cap (the pin's
/// `ProcessRollOver` past a tangent edge, traced again to the End), or across a split of its
/// support at a free end the pin merges ([`free_end_at`], row `PF953`). One smooth crossing
/// for each rail with none, with its piece traced to the end ([`Toward::End`]); a rollover the
/// march cannot build is refused by name ([`TraceError::RollOn`]). The others' ends are not
/// read.
#[allow(clippy::too_many_arguments)]
fn onto_ends(
    body: &Brep,
    ask: usize,
    t: &Trace,
    k: usize,
    bridged: [bool; 2],
    open: [bool; 2],
    read: &[Leave],
    (tol, scale): (f64, f64),
    bend_of: &BTreeMap<EdgeId, Bend>,
    rims: &crate::closed::Rims<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(Leave, Run)>, PlanError> {
    let Some(run) = t.runs().get(k) else {
        return Ok(Vec::new());
    };
    let vertices = ends(body, run.edge())?;
    for (v, open) in vertices.into_iter().zip(open) {
        if !open {
            continue;
        }
        for (j, other) in t.runs().iter().enumerate() {
            if j != k && ends(body, other.edge())?.contains(&v) {
                return Ok(Vec::new());
            }
        }
    }
    // only an open end that is an End at a smooth vertex is read again: elsewhere no rail
    // rolls on toward the run's end, and the run stays unsettled without the read
    // (or, row PF953, a free end the pin merges, where a rail rolls on over its support's split)
    let mut smooth = [false, false];
    let mut free = [false, false];
    for (end, (&v, &o)) in vertices.iter().zip(&open).enumerate() {
        if !o || bridged.get(end).copied().unwrap_or(false) {
            continue;
        }
        let at_smooth = rims.rolls_to_end(run.edge(), v);
        let at_free = free_end_at(body, run, v, scale, bend_of, budget, stop)?;
        if let (Some(s), Some(f)) = (smooth.get_mut(end), free.get_mut(end)) {
            (*s, *f) = (at_smooth, at_free);
        }
    }
    let skip = [0, 1].map(|end| smooth.get(end) != Some(&true) && free.get(end) != Some(&true));
    if skip == [true, true] {
        return Ok(Vec::new());
    }
    let ls = match crate::leave::leaves_in(body, run, true, skip, budget, stop) {
        Ok(ls) => ls,
        Err(TraceError::Exhausted(e)) => return Err(PlanError::Exhausted(e)),
        Err(TraceError::Stopped) => return Err(PlanError::Stopped),
        Err(_) => return Ok(Vec::new()),
    };
    let mut more = Vec::new();
    // the rails that leave their faces exactly at an End's plane (the pin's
    // #2406 bottom End): the cap cuts them where they reach their seam, nothing rolls on
    let mut capped = Vec::new();
    for l in ls {
        if l.smooth()
            && smooth.get(l.end()) == Some(&true)
            && let Some(&v) = vertices.get(l.end())
            && at_cap(body, run, v, &l)
        {
            capped.push((l.end(), l.rail()));
        }
        let fresh = l.smooth()
            && skip.get(l.end()) == Some(&false)
            && !read
                .iter()
                .any(|r| r.rail() == l.rail() && r.end() == l.end());
        let rolls = |end: usize, gate: &[bool; 2]| gate.get(end) == Some(&true);
        if fresh
            && let Some(&v) = vertices.get(l.end())
            && ((rolls(l.end(), &smooth) && before_cap(body, run, v, &l))
                || (rolls(l.end(), &free) && splits(body, run, v, &l)))
        {
            more.push(l);
        }
    }
    // each rail that left its face at an open end crossed: read before or here
    let crossed = |end: usize, rail: usize| {
        read.iter()
            .chain(&more)
            .any(|l| l.end() == end && l.rail() == rail)
            || capped.contains(&(end, rail))
    };
    let left = |end: usize, rail: usize| {
        run.ends()
            .get(rail)
            .and_then(|e| e.get(end))
            .is_some_and(|e| matches!(e, TraceEnd::Boundary { .. }))
    };
    let whole = !more.is_empty()
        && (0..2).all(|end| {
            open.get(end) != Some(&true) || (0..2).all(|r| !left(end, r) || crossed(end, r))
        });
    if !whole {
        return Ok(Vec::new());
    }
    let mut out = Vec::with_capacity(more.len());
    for l in more {
        let Some(&vertex) = vertices.get(l.end()) else {
            return Ok(Vec::new());
        };
        let [a, b] = l.t();
        let at = Crossing {
            t: 0.5 * (a + b),
            end: l.end(),
            vertex,
            onto: l.onto(),
            rail: l.rail(),
            to: Toward::End,
        };
        // the gate above holds: the ball rolls on over the seam, and a piece the march does
        // not build is refused by name, as a join's is
        let refused = TraceError::RollOn {
            edge: run.edge(),
            boundary: l.edge(),
            face: l.onto(),
        };
        let piece = crate::trace::roll_on_to_end(body, run, at, l.edge(), tol, scale, budget, stop)
            .and_then(|p| p.ok_or(refused))
            .map_err(|cause| PlanError::trace(ask, cause))?;
        out.push((l, piece));
    }
    Ok(out)
}

/// Row `PF953`: whether the chain of the round of `run` ends at `v` as a free end the pin
/// merges: no other asked edge there, an edge at `v` splits one of the round's supports (its
/// two faces on one surface), and the pin's corner reading gives the global merge
/// ([`EndSides::merges`]): the round is cut by the faces round the vertex, the split's face
/// among them being the support a rail rolls on to ([`splits`]). The structural tests come
/// before the corner's reading.
#[allow(clippy::too_many_arguments)]
fn free_end_at(
    body: &Brep,
    run: &Run,
    v: VertexId,
    size: f64,
    bend_of: &BTreeMap<EdgeId, Bend>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    let e = run.edge();
    let Some(&mine) = bend_of.get(&e) else {
        return Ok(false);
    };
    let others = others_at(body, v, &[e])?;
    let support = |x: EdgeId| {
        body.edge(x)
            .is_some_and(|g| g.fins().any(|fin| run.faces().contains(&fin.face)))
    };
    let split = others.iter().any(|&o| one_surface(body, o) && support(o));
    if !split || others.iter().any(|o| bend_of.contains_key(o)) {
        return Ok(false);
    }
    Ok(same_sides(body, v, e, &others, mine, size, budget, stop)?.is_some_and(|s| s.merges))
}

/// Row `PF953`: whether the smooth crossing `l` of a rail of `run`, at an end
/// [`free_end_at`] holds for, is its roll-on to that free end at `v`: the seam crossed is an
/// edge at `v` that splits the rail's support, the face across on the support's own surface.
fn splits(body: &Brep, run: &Run, v: VertexId, l: &Leave) -> bool {
    let at_v = body.edge(l.edge()).is_some_and(|g| g.ends().contains(&v));
    let surface = |f: FaceId| body.face(f).map(scx_brep::Face::surface);
    let own = run.faces().get(l.rail()).copied();
    at_v && own.is_some_and(|f| surface(f) == surface(l.onto())) && one_surface(body, l.edge())
}

/// Whether the smooth crossing `l` of a rail of `run` is the pin's rollover before an End at
/// the smooth vertex `v` (`end_past_tangent_edge`, `end_awaits_rollover`), an end
/// [`at_smooth_end`] holds for: the seam crossed is an edge at `v` between two surfaces, and
/// the crossing lies short of the End's plane through `v` square to the edge, so the rail
/// leaves its support's surface before the cap would cut it.
fn before_cap(body: &Brep, run: &Run, v: VertexId, l: &Leave) -> bool {
    let at_v = |x: EdgeId| body.edge(x).is_some_and(|g| g.ends().contains(&v));
    if !at_v(l.edge()) {
        return false;
    }
    // a seam of one surface (a cylinder in two faces) is no rollover: the rail runs on along
    // the surface it is on, and the cap cuts it there
    let from = run.faces().get(l.rail()).and_then(|&f| body.face(f));
    if from.is_some_and(|f| {
        body.face(l.onto())
            .is_some_and(|g| g.surface() == f.surface())
    }) {
        return false;
    }
    ahead_of_cap(body, run, v, l).is_some_and(|ahead| ahead > body.resolution().approx().mm())
}

/// Whether the smooth crossing `l` of a rail of `run` lies on the End's plane at the smooth
/// vertex `v`, within the approximation tolerance: the rail reaches the seam,
/// an edge at `v`, just where the cap cuts the round (the pin's #2406 plate, whose middle
/// edge's bottom End is the plane of the front round's seam with the front face). The cap
/// ends the rail there; it does not roll on.
fn at_cap(body: &Brep, run: &Run, v: VertexId, l: &Leave) -> bool {
    let at_v = |x: EdgeId| body.edge(x).is_some_and(|g| g.ends().contains(&v));
    at_v(l.edge())
        && ahead_of_cap(body, run, v, l)
            .is_some_and(|ahead| ahead.abs() <= body.resolution().approx().mm())
}

/// How far the crossing `l` of a rail of `run` lies ahead of the End's plane at `v`, square
/// to the edge there, back along the run; `None` without the vertex or the edge's tangent.
fn ahead_of_cap(body: &Brep, run: &Run, v: VertexId, l: &Leave) -> Option<f64> {
    let vertex = body.vertex(v)?;
    // the edge leaving `v` points back along the run
    let into = crate::runout::leaving(body, run.edge(), v)?;
    Some((l.point() - vertex.point()).dot(into))
}

/// Whether the chain of `e` ends at `v` as an End at a smooth vertex, as the corner reads it
/// ([`at_smooth`]): no other asked edge there, and `e` runs on into one that is not asked
/// and stays in the part. A cheap test that `e` runs on smoothly into any edge there comes
/// first.
#[allow(clippy::too_many_arguments)]
fn at_smooth_end(
    body: &Brep,
    e: EdgeId,
    v: VertexId,
    size: f64,
    bend_of: &BTreeMap<EdgeId, Bend>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    let others = others_at(body, v, &[e])?;
    let mut smooth = false;
    for &g in &others {
        smooth |= continues_at(body, e, g, v);
    }
    Ok(smooth
        && !others.iter().any(|o| bend_of.contains_key(o))
        && at_smooth(body, v, e, &others, size, bend_of, budget, stop)?.is_some())
}

/// The leaves of run `k` of `t` with the crossings of smooth seams onto analytic faces read
/// too ([`crate::leave`]'s fences, as [`plan_across_seams`]), where the ball rolls on past
/// each such crossing onto a face of the chain's next link ([`roll_on_next`]); `None` where
/// one of them has no next link, as at an end in `open` (those with a rail no crossing was read
/// for) where the chain ends, or they do not settle (row `PF528`: at an oblique join a rail
/// crosses the smooth edge between its support and the next link's before the links meet, as
/// the pin's `OnExtendEdge` pieces). The run's own trace is kept: only
/// the read of its ends is widened.
fn onto_links(
    body: &Brep,
    t: &Trace,
    k: usize,
    bridged: [bool; 2],
    open: [bool; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Leave>>, PlanError> {
    let Some(run) = t.runs().get(k) else {
        return Ok(None);
    };
    let vertices = ends(body, run.edge())?;
    // an end with no link at its vertex has none to roll on to: nothing is read again
    for (v, open) in vertices.into_iter().zip(open) {
        if !open {
            continue;
        }
        let mut link = false;
        for (j, other) in t.runs().iter().enumerate() {
            link |= j != k && ends(body, other.edge())?.contains(&v);
        }
        if !link {
            return Ok(None);
        }
    }
    let ls = match crate::leave::leaves_in(body, run, true, bridged, budget, stop) {
        Ok(ls) => ls,
        Err(TraceError::Exhausted(e)) => return Err(PlanError::Exhausted(e)),
        Err(TraceError::Stopped) => return Err(PlanError::Stopped),
        Err(_) => return Ok(None),
    };
    let linked = |l: &Leave| {
        let [a, b] = l.t();
        vertices.get(l.end()).is_some_and(|&vertex| {
            let at = Crossing {
                t: 0.5 * (a + b),
                end: l.end(),
                vertex,
                onto: l.onto(),
                rail: l.rail(),
                to: Toward::Join,
            };
            roll_on_next(body, t.runs(), k, at).is_some()
        })
    };
    Ok(ls.iter().filter(|l| l.smooth()).all(linked).then_some(ls))
}

/// The crossings of smooth seams read at the ends of run `k` of `t` that are in `open` and
/// meet another link, where another end in `open` meets none (row `PF973`): there
/// [`onto_links`] reads nothing again, the run ending at a cap beside a tangent edge, yet at
/// the join the rail rolls on past the seam onto the next link's face as there. Only those
/// [`roll_on_next`] takes, and not already in `read`; none for any other run.
#[allow(clippy::too_many_arguments)]
fn joins_read(
    body: &Brep,
    t: &Trace,
    k: usize,
    bridged: [bool; 2],
    open: [bool; 2],
    read: &[Leave],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Leave>, PlanError> {
    let Some(run) = t.runs().get(k) else {
        return Ok(Vec::new());
    };
    let vertices = ends(body, run.edge())?;
    let mut linked = [false; 2];
    for (end, (v, open)) in vertices.into_iter().zip(open).enumerate() {
        if !open {
            continue;
        }
        let mut link = false;
        for (j, other) in t.runs().iter().enumerate() {
            link |= j != k && ends(body, other.edge())?.contains(&v);
        }
        if let Some(l) = linked.get_mut(end) {
            *l = link;
        }
    }
    let unlinked = open.iter().zip(linked).any(|(&o, l)| o && !l);
    if !unlinked || !linked.iter().any(|&l| l) {
        return Ok(Vec::new());
    }
    // only the linked ends are read: the others take nothing
    let skip = [0, 1].map(|end| {
        bridged.get(end).copied().unwrap_or(false) || !linked.get(end).copied().unwrap_or(false)
    });
    let ls = match crate::leave::leaves_in(body, run, true, skip, budget, stop) {
        Ok(ls) => ls,
        Err(TraceError::Exhausted(e)) => return Err(PlanError::Exhausted(e)),
        Err(TraceError::Stopped) => return Err(PlanError::Stopped),
        Err(_) => return Ok(Vec::new()),
    };
    let takes = |l: &Leave| {
        let [a, b] = l.t();
        linked.get(l.end()).copied().unwrap_or(false)
            && l.smooth()
            && !read
                .iter()
                .any(|r| r.rail() == l.rail() && r.end() == l.end())
            && vertices.get(l.end()).is_some_and(|&vertex| {
                let at = Crossing {
                    t: 0.5 * (a + b),
                    end: l.end(),
                    vertex,
                    onto: l.onto(),
                    rail: l.rail(),
                    to: Toward::Join,
                };
                roll_on_next(body, t.runs(), k, at).is_some()
            })
    };
    Ok(ls.into_iter().filter(takes).collect())
}

/// The plan of a blend (the module docs).
#[derive(Debug, Clone, PartialEq)]
pub struct Plan {
    chains: Vec<Planned>,
    corners: Vec<Corner>,
    overflows: Vec<Overflow>,
    /// Row `BL23`: the leaves (chain, run, leave) past their planar end face
    /// ([`past_end_face`]), overflows here, run out in [`plan_run_out`]'s plan.
    beyond: Vec<(usize, usize, Leave)>,
    /// Row `BL16u`: whether a run lies off its edge's own faces (on a smooth neighbour) or a
    /// roll-on rolls on again, which the insert does not take yet.
    neighbours: bool,
    /// Row `PF102`: the arcs bridged, each out of the chains.
    bridges: Vec<crate::tight::Bridge>,
    /// Row `PF80`: the asked edges' sides that roll over onto the face beyond, traced there
    /// ([`crate::tangent_roll`]).
    rolled_over: Vec<crate::tangent_roll::RolledOver>,
    /// Row `PF80`: the sides whose ball is off its face past a smooth far edge onto a face
    /// beyond that does not carry it ([`crate::tangent_roll::Decided::folded`]).
    folded: Vec<crate::tangent_roll::RolledOver>,
}

impl Plan {
    /// Row `BL16u`: whether a run of the plan lies on a smooth neighbour of its edge's face
    /// or a roll-on piece rolls on again; only [`plan_across_seams`] plans either.
    #[must_use]
    pub fn on_neighbours(&self) -> bool {
        self.neighbours
    }

    /// Row `PF102`: the arcs bridged.
    pub(crate) fn bridges(&self) -> &[crate::tight::Bridge] {
        &self.bridges
    }

    /// Row `PF80`: the sides rolled over onto the face beyond.
    pub(crate) fn rolled_over(&self) -> &[crate::tangent_roll::RolledOver] {
        &self.rolled_over
    }

    /// Row `PF80`: the face beyond a smooth far edge of `off` that does not carry the ball of
    /// asked edge `edge` (its offset by the ball folds), where the ball is off `off` there.
    pub(crate) fn folded_onto(&self, edge: EdgeId, off: FaceId) -> Option<FaceId> {
        self.folded
            .iter()
            .find(|r| r.edge == edge && r.off == off)
            .map(|r| r.onto)
    }

    /// The chains, in the order of their first asked edge.
    #[must_use]
    pub fn chains(&self) -> &[Planned] {
        &self.chains
    }

    /// The corners, each vertex once, in the order the chains reach them.
    #[must_use]
    pub fn corners(&self) -> &[Corner] {
        &self.corners
    }

    /// The corner at `vertex`, if an asked edge ends there.
    #[must_use]
    pub fn corner(&self, vertex: VertexId) -> Option<&Corner> {
        self.corners.iter().find(|c| c.vertex == vertex)
    }

    /// The other edges round `vertex` its end faces are read from: the corner's, less a
    /// split of the support a roll-on piece crossed to this free end (row `PF953`), which
    /// bounds the round, not its cut (as [`crate::corner`]'s cap leaves it out at a capped
    /// end, row `PF1002`).
    pub(crate) fn end_others(&self, vertex: VertexId) -> Option<Vec<EdgeId>> {
        let seam = self.chains.iter().find_map(|p| p.free_seam_at(vertex));
        self.corner(vertex).map(|c| {
            c.others()
                .iter()
                .copied()
                .filter(|&x| Some(x) != seam)
                .collect()
        })
    }

    /// The overflows, in chain order and then run order.
    #[must_use]
    pub fn overflows(&self) -> &[Overflow] {
        &self.overflows
    }

    /// Row `BL23`: whether `leave` of run `run` of chain `chain` is past its planar end face,
    /// so [`plan_run_out`] runs it out there.
    pub(crate) fn beyond(&self, chain: usize, run: usize, leave: &Leave) -> bool {
        self.beyond.contains(&(chain, run, *leave))
    }
}

/// An edge not asked at a corner: smooth (its faces continue each other, or it is a seam of
/// one face) or sharp with a convexity.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Character {
    Smooth,
    Sharp(Bend),
}

/// The plan of blending `asks` on `body`, each chain traced to `tolerance` (the module docs).
/// Each work unit is one edge read, or the trace's and the intersector's.
///
/// # Errors
///
/// [`PlanError::NoEdges`] for an ask with no edges, [`PlanError::Twice`] for an edge asked
/// twice, [`PlanError::NoBend`] for an asked edge whose ball lies in the material on one face
/// only, [`PlanError::Read`] where an edge at a corner is not read, [`PlanError::Trace`] where a
/// chain is not formed, traced or left (other than off its face from the start), the budget's
/// and the stop's.
pub fn plan(
    body: &Brep,
    asks: &[BlendAsk],
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Plan, PlanError> {
    plan_ends(
        body, asks, tolerance, budget, stop, false, false, false, None,
    )
    .0
}

/// Row `BL63c`: [`plan`] with each chain off its face from the start ([`Overflow::Off`])
/// traced with [`crate::trace_past`], its rails on that face marched on the face's support
/// continued past it.
pub(crate) fn plan_past(
    body: &Brep,
    asks: &[BlendAsk],
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Plan, PlanError> {
    plan_ends(
        body, asks, tolerance, budget, stop, false, false, true, None,
    )
    .0
}

/// The face [`plan_past`] continues for a chain whose trace starts off `face`: the one its
/// links all border (the crease trim's scope), which need not be the one the first failing
/// link is off; `face` itself where there is no such face.
fn along_the_chain(body: &Brep, chain: &Chain, face: FaceId) -> FaceId {
    let along = |f: FaceId| crate::insert::along_every_link(body, chain, f);
    if along(face) {
        return face;
    }
    let first = chain.links().first().and_then(|l| body.edge(l.edge()));
    first
        .and_then(|e| e.fins().map(|f| f.face).find(|&f| along(f)))
        .unwrap_or(face)
}

/// Row `BL16u`: [`plan`] across smooth seams. Each chain is traced with
/// [`crate::trace_across_seams`]; each run's leaves also read the crossings of a smooth (G1)
/// seam onto an analytic face (a double root of the face's form, read across the seam's
/// fence) and of a cylinder support's ruling; and a roll-on piece that leaves its face across
/// another smooth seam rolls on again ([`Plan::on_neighbours`] says the plan has either). The
/// insert does not splice those yet, so [`crate::blend`] plans with [`plan`], and takes this
/// plan only where [`plan`] leaves a crossing unsettled and this one settles every crossing
/// with neither (row `BL63b`).
///
/// # Errors
///
/// [`plan`]'s.
pub fn plan_across_seams(
    body: &Brep,
    asks: &[BlendAsk],
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Plan, PlanError> {
    plan_ends(
        body, asks, tolerance, budget, stop, false, true, false, None,
    )
    .0
}

/// [`plan_across_seams`] after `before`, [`plan`]'s plan of the same asks: a chain whose
/// trace there is the trace across seams ([`crate::Trace::across_seams`], row `PF22-e`) is
/// not traced again.
pub(crate) fn plan_across_seams_after(
    body: &Brep,
    asks: &[BlendAsk],
    tolerance: Length,
    before: &Plan,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Plan, PlanError> {
    plan_ends(
        body,
        asks,
        tolerance,
        budget,
        stop,
        false,
        true,
        false,
        Some(before),
    )
    .0
}

/// Row `BL23`: [`plan`] with each leave past its planar end face ([`Plan::beyond`]) run out
/// at the end face (row `BL35`'s end) instead of an overflow. Asked only where the overflow's
/// roll or crease refused, so a blend the roll builds keeps its route and its work. `before`
/// is that plan, of the same asks: a chain it traced on its own faces,
/// each link from its middle, is not traced again (row `PF840`).
pub(crate) fn plan_run_out(
    body: &Brep,
    asks: &[BlendAsk],
    tolerance: Length,
    before: &Plan,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Plan, PlanError> {
    plan_ends(
        body,
        asks,
        tolerance,
        budget,
        stop,
        true,
        false,
        false,
        Some(before),
    )
    .0
}

#[allow(clippy::too_many_arguments)]
fn plan_ends(
    body: &Brep,
    asks: &[BlendAsk],
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
    run_out: bool,
    neighbours: bool,
    past: bool,
    before: Option<&Plan>,
) -> (Result<Plan, PlanError>, bool) {
    let mut tried = false;
    let plan = plan_body(
        body, asks, tolerance, budget, stop, run_out, neighbours, past, before, &mut tried,
    );
    (plan, tried)
}

/// [`plan_ends`]'s plan, setting `tried` once a run lies off its edge's own faces or a
/// roll-on piece rolls on again.
#[allow(clippy::too_many_arguments)]
fn plan_body(
    body: &Brep,
    asks: &[BlendAsk],
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
    run_out: bool,
    neighbours: bool,
    past: bool,
    before: Option<&Plan>,
    tried: &mut bool,
) -> Result<Plan, PlanError> {
    // The asked edges in first-appearance order, each with its ask and convexity.
    let mut order = Vec::new();
    let mut ask_of = BTreeMap::new();
    for (i, ask) in asks.iter().enumerate() {
        if ask.edges.is_empty() {
            return Err(PlanError::NoEdges { ask: i });
        }
        for &e in &ask.edges {
            if ask_of.insert(e, i).is_some() {
                return Err(PlanError::Twice { edge: e });
            }
            order.push(e);
        }
    }
    let mut bend_of = BTreeMap::new();
    for &e in &order {
        stop.check()?;
        let ask = ask_of.get(&e).copied().unwrap_or(0);
        let radius = asks.get(ask).map_or(0.0, |a| a.size.scale().mm());
        let Character::Sharp(bend) = character(body, e, radius, budget, stop)? else {
            return Err(PlanError::Read {
                edge: e,
                cause: TraceError::Smooth { edge: e },
            });
        };
        bend_of.insert(e, bend);
    }

    // The asked edges at each vertex, in first-appearance order, a closed edge once.
    let mut at: BTreeMap<VertexId, Vec<EdgeId>> = BTreeMap::new();
    for &e in &order {
        for v in ends(body, e)? {
            let list = at.entry(v).or_default();
            if !list.contains(&e) {
                list.push(e);
            }
        }
    }

    // Links: two asked edges, the only ones at the vertex, open, of one convexity and one
    // ask's size and section, running on into each other with no sharp side edge between
    // them ([`turns_at_side_edge`]).
    let same_ask = |a: EdgeId, b: EdgeId| {
        let (Some(&i), Some(&j)) = (ask_of.get(&a), ask_of.get(&b)) else {
            return false;
        };
        match (asks.get(i), asks.get(j)) {
            (Some(x), Some(y)) => {
                x.section == y.section
                    && (x.size == y.size || one_side(body, [a, b], [&x.size, &y.size]))
            }
            _ => false,
        }
    };
    let size_of = |e: EdgeId| {
        ask_of
            .get(&e)
            .and_then(|&i| asks.get(i))
            .map(|a| a.size.scale())
    };
    let mut links: BTreeMap<VertexId, [EdgeId; 2]> = BTreeMap::new();
    for (&v, list) in &at {
        let &[a, b] = list.as_slice() else {
            continue;
        };
        if is_closed(body, a)? || is_closed(body, b)? {
            continue;
        }
        if bend_of.get(&a) == bend_of.get(&b)
            && same_ask(a, b)
            && rolls_on(body, a, b, v, size_of(a))
                .map_err(|cause| PlanError::Read { edge: a, cause })?
        {
            let size = ask_of.get(&a).and_then(|&i| asks.get(i));
            let size = size.map_or(0.0, |a| a.size.scale().mm());
            let others = others_at(body, v, &[a, b])?;
            if !turns_at_side_edge(body, &others, size, budget, stop)? {
                links.insert(v, [a, b]);
            }
        }
    }
    // Row PF102: an asked arc of a corner cylinder tighter than its round, linked to both
    // its flanks, is bridged: the ball's march along it would refuse (`TooTight`), so the
    // arc leaves the chains and each flank ends there (the `tight` module docs).
    let bridges = bridges_in(body, &order, &ask_of, asks, &links, tolerance);
    for b in &bridges {
        for v in b.vertices {
            links.remove(&v);
        }
    }
    let partner = |v: VertexId, e: EdgeId| -> Option<EdgeId> {
        let [a, b] = *links.get(&v)?;
        if a == e {
            Some(b)
        } else if b == e {
            Some(a)
        } else {
            None
        }
    };

    // The chains, walked back from the first asked edge not yet in one, then on.
    let mut placed: BTreeSet<EdgeId> = bridges.iter().map(|b| b.edge).collect();
    let mut chains = Vec::new();
    let mut overflows = Vec::new();
    let mut beyond = Vec::new();
    // every face's edges, listed once for all the chains (`closed` module docs)
    // Row PF80: the sides of the asked edges that roll over a smooth far edge onto the face
    // beyond (the `tangent_roll` module docs); the trace puts their supports there.
    let (mut rolled_over, mut folded) = (Vec::new(), Vec::new());
    for &e in &order {
        let Some(a) = ask_of.get(&e).and_then(|&i| asks.get(i)) else {
            continue;
        };
        let decided =
            crate::tangent_roll::decide(body, e, &a.size, a.section, tolerance, budget, stop)?;
        rolled_over.extend(decided.rolled);
        folded.extend(decided.folded);
    }
    // Row PF1002: the ends the plan settles by its roll-on to an End, an End at a smooth
    // vertex, decided before the trace: a march that stalls toward one after a rail left
    // its face runs out there (the pin's #2406), and the roll-on reads it ([`onto_ends`])
    let mut to_ends = Vec::new();
    if !neighbours {
        for &e in &order {
            let size = ask_of
                .get(&e)
                .and_then(|&i| asks.get(i))
                .map_or(0.0, |a| a.size.scale().mm());
            for v in ends(body, e)? {
                if at_smooth_end(body, e, v, size, &bend_of, budget, stop)? {
                    to_ends.push((e, v));
                }
            }
        }
    }
    let rims = crate::closed::Rims::new(body)
        .asked(&order)
        .rolled(rolled_over.clone())
        .rolling_to(to_ends);
    for &first in &order {
        if placed.contains(&first) {
            continue;
        }
        let [start, end] = ends(body, first)?;
        let mut edges = std::collections::VecDeque::from([first]);
        let mut closed = false;
        let (mut v, mut cur) = (start, first);
        while let Some(p) = partner(v, cur) {
            if p == first {
                closed = true;
                break;
            }
            edges.push_front(p);
            v = other_end(body, p, v)?;
            cur = p;
        }
        if closed {
            // A loop: from `first` on, in its own direction.
            edges.clear();
            edges.push_back(first);
            let (mut v, mut cur) = (end, first);
            while let Some(p) = partner(v, cur) {
                if p == first {
                    break;
                }
                edges.push_back(p);
                v = other_end(body, p, v)?;
                cur = p;
            }
        } else {
            let (mut v, mut cur) = (end, first);
            while let Some(p) = partner(v, cur) {
                edges.push_back(p);
                v = other_end(body, p, v)?;
                cur = p;
            }
        }
        let edges: Vec<EdgeId> = edges.into_iter().collect();
        placed.extend(edges.iter().copied());
        let ask = ask_of.get(&first).copied().unwrap_or(0);
        let index = chains.len();
        let mut chain = Chain::rolled(body, &edges, size_of(first))
            .map_err(|cause| PlanError::trace(ask, cause))?;
        let bend = bend_of.get(&first).copied().unwrap_or(Bend::Convex);
        let Some(a) = asks.get(ask) else {
            return Err(PlanError::NoEdges { ask });
        };
        let mut seams = Vec::new();
        let mut joined = Vec::new();
        let mut rolled = Vec::new();
        let traced_before = before
            .and_then(|b| b.chains.get(index))
            .filter(|b| b.chain == chain)
            .and_then(|b| b.trace.as_ref());
        // row PF22-e: the plan before traced this chain as across seams; row PF840: or, for a
        // plan not across seams, on its own faces as this one would
        let same = traced_before.filter(|t| t.across_seams() && (neighbours || !t.off(body)));
        let traced = if let Some(t) = same {
            *tried |= t.off(body);
            Ok(t.clone())
        } else if neighbours {
            let (t, off) = trace_tried(
                body,
                &chain,
                &a.size,
                a.section,
                tolerance,
                traced_before,
                &rims,
                budget,
                stop,
            );
            *tried |= off;
            t
        } else {
            trace_on_rims(
                body, &chain, &a.size, a.section, tolerance, &rims, budget, stop,
            )
        };
        // row PF830: a trace stops at the first link whose foot starts off its face, so an open
        // chain walked from one end stops at that end's link where that is off; the other
        // end's link may be off a face of every link, which the plan past the face continues.
        // The walk is the first given edge's; the answer must not be. The pin judges each edge
        // on its own, so it reads both ends. Row PF987: where this walk's first link is off a
        // face not of every link, the other end's link is read at its first station only
        // ([`crate::trace::first_link_off`]), and where that is off a face of every link the
        // chain is walked from that end and is off that face
        let traced = match traced {
            Err(TraceError::StartsOutside { face, .. })
                if same.is_none()
                    && !chain.is_closed()
                    && chain.links().len() > 1
                    && !crate::insert::along_every_link(body, &chain, face) =>
            {
                let back: Vec<EdgeId> = edges.iter().rev().copied().collect();
                let other =
                    Chain::new(body, &back).map_err(|cause| PlanError::trace(ask, cause))?;
                match crate::trace::first_link_off(
                    body, &other, &a.size, a.section, tolerance, neighbours, &rims, budget, stop,
                ) {
                    Ok(Some((edge, f))) if crate::insert::along_every_link(body, &other, f) => {
                        chain = other;
                        Err(TraceError::StartsOutside { edge, face: f })
                    }
                    Ok(_) => traced,
                    Err(cause) => Err(cause),
                }
            }
            t => t,
        };
        // row PF997: an end link off its face from the start is traced past the chain's end
        // where the run before it leaves across its supports' side edges at that end
        let mut past_end = None;
        let traced = match traced {
            Err(TraceError::StartsOutside { edge, face })
                if !past && !neighbours && same.is_none() && bend == Bend::Concave =>
            {
                match beyond_the_end(body, &chain, edge, a, tolerance, &rims, budget, stop)? {
                    Some((t, at)) => {
                        past_end = Some(at);
                        Ok(t)
                    }
                    None => Err(TraceError::StartsOutside { edge, face }),
                }
            }
            t => t,
        };
        let traced = match traced {
            Err(TraceError::StartsOutside { face, .. }) if past => traced_past(
                body,
                &chain,
                &a.size,
                a.section,
                tolerance,
                &[along_the_chain(body, &chain, face)],
                &rims,
                budget,
                stop,
            ),
            t => t,
        };
        let (traced, left) = match traced {
            Ok(mut t) => {
                let mut left = Vec::with_capacity(t.runs().len());
                let mut rolls = Vec::new();
                let mut ran_out = Vec::new();
                let mut ends_to: Vec<(usize, Leave, Run)> = Vec::new();
                for (k, run) in t.runs().iter().enumerate() {
                    let ev = ends(body, run.edge())?;
                    let bridged = ev.map(|v| bridges.iter().any(|b| b.vertices.contains(&v)));
                    let crate::leave::Leaves {
                        read: mut ls,
                        unsettled,
                        open,
                    } = crate::leave::leaves_read(body, run, neighbours, bridged, budget, stop)
                        .map_err(|cause| PlanError::trace(ask, cause))?;
                    let rolled = if !neighbours
                        && matches!(unsettled, Some(TraceError::NoCrossing { .. }))
                    {
                        onto_links(body, &t, k, bridged, open, budget, stop)?
                    } else {
                        None
                    };
                    // row PF1002: a run whose open ends are the chain's, each rail rolling on
                    // over a smooth seam before it, settles there with those crossings
                    let to_ends = match (&rolled, &unsettled) {
                        (None, Some(TraceError::NoCrossing { .. })) if !neighbours => {
                            let at = (tolerance.mm(), a.size.scale().mm());
                            let b = &bend_of;
                            let r = &rims;
                            onto_ends(body, ask, &t, k, bridged, open, &ls, at, b, r, budget, stop)?
                        }
                        _ => Vec::new(),
                    };
                    // a march that ran out stalled toward an end the plan gave its roll-on to
                    // an End (`Rims::to_ends`) is refused where that roll-on does not build
                    for end in 0..2 {
                        if let Some(stalled) = run.stall(end)
                            && !to_ends.iter().any(|(l, _)| l.end() == end)
                        {
                            return Err(PlanError::trace(ask, stalled));
                        }
                    }
                    let unsettled = if to_ends.is_empty() {
                        unsettled
                    } else {
                        ls.extend(to_ends.iter().map(|(l, _)| *l));
                        ends_to.extend(to_ends.into_iter().map(|(l, p)| (k, l, p)));
                        None
                    };
                    if let Some(on) = rolled {
                        ls = on;
                    } else if let Some(cause) = unsettled {
                        if !neighbours && matches!(cause, TraceError::NoCrossing { .. }) {
                            let more = joins_read(body, &t, k, bridged, open, &ls, budget, stop)?;
                            ls.extend(more);
                        }
                        overflows.push(Overflow::Unsettled {
                            chain: index,
                            run: k,
                            cause,
                        });
                        // an end one of whose rails has no crossing is not known to run past
                        // the corner's faces by the other's: it is left open whole
                        ls.retain(|l| {
                            open.get(l.end()) != Some(&true)
                                || ev
                                    .get(l.end())
                                    .is_some_and(|&v| face_holds(body, l.onto(), v))
                        });
                    }
                    // row BL23: a rail that leaves only past its end face's plane, the end
                    // face cutting it first, runs out there (row BL35's end) on the retry
                    ls.retain(|l| {
                        let v = ev.get(l.end()).copied();
                        let past = !l.smooth()
                            && v.is_some_and(|v| {
                                !face_holds(body, l.onto(), v)
                                    && past_end_face(body, run, l, v, tolerance.mm())
                            });
                        if !past {
                            return true;
                        }
                        beyond.push((index, k, *l));
                        if !run_out {
                            return true;
                        }
                        // the last parameter on the face: the bracket's end nearer the edge
                        let [lo, hi] = l.t();
                        let inside = if l.end() == 0 { hi } else { lo };
                        ran_out.push((k, l.rail(), l.end(), inside));
                        false
                    });
                    let size = a.size.scale().mm();
                    for l in ls.iter().filter(|l| l.smooth()) {
                        let cut = cut_at_seam(body, &ls, l, tolerance, budget, stop)?
                            || match ev.get(l.end()) {
                                Some(&v) => {
                                    ends_past_bend(body, run, l, v, size, &bend_of, budget, stop)?
                                }
                                None => false,
                            };
                        if !cut {
                            rolls.push((k, *l));
                        }
                    }
                    for l in &ls {
                        // row BL16-cove: a rail run past its end face onto the face beyond
                        // ends on that face, the end faces' cut crossing it too
                        let ends_there = match ev.get(l.end()).copied() {
                            Some(v) => {
                                face_holds(body, l.onto(), v)
                                    || past_end.is_some_and(|p: PastEnd| p.takes(body, run, l, v))
                                    || past_end_faces(body, run, &ls, l, v, budget, stop)?
                            }
                            None => false,
                        };
                        if !ends_there {
                            overflows.push(Overflow::Leaves {
                                chain: index,
                                run: k,
                                leave: *l,
                            });
                        }
                    }
                    left.push(ls);
                }
                for (k, rail, end, inside) in ran_out {
                    t.run_out(k, rail, end, inside);
                }
                let scale = a.size.scale().mm();
                for (k, l) in rolls {
                    let piece = t.runs().len() + seams.len();
                    let to_end = ends_to
                        .iter()
                        .find(|(j, m, _)| *j == k && *m == l)
                        .map(|(.., p)| p.clone());
                    seams.extend(
                        roll_on(
                            body,
                            &t,
                            k,
                            &l,
                            piece,
                            scale,
                            tolerance.mm(),
                            neighbours,
                            to_end,
                            tried,
                            &mut rolled,
                            &mut joined,
                            budget,
                            stop,
                        )
                        .map_err(|cause| PlanError::trace(ask, cause))?,
                    );
                }
                (Some(t), left)
            }
            Err(TraceError::StartsOutside { edge, face }) => {
                overflows.push(Overflow::Off {
                    chain: index,
                    edge,
                    face,
                });
                (None, Vec::new())
            }
            Err(cause) => return Err(PlanError::trace(ask, cause)),
        };
        // a piece to a free end (row PF953) left its faces where the end's cut takes it
        let mut rolled_leaves = Vec::with_capacity(rolled.len());
        for (i, piece) in rolled.iter().enumerate() {
            let free = seams
                .iter()
                .any(|s| s.next.is_none() && s.traced == Some(i))
                && piece
                    .ends()
                    .iter()
                    .flatten()
                    .any(|e| matches!(e, TraceEnd::Boundary { .. }));
            if !free {
                rolled_leaves.push(Vec::new());
                continue;
            }
            // a rail can leave across a smooth seam there too (the cove's tangent front)
            let got = crate::leave::leaves_read(body, piece, true, [false; 2], budget, stop)
                .map_err(|cause| PlanError::trace(ask, cause))?;
            if let Some(cause) = got.unsettled {
                return Err(PlanError::trace(ask, cause));
            }
            rolled_leaves.push(got.read);
        }
        chains.push(Planned {
            chain,
            ask,
            bend,
            trace: traced,
            leaves: left,
            seams,
            joined,
            rolled,
            past_end,
            rolled_leaves,
        });
    }

    // The corners, each vertex once, in the order the chains reach them.
    let mut seen = BTreeSet::new();
    let mut corners = Vec::new();
    for planned in &chains {
        for link in planned.chain.links() {
            let [s, t] = ends(body, link.edge())?;
            let (entry, exit) = if link.is_forward() { (s, t) } else { (t, s) };
            for v in [entry, exit] {
                if !seen.insert(v) {
                    continue;
                }
                stop.check()?;
                let blended = at.get(&v).cloned().unwrap_or_default();
                if bridges.iter().any(|b| b.vertices.contains(&v)) {
                    let vertex = body.vertex(v).ok_or(PlanError::NoVertex { vertex: v })?;
                    let others = vertex
                        .edges()
                        .map(scx_brep::Edge::id)
                        .filter(|e| !blended.contains(e))
                        .collect();
                    corners.push(Corner {
                        vertex: v,
                        kind: CornerKind::Bridge,
                        blended,
                        others,
                        sides: None,
                        short_seams: Vec::new(),
                    });
                    continue;
                }
                let corner = corner_at(
                    body,
                    v,
                    blended,
                    &Ctx {
                        chains: &chains,
                        bend_of: &bend_of,
                        links: &links,
                        asks,
                        ask_of: &ask_of,
                    },
                    budget,
                    stop,
                )?;
                corners.push(corner);
            }
        }
    }

    Ok(Plan {
        chains,
        corners,
        overflows,
        beyond,
        neighbours: *tried,
        bridges,
        rolled_over,
        folded,
    })
}

/// Row `PF102`: the asked arcs [`crate::tight::bridge_at`] bridges, each linked at both ends
/// to its flank, asked with it as a ball's circular round.
fn bridges_in(
    body: &Brep,
    order: &[EdgeId],
    ask_of: &BTreeMap<EdgeId, usize>,
    asks: &[BlendAsk],
    links: &BTreeMap<VertexId, [EdgeId; 2]>,
    tolerance: Length,
) -> Vec<crate::tight::Bridge> {
    let mut out = Vec::new();
    for &e in order {
        let Some(ask) = ask_of.get(&e).and_then(|&i| asks.get(i)) else {
            continue;
        };
        let (Size::Radius(big), Section::Circle) = (&ask.size, ask.section) else {
            continue;
        };
        let big = big.mm();
        // the cheap test first: an arc tighter than the ball
        let tight = body.edge(e).is_some_and(|x| {
            matches!(x.shape(), EdgeShape::Curve { curve: Curve::Circle(c), .. } if c.radius().mm() < big)
        });
        if !tight {
            continue;
        }
        let Some(b) = crate::tight::bridge_at(body, e, big, tolerance.mm()) else {
            continue;
        };
        let linked = b.vertices.iter().zip(b.flanks).all(|(v, f)| {
            links
                .get(v)
                .is_some_and(|l| l.contains(&e) && l.contains(&f))
        });
        if linked {
            out.push(b);
        }
    }
    out
}

/// What a corner reads from the plan so far.
struct Ctx<'a> {
    chains: &'a [Planned],
    bend_of: &'a BTreeMap<EdgeId, Bend>,
    links: &'a BTreeMap<VertexId, [EdgeId; 2]>,
    asks: &'a [BlendAsk],
    ask_of: &'a BTreeMap<EdgeId, usize>,
}

fn corner_at(
    body: &Brep,
    v: VertexId,
    blended: Vec<EdgeId>,
    ctx: &Ctx<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Corner, PlanError> {
    let others = others_at(body, v, &blended)?;
    let size = blended
        .first()
        .and_then(|e| ctx.ask_of.get(e))
        .and_then(|&i| ctx.asks.get(i))
        .map_or(0.0, |a| a.size.scale().mm());
    let bend = |e: &EdgeId| ctx.bend_of.get(e).copied();
    let join = |budget: &mut Budget| -> Result<CornerKind, PlanError> {
        for &o in &others {
            if character(body, o, size, budget, stop)? != Character::Smooth {
                return Ok(CornerKind::Join(JoinKind::Cliff));
            }
        }
        Ok(CornerKind::Join(JoinKind::Plain))
    };
    let kind = match blended.as_slice() {
        _ if vanishes_at(v, &blended, ctx) => CornerKind::End(EndKind::Vanishes),
        [e] if is_closed(body, *e)? => join(budget)?,
        [e] => end_at(body, v, *e, &others, size, ctx, budget, stop)?,
        [a, b] => {
            let linked = ctx.links.get(&v).is_some();
            if linked {
                join(budget)?
            } else if bend(a) != bend(b) {
                CornerKind::Mixed
            } else if rolls_on(body, *a, *b, v, Some(Length::from_mm(size)))
                .map_err(|cause| PlanError::Read { edge: *a, cause })?
                && !turns_at_side_edge(body, &others, size, budget, stop)?
            {
                CornerKind::Join(JoinKind::Unequal)
            } else {
                CornerKind::Turn
            }
        }
        _ => {
            let first = blended.first().and_then(bend);
            let shared = blended.iter().all(|e| bend(e) == first);
            CornerKind::Meet {
                bend: if shared { first } else { None },
            }
        }
    };
    // a closed round's seam inside its band goes with it (row PF1, the pin's
    // `seams_short_of_rails`)
    let short_seams = match (kind, blended.as_slice()) {
        (CornerKind::Join(_), [e]) if is_closed(body, *e)? => match (bend(e), ctx.ask_of.get(e)) {
            (Some(b), Some(&i)) => match ctx.asks.get(i).map(|a| &a.size) {
                Some(Size::Radius(r)) => {
                    crate::short_seam::short_seams(body, v, *e, &others, b, r.mm())
                }
                _ => Vec::new(),
            },
            _ => Vec::new(),
        },
        _ => Vec::new(),
    };
    let others: Vec<EdgeId> = others
        .into_iter()
        .filter(|o| !short_seams.iter().any(|s| s.seam == *o))
        .collect();
    let sides = match (kind, blended.as_slice()) {
        (CornerKind::End(EndKind::OnEndFace), [e]) => match bend(e) {
            Some(mine) => {
                same_sides(body, v, *e, &others, mine, size, budget, stop)?.map(|s| s.sides)
            }
            None => None,
        },
        _ => None,
    };
    Ok(Corner {
        vertex: v,
        kind,
        blended,
        others,
        sides,
        short_seams,
    })
}

/// What the pin reads of an End's side edges at its vertex (`make_nx1_corner_topology`):
/// each support with whether its side edge bends as the round's edge does, and whether the
/// end is the pin's global merge (`do_global_merge`: no Nx1 end, the round cut by the faces
/// round the vertex).
pub(crate) struct EndSides {
    pub(crate) sides: [(FaceId, bool); 2],
    /// `!mixed && corner_total > 3` (row `PF953`). The pin's walk past a tangent or G1 side
    /// edge, which lowers `corner_total`, runs only where the other side is not the same and
    /// sets only the walked side's, so it never turns a mixed corner into a merge; and a
    /// round closing onto its vertex (`closes_onto_vertex`) is an End that vanishes there,
    /// read before this one ([`EndKind::Vanishes`]).
    pub(crate) merges: bool,
}

/// At the end `v` of the round of `e` (of bend `mine`) between two end faces (row `BL14h`'s
/// corner, [`crate::corner::two_end_faces`]): each support, with whether its side edge at `v`
/// bends as `e` does, a side edge whose faces meet tangentially there counting as if it did
/// (the pin's same sides in `make_nx1_corner_topology`, WR-600). With both the same the pin
/// cuts the round by both end faces (row `PF982`); with one cliff it closes the round on the
/// cliff's end face (row `PF923`). The corner has four edges, so with both the same it is
/// the pin's global merge ([`EndSides::merges`]), unless a tangent side edge is between two
/// surfaces: the pin may read that one as a tangent seam (`is_tangent_seam_at_vertex`), whose
/// side is then not the same, and its normal curvatures across it are not compared here.
/// `None` at any other end, or where a side edge is not read.
#[allow(clippy::too_many_arguments)]
fn same_sides(
    body: &Brep,
    v: VertexId,
    e: EdgeId,
    others: &[EdgeId],
    mine: Bend,
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<EndSides>, PlanError> {
    let Some(edge) = body.edge(e) else {
        return Ok(None);
    };
    let faces: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
    let Ok(supports) = <[FaceId; 2]>::try_from(faces) else {
        return Ok(None);
    };
    if crate::corner::two_end_faces(body, others, supports).is_none() {
        return Ok(None);
    }
    let mut sides = supports.map(|f| (f, false));
    let mut seam = false;
    for (face, same) in &mut sides {
        // the support's one side edge at `v` (`two_end_faces` holds it to one)
        let Some(&side) = others.iter().find(|&&o| {
            body.edge(o)
                .is_some_and(|x| x.fins().any(|fin| fin.face == *face))
        }) else {
            return Ok(None);
        };
        *same = match crate::corner::tangent_at(body, side, v, budget, stop) {
            Ok(true) => {
                seam |= !one_surface(body, side);
                true
            }
            Ok(false) => match character(body, side, size, budget, stop) {
                Ok(c) => c == Character::Sharp(mine),
                Err(x @ (PlanError::Exhausted(_) | PlanError::Stopped)) => return Err(x),
                Err(_) => return Ok(None),
            },
            Err(TraceError::Exhausted(x)) => return Err(PlanError::Exhausted(x)),
            Err(TraceError::Stopped) => return Err(PlanError::Stopped),
            Err(_) => return Ok(None),
        };
    }
    let merges = sides.iter().all(|&(_, same)| same) && !seam && others.len() + 1 > 3;
    Ok(Some(EndSides { sides, merges }))
}

/// Whether edge `x`'s two faces lie on one surface: a split of it.
fn one_surface(body: &Brep, x: EdgeId) -> bool {
    let Some(edge) = body.edge(x) else {
        return false;
    };
    let surfaces: Vec<&Surface> = edge
        .fins()
        .filter_map(|f| body.face(f.face).map(scx_brep::Face::surface))
        .collect();
    matches!(surfaces.as_slice(), [a, b] if a == b)
}

/// The edges at `v` besides the `blended` ones, each once.
fn others_at(body: &Brep, v: VertexId, blended: &[EdgeId]) -> Result<Vec<EdgeId>, PlanError> {
    let vertex = body.vertex(v).ok_or(PlanError::NoVertex { vertex: v })?;
    let mut others = Vec::new();
    for e in vertex.edges() {
        let id = e.id();
        if !blended.contains(&id) && !others.contains(&id) {
            others.push(id);
        }
    }
    Ok(others)
}

/// Whether two rounds whose edges run on into each other turn there all the same (the pin's
/// `blend_corner::classify`, `side_edges_tangent`): the one other edge at the vertex (in
/// `others`) is sharp. It stands between the rounds' side faces, and their balls where the
/// rails cross it stand a radius off each, so they are one only where those faces are tangent
/// along it. The rounds are mitred on their crossing, even where the side faces are tangent at
/// the vertex itself (a ruled loft's side edge at its circular rim).
///
/// With two or more other edges a face stands between the side faces, or none is shared: the
/// shared section ends on a cliff ([`JoinKind::Cliff`]), which the pin builds by its overflow.
fn turns_at_side_edge(
    body: &Brep,
    others: &[EdgeId],
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    match others {
        &[o] => Ok(character(body, o, size, budget, stop)? != Character::Smooth),
        _ => Ok(false),
    }
}

/// Whether every run of the `blended` edges at `v` vanishes there, both rails
/// ([`TraceEnd::Vanishes`]).
fn vanishes_at(v: VertexId, blended: &[EdgeId], ctx: &Ctx<'_>) -> bool {
    let runs: Vec<&Run> = ctx
        .chains
        .iter()
        .filter_map(|p| p.trace.as_ref())
        .flat_map(Trace::runs)
        .filter(|r| blended.contains(&r.edge()))
        .collect();
    let at_v = |r: &Run| {
        r.ends().iter().all(|rail| {
            rail.iter()
                .any(|x| matches!(x, TraceEnd::Vanishes { vertex } if *vertex == v))
        })
    };
    !runs.is_empty() && runs.len() == blended.len() && runs.into_iter().all(at_v)
}

/// The end of the chain holding `e` at its open end `v`.
#[allow(clippy::too_many_arguments)]
fn end_at(
    body: &Brep,
    v: VertexId,
    e: EdgeId,
    others: &[EdgeId],
    size: f64,
    ctx: &Ctx<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<CornerKind, PlanError> {
    // A blend run on past this end into the part refuses before anything is built.
    if let Some((vertex, fits)) = into_the_part(body, v, e, size, ctx, budget, stop)? {
        return Err(PlanError::IntoThePart {
            edge: e,
            vertex,
            fits,
        });
    }
    // A tangent continuation into an unasked sharp edge of the same bend comes first: it
    // is a fact of the body, where a rail running out is a fact of the trace (the spine
    // past the open end), and the round meeting a tangent edge is what the end is. Only an
    // edge along a face of `e` is one (the pin's `continuing_edges`, `along_its_face`): where
    // it runs on between two other faces both supports end at `v`, and the round ends on the
    // faces there as at any other vertex (row `PF982`).
    if let Some(o) = at_smooth(body, v, e, others, size, ctx.bend_of, budget, stop)? {
        return Ok(CornerKind::End(EndKind::AtSmooth { edge: o }));
    }
    // A rail that runs out at this end of its run.
    let [s, _] = ends(body, e)?;
    let side = usize::from(s != v);
    // a link past the chain's end (row PF997) runs on to the march's limit: its End is the
    // end face's
    let runs_out = ctx
        .chains
        .iter()
        .filter(|p| p.past_end.is_none_or(|at| at.link != e))
        .filter_map(|p| p.trace.as_ref())
        .flat_map(Trace::runs)
        .find(|r| r.edge() == e)
        .is_some_and(|r| {
            r.ends()
                .iter()
                .any(|rail| matches!(rail.get(side), Some(TraceEnd::RunsOut { .. })))
        });
    if runs_out {
        return Ok(CornerKind::End(EndKind::RunsOut));
    }
    Ok(CornerKind::End(EndKind::OnEndFace))
}

/// How many of the edges' tolerances, on the ball, a blend run on into the part keeps
/// short of its bound ([`into_the_part`]), as the pin's fit margin (#24528).
pub(crate) const FIT_MARGIN: f64 = 1000.0;

/// The pin's run on into the part (#24528), at the end `v` of convex asked edge `e`, a
/// line between planes: a face `F` of `e` whose side runs on smoothly from `e` at `v`
/// ([`runout::side_chain`]) to a corner `P`, not on `e`'s other face `G`, where `F`'s next
/// edge is concave and leaves `P` deeper into `F`. The blend's contact line on `F` is `e`'s
/// line moved its setback `s` into `F`; past `v` it runs on along `F` until it meets the
/// side. Where the side is proved no deeper than `P` from `e`'s line
/// ([`runout::no_deeper`], within the tolerance) and `s` reaches `P`'s depth `h`, the line
/// misses the side and runs past `P` into the part behind the concave edge: no such blend.
/// The largest that fits is the ask's size scaled to `h`; a setback short of `h` by less
/// than [`FIT_MARGIN`] tolerances on the ball (`s` times its offset over its setback) is
/// that open bound's, and names `h` less the margin. Returns `P` and that size, in mm.
#[allow(clippy::too_many_arguments)]
fn into_the_part(
    body: &Brep,
    v: VertexId,
    e: EdgeId,
    size: f64,
    ctx: &Ctx<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(VertexId, f64)>, PlanError> {
    let read_err = |cause: TraceError| match cause {
        TraceError::Exhausted(x) => PlanError::Exhausted(x),
        TraceError::Stopped => PlanError::Stopped,
        cause => PlanError::Read { edge: e, cause },
    };
    let ask = ctx.ask_of.get(&e).and_then(|&i| ctx.asks.get(i));
    let (Some(ask), Some(Bend::Convex)) = (ask, ctx.bend_of.get(&e).copied()) else {
        return Ok(None);
    };
    let Some(edge) = body.edge(e) else {
        return Ok(None);
    };
    let EdgeShape::Curve {
        curve: Curve::Line(_),
        ..
    } = edge.shape()
    else {
        return Ok(None);
    };
    let faces: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
    let plane = |f: FaceId| {
        body.face(f)
            .is_some_and(|x| matches!(x.surface(), Surface::Plane(_)))
    };
    let &[f0, f1] = faces.as_slice() else {
        return Ok(None);
    };
    if f0 == f1 || !plane(f0) || !plane(f1) {
        return Ok(None);
    }
    let zone = body.resolution().zone().mm();
    let tolerance = |x: EdgeId| {
        body.edge(x)
            .map_or(zone, |x| crate::chain::accuracy(body, x))
    };
    for (f, g) in [(f0, f1), (f1, f0)] {
        let Some(side) = crate::runout::side_chain(body, v, e, f).map_err(read_err)? else {
            continue;
        };
        let Some(corner) = body.vertex(side.corner) else {
            continue;
        };
        let on_g = corner.edges().any(|x| x.fins().any(|fin| fin.face == g));
        if on_g
            || character(body, side.next, size, budget, stop)? != Character::Sharp(Bend::Concave)
        {
            continue;
        }
        let (_, [t0, t1]) = curve_of(body, e).map_err(read_err)?;
        let at_v = if edge.start().id() == v { t0 } else { t1 };
        let reading = read(body, e, at_v, budget, stop).map_err(read_err)?;
        // whether `f` is the reading's first face
        let first = match reading.faces {
            [a, _] if a == f => true,
            [_, b] if b == f => false,
            _ => continue,
        };
        let [ia, ib] = reading.into;
        let (o, m) = (reading.p, if first { ia } else { ib });
        let wedge = fmath::acos(ia.dot(ib).clamp(-1.0, 1.0));
        let Ok(at) = ask.size.at_wedge(e, reading.faces, wedge, ask.section) else {
            continue;
        };
        let ([sa, sb], [ba, bb]) = (at.setbacks, at.offsets);
        let (s, ball) = if first { (sa, ba) } else { (sb, bb) };
        let depth = (corner.point() - o).dot(m);
        let tol = side
            .edges
            .iter()
            .copied()
            .map(tolerance)
            .fold(tolerance(e), f64::max);
        let margin = FIT_MARGIN * tol * s / ball;
        if !(depth > margin && s > depth - margin) {
            continue;
        }
        let deeper =
            crate::runout::leaving(body, side.next, side.corner).is_some_and(|d| d.dot(m) > 0.0);
        if !deeper
            || !crate::runout::no_deeper(body, &side.edges, o, m, depth + tol, budget)
                .map_err(read_err)?
        {
            continue;
        }
        let bound = if s >= depth { depth } else { depth - margin };
        return Ok(Some((side.corner, ask.size.scale().mm() * bound / s)));
    }
    Ok(None)
}

/// Whether edge `e` is a convex sharp edge ([`character`]); a smooth one is not.
pub(crate) fn convex(
    body: &Brep,
    e: EdgeId,
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    Ok(character(body, e, size, budget, stop)? == Character::Sharp(Bend::Convex))
}

/// The edge's convexity, or smooth.
pub(crate) fn character(
    body: &Brep,
    e: EdgeId,
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Character, PlanError> {
    let edge = body.edge(e).ok_or(PlanError::Read {
        edge: e,
        cause: TraceError::NoEdge { edge: e },
    })?;
    let fins: Vec<_> = edge.fins().collect();
    if let [a, b] = fins.as_slice()
        && a.face == b.face
    {
        // a seam: one face on both sides
        return Ok(Character::Smooth);
    }
    let side = match sides(body, e, size, budget, stop) {
        Ok(s) => s,
        Err(TraceError::Smooth { .. }) => return Ok(Character::Smooth),
        Err(TraceError::Exhausted(x)) => return Err(PlanError::Exhausted(x)),
        Err(TraceError::Stopped) => return Err(PlanError::Stopped),
        Err(cause) => return Err(PlanError::Read { edge: e, cause }),
    };
    let mut inside = [false; 2];
    for ((slot, fin), s) in inside.iter_mut().zip(&fins).zip(side) {
        let face = body.face(fin.face).ok_or(PlanError::Read {
            edge: e,
            cause: TraceError::NotTwoFaces { edge: e },
        })?;
        let solid_front = face.shell(FaceSide::Front).region().is_solid();
        *slot = (s == Side::Front) == solid_front;
    }
    match inside {
        [true, true] => Ok(Character::Sharp(Bend::Convex)),
        [false, false] => Ok(Character::Sharp(Bend::Concave)),
        _ => Err(PlanError::NoBend { edge: e }),
    }
}

fn ends(body: &Brep, e: EdgeId) -> Result<[VertexId; 2], PlanError> {
    let edge = body.edge(e).ok_or(PlanError::Read {
        edge: e,
        cause: TraceError::NoEdge { edge: e },
    })?;
    Ok([edge.start().id(), edge.end().id()])
}

/// The edge of `others` at `v` that `e` runs on into there as an [`EndKind::AtSmooth`] end
/// ([`end_at`]'s rule): not asked, along a face of `e` (row `PF982`), tangent, sharp in `e`'s
/// bend, and not running out of the part ([`run_on_leaves`]).
#[allow(clippy::too_many_arguments)]
fn at_smooth(
    body: &Brep,
    v: VertexId,
    e: EdgeId,
    others: &[EdgeId],
    size: f64,
    bend_of: &BTreeMap<EdgeId, Bend>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<EdgeId>, PlanError> {
    let Some(&mine) = bend_of.get(&e) else {
        return Ok(None);
    };
    for &o in others {
        if shares_face(body, e, o)
            && bend_runs_on(body, v, e, o, mine, size, budget, stop)?
            && !run_on_leaves(body, v, e, o, budget, stop)?
        {
            return Ok(Some(o));
        }
    }
    Ok(None)
}

/// Whether a face lies on both `e` and `o`.
fn shares_face(body: &Brep, e: EdgeId, o: EdgeId) -> bool {
    let (Some(e), Some(o)) = (body.edge(e), body.edge(o)) else {
        return false;
    };
    e.fins().any(|f| o.fins().any(|g| g.face == f.face))
}

fn is_closed(body: &Brep, e: EdgeId) -> Result<bool, PlanError> {
    let [s, t] = ends(body, e)?;
    Ok(s == t)
}

fn other_end(body: &Brep, e: EdgeId, v: VertexId) -> Result<VertexId, PlanError> {
    let [s, t] = ends(body, e)?;
    Ok(if s == v { t } else { s })
}

/// Whether edge `o` continues `e` (of bend `mine`) at their vertex `v`: tangent there, open,
/// and of its convexity. An edge whose own faces meet tangentially at `v` (a flat side running
/// onto a round end, a shallow crease) has no convexity and continues nothing (the pin's
/// `continuing_edges`, its `check_tangential_edgeuse_at_vertex` test).
#[allow(clippy::too_many_arguments)]
fn bend_runs_on(
    body: &Brep,
    v: VertexId,
    e: EdgeId,
    o: EdgeId,
    mine: Bend,
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    Ok(!is_closed(body, o)?
        && continues_at(body, e, o, v)
        && !crate::corner::tangent_at(body, o, v, budget, stop).map_err(|cause| match cause {
            TraceError::Exhausted(x) => PlanError::Exhausted(x),
            _ => PlanError::Stopped,
        })?
        && character(body, o, size, budget, stop)? == Character::Sharp(mine))
}

/// Whether `o` runs on from `e` at their vertex `v`: it leaves `v` opposite to `e` within the
/// pin's fillet tangency, 10 degrees (`continuing_edges`, the fork's `EndAtSmoothVertex`
/// test: `leave_e . leave_o < -cos(tangency)`). Two edges leaving the same way meet in a
/// cusp, which nothing continues; a closed edge or one with no tangent there leaves no way.
fn continues_at(body: &Brep, e: EdgeId, o: EdgeId, v: VertexId) -> bool {
    let closed = |x: EdgeId| body.edge(x).is_none_or(|x| x.start().id() == x.end().id());
    if closed(e) || closed(o) {
        return false;
    }
    let sin = crate::corner::PIN_TANGENCY_SIN;
    let cos = (1.0 - sin * sin).sqrt();
    match (
        crate::runout::leaving(body, e, v),
        crate::runout::leaving(body, o, v),
    ) {
        (Some(a), Some(b)) => a.dot(b) < -cos,
        _ => false,
    }
}

/// Whether the blend of `run` ends at `seam`, a rail's crossing of a smooth seam, where the
/// other rail runs out (row `PF936`): at the open end `v` an edge that is not asked continues
/// the run's edge and turns into the face they share, so the blend runs out of the part
/// ([`run_on_leaves`]), and the seam is the vertex's other edge, both between a support and
/// the one face `seam` crosses onto ([`crate::runout::end_face`]'s corner). That face cuts
/// the blend from the crossing to where the other rail meets the continuing edge. The
/// crossing is certified ([`Leave::smooth`]); anywhere else the ball rolls on onto the face.
#[allow(clippy::too_many_arguments)]
fn ends_past_bend(
    body: &Brep,
    run: &Run,
    seam: &Leave,
    v: VertexId,
    size: f64,
    bend_of: &BTreeMap<EdgeId, Bend>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    let e = run.edge();
    let other_runs_out = run.ends().iter().enumerate().any(|(j, rail)| {
        j != seam.rail() && matches!(rail.get(seam.end()), Some(TraceEnd::RunsOut { .. }))
    });
    if !other_runs_out
        || crate::runout::runs_out_onto(body, v, e, &run.faces()) != Some(seam.onto())
    {
        return Ok(false);
    }
    let Some(&mine) = bend_of.get(&e) else {
        return Ok(false);
    };
    let others = others_at(body, v, &[e])?;
    if others.iter().any(|o| bend_of.contains_key(o)) {
        return Ok(false);
    }
    for o in others {
        if bend_runs_on(body, v, e, o, mine, size, budget, stop)?
            && run_on_leaves(body, v, e, o, budget, stop)?
        {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether the round of `e`, run on past `v` along `o` (an edge not asked that continues `e`
/// tangentially there, of its convexity), runs out of the part (row `BL41`): `o` turns into
/// the face `A` the two share, away from `e` continued and toward the round's side (an
/// earlier round's end arc does). The part then falls away from the round run on, which
/// takes off (concave: fills) what is left of its corner and runs out of the part: the
/// rolling ball's run-on, built as an end on the faces past `v`. Otherwise (`o` straight past
/// a curved `e`, `o` along `e` continued, one face round `v`) the round would follow `o`, and
/// the cap at the smooth vertex holds.
///
/// The two curves are compared as heights `c1 x + c2 x^2 + c3 x^3` over the distance `x`
/// past `v` along `e`'s tangent, in `A`'s direction into itself square to `e` at `v`, from
/// their derivatives there, over the shorter of the two edges' chords from `v`, against the
/// resolution: first the bend (`o` leaving under `e` continued, deeper than the tolerance,
/// keeps the part across the run-on and the cap), then the second orders where they differ
/// more than both third orders, else `o`'s third order.
fn run_on_leaves(
    body: &Brep,
    v: VertexId,
    e: EdgeId,
    o: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    let read_err = |edge: EdgeId| move |cause: TraceError| PlanError::Read { edge, cause };
    let faces = |x: EdgeId| -> Result<Vec<FaceId>, PlanError> {
        let edge = body.edge(x).ok_or(PlanError::Read {
            edge: x,
            cause: TraceError::NoEdge { edge: x },
        })?;
        Ok(edge.fins().map(|f| f.face).collect())
    };
    let (fe, fo) = (faces(e)?, faces(o)?);
    // one face round the vertex: the round run on would follow the edge
    if fe.iter().all(|f| fo.contains(f)) {
        return Ok(false);
    }
    let shared: Vec<FaceId> = fe.iter().copied().filter(|f| fo.contains(f)).collect();
    let [a] = shared.as_slice() else {
        return Ok(false);
    };
    let (ce, [e0, e1]) = curve_of(body, e).map_err(read_err(e))?;
    let (co, [o0, o1]) = curve_of(body, o).map_err(read_err(o))?;
    let [es, _] = ends(body, e)?;
    let [os, _] = ends(body, o)?;
    let (te, e_start) = if es == v { (e0, true) } else { (e1, false) };
    let (to, o_start) = if os == v { (o0, true) } else { (o1, false) };
    let reading = read(body, e, te, budget, stop).map_err(read_err(e))?;
    let Some(d) = reading
        .faces
        .iter()
        .zip(reading.into)
        .find_map(|(f, into)| (f == a).then_some(into))
    else {
        return Ok(false);
    };
    // past v along e's tangent (e continued), which o leaves v along
    let side = |start: bool| {
        if start {
            Approach::Above
        } else {
            Approach::Below
        }
    };
    let je = ce.jet::<3>(te, side(e_start));
    let along = if e_start { -je.d[0] } else { je.d[0] };
    let len = along.length();
    if len.is_nan() || len <= 0.0 {
        return Ok(false);
    }
    let along = along / len;
    // (c1, c2, c3): the height over the distance past v, differentiated by the distance
    let heights = |d1: Vec3, d2: Vec3, d3: Vec3| -> Option<[f64; 3]> {
        let (d1, d3) = if d1.dot(along) < 0.0 {
            (-d1, -d3)
        } else {
            (d1, d3)
        };
        let x1 = d1.dot(along);
        if x1.is_nan() || x1 <= 0.0 {
            return None;
        }
        let (x2, x3) = (d2.dot(along), d3.dot(along));
        let (h1, h2, h3) = (d1.dot(d), d2.dot(d), d3.dot(d));
        let turn = h2 * x1 - h1 * x2;
        Some([
            h1 / x1,
            turn / (2.0 * x1 * x1 * x1),
            ((h3 * x1 - h1 * x3) * x1 - 3.0 * x2 * turn) / (6.0 * (x1 * x1 * x1 * x1 * x1)),
        ])
    };
    let jo = co.jet::<3>(to, side(o_start));
    let (Some([e1c, e2c, e3c]), Some([o1c, o2c, o3c])) = (
        heights(je.d[0], je.d[1], je.d[2]),
        heights(jo.d[0], jo.d[1], jo.d[2]),
    ) else {
        return Ok(false);
    };
    // over the shorter of the two edges' chords from v
    let at = body
        .vertex(v)
        .ok_or(PlanError::Read {
            edge: e,
            cause: TraceError::NoEdge { edge: e },
        })?
        .point();
    let mut span = f64::INFINITY;
    for x in [e, o] {
        let far = other_end(body, x, v)?;
        if far != v
            && let Some(p) = body.vertex(far)
        {
            span = span.min((p.point() - at).length());
        }
    }
    if !(span > 0.0 && span.is_finite()) {
        return Ok(false);
    }
    let tol = body.resolution().approx().mm();
    // the bend: o leaving under e continued, deeper than the tolerance, keeps the part
    // across the round run on
    if depth_under(o1c - e1c, o2c - e2c, span) > tol {
        return Ok(false);
    }
    let second = (o2c - e2c) * span * span;
    if second.abs() > (o3c.abs() + e3c.abs()) * span * span * span {
        return Ok(second > tol);
    }
    Ok(o3c * span * span * span > tol)
}

/// How deep the bend at the vertex takes the continuing edge under the asked edge continued
/// ([`run_on_leaves`]): it stands `first x + second x^2` over it at `x` past the vertex, over
/// `0 < x <= span`. Zero where it leaves on the round's side or along the edge continued.
fn depth_under(first: f64, second: f64, span: f64) -> f64 {
    if first >= 0.0 {
        return 0.0;
    }
    if second > 0.0 {
        let x = (-first / (2.0 * second)).min(span);
        -first * x - second * x * x
    } else {
        -first * span
    }
}

/// Whether the blend ends at `seam`, a rail's crossing of a smooth seam (row `BL47`): the
/// other rail leaves at the same end of the run onto an end face (across a transversal
/// edge) whose surface passes through the crossing, within its bound and `tolerance`. The
/// end face then cuts the blend at the seam and the ball does not roll on past it (the
/// half cylinder ending square on a round's tangent line, `11991-*`); anywhere else the
/// ball rolls on onto the face across the seam ([`TraceError::RollOn`]). One inversion per
/// leave tested.
fn cut_at_seam(
    body: &Brep,
    leaves: &[Leave],
    seam: &Leave,
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    let reach = seam.bound() + tolerance.mm();
    for m in leaves
        .iter()
        .filter(|m| m.end() == seam.end() && m.rail() != seam.rail() && !m.smooth())
    {
        let Some(face) = body.face(m.onto()) else {
            continue;
        };
        budget.charge(1)?;
        match face
            .surface()
            .invert(seam.point(), None, None, budget, stop)
        {
            Ok(inv) if inv.foot().distance <= reach => return Ok(true),
            Err(scx_surface::SurfaceError::Exhausted(x)) => return Err(PlanError::Exhausted(x)),
            Err(scx_surface::SurfaceError::Stopped) => return Err(PlanError::Stopped),
            // too far, or no foot: not shown to pass through the crossing
            Ok(_) | Err(_) => {}
        }
    }
    Ok(false)
}

/// Row `BL23`: whether rail leave `l` of `run` at its edge's end vertex `v` lies past the
/// vertex and past the plane of the one end face there, so the end face cuts the rail before
/// it leaves. The pin's full round whose rails meet along part of one of them (#19502): a
/// round ending on a plate's side runs on along its other support, which the plate's end
/// shares, and leaves it only at the plate's far edge. The end is the end face's shape of
/// [`crate::runout::end_face`]: `v` has two other edges, each between one support and one
/// face `F` that is no support, the same for both. `F` is a plane: the leave's point is past it
/// (on the side away from the edge's middle) by more than its bound and `tol`, and the edge's
/// middle is off it by more than `tol`, so the rail, on its face from the vertex to the leave,
/// crosses the plane first. Closed form; no solve.
fn past_end_face(body: &Brep, run: &Run, l: &Leave, v: VertexId, tol: f64) -> bool {
    let Some(edge) = body.edge(run.edge()) else {
        return false;
    };
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return false;
    };
    // past the vertex along the spine
    let [lo, hi] = l.t();
    let past = match l.end() {
        0 => hi < interval.min(),
        _ => lo > interval.max(),
    };
    if !past {
        return false;
    }
    let Some(vertex) = body.vertex(v) else {
        return false;
    };
    let others: Vec<EdgeId> = vertex
        .edges()
        .map(scx_brep::Edge::id)
        .filter(|&x| x != run.edge())
        .collect();
    let supports = run.faces();
    let off = |x: EdgeId| -> Option<(FaceId, FaceId)> {
        let fs: Vec<FaceId> = body.edge(x)?.fins().map(|f| f.face).collect();
        match fs.as_slice() {
            [s, f] | [f, s] if supports.contains(s) && !supports.contains(f) => Some((*s, *f)),
            _ => None,
        }
    };
    let [a, b] = others.as_slice() else {
        return false;
    };
    let (Some((sa, f)), Some((sb, g))) = (off(*a), off(*b)) else {
        return false;
    };
    if f != g || sa == sb {
        return false;
    }
    let Some(Surface::Plane(plane)) = body.face(f).map(scx_brep::Face::surface) else {
        return false;
    };
    let n = Vec3::from(plane.normal(Point2::ORIGIN));
    let at = vertex.point();
    let side = |p: Point3| n.dot(p - at);
    let mid = side(curve.point(interval.mid()));
    let out = side(l.point());
    mid.abs() > tol && out.abs() > l.bound() + tol && (mid > 0.0) != (out > 0.0)
}

/// Rows `BL16-cove` and `PF953`: whether leave `l`, at end vertex `v`, is its rail's run past
/// its end face onto the face beyond, the other rail's leave (of `ls`) onto its own end face
/// ([`crate::corner::end_chain`], the end faces one or more). With two end faces (three
/// other edges, row `BL16-cove`) topology only. Otherwise the face beyond must also continue
/// its end face smoothly across the edge they share, to the pin's tangency (its walk past
/// tangent edges round the vertex, `make_nx1_corner_topology`): the end face's surface runs on
/// into it and still cuts the round there. Across a crease the rail leaves its face before the
/// end, an overflow. A face beyond on the end face's own surface is a split of it (row
/// `PF953` B's roll-on), not this end.
fn past_end_faces(
    body: &Brep,
    run: &Run,
    ls: &[Leave],
    l: &Leave,
    v: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    let Some(other) = ls
        .iter()
        .find(|o| o.end() == l.end() && o.rail() != l.rail())
    else {
        return Ok(false);
    };
    let Some(vertex) = body.vertex(v) else {
        return Ok(false);
    };
    let others: Vec<EdgeId> = vertex
        .edges()
        .map(scx_brep::Edge::id)
        .filter(|&x| x != run.edge())
        .collect();
    let mut onto = [l.onto(); 2];
    if let Some(slot) = onto.get_mut(other.rail()) {
        *slot = other.onto();
    }
    let Some((faces, edges)) = crate::corner::end_chain(body, &others, run.faces(), onto) else {
        return Ok(false);
    };
    if others.len() == 3 {
        return Ok(true);
    }
    // the edge between the face beyond and its end face: the chain's first or last
    let across = if faces.first() == Some(&l.onto()) {
        edges.first()
    } else {
        edges.last()
    };
    let Some(&x) = across else {
        return Ok(false);
    };
    // a face beyond on the end face's own surface is a split of it, not a face that cuts
    let surface = |f: FaceId| body.face(f).map(scx_brep::Face::surface);
    let near = if faces.first() == Some(&l.onto()) {
        faces.get(1)
    } else {
        faces.iter().rev().nth(1)
    };
    if near.is_none_or(|&f| surface(f) == surface(l.onto())) {
        return Ok(false);
    }
    let Some(EdgeShape::Curve { interval, .. }) = body.edge(x).map(scx_brep::Edge::shape) else {
        return Ok(false);
    };
    match read(body, x, interval.mid(), budget, stop) {
        Ok(r) => {
            let ([n0, n1], [b0, b1]) = (r.n, r.into);
            let sin = crate::corner::PIN_TANGENCY_SIN * n0.length() * n1.length();
            Ok(n0.cross(n1).length() <= sin && b0.dot(b1) <= 0.0)
        }
        Err(TraceError::Exhausted(e)) => Err(PlanError::Exhausted(e)),
        Err(TraceError::Stopped) => Err(PlanError::Stopped),
        Err(_) => Ok(false),
    }
}

/// Row `PF997`: an end link of a chain traced past the chain's end ([`beyond_the_end`]): the
/// link, the vertex it joins the run before it at, and the chain's end vertex.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct PastEnd {
    pub(crate) link: EdgeId,
    pub(crate) join: VertexId,
    pub(crate) end: VertexId,
    /// The end face rail 0 of the run before leaves onto.
    pub(crate) face: FaceId,
}

impl PastEnd {
    /// Whether leave `l` of `run`, at its edge's end vertex `v`, crosses its support's side
    /// edge at the chain's end ([`side_crossing`]).
    fn takes(self, body: &Brep, run: &Run, l: &Leave, v: VertexId) -> bool {
        side_crossing(body, run, l, v, self.link, self.join, self.end)
    }
}

/// Row `PF997`: whether leave `l` of `run`, at its edge's end vertex `v`, is at `join`, where
/// `run` meets the chain's end link `link`, and crosses its support's side edge at the chain's
/// end `end`: the edge at that end, other than the end link, along the support (the pin's
/// `side_edge_ends` through `leaves_past_an_end`, read for the run before the link past the
/// end).
fn side_crossing(
    body: &Brep,
    run: &Run,
    l: &Leave,
    v: VertexId,
    link: EdgeId,
    join: VertexId,
    end: VertexId,
) -> bool {
    if v != join || run.edge() == link || l.edge() == link {
        return false;
    }
    let Some(support) = run.faces().get(l.rail()).copied() else {
        return false;
    };
    body.edge(l.edge())
        .is_some_and(|x| x.ends().contains(&end) && x.fins().any(|f| f.face == support))
}

/// Row `PF997`: where `link`, an end link of the open chain `chain` of more than one link, is
/// off its face from its first station (the trace's [`TraceError::StartsOutside`]), the
/// chain traced with that link's rails on their supports continued
/// ([`crate::trace::trace_past_end`]), where every rail of the run before it leaves at their
/// join across its support's side edge at the chain's end ([`PastEnd::takes`]): the pin's rail
/// past the end, which the end trims (`leaves_past_an_end`, `side_edge_ends`, solidcore-blend
/// `fillet_solver/p5/rails_fit.rs`). `None` where the link is no such end link, the trace
/// past it does not finish, or a rail of the run before stays on its face to the join, so
/// the chain is off its face as before ([`Overflow::Off`]).
#[allow(clippy::too_many_arguments)]
fn beyond_the_end(
    body: &Brep,
    chain: &Chain,
    link: EdgeId,
    ask: &BlendAsk,
    tolerance: Length,
    rims: &crate::closed::Rims<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Trace, PastEnd)>, PlanError> {
    let links = chain.links();
    if chain.is_closed() || links.len() < 2 {
        return Ok(None);
    }
    let (first, last) = (links.first(), links.last());
    let k = if first.is_some_and(|l| l.edge() == link) {
        1
    } else if last.is_some_and(|l| l.edge() == link) {
        links.len() - 2
    } else {
        return Ok(None);
    };
    let Some(&before) = links.get(k) else {
        return Ok(None);
    };
    // the end link's vertices: the join with the link before, and the chain's end
    let [s, t] = ends(body, link)?;
    let join = if ends(body, before.edge())?.contains(&s) {
        s
    } else {
        t
    };
    let end = if join == s { t } else { s };
    let trace = match crate::trace::trace_past_end(
        body,
        chain,
        &ask.size,
        ask.section,
        tolerance,
        link,
        rims,
        budget,
        stop,
    ) {
        Ok(t) => t,
        Err(TraceError::Exhausted(x)) => return Err(PlanError::Exhausted(x)),
        Err(TraceError::Stopped) => return Err(PlanError::Stopped),
        Err(_) => return Ok(None),
    };
    let Some(run) = trace.runs().iter().find(|r| r.edge() == before.edge()) else {
        return Ok(None);
    };
    // the end of the run before at the join
    let end_at = usize::from(ends(body, run.edge())?[1] == join);
    let ls = match crate::leave::leaves(body, run, budget, stop) {
        Ok(ls) => ls,
        Err(TraceError::Exhausted(x)) => return Err(PlanError::Exhausted(x)),
        Err(TraceError::Stopped) => return Err(PlanError::Stopped),
        Err(_) => return Ok(None),
    };
    let crossing = |rail: usize| {
        ls.iter().find(|l| {
            l.rail() == rail
                && l.end() == end_at
                && side_crossing(body, run, l, join, link, join, end)
        })
    };
    let (Some(l0), Some(_)) = (crossing(0), crossing(1)) else {
        return Ok(None);
    };
    let at = PastEnd {
        link,
        join,
        end,
        face: l0.onto(),
    };
    Ok(Some((trace, at)))
}

/// Whether a loop of `face` passes through `v`.
fn face_holds(body: &Brep, face: FaceId, v: VertexId) -> bool {
    body.face(face)
        .is_some_and(|f| f.uses().any(|u| u.start().id() == v))
}

impl From<Exhausted> for PlanError {
    fn from(e: Exhausted) -> Self {
        Self::Exhausted(e)
    }
}

impl From<Stopped> for PlanError {
    fn from(_: Stopped) -> Self {
        Self::Stopped
    }
}

/// Whether the chamfers `sizes` of the edges `edges`, linked at a vertex, are one size there
/// though their first faces differ (#24995, the pin's `sides_kept_along_chains`): the same
/// distances (or distance and angle), the first along the same side of the link, where the
/// two edges' first faces are one face or their other faces are. A chamfer asked edge by edge
/// along a tangent chain names each edge's own face on the side it keeps.
fn one_side(body: &Brep, edges: [EdgeId; 2], sizes: [&Size; 2]) -> bool {
    use crate::Chamfer;
    let [Size::Chamfer(x), Size::Chamfer(y)] = sizes else {
        return false;
    };
    let (along, other_along) = match (x, y) {
        (
            Chamfer::Distances {
                first,
                second,
                along,
            },
            Chamfer::Distances {
                first: f,
                second: s,
                along: a,
            },
        ) if first == f && second == s => (*along, *a),
        (
            Chamfer::DistanceAngle {
                distance,
                angle,
                along,
            },
            Chamfer::DistanceAngle {
                distance: d,
                angle: g,
                along: a,
            },
        ) if distance == d && angle == g => (*along, *a),
        _ => return false,
    };
    // the edge's face that is not `along`, where `along` is one of its two
    let other = |e: EdgeId, along: FaceId| -> Option<FaceId> {
        let edge = body.edge(e)?;
        let mut faces = edge.fins().map(|f| f.face);
        match [faces.next()?, faces.next()?] {
            [f, g] if f == along && g != along => Some(g),
            [f, g] if g == along && f != along => Some(f),
            _ => None,
        }
    };
    let [a, b] = edges;
    match (other(a, along), other(b, other_along)) {
        (Some(p), Some(q)) => along == other_along || p == q,
        _ => false,
    }
}
