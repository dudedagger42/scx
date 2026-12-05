// Written for solidcorex. Apache-2.0.
//! The trace (row BL6): a constant-size round's rails along a chain, marched by certified
//! spans and ended where each rail leaves its face (the crate docs).

// `!(x < bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use std::sync::Arc;

use scx_brep::{Brep, EdgeId, FaceId, FaceSide, UvSide, VertexId};
use scx_curve::{Curve, Curve2, CurveError, Inversion};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::domain::{ParamDomain, UvDomain};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::jet::SurfaceJet;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Definition;
use scx_surface::Surface;
use scx_surface::blend::{
    Blend, ExactRound, JointEnd, Law, Measure, NetJoint, RailError, RailJoint, RailKnot, RailSpan,
    Section, Side, Size as DefSize, Station, Support, TangentClose, rail_curve_closed,
};

use crate::TraceError;
use crate::angle;
use crate::chain::{Chain, ROUNDING, accuracy, curve_of, decide_sides, read};
use crate::closed::{self, Closed};
use crate::size::{Chamfer, Size, SizeError};
use crate::unroll;

mod centre;
mod neighbour;
mod past_end;
mod rest;
mod roll_on;
mod sections;
pub(crate) use past_end::past_end;
pub(crate) use roll_on::{
    Crossing, Toward, chained as roll_on_chained, joins_at_crossing as roll_on_joins_at_crossing,
    next_of as roll_on_next, piece as roll_on_piece, to_end as roll_on_to_end,
};
pub(crate) use sections::SETTLED;
pub(crate) use sections::{Chord, chords_at, span as station_span};

const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

/// The depth of the halving that tells a span's cell against a face where the whole cell is
/// not proved inside: a search for the first point outside, not a retry (the span stands).
const CELL_DEPTH: u32 = 3;

/// The closing piece toward a vanishing end ([`Tracer::closing`]).
enum Closing {
    /// Certified, with the end's spine parameter.
    Closed(f64, TangentClose),
    /// Certified, but a rail open toward the end is not proved on its face along it: the
    /// end's spine parameter and the piece.
    OffFace(f64, TangentClose),
    /// No piece: the end does not vanish, a support does not take the vertex's foot, or the
    /// piece is not certified ([`Blend::tangent_close`]).
    Unproved,
}

/// How many times a closing piece's run in a face's parameters is cut in half to prove it on
/// the face up to the end's tolerance ball ([`Tracer::closing_on_faces`]).
const CLOSE_DEPTH: u32 = 24;

/// How many times a piece off that end is cut in the proof of the closing piece that stands
/// for one shorter than the resolution ([`Tracer::close_from_back`]): deeper than
/// [`CELL_DEPTH`], for this proof is not followed by a march that decides the rest.
const BACK_DEPTH: u32 = 10;

/// How many stations, and steps that fail, [`Tracer::approach`] tries.
const APPROACH: u32 = 8;

/// The share of what is left to a vanishing end that one of [`Tracer::approach`]'s steps
/// takes at most.
const APPROACH_SHARE: f64 = 0.25;

/// How far below zero `1 - r k` may read before a face is taken as curving tighter than the
/// offset `r` ([`TraceError::TooTight`]): the pin's focal margin, so a face exactly as wide as
/// the offset (a chamfer across a whole top, to a cone's apex) is not refused.
const FOCAL: f64 = 1e-6;

/// The share of the tolerance the step rule aims the Hermite remainder at.
const AIM: f64 = 0.5;

/// How far past the length its rules ask a step may run to end at a knot of the spine: the
/// Hermite remainder, its fourth power, stays at three quarters of the tolerance.
const STRETCH: f64 = 1.1;

/// How many steps before a knot of the spine the march evens them out.
const EVEN_STEPS: f64 = 4.0;

/// The most the spine's tangent or a support's normal along a rail turns over one span, in
/// radians: the step rule's second limit (`Tracer::step`).
const TURN: f64 = 0.125;

/// How often a sampled trace halves a step whose span's measured deviation passes the
/// tolerance before it keeps the span ([`Tracer::knot_at`]).
const SAMPLED_HALVINGS: u32 = 24;

/// The power of the aim over the bound such a step is shortened by: the bound falls as the
/// step's eighth power or so while its series is wide (the net's `SPLIT_RATE`). A step just
/// over the tolerance is so cut by a tenth: halved, its bound would fall so far that the next
/// step asked twice its length, and would be over again.
const CUT_RATE: f64 = 0.125;

/// The contraction a step aims its span's box test at: [`RailKnot::rate`] times the step.
const CONTRACTION: f64 = 0.15;

/// How many times shorter than the rails' own step the box test's may be at the first knot
/// before the trace is the pin's sampled one ([`Tracer::contracted`], row `BB1b`).
///
/// The ratio measures how far the station system's interval evaluation over a span
/// overestimates the rails' own curving: past a few hundred, the span series' enclosures
/// are wrapping, not shape (on `14755-round-between-cone-and-plane-chamfers` the fourth
/// coefficient over a span reads about 1e9 times its value at a point), and the march and
/// the net take thousands of knots where the rails ask for tens. The fillets corpus's
/// first knots fall in two groups with an empty band between them: up to 325, and from 454
/// on (454 the cone-and-plane round above, 544 one on an edge 87 long; the far-centred
/// crown reads 505 to 829). The bound sits near the middle of that band, so no case lies
/// close to it on either side (row `PF100`).
const CONTRACTED: f64 = 390.0;

/// The most spans one leg of the march takes: a leg that needs more stops with
/// [`TraceError::Stalled`]. Where the rails' system turns ill-conditioned the step rule's
/// contraction limit shrinks the step toward a point the march may never pass (the fillets
/// corpus has two such legs, still shrinking after 36,000 spans), and the budget only meters
/// that spin at about a millisecond a span. The longest leg the corpus completes takes about
/// 29,500 spans (research 80, the `BL18b` as built section), under half of this.
const MAX_SPANS: usize = 65_536;

/// How a rail ends at one end of its run.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum TraceEnd {
    /// It leaves its face: the face holds the rail's point at the first parameter of
    /// `bracket` (along the march) and not at the second, which is where the rail ends, its
    /// foot within the tolerance of the first's.
    Boundary {
        /// The parameters inside and outside, in the order the march met them.
        bracket: [f64; 2],
    },
    /// The chain runs on into its next edge at this vertex.
    Join {
        /// The vertex.
        vertex: VertexId,
    },
    /// The trace cannot continue (the spine run out of its reach past an open end with the
    /// rail still on its face, or a station past the edge's end not certified): the rail
    /// ends at `t`, inside its face.
    RunsOut {
        /// The last parameter reached.
        t: f64,
    },
    /// The faces meet tangentially at the edge's end: the round runs to nothing there, its
    /// rails meeting at the vertex over a closing piece certified only backward
    /// ([`Run::closes`], research 80 `BL52d`).
    Vanishes {
        /// The vertex.
        vertex: VertexId,
    },
}

/// One edge's traced round: the blend with its traced rails, the certified spans, and each
/// rail's run and ends.
#[derive(Debug, Clone, PartialEq)]
pub struct Run {
    edge: EdgeId,
    faces: [FaceId; 2],
    blend: Blend,
    spans: Vec<RailSpan>,
    rails: [[f64; 2]; 2],
    ends: [[TraceEnd; 2]; 2],
    exact: Option<ExactRound>,
    closed: Option<Closed>,
    joints: Vec<NetJoint>,
    closes: [Option<TangentClose>; 2],
    past: [bool; 2],
    sampled: Option<Owed>,
    /// How far the march may run past each end: the WR-609 reach, an arc's closing
    /// extension or a law's held span ([`past_end`]).
    lims: [f64; 2],
    /// The tolerance it was traced to.
    tol: f64,
    /// Per support, the certified distance of a closed chamfer's support net from its face's
    /// exact offset, where the pin's swapped one in ([`Run::swapped`]).
    swapped: [Option<f64>; 2],
    /// Per end, where the march stalled after a rail had left its face toward it, at an end
    /// the plan settles by its roll-on to an End (the parameter and the last step,
    /// [`Run::stall`]).
    stalls: [Option<[f64; 2]>; 2],
}

impl Run {
    /// Where the march toward end `end` stalled after a rail had already left its face
    /// toward that end, an end the plan gave as one its roll-on to an End settles before the
    /// march ([`closed::Rims::to_ends`], the pin's #2406: past the rollover the ball on the
    /// support it left may turn back short of the edge's end, its trace going on without the
    /// end's section). The leg runs out there, and the plan refuses the run
    /// `TraceError::Stalled` where its roll-on to the End then does not build.
    #[must_use]
    pub(crate) fn stall(&self, end: usize) -> Option<TraceError> {
        let [t, step] = self.stalls.get(end).copied().flatten()?;
        Some(TraceError::Stalled {
            edge: self.edge,
            t,
            step,
        })
    }

    /// Per support, where the support is the pin's net of a closed chamfer on an offset
    /// (research 88 `PF960`), its certified distance from the face's exact offset, the copy's
    /// gap across the seam included: the rail's pcurve is checked against the face, with this
    /// added to its reach. `None` where the support is the face's surface.
    #[must_use]
    pub const fn swapped(&self) -> [Option<f64>; 2] {
        self.swapped
    }

    /// The edge (the spine is its curve, by its own parameter).
    #[must_use]
    pub const fn edge(&self) -> EdgeId {
        self.edge
    }

    /// The faces, in the order of the edge's fins: support `i` is face `i`'s surface.
    #[must_use]
    pub const fn faces(&self) -> [FaceId; 2] {
        self.faces
    }

    /// Which rails run on their supports continued past their faces ([`trace_past`]):
    /// such a rail is not judged against its face, so it ends only at a join or the
    /// march's limit, wherever its face ends.
    #[must_use]
    pub const fn past(&self) -> [bool; 2] {
        self.past
    }

    /// The tolerance it was traced to: its stored rails' distance from the exact feet is
    /// certified within it.
    pub(crate) const fn tolerance(&self) -> f64 {
        self.tol
    }

    /// The proof a run traced by the pin's sampled trace owes: [`Owed::TraceAtSeam`] where a
    /// rail runs across its face's own seam, its support unrolled there (research 80
    /// `SE1h`, `SE1j`) or a net with its period (research 88 `PF717`),
    /// [`Owed::TraceContraction`] where the certified march's steps are held far under the
    /// rails' own by its box test (row `BB1b`). Such a run's net is built by the pin's
    /// sampled fit and recorded as owing this. `None` for a certified trace.
    #[must_use]
    pub const fn sampled(&self) -> Option<Owed> {
        self.sampled
    }

    /// The blend, its rails the traced ones.
    #[must_use]
    pub const fn blend(&self) -> &Blend {
        &self.blend
    }

    /// The rail joints the trace crossed, in increasing spine parameter: the blend's net is
    /// built across them ([`Blend::to_nurbs_across`]).
    #[must_use]
    pub fn joints(&self) -> &[NetJoint] {
        &self.joints
    }

    /// The certified spans, in increasing spine parameter, covering both rails' runs; none
    /// where the run is closed-form ([`Run::closed_form`]).
    #[must_use]
    pub fn spans(&self) -> &[RailSpan] {
        &self.spans
    }

    /// Each rail's run of spine parameters, start and end.
    #[must_use]
    pub const fn rails(&self) -> [[f64; 2]; 2] {
        self.rails
    }

    /// How each rail ends, at its run's start and end.
    #[must_use]
    pub const fn ends(&self) -> [[TraceEnd; 2]; 2] {
        self.ends
    }

    /// The analytic surface the round is, where it is one ([`Blend::exact`]): a chord on a
    /// circle is a cone, a ball along a line a cylinder (a function of the definition).
    #[must_use]
    pub const fn exact(&self) -> Option<ExactRound> {
        self.exact
    }

    /// Whether the run is closed-form (research 80, OF4f): a ball of one radius along a line
    /// or about a circle's axis, its rails the spine's rigid copies through the feet and
    /// nothing marched, so it has no spans.
    #[must_use]
    pub const fn closed_form(&self) -> bool {
        self.closed.is_some()
    }

    pub(crate) const fn closed(&self) -> Option<&Closed> {
        self.closed.as_ref()
    }

    /// Whether the run is joined at `v` to its chain's next link.
    fn joined_at(&self, v: Option<VertexId>) -> bool {
        v.is_some_and(|v| {
            self.ends
                .iter()
                .flatten()
                .any(|e| *e == TraceEnd::Join { vertex: v })
        })
    }

    /// The closing pieces at the run's start and end where it vanishes there
    /// ([`TraceEnd::Vanishes`]): both rails run straight from the last certified station to
    /// the vertex's feet.
    #[must_use]
    pub const fn closes(&self) -> [Option<TangentClose>; 2] {
        self.closes
    }

    /// Over the closing pieces, the largest backward bound: how far their balls stand
    /// from tangent to both supports ([`TangentClose::gap`] halved). It does not bound the
    /// distance to the exact feet, which [`Run::bound`] does over the spans. `None` where
    /// the run has no closing piece.
    #[must_use]
    pub fn backward(&self) -> Option<f64> {
        self.closes
            .iter()
            .flatten()
            .map(|c| 0.5 * c.gap())
            .reduce(f64::max)
    }

    /// An upper bound on the distance from a stored rail's point to the exact foot, over
    /// both rails' runs: certified by the spans, or a closed-form run's rounding-level bound
    /// ([`Run::closed_form`]).
    #[must_use]
    pub fn bound(&self) -> f64 {
        if let Some(c) = &self.closed {
            return c.bound;
        }
        let mut b = 0.0_f64;
        for s in &self.spans {
            let [a, z] = s.t();
            for (j, run) in self.rails.iter().enumerate() {
                let [lo, hi] = *run;
                if lo <= a && z <= hi {
                    b = b.max(s.bound().get(j).copied().unwrap_or(f64::INFINITY));
                }
            }
        }
        b
    }

    /// [`Run::bound`] over the rails as built, `over[j]` of rail `j` (row `TB16`): only
    /// the spans that meet a rail's built run count. A rail trimmed short of its traced
    /// run (a run-out's crossing, row `BL35`) leaves out the spans past its end, where the
    /// trace ran on beyond the face.
    #[must_use]
    pub fn bound_over(&self, over: [[f64; 2]; 2]) -> f64 {
        if let Some(c) = &self.closed {
            return c.bound;
        }
        let mut b = 0.0_f64;
        for s in &self.spans {
            let [a, z] = s.t();
            for (j, run) in over.iter().enumerate() {
                let [lo, hi] = *run;
                if a < hi && lo < z {
                    b = b.max(s.bound().get(j).copied().unwrap_or(f64::INFINITY));
                }
            }
        }
        b
    }
}

/// A chain's traced rounds, one run per edge, in chain order.
#[derive(Debug, Clone, PartialEq)]
pub struct Trace {
    runs: Vec<Run>,
    /// The links started off their middles (row `PT15e`), each with its first station: the
    /// middle did not trace, so a trace across seams ([`trace_across_seams`]) may start them
    /// otherwise.
    restarted: Vec<(EdgeId, f64)>,
    /// Whether the runs are traced on their centre conics ([`centre`]).
    centred: bool,
}

impl Trace {
    /// Row `PF22-e`: whether this trace, traced without neighbours, is what a trace across
    /// seams ([`trace_across_seams`]) traces: a neighbour is tried only where a link's
    /// station does not trace, and every link of this one traced at its middle. A plan
    /// across seams takes it from the plan before, not tracing the chain again.
    pub(crate) const fn across_seams(&self) -> bool {
        self.restarted.is_empty()
    }

    /// Row `PF840`: the run of `edge` a trace across seams, on its centre conics or not as
    /// `centred` says, traces again as it is here when it starts at `first` (`None` for the
    /// link's middle): [`Self::across_seams`]'s reason, link by link.
    fn same_across_seams(&self, edge: EdgeId, centred: bool, first: Option<f64>) -> Option<&Run> {
        let started = self.restarted.iter().find(|(e, _)| *e == edge);
        // beside a still ball (row `PF896`) a link's end is set by the ball's run: traced again
        let still = self
            .runs
            .iter()
            .any(|r| r.closed().is_some_and(|c| c.still.is_some()));
        if still || self.centred != centred || started.map(|&(_, t)| t) != first {
            return None;
        }
        self.runs.iter().find(|r| r.edge() == edge)
    }

    /// Whether a run lies off its edge's own faces (row `BL16u`).
    pub(crate) fn off(&self, body: &Brep) -> bool {
        self.runs.iter().any(|r| off_own(body, r))
    }

    /// The runs.
    #[must_use]
    pub fn runs(&self) -> &[Run] {
        &self.runs
    }

    /// Row `BL23`: rail `rail` of run `run`, which left its face at end `end` only past the
    /// end face's plane ([`crate::plan`]), runs out there instead, at `t`, the last
    /// parameter it was on its face; its leave there is dropped from a closed-form run's.
    pub(crate) fn run_out(&mut self, run: usize, rail: usize, end: usize, t: f64) {
        let Some(r) = self.runs.get_mut(run) else {
            return;
        };
        if let Some(slot) = r.ends.get_mut(rail).and_then(|e| e.get_mut(end)) {
            *slot = TraceEnd::RunsOut { t };
        }
        if let Some(slot) = r.rails.get_mut(rail).and_then(|e| e.get_mut(end)) {
            *slot = t;
        }
        if let Some(c) = &mut r.closed {
            c.leaves.retain(|l| !(l.rail() == rail && l.end() == end));
        }
    }
}

/// The round or chamfer of `size` and `section` along `chain` of `body`, its rails
/// within about `tolerance` of the exact feet (the crate docs). Each work unit is one
/// station, one rail knot, one span (two) or one cell.
///
/// # Errors
///
/// The [`TraceError`] causes: the knife-edge rule's ([`TraceError::Smooth`],
/// [`TraceError::Osculating`], [`TraceError::KnifeEdge`]), a first foot outside its face or
/// on another root, a station or span along an edge not certified (never retried with a
/// smaller step), the size's at the edge ([`TraceError::Size`]), a ball too big for a
/// face's curvature ([`TraceError::TooTight`]), a leg past its most spans
/// ([`TraceError::Stalled`]), the blend definition's, the budget's and the stop's.
pub fn trace(
    body: &Brep,
    chain: &Chain,
    size: &Size,
    section: Section,
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Trace, TraceError> {
    traced(
        body,
        chain,
        size,
        section,
        tolerance,
        &[],
        false,
        &closed::Rims::new(body),
        budget,
        stop,
    )
}

/// [`trace`] with the closed chains' rims `rims`.
#[allow(clippy::too_many_arguments)]
pub(crate) fn trace_on_rims(
    body: &Brep,
    chain: &Chain,
    size: &Size,
    section: Section,
    tolerance: Length,
    rims: &closed::Rims<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Trace, TraceError> {
    traced(
        body,
        chain,
        size,
        section,
        tolerance,
        &[],
        false,
        rims,
        budget,
        stop,
    )
}

/// Row `BL16u`: [`trace`], with a link whose foot is off its face from the start (where
/// [`trace`] refuses [`TraceError::StartsOutside`]) traced on a smooth neighbour of that face
/// instead, the first in the face's loop order whose run starts on its face and marches. The
/// insert does not splice such a run yet, so [`crate::blend`] plans with [`trace`].
///
/// # Errors
///
/// [`trace`]'s.
pub fn trace_across_seams(
    body: &Brep,
    chain: &Chain,
    size: &Size,
    section: Section,
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Trace, TraceError> {
    traced(
        body,
        chain,
        size,
        section,
        tolerance,
        &[],
        true,
        &closed::Rims::new(body),
        budget,
        stop,
    )
}

/// [`trace_across_seams`], and whether a run was traced off its edge's own faces before it
/// ended. `before` is [`trace_on_rims`]'s trace of
/// the same chain, whose links that start where they did there are not traced again.
#[allow(clippy::too_many_arguments)]
pub(crate) fn trace_tried(
    body: &Brep,
    chain: &Chain,
    size: &Size,
    section: Section,
    tolerance: Length,
    before: Option<&Trace>,
    rims: &closed::Rims<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> (Result<Trace, TraceError>, bool) {
    traced_off(
        body,
        chain,
        size,
        section,
        tolerance,
        &[],
        None,
        true,
        before,
        rims,
        budget,
        stop,
    )
}

/// Row `BL16r`: [`trace`] with every rail on a face of `past` marched on its support
/// continued past the face, the plane or other surface extended, not trimmed. Such a rail
/// never leaves: its first foot may lie off its face (where [`trace`] refuses
/// [`TraceError::StartsOutside`], an [`crate::Overflow::Off`] link), and it runs on to the
/// join or the march's limit ([`Run::past`]). A rail on any other face ends where it
/// leaves, as in [`trace`], or, where its first foot lies off its face or the first station
/// is not decided there, runs on a smooth neighbour of its face as in
/// [`trace_across_seams`] (row `BL63`). Each span is certified as [`trace`]'s are, on the support's
/// surface, so [`Run::bound`] holds for the continued rails too; a run with a continued
/// rail is always marched, never the closed-form run (that one ends its rails on the
/// face's boundary), and its [`Run::exact`] is the blend's own closed form where the
/// supports allow one (a chamfer between planes is a plane).
///
/// The sheet runs past the face for a later cut: by the faces beyond it, which this does
/// not do.
///
/// # Errors
///
/// As [`trace`], less [`TraceError::StartsOutside`] on a face of `past`.
#[allow(clippy::too_many_arguments)]
pub fn trace_past(
    body: &Brep,
    chain: &Chain,
    size: &Size,
    section: Section,
    tolerance: Length,
    past: &[FaceId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Trace, TraceError> {
    traced_past(
        body,
        chain,
        size,
        section,
        tolerance,
        past,
        &closed::Rims::new(body),
        budget,
        stop,
    )
}

/// [`trace_past`], the faces' edges listed in `rims` ([`closed::Rims`]).
#[allow(clippy::too_many_arguments)]
pub(crate) fn traced_past(
    body: &Brep,
    chain: &Chain,
    size: &Size,
    section: Section,
    tolerance: Length,
    past: &[FaceId],
    rims: &closed::Rims<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Trace, TraceError> {
    traced(
        body, chain, size, section, tolerance, past, true, rims, budget, stop,
    )
}

/// Row `PF997`: [`trace_on_rims`] with the chain's end link `link`, whose first station is off
/// its face ([`TraceError::StartsOutside`]), traced with both rails on their supports
/// continued ([`Run::past`]), as [`trace_past`] continues a face of every link: the pin's rail
/// past the chain's end, which its End trims (`leaves_past_an_end`). Every other link is
/// traced as [`trace_on_rims`] traces it.
#[allow(clippy::too_many_arguments)]
pub(crate) fn trace_past_end(
    body: &Brep,
    chain: &Chain,
    size: &Size,
    section: Section,
    tolerance: Length,
    link: EdgeId,
    rims: &closed::Rims<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Trace, TraceError> {
    traced_off(
        body,
        chain,
        size,
        section,
        tolerance,
        &[],
        Some(link),
        false,
        None,
        rims,
        budget,
        stop,
    )
    .0
}

#[allow(clippy::too_many_arguments)]
fn traced(
    body: &Brep,
    chain: &Chain,
    size: &Size,
    section: Section,
    tolerance: Length,
    past: &[FaceId],
    neighbours: bool,
    rims: &closed::Rims<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Trace, TraceError> {
    traced_off(
        body, chain, size, section, tolerance, past, None, neighbours, None, rims, budget, stop,
    )
    .0
}

/// [`traced`], and whether a run was traced off its edge's own faces (row `BL16u`) before
/// it ended, with a trace or a refusal.
#[allow(clippy::too_many_arguments)]
fn traced_off(
    body: &Brep,
    chain: &Chain,
    size: &Size,
    section: Section,
    tolerance: Length,
    past: &[FaceId],
    past_link: Option<EdgeId>,
    neighbours: bool,
    before: Option<&Trace>,
    rims: &closed::Rims<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> (Result<Trace, TraceError>, bool) {
    let go = |centred: bool, budget: &mut Budget| {
        let mut off = false;
        let trace = trace_links(
            body, chain, size, section, tolerance, past, past_link, neighbours, centred, before,
            rims, &mut off, budget, stop,
        );
        (trace, off)
    };
    let (trace, off) = go(false, budget);
    let first = match trace {
        Err(
            first @ (TraceError::Station { edge, .. }
            | TraceError::Folds { edge, .. }
            | TraceError::Stalled { edge, .. }
            | TraceError::StartsOutside { edge, .. }),
        ) if past.is_empty() && past_link.is_none() && centre::may_hold(body, edge) => first,
        trace => return (trace, off),
    };
    // where a plane square to an edge misses the ball's centre, or holds a ball whose foot is
    // beyond the arc (row `PF900`), the whole chain once more on its centre conics ([`centre`]),
    // kept where its balls meet at the joins; else the first error
    let (again, again_off) = go(true, budget);
    let joined = again.and_then(|t| {
        centre::joined(body, chain, t.runs(), tolerance.mm(), budget).map(|ok| ok.then_some(t))
    });
    match joined {
        Ok(Some(t)) => (Ok(t), again_off),
        Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => (Err(e), off),
        _ => (Err(first), off),
    }
}

#[allow(clippy::too_many_arguments)]
fn trace_links(
    body: &Brep,
    chain: &Chain,
    size: &Size,
    section: Section,
    tolerance: Length,
    past: &[FaceId],
    past_link: Option<EdgeId>,
    neighbours: bool,
    centred: bool,
    before: Option<&Trace>,
    rims: &closed::Rims<'_>,
    off: &mut bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Trace, TraceError> {
    let links = chain.links();
    let n = links.len();
    let mut runs: Vec<Run> = Vec::with_capacity(n);
    let mut asked = Vec::with_capacity(n);
    let mut restarted = Vec::new();
    let measured = crate::chain::measure_chain(body, chain, size.scale().mm(), budget, stop);
    let measured = crate::wedge::unfold(body, chain, size, section, measured, budget)?;
    // each link's first face on the chain's side (#24995)
    let sizes = chain.link_sizes(body, size);
    let size_of = |e: EdgeId| {
        links
            .iter()
            .position(|l| l.edge() == e)
            .and_then(|k| sizes.get(k))
            .unwrap_or(size)
            .clone()
    };
    // row PF997: the link past the chain's end has both its rails on their supports continued
    let own_past: Vec<FaceId> = past_link
        .and_then(|e| body.edge(e))
        .map_or_else(Vec::new, |edge| edge.fins().map(|f| f.face).collect());
    let ask_of = |e: EdgeId,
                  m: crate::chain::Measured,
                  joins: [Option<VertexId>; 2],
                  beside: [Option<EdgeId>; 2]| LinkAsk {
        body,
        rims,
        e,
        m,
        joins,
        beside,
        size: size_of(e),
        section,
        tol: tolerance.mm(),
        past: if past_link == Some(e) {
            &own_past
        } else {
            past
        },
        neighbours,
        centred,
        stop,
    };
    for ((k, link), m) in links.iter().enumerate().zip(measured) {
        let same = |first| before.and_then(|b| b.same_across_seams(link.edge(), centred, first));
        let (joins, beside) = link_context(body, chain, k, *link)?;
        if let Some(r) = same(None) {
            *off |= off_own(body, r);
            asked.push((m, None, joins, beside, [None; 2]));
            runs.push(r.clone());
            continue;
        }
        let (_, tv) = curve_of(body, link.edge())?;
        let ask = ask_of(link.edge(), m, joins, beside);
        let Started {
            first,
            out: mut r,
            before: ran_on,
        } = started::<Whole, _>(&ask, n, tv, same, budget)?;
        if let Some(t) = first {
            restarted.push((link.edge(), t));
        }
        // the trace before ran a restarted link on already
        let most_on = if ran_on { 0 } else { crate::runout::RUN_ON };
        // a rail that ran out at an open end short of its support's edge there runs on
        // until it crosses it (row `PT10b`, [`crate::runout::run_on`])
        let mut on = [None; 2];
        for _ in 0..most_on {
            let want = crate::runout::run_on(body, &r, joins, tv, on, budget, stop).map_err(
                |m| match m {
                    crate::runout::Missed::Exhausted(x) => TraceError::Exhausted(x),
                    _ => TraceError::Stopped,
                },
            )?;
            if want == [None; 2] {
                break;
            }
            for (slot, w) in on.iter_mut().zip(want) {
                if w.is_some() {
                    *slot = w;
                }
            }
            r = ask.run::<Whole>(first, on, budget)?;
        }
        *off |= off_own(body, &r);
        asked.push((m, first, joins, beside, on));
        runs.push(r);
    }
    // a link beside a still ball ends on the section through its centre (row `PF896`), which
    // need not be at the vertex they join at
    let mut again: Vec<Option<[Option<f64>; 2]>> = vec![None; n];
    for (k, still) in runs.iter().enumerate() {
        let Some(c) = still.closed().and_then(|c| c.still) else {
            continue;
        };
        for (j, (r, (_, _, joins, beside, on))) in runs.iter().zip(&asked).enumerate() {
            if j == k || r.closed().is_some_and(|c| c.still.is_some()) {
                continue;
            }
            for (end, (join, e)) in joins.iter().zip(beside).enumerate() {
                if *e != Some(still.edge()) || !still.joined_at(*join) {
                    continue;
                }
                budget.charge(1)?;
                if let Some(t) = closed::still::section(body, r, end, c)?
                    && let Some(slot) = again.get_mut(j)
                    && let Some(to) = slot.get_or_insert(*on).get_mut(end)
                {
                    *to = Some(t);
                }
            }
        }
    }
    // a joint that turns within the pin's tangency tolerance (row `PF979`): the sections square
    // to each link's own edge at the vertex hold two balls `size` times the turn apart, so one
    // link runs on or back to the section of its spine that holds the other's ball there, one
    // section both reach (the pin's Join). The next link moves where its spine has that
    // section, else the one before
    let pairs = n - usize::from(!chain.is_closed());
    for k in 0..pairs {
        let next = (k + 1) % n;
        let (Some(a), Some(b), Some(la), Some(lb)) =
            (runs.get(k), runs.get(next), links.get(k), links.get(next))
        else {
            continue;
        };
        let still = |r: &Run| r.closed().is_some_and(|c| c.still.is_some());
        let edge = body
            .edge(la.edge())
            .ok_or_else(|| TraceError::NoEdge { edge: la.edge() })?;
        let v = if la.is_forward() {
            edge.end().id()
        } else {
            edge.start().id()
        };
        if still(a) || still(b) || !chain.turns_at(v) {
            continue;
        }
        let (ea, eb) = (usize::from(la.is_forward()), usize::from(!lb.is_forward()));
        let mut moved = None;
        for (from, fe, to, te, j) in [(a, ea, b, eb, next), (b, eb, a, ea, k)] {
            let Some((c, _)) = centre::end_ball(body, from, fe, budget)? else {
                continue;
            };
            if let Some(t) = closed::still::section(body, to, te, c)? {
                moved = Some((j, te, t));
                break;
            }
        }
        if let Some((j, end, t)) = moved
            && let Some((_, _, _, _, on)) = asked.get(j)
            && let Some(slot) = again.get_mut(j)
            && let Some(to) = slot.get_or_insert(*on).get_mut(end)
        {
            *to = Some(t);
        }
    }
    // a smooth joint where one link's rail crosses the seam onto the other's face before the
    // join (rows `PF1006`, `PF1017`): the link runs to its crossing and the other to the
    // section that holds its ball there, one section both reach (the pin's Join), and no
    // roll-on piece is built between them. Where the other's spine holds no section there,
    // neither moves and the plan reads the crossing as its roll-on piece (row `BL47b`).
    for k in 0..pairs {
        let next = (k + 1) % n;
        let (Some(a), Some(b), Some(la), Some(lb)) =
            (runs.get(k), runs.get(next), links.get(k), links.get(next))
        else {
            continue;
        };
        let still = |r: &Run| r.closed().is_some_and(|c| c.still.is_some());
        let edge = body
            .edge(la.edge())
            .ok_or_else(|| TraceError::NoEdge { edge: la.edge() })?;
        let v = if la.is_forward() {
            edge.end().id()
        } else {
            edge.start().id()
        };
        if still(a) || still(b) || chain.turns_at(v) {
            continue;
        }
        let (ea, eb) = (usize::from(la.is_forward()), usize::from(!lb.is_forward()));
        let mut moved = Vec::new();
        for (from, fe, jf, to, te, jt) in [(a, ea, k, b, eb, next), (b, eb, next, a, ea, k)] {
            let Some((t, c)) = centre::crossing_ball(body, from, fe, to, te, budget, stop)? else {
                continue;
            };
            match closed::still::held(body, to, te, c)? {
                Some(closed::still::Held::At(s)) => moved.extend([(jf, fe, t), (jt, te, s)]),
                Some(closed::still::Held::Vertex) => moved.push((jf, fe, t)),
                None => {}
            }
            break;
        }
        for (j, end, t) in moved {
            if let Some((_, _, _, _, on)) = asked.get(j)
                && let Some(slot) = again.get_mut(j)
                && let Some(to) = slot.get_or_insert(*on).get_mut(end)
            {
                *to = Some(t);
            }
        }
    }
    for ((r, on), (m, first, joins, beside, _)) in runs.iter_mut().zip(again).zip(asked) {
        if let Some(on) = on {
            *r = ask_of(r.edge(), m, joins, beside).run::<Whole>(first, on, budget)?;
            *off |= off_own(body, r);
        }
    }
    Ok(Trace {
        runs,
        restarted,
        centred,
    })
}

/// A link's joins (its edge's start vertex, then its end's, where the chain goes on there)
/// and the links across them, the run's start side first.
type Context = ([Option<VertexId>; 2], [Option<EdgeId>; 2]);

/// The [`Context`] of `link`, link `k` of `chain`.
fn link_context(
    body: &Brep,
    chain: &Chain,
    k: usize,
    link: crate::chain::Link,
) -> Result<Context, TraceError> {
    let links = chain.links();
    let n = links.len();
    let has_prev = k > 0 || chain.is_closed();
    let has_next = k + 1 < n || chain.is_closed();
    let (start_join, end_join) = if link.is_forward() {
        (has_prev, has_next)
    } else {
        (has_next, has_prev)
    };
    let edge = body
        .edge(link.edge())
        .ok_or_else(|| TraceError::NoEdge { edge: link.edge() })?;
    let joins = [
        start_join.then(|| edge.start().id()),
        end_join.then(|| edge.end().id()),
    ];
    let prev = k
        .checked_sub(1)
        .or_else(|| chain.is_closed().then(|| n - 1));
    let next = (k + 1 < n)
        .then_some(k + 1)
        .or_else(|| chain.is_closed().then_some(0));
    let edge_of = |i: Option<usize>| i.and_then(|i| links.get(i)).map(crate::chain::Link::edge);
    let beside = if link.is_forward() {
        [edge_of(prev), edge_of(next)]
    } else {
        [edge_of(next), edge_of(prev)]
    };
    Ok((joins, beside))
}

/// How far [`run`] traces a link (row `PF987`): the whole run, or only as far as its first
/// station, to read whether that station starts on the link's faces.
trait Reach {
    /// What the trace gives.
    type Out;
    /// The answer for a traced run.
    fn ran(run: Run) -> Self::Out;
    /// The answer where the first station is on both faces, if the trace stops there.
    fn first_on() -> Option<Self::Out>;
    /// Whether the trace stops at its first station once solved ([`Self::solved`]), so the
    /// closed-form run, which tells its feet against the faces as it goes, is not tried.
    const SOLVED: bool = false;
    /// The answer at the first station once solved, before its feet are told against the
    /// faces, if the trace stops there.
    fn solved(_faces: [FaceId; 2], _station: Station) -> Option<Self::Out> {
        None
    }
}

/// The whole run.
struct Whole;

impl Reach for Whole {
    type Out = Run;
    fn ran(run: Run) -> Run {
        run
    }
    fn first_on() -> Option<Run> {
        None
    }
}

/// Only the first station (row `PF987`): the link starts on its faces.
struct FirstStation;

impl Reach for FirstStation {
    type Out = ();
    fn ran(_: Run) {}
    fn first_on() -> Option<()> {
        Some(())
    }
}

/// The first station where it is solved, before it is told against the faces (row `PF996`,
/// [`contact`]). A closed-form run has its feet on both faces already, and answers `None`.
struct AtFirst;

impl Reach for AtFirst {
    type Out = Option<Contact>;
    const SOLVED: bool = true;
    fn ran(_: Run) -> Option<Contact> {
        None
    }
    fn first_on() -> Option<Option<Contact>> {
        None
    }
    fn solved(faces: [FaceId; 2], station: Station) -> Option<Option<Contact>> {
        Some(Some(Contact { faces, station }))
    }
}

/// One link's run as [`trace_links`] asks it, all but where it starts and how far its rails
/// run on past an open end.
struct LinkAsk<'a, 'b> {
    body: &'a Brep,
    rims: &'a closed::Rims<'b>,
    e: EdgeId,
    m: crate::chain::Measured,
    joins: [Option<VertexId>; 2],
    beside: [Option<EdgeId>; 2],
    size: Size,
    section: Section,
    tol: f64,
    past: &'a [FaceId],
    neighbours: bool,
    centred: bool,
    stop: &'a Stop,
}

impl LinkAsk<'_, '_> {
    /// [`run`] from `first` (the edge's middle where `None`), its rails run on to `on`.
    fn run<R: Reach>(
        &self,
        first: Option<f64>,
        on: [Option<f64>; 2],
        budget: &mut Budget,
    ) -> Result<R::Out, TraceError> {
        run::<R>(
            self.body,
            self.rims,
            self.e,
            self.m,
            first,
            self.joins,
            self.beside,
            &self.size,
            self.section,
            self.tol,
            self.past,
            self.neighbours,
            self.centred,
            on,
            budget,
            self.stop,
        )
    }
}

/// Where a link starts ([`started`]): the station it is first traced from (`None` at its
/// middle), the answer there, and whether that answer is the trace before's.
struct Started<O> {
    first: Option<f64>,
    out: O,
    before: bool,
}

/// The link of `ask`, in a chain of `n` links, traced from where it starts. A link of a
/// longer chain whose feet are off its faces at its middle (a wall standing over the chain's
/// end, an end running out past the body's outline) starts where they are on (row `PT15e`):
/// its first station is tried toward each join in turn, the march then reaching the end as
/// from the middle, and at each join last, in closed form only. `same` gives the trace
/// before's run where that started the link at the station given; `tv` is the edge's
/// parameter range.
fn started<'r, R: Reach, S: Fn(Option<f64>) -> Option<&'r Run>>(
    ask: &LinkAsk<'_, '_>,
    n: usize,
    tv: [f64; 2],
    same: S,
    budget: &mut Budget,
) -> Result<Started<R::Out>, TraceError> {
    match ask.run::<R>(None, [None; 2], budget) {
        Err(outside @ TraceError::StartsOutside { face, .. })
            if n > 1 && !split_at_join(ask.body, face, ask.joins) =>
        {
            for t in starts(tv, ask.joins) {
                budget.charge(1)?;
                // the trace before started the link here, and ran it on already
                if let Some(r) = same(Some(t)) {
                    return Ok(Started {
                        first: Some(t),
                        out: R::ran(r.clone()),
                        before: true,
                    });
                }
                match ask.run::<R>(Some(t), [None; 2], budget) {
                    Ok(out) => {
                        return Ok(Started {
                            first: Some(t),
                            out,
                            before: false,
                        });
                    }
                    Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(e),
                    // a station that does not trace from there is no start: the link
                    // stays off its faces, as from its middle
                    Err(_) => {}
                }
            }
            Err(outside)
        }
        r => r.map(|out| Started {
            first: None,
            out,
            before: false,
        }),
    }
}

/// Row `PF987`: the edge and face of the first link of `chain` where that link's first
/// station starts off the face, as [`trace`] (or, with `neighbours`, [`trace_across_seams`])
/// starts that link: at its middle, then toward its join (row `PT15e`). Only the first
/// stations are traced, never the run; `None` where one is on both faces, or the link is
/// refused another way. The pin judges each edge of a chain on its own (one fillet solver
/// per edge, `FilletExecutive::load_fillet_solver`), so it reads an end link's overflow from
/// either end; this reads the other end's link of a walk that stopped at its first.
///
/// # Errors
///
/// The budget's and the stop's, and those of reading the chain's links.
#[allow(clippy::too_many_arguments)]
pub(crate) fn first_link_off(
    body: &Brep,
    chain: &Chain,
    size: &Size,
    section: Section,
    tolerance: Length,
    neighbours: bool,
    rims: &closed::Rims<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(EdgeId, FaceId)>, TraceError> {
    let first = FirstAsk {
        body,
        chain,
        size,
        section,
        tolerance,
        neighbours,
        rims,
        stop,
    };
    let Some(ask) = first.ask(budget)? else {
        return Ok(None);
    };
    let (_, tv) = curve_of(body, ask.e)?;
    let none = |_: Option<f64>| -> Option<&Run> { None };
    match started::<FirstStation, _>(&ask, chain.links().len(), tv, none, budget) {
        Err(TraceError::StartsOutside { edge, face }) => Ok(Some((edge, face))),
        Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => Err(e),
        Ok(_) | Err(_) => Ok(None),
    }
}

/// The first link of a chain, asked as [`trace`] asks it from its first station.
struct FirstAsk<'a, 'b> {
    body: &'a Brep,
    chain: &'a Chain,
    size: &'a Size,
    section: Section,
    tolerance: Length,
    neighbours: bool,
    rims: &'a closed::Rims<'b>,
    stop: &'a Stop,
}

impl<'a, 'b> FirstAsk<'a, 'b> {
    /// The link's ask, measured as its chain is; `None` for a chain of no link.
    fn ask(&self, budget: &mut Budget) -> Result<Option<LinkAsk<'a, 'b>>, TraceError> {
        let Self {
            body,
            chain,
            size,
            section,
            stop,
            ..
        } = *self;
        let Some(link) = chain.links().first() else {
            return Ok(None);
        };
        let measured = crate::chain::measure_chain(body, chain, size.scale().mm(), budget, stop);
        let measured = crate::wedge::unfold(body, chain, size, section, measured, budget)?;
        let Some(m) = measured.first().copied() else {
            return Ok(None);
        };
        let (joins, beside) = link_context(body, chain, 0, *link)?;
        let size = chain
            .link_sizes(body, size)
            .into_iter()
            .next()
            .unwrap_or_else(|| size.clone());
        Ok(Some(LinkAsk {
            body,
            rims: self.rims,
            e: link.edge(),
            m,
            joins,
            beside,
            size,
            section,
            tol: self.tolerance.mm(),
            past: &[],
            neighbours: self.neighbours,
            centred: false,
            stop,
        }))
    }
}

/// Where the ball of `size` on edge `e` alone touches the surfaces of its two faces at the
/// edge's middle, wherever on those surfaces that is (row `PF996`): the first station the
/// trace solves there, before it is told against the faces. The pin reads the contact in
/// the edge's middle section the same way, before its trace (`cylinder_rollover_supports`,
/// #15767). `None` where the run there is on both faces (the closed form took it) or the
/// trace refuses before its first station.
///
/// # Errors
///
/// The budget's and the stop's.
pub(crate) fn contact(
    body: &Brep,
    e: EdgeId,
    size: &Size,
    section: Section,
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Contact>, TraceError> {
    let Ok(chain) = Chain::new(body, &[e]) else {
        return Ok(None);
    };
    let rims = closed::Rims::new(body);
    let first = FirstAsk {
        body,
        chain: &chain,
        size,
        section,
        tolerance,
        neighbours: false,
        rims: &rims,
        stop,
    };
    let read = first
        .ask(budget)
        .and_then(|ask| ask.map_or(Ok(None), |ask| ask.run::<AtFirst>(None, [None; 2], budget)));
    match read {
        Ok(c) => Ok(c),
        Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => Err(e),
        Err(_) => Ok(None),
    }
}

/// The ball's first station on the surfaces of an edge's two faces ([`contact`]).
#[derive(Debug, Clone)]
pub(crate) struct Contact {
    /// The faces, in the order of the feet.
    pub(crate) faces: [FaceId; 2],
    /// The station: its feet and their parameters on each face's surface, and its bound.
    pub(crate) station: Station,
}

/// Where the uv point `uv` of `face`'s surface lies against the face's region, moved by
/// whole periods of the surface (or of the length `unrolled` names) toward the face's uv
/// box first; [`UvSide::Near`] where the region cannot tell.
pub(crate) fn side_on(
    face: scx_brep::Face<'_>,
    uv: Point2,
    unrolled: Option<(ParamAxis, f64)>,
) -> Result<UvSide, TraceError> {
    let cell =
        Extent2d::from_point(uv).ok_or_else(|| TraceError::RegionUnproved { face: face.id() })?;
    let p = wrapped(face, cell, unrolled).mid();
    Ok(face.contains_uv(p).unwrap_or(UvSide::Near))
}

/// `cell` moved by whole periods of `face`'s surface (or of the length `unrolled` names)
/// towards the face's uv box.
fn wrapped(
    face: scx_brep::Face<'_>,
    cell: Extent2d,
    unrolled: Option<(ParamAxis, f64)>,
) -> Extent2d {
    let Some(window) = face.uv_box() else {
        return cell;
    };
    let domain = face.surface().domain();
    let period = |d: ParamDomain, axis: ParamAxis| {
        d.period()
            .or_else(|| unrolled.filter(|u| u.0 == axis).map(|u| u.1))
    };
    let shift = |p: Option<f64>, mid: f64, lo: f64| -> f64 {
        p.map_or(0.0, |p| -((mid - lo) / p).floor() * p)
    };
    let m = cell.mid();
    let du = shift(period(domain.u, ParamAxis::U), m.x, window.x_min());
    let dv = shift(period(domain.v, ParamAxis::V), m.y, window.y_min());
    if du == 0.0 && dv == 0.0 {
        return cell;
    }
    Extent2d::from_bounds(
        cell.x_min() + du,
        cell.y_min() + dv,
        cell.x_max() + du,
        cell.y_max() + dv,
    )
    .unwrap_or(cell)
}

/// Whether run `r` lies off its edge's own faces (row `BL16u`).
fn off_own(body: &Brep, r: &Run) -> bool {
    body.edge(r.edge())
        .is_some_and(|edge| !r.faces().iter().all(|f| edge.fins().any(|x| x.face == *f)))
}

/// Whether face `f` meets a face of its own surface across an edge at one of the link's
/// joins: a foot off `f` there is on `f`'s split (the hand-off's case, `crate::handoff`),
/// not past a wall or the body's outline, so the link is not started elsewhere (row `PT15e`).
fn split_at_join(body: &Brep, f: FaceId, joins: [Option<VertexId>; 2]) -> bool {
    let Some(own) = body.face(f).map(scx_brep::Face::surface) else {
        return false;
    };
    joins.into_iter().flatten().any(|v| {
        body.vertex(v).is_some_and(|vx| {
            vx.edges().any(|x| {
                let fs: Vec<FaceId> = x.fins().map(|g| g.face).collect();
                fs.contains(&f)
                    && fs
                        .iter()
                        .any(|&g| g != f && body.face(g).is_some_and(|h| h.surface() == own))
            })
        })
    })
}

/// The first stations a link's run is tried from where its middle's feet are off its faces
/// (row `PT15e`): a quarter of the edge in from each joined end, the start's join first.
/// Nearer an end a station stalls the march for little gain: an eighth in cost
/// `round-slot ... r0-9` 333G instructions against main's 0.31G, and built no case.
///
/// Then each joined end itself, where a run is closed form or nothing ([`run`]; row `PF901`
/// group 14): a wall may stand over all of the link but its first stretch. The pin's exact
/// classes (`c3_exact_by_class`) are read at the chain's end sections, wherever its middle is.
fn starts([ta, tb]: [f64; 2], joins: [Option<VertexId>; 2]) -> Vec<f64> {
    let q = 0.25 * (tb - ta);
    let [start, end] = joins.map(|j| j.is_some());
    [(start, ta + q), (end, tb - q), (start, ta), (end, tb)]
        .into_iter()
        .filter_map(|(joined, t)| joined.then_some(t))
        .collect()
}

/// The size of a ball in a cusp whose faces part by `gap` (`1/mm`, [`decide_sides`]): a
/// circular round of radius `r`, or an equal chamfer `d` cut along the chord of the ball of radius
/// `d` that fits there (the cusp has no wedge to measure a setback along), its feet
/// `sqrt(4 r / gap)` back from the edge, where the faces part by `2 r` to second order (the
/// seed; the station is solved from it). `None` for any other size or section: a chamfer by
/// distances or by an angle, a chord width, a law, and a conic or smooth section (whose
/// apex the near-parallel tangents put far off) are not defined in a cusp.
fn in_cusp(asked: &Size, section: Section, gap: f64) -> Option<crate::size::AtWedge> {
    let r = match *asked {
        Size::Radius(r) if section == Section::Circle => r,
        Size::Chamfer(Chamfer::Equal(d)) if section == Section::Chord => d,
        _ => return None,
    };
    let x = r.mm();
    let s = (4.0 * x / gap).sqrt();
    (x.is_finite() && x > 0.0 && s.is_finite()).then_some(crate::size::AtWedge {
        size: DefSize::Constant(r),
        offsets: [x; 2],
        setbacks: [s; 2],
    })
}

/// A law's certified range over the spine parameters `run`, refused unless above zero there
/// ([`SizeError::LawNotPositive`]) or zero only at an end of the run that is the law's own
/// ([`Law::zero_at`]); its top as the largest offset and setback across a wedge of angle
/// `wedge` (`crate::size`'s ball: `d = r / tan(a/2)`).
fn law_top(law: Law, e: EdgeId, run: [f64; 2], wedge: f64) -> Result<[f64; 2], TraceError> {
    let range = law.range(run[0], run[1]).ok_or(TraceError::Size {
        edge: e,
        cause: SizeError::LawNotPositive {
            edge: e,
            low: f64::NAN,
        },
    })?;
    let zero_end = run.iter().any(|&t| law.zero_at(t));
    if !(range.lo > 0.0 || zero_end) {
        return Err(TraceError::Size {
            edge: e,
            cause: SizeError::LawNotPositive {
                edge: e,
                low: range.lo,
            },
        });
    }
    let half_tan = fmath::tan(0.5 * wedge);
    let r = match law.measure() {
        Measure::Radius => range.hi,
        Measure::ChordWidth => range.hi / (2.0 * fmath::sin(0.5 * wedge)) * half_tan,
    };
    Ok([r, r / half_tan])
}

/// The low end of a law's certified range over the edge's parameters `run`, refused unless
/// above zero ([`SizeError::LawNotPositive`]).
fn law_low(law: Law, e: EdgeId, run: [f64; 2]) -> Result<f64, TraceError> {
    let lo = law.range(run[0], run[1]).map_or(f64::NAN, |r| r.lo);
    if lo > 0.0 {
        Ok(lo)
    } else {
        Err(TraceError::Size {
            edge: e,
            cause: SizeError::LawNotPositive { edge: e, low: lo },
        })
    }
}

/// The furthest parameter from the edge's end `end` towards `limit` over which the law's
/// certified range stays above `floor`: `limit` itself where it does, else bisected (40
/// steps, each one [`Law::range`]) to the last certified parameter.
fn law_held(law: Law, end: f64, limit: f64, floor: f64) -> f64 {
    let holds = |t: f64| law.range(end, t).is_some_and(|r| r.lo > floor);
    if holds(limit) {
        return limit;
    }
    let (mut good, mut bad) = (end, limit);
    for _ in 0..40 {
        let mid = 0.5 * (good + bad);
        if holds(mid) {
            good = mid;
        } else {
            bad = mid;
        }
    }
    good
}

/// One edge's leg in one direction: its spans in march order, each rail's exit, and the
/// last parameter reached.
struct Leg {
    spans: Vec<RailSpan>,
    exits: [Option<[f64; 2]>; 2],
    reached: f64,
    out: bool,
    joints: Vec<NetJoint>,
    close: Option<TangentClose>,
    /// Where the march stalled after a rail had left its face ([`Run::stall`]).
    stall: Option<[f64; 2]>,
}

/// A leg at a station its march went on from, and a closing piece certified from there
/// ([`Closing::OffFace`]).
struct Back {
    t_end: f64,
    close: TangentClose,
    spans: usize,
    joints: usize,
    exits: [Option<[f64; 2]>; 2],
}

struct Tracer<'a> {
    body: &'a Brep,
    edge: EdgeId,
    faces: [FaceId; 2],
    blend: Blend,
    edge_t: [f64; 2],
    tol: f64,
    /// The asked size's scale, for the knife-edge rule on a boundary edge at a join.
    scale: f64,
    /// The joint a span with an end at its parameter owes (a [`RailJoint`]'s side of it),
    /// where this tracer's blend is one piece of a support crossed there.
    entry: Option<JointEnd>,
    /// At the run's start and end, where the round vanishes ([`vanishing`]): the edge's
    /// parameter and vertex there.
    vanish: [Option<(f64, VertexId)>; 2],
    /// The rails on their supports continued past their faces ([`trace_past`]).
    past: [bool; 2],
    /// Per support, the axis and length of the seam its face's surface was unrolled
    /// across ([`unroll`]): the support's parameters past the face's seam name the face's
    /// points a length back.
    unrolled: [Option<(ParamAxis, f64)>; 2],
    /// Per support, a closed chamfer's support net's gap to its face ([`Run::swapped`]).
    swapped: [Option<f64>; 2],
    /// At the run's start and end, where its law runs to zero at the edge's own end: the
    /// vertex there. The rails march to it and meet there.
    zeros: [Option<VertexId>; 2],
    /// At the run's start and end, whether the plan settles the end by its roll-on to an End
    /// ([`closed::Rims::to_ends`]): a march toward it that stalls after a rail left its face
    /// runs out there ([`Run::stall`]) instead of being refused.
    runs_out: [bool; 2],
    /// Why the trace is the pin's sampled one ([`Tracer::sampled`]); `None` for certified.
    sampled: Option<Owed>,
}

/// The run's own edge, for a rail toward a vanishing end ([`Tracer::approach`]): there the
/// rails close in on the edge, and one crosses the edge's curve before the end where that
/// curve stands off the faces' true meeting. Within the edge's accuracy of the curve the face
/// is not known to end, so the rail has not left it.
struct Own<'a> {
    curve: &'a Curve,
    over: Extent1d,
    ends: [Point3; 2],
    accuracy: f64,
    stop: &'a Stop,
}

impl<'a> Own<'a> {
    fn new(body: &'a Brep, e: EdgeId, stop: &'a Stop) -> Result<Self, TraceError> {
        let edge = body.edge(e).ok_or(TraceError::NoEdge { edge: e })?;
        let (curve, [a, b]) = curve_of(body, e)?;
        let over = Extent1d::new(a, b).ok_or(TraceError::NoEdge { edge: e })?;
        Ok(Self {
            curve,
            over,
            ends: [edge.start().point(), edge.end().point()],
            accuracy: accuracy(body, edge),
            stop,
        })
    }

    /// Whether every one of `points` lies within the edge's accuracy of it.
    fn holds(&self, points: &[Point3], budget: &mut Budget) -> Result<bool, TraceError> {
        for &p in points {
            budget.charge(1)?;
            if self.ends.iter().any(|q| q.distance(p) <= self.accuracy) {
                continue;
            }
            match self
                .curve
                .invert_within(p, Some(&self.over), budget, self.stop)
            {
                Ok(Inversion::Inside(f)) if f.distance <= self.accuracy => {}
                Err(CurveError::Exhausted(x)) => return Err(TraceError::Exhausted(x)),
                Err(CurveError::Stopped) => return Err(TraceError::Stopped),
                Ok(_) | Err(_) => return Ok(false),
            }
        }
        Ok(true)
    }
}

#[allow(clippy::too_many_arguments)]
fn run<R: Reach>(
    body: &Brep,
    rims: &closed::Rims<'_>,
    e: EdgeId,
    m: crate::chain::Measured,
    first: Option<f64>,
    joins: [Option<VertexId>; 2],
    beside: [Option<EdgeId>; 2],
    asked: &Size,
    section: Section,
    tol: f64,
    past: &[FaceId],
    neighbours: bool,
    centred: bool,
    on: [Option<f64>; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<R::Out, TraceError> {
    let (curve, [ta, tb]) = curve_of(body, e)?;
    // a straight edge stored as a NURBS curve is the line it is, by the same parameter: its
    // round can be the closed form ([`closed`])
    let spine = curve.as_line().map(Curve::Line);
    let curve = spine.as_ref().unwrap_or(curve);
    // the first station: the edge's middle, read once per chain, or a station `first` off
    // it (row `PT15e`), read there
    let (tm, reading) = match first {
        Some(t) => (t, read(body, e, t, budget, stop)?),
        None => (0.5 * (ta + tb), m.reading?),
    };
    let (sides, cusp) = decide_sides(body, e, &reading, asked.scale().mm())?;
    // at a cusp the ball sits back from the edge where the faces part by its diameter
    let cusp = match cusp {
        Some(gap) => Some(in_cusp(asked, section, gap).ok_or(TraceError::KnifeEdge { edge: e })?),
        None => None,
    };
    // the wedge the ball sits in, read at the edge's middle; the size there (crate::size):
    // the centre's offsets off each face and its feet's setbacks back from the edge
    let [b0, b1] = reading.into;
    let theta = fmath::acos(b0.dot(b1).clamp(-1.0, 1.0));
    let size_err = |cause| match cause {
        SizeError::NoWedge { .. } => TraceError::KnifeEdge { edge: e },
        cause => TraceError::Size { edge: e, cause },
    };
    // a law is mapped onto the edge and read at its middle; its reach is judged by the top
    // of its certified range over the edge (the march's run is certified below)
    let law = match asked {
        Size::Law(l) => {
            let ends = body.edge(e).ok_or(TraceError::NoEdge { edge: e })?.ends();
            Some(l.on(e, [ta, tb], ends).map_err(size_err)?)
        }
        _ => None,
    };
    // a distance and angle beside a curved face ends on that face (row BL30)
    let true_feet = match *asked {
        Size::Chamfer(Chamfer::DistanceAngle {
            distance,
            angle,
            along,
        }) if section == Section::Chord => {
            angle::true_feet(body, e, &reading, sides, distance, angle, along)?
        }
        _ => None,
    };
    let at = match (cusp, law, true_feet) {
        (Some(at), _, _) => at,
        (None, Some(l), _) => crate::size::law_at_wedge(l, e, tm, theta).map_err(size_err)?,
        (None, None, Some(t)) => t.at,
        // a chamfer's sizes are turned into offsets once, at its chain's wedge (row BL54a)
        (None, None, None) => asked
            .at_wedge(e, reading.faces, m.wedge.unwrap_or(theta), section)
            .map_err(size_err)?,
    };
    // a round's setbacks only seed its first station; where the chain's wedge (a chamfer's
    // measure, row BL54a) is not the link's own, the feet at its own wedge seed it again
    // should the first seeds not solve (`march_run`)
    let own_nears = match (section, law, true_feet, m.wedge) {
        (Section::Circle, None, None, Some(wedge)) if cusp.is_none() && wedge != theta => asked
            .at_wedge(e, reading.faces, theta, section)
            .ok()
            .map(|own| {
                [(b0, own.setbacks[0]), (b1, own.setbacks[1])].map(|(w, d)| reading.p + w * d)
            }),
        _ => None,
    };
    let [mut r_hi, mut d_hi] = [at.offsets, at.setbacks].map(|x| x[0].max(x[1]));
    if let Some(l) = law {
        let top = law_top(l, e, [ta, tb], theta)?;
        r_hi = r_hi.max(top[0]);
        d_hi = d_hi.max(top[1]);
    }
    if !(d_hi.is_finite() && at.setbacks.iter().all(|d| *d >= 0.0)) {
        return Err(TraceError::KnifeEdge { edge: e });
    }
    // WR-609: the trace reaches twice the feet's distance plus the radius past an open end
    let reach = 2.0 * d_hi + r_hi;

    // a side that rolls over (row `PF80`, [`crate::tangent_roll`]): its support is the face
    // beyond the smooth far edge of the face it rolls off, whose surface the seed is read on;
    // the ball stays in the material, so its side flips where the two faces' surfaces face
    // the material oppositely
    let mut reading = reading;
    let mut sides = sides;
    let mut rolled = [false; 2];
    let solid_front = |f: FaceId| {
        body.face(f)
            .map(|x| x.shell(FaceSide::Front).region().is_solid())
    };
    for ((face, slot), side) in reading.faces.iter_mut().zip(&mut rolled).zip(&mut sides) {
        if let Some(onto) = rims.onto(e, *face) {
            if solid_front(*face) != solid_front(onto) {
                *side = match side {
                    Side::Front => Side::Back,
                    Side::Back => Side::Front,
                };
            }
            *face = onto;
            *slot = true;
        }
    }
    let mut seeds = [Point2::ORIGIN; 2];
    let mut nears = [reading.p; 2];
    let mut supports = Vec::with_capacity(2);
    // a closed NURBS face whose own seam the rails must cross is unrolled across it
    // (crate::unroll, research 80 BL45f); one that does not close exactly is refused below
    let seam_face = seam_crossed(body, e, reading.faces);
    let mut unrolled = [None; 2];
    let mut swapped = [None; 2];
    let mut on_round = false;
    for (k, face_id) in reading.faces.iter().enumerate() {
        let face = body
            .face(*face_id)
            .ok_or(TraceError::NotTwoFaces { edge: e })?;
        if !face.is_region_proved() {
            return Err(TraceError::RegionUnproved { face: *face_id });
        }
        let s = face.surface();
        let uv = reading.uv.get(k).copied().unwrap_or(Point2::ORIGIN);
        let w = reading.into.get(k).copied().unwrap_or(b0);
        let d = at.setbacks.get(k).copied().unwrap_or(d_hi);
        let near = match true_feet {
            Some(t) => t.feet.get(k).copied().unwrap_or(reading.p),
            None => reading.p + w * d,
        };
        budget.charge(1)?;
        let hint = (!rolled.get(k).copied().unwrap_or(false)).then_some(uv);
        let seed = s
            .invert(near, hint, None, budget, stop)
            .map_err(|_| TraceError::NoFoot {
                edge: e,
                face: *face_id,
            })?
            .foot()
            .at;
        if let (Some(slot), Some(n)) = (seeds.get_mut(k), nears.get_mut(k)) {
            *slot = seed;
            *n = near;
        }
        let side = sides.get(k).copied().unwrap_or(Side::Front);
        let mut surface = s.clone();
        // a rolled side's face beyond is often an earlier round, whose points are exactly its
        // net at the same `uv`: the station's proof and the leaves read the net
        if rolled.get(k).copied().unwrap_or(false)
            && let Some((net, _)) = crate::geom::exact_net(s)
        {
            surface = net;
            on_round = true;
        }
        // the pin's closed chamfer on an offset whose fitted net meets itself at an angle:
        // the support is a net of the exact section closing smoothly, proved within the
        // offset's bound, unrolled (research 88 `PF960`); the face keeps its exact offset
        if let Some((net, gap)) = closed_chamfer_support(body, e, s, section, tol, budget, stop)?
            && let Some((axis, l)) = unroll::closed_axis(&net)
            && let Some(u) = unroll::unrolled(&net, axis, l)
            && let Some(copy) = unroll::copy_gap(&net, axis, l)
        {
            surface = Surface::Nurbs(Arc::new(u));
            if let (Some(slot), Some(g)) = (unrolled.get_mut(k), swapped.get_mut(k)) {
                *slot = Some((axis, l));
                // rounded up: the sum is widened by its own rounding
                *g = Some((gap + copy) * (1.0 + f64::EPSILON));
            }
        } else if seam_face == Some(*face_id)
            && let Surface::Nurbs(n) = s
            && let Some((axis, l)) = unroll::closed_axis(n)
            && let Some(u) = unroll::unrolled(n, axis, l)
        {
            surface = Surface::Nurbs(Arc::new(u));
            if let Some(slot) = unrolled.get_mut(k) {
                *slot = Some((axis, l));
            }
        }
        supports.push(Support::new(Arc::new(surface), side, placeholder(seed)?));
    }
    for ((uv, seed), r) in reading.uv.iter_mut().zip(seeds).zip(rolled) {
        if r {
            *uv = seed;
        }
    }
    let [s0, s1] =
        <[Support; 2]>::try_from(supports).map_err(|_| TraceError::NotTwoFaces { edge: e })?;
    let mut size = at.size;
    let mut seed_blend = Blend::new([s0.clone(), s1.clone()], curve.clone(), size, section)
        .map_err(|cause| TraceError::Blend { cause })?;
    // the true chamfer's offsets hold along the edge only in a class that keeps the section
    // rigid (crate::angle)
    if true_feet.is_some() && seed_blend.exact().is_none() {
        return Err(size_err(SizeError::AngleNotHeld { edge: e }));
    }
    // a chamfer keeps its chain wedge's offsets (80 "BL54 as built"); its setbacks are held at
    // every station only in the pin's stationwise case: the chain's planar wedges conflict and
    // the asked setbacks are equal (80 "BL54c as built")
    if cusp.is_none()
        && let Some(held @ [first, second]) = asked.held(e, reading.faces).map_err(size_err)?
        && seed_blend.exact().is_none()
        && m.conflicting
        && first == second
    {
        size = DefSize::Setbacks(held);
        seed_blend = Blend::new([s0.clone(), s1.clone()], curve.clone(), size, section)
            .map_err(|cause| TraceError::Blend { cause })?;
    }
    let tracer = Tracer {
        body,
        edge: e,
        faces: reading.faces,
        blend: seed_blend,
        edge_t: [ta, tb],
        tol,
        scale: asked.scale().mm(),
        entry: None,
        vanish: [None, None],
        past: reading.faces.map(|f| past.contains(&f)),
        unrolled,
        swapped,
        zeros: [None, None],
        runs_out: [false; 2],
        // a net with its period needs no unrolling, but its certified rails and net cost tens
        // of times the pin's (research 88, `PF717`), so the round is the pin's sampled one too
        // a rail on an earlier round's net crosses a knot line at each of its stations: the
        // round is the pin's sampled one (row `PF80`)
        sampled: if on_round {
            Some(Owed::TraceOnRound)
        } else {
            (unrolled.iter().any(Option::is_some)
                || reading.faces.iter().any(|&f| laps_cut(body, e, f)))
            .then_some(Owed::TraceAtSeam)
        },
    };

    let speed = |t: f64| curve.jet::<1>(t, Approach::Above).d[0].length();
    // an open spine that turns back on itself (an arc past half a turn) is continued no
    // further than where its ends' tangent lines meet: past that it holds points twice
    let low = curve.jet::<1>(ta, Approach::Above);
    let high = curve.jet::<1>(tb, Approach::Below);
    let closing = closing_extension((low.point, low.d[0]), (high.point, high.d[0]));
    let limit = |join: Option<VertexId>, t: f64, dir: f64| match join {
        Some(_) => t,
        None => t + dir * closing.map_or_else(|| reach / speed(t), |c| c.min(reach / speed(t))),
    };
    let [start_join, end_join] = joins;
    let mut lims = [limit(start_join, ta, -1.0), limit(end_join, tb, 1.0)];
    // run on past an open end (row `PT10b`), no further than an arc's closing extension
    for ((l, o), (t, dir)) in lims.iter_mut().zip(on).zip([(ta, -1.0), (tb, 1.0)]) {
        if let Some(o) = o {
            let most = t + dir * closing.unwrap_or(f64::INFINITY);
            *l = if (o - most) * dir > 0.0 { most } else { o };
        }
    }
    let mut zeros = [None, None];
    if let Some(l) = law {
        let ends = body.edge(e).ok_or(TraceError::NoEdge { edge: e })?.ends();
        zeros = [(ta, ends[0]), (tb, ends[1])].map(|(t, v)| l.zero_at(t).then_some(v));
    }
    if let Some(l) = law
        && zeros.iter().any(Option::is_some)
    {
        // the law runs to zero at an end: the march ends there, and the other end's limit is
        // held above half the law's least value from the first station to that end
        for (((lim, t), zero), join) in lims.iter_mut().zip([ta, tb]).zip(zeros).zip(joins) {
            *lim = match zero {
                Some(_) if join.is_some() => {
                    return Err(size_err(SizeError::LawNotPositive { edge: e, low: 0.0 }));
                }
                Some(_) => t,
                None => law_held(l, t, *lim, 0.5 * law_low(l, e, [tm, t])?),
            };
        }
    } else if let Some(l) = law {
        // past an open end the polynomial runs on and may fall to zero within the reach: each
        // limit is drawn in to where the law stays, certified, above half its least value
        // over the edge
        let low = law_low(l, e, [ta, tb])?;
        lims = [
            law_held(l, ta, lims[0], 0.5 * low),
            law_held(l, tb, lims[1], 0.5 * low),
        ];
    }
    if law.is_none()
        && let Some(k) = rest::rests(&tracer, &reading, nears, budget, stop)?
        && let Some(face) = reading.faces.get(k)
    {
        return Err(TraceError::StartsOutside {
            edge: e,
            face: *face,
        });
    }
    // the joined end the run starts at, where it does ([`starts`])
    let from = [(ta, start_join), (tb, end_join)]
        .into_iter()
        .find_map(|(t, join)| join.filter(|_| first == Some(t)));
    // a continued rail is marched: the closed-form run ends its rails on the faces' edges
    if law.is_none() && tracer.past == [false; 2] && !R::SOLVED {
        let ask = closed::Ask {
            body,
            rims,
            edge: e,
            faces: reading.faces,
            lims,
            tm,
            from,
            joins,
            beside,
            seeds,
            blend: &tracer.blend,
            tol,
        };
        if let Some(m) = closed::run(&ask, |j, uv| tracer.point_side(j, uv), budget, stop)? {
            return Ok(R::ran(Run {
                edge: e,
                faces: reading.faces,
                blend: m.blend,
                spans: Vec::new(),
                rails: m.rails,
                ends: m.ends,
                exact: Some(m.exact),
                closed: Some(m.closed),
                joints: Vec::new(),
                closes: [None, None],
                past: [false; 2],
                sampled: None,
                lims: m.lims,
                tol,
                swapped: [None; 2],
                stalls: [None; 2],
            }));
        }
    }
    // a march is not started at a join: chamfers that another way builds trace from there
    // as far as a station that is not proved (research 88, `PF901` group 14)
    if from.is_some() {
        let [face, _] = reading.faces;
        return Err(TraceError::StartsOutside { edge: e, face });
    }
    if let Some(face) = seam_face
        && unrolled.iter().all(Option::is_none)
    {
        return Err(TraceError::AtSeam { edge: e, face });
    }
    // a march toward an end where the faces meet tangentially never reaches it: the rails'
    // system turns singular there, and the run closes on the vertex (Tracer::close)
    let tracer = Tracer {
        vanish: vanishing(body, e, [ta, tb], joins, tol / tracer.scale, budget, stop)?,
        zeros,
        runs_out: rims.to_ends(e),
        ..tracer
    };
    // on the centre's conic (row `PF901` group 11, [`centre`]), each first foot is the centre's
    let (tracer, seeds) = match centred
        .then(|| centre::conic(curve, tracer.blend.supports(), size, at.offsets))
        .flatten()
    {
        Some(spine) => {
            let c = spine.point(tm);
            let mut feet = seeds;
            for (s, slot) in tracer.blend.supports().iter().zip(&mut feet) {
                budget.charge(1)?;
                if let Ok(f) = s.surface().invert(c, Some(*slot), None, budget, stop) {
                    *slot = f.foot().at;
                }
            }
            let blend = Blend::new([s0.clone(), s1.clone()], spine, size, section)
                .map_err(|cause| TraceError::Blend { cause })?;
            (Tracer { blend, ..tracer }, feet)
        }
        None => (tracer, seeds),
    };
    // the march along the edge's own spine; where its stations' planes fold (row BL44), once
    // more along a spine through the ball's centres (round a ring, or from end to end of an
    // open link: the pin traces along the centre curve, PF1029). A march that stalls is
    // tried again too: where the fold begins the planes turn tangent to the centre's path
    // and the steps shrink before a knot shows the fold. Should the second march fail, the
    // first one's error stands.
    let ring = beside.iter().all(|b| *b == Some(e));
    let marched = |tracer: &Tracer<'_>, first: Station, lims: [f64; 2], budget: &mut Budget| {
        march_run::<R>(
            tracer,
            &reading,
            tm,
            first,
            seeds,
            [lims, [reach, 0.0]],
            joins,
            size,
            section,
            budget,
            stop,
        )
    };
    let first_at = |tracer: &Tracer<'_>, budget: &mut Budget| {
        first_station(
            tracer, &reading, tm, seeds, own_nears, &size, &section, budget, stop,
        )
    };
    // the run on the centre curve's spine; `None` where no such spine is built. Started on it
    // (`over`), a foot of its centres off its face across a smooth seam is the partial
    // roll-over, refused before the march ([`rolls_over`])
    let on_centre =
        |lims: [f64; 2], over: bool, budget: &mut Budget| -> Option<Result<R::Out, TraceError>> {
            let centres = centre_spine(
                curve,
                [ta, tb],
                ring,
                tracer.blend.supports(),
                reading.uv,
                at.offsets,
                e,
                budget,
                stop,
            )
            .ok()?;
            let blend = Blend::new([s0.clone(), s1.clone()], centres.spine, size, section).ok()?;
            let on = Tracer { blend, ..tracer };
            let first = match first_at(&on, budget) {
                Ok(first) => first,
                Err(err) => return Some(Err(err)),
            };
            // the roll-over is told only on a spine whose first station is proved
            if over {
                match rolls_over(&tracer, reading.faces, &centres.feet, budget, stop) {
                    Ok(None) => {}
                    Ok(Some(refused)) | Err(refused) => return Some(Err(refused)),
                }
            }
            Some(marched(&on, first, lims, budget))
        };
    // row `PF1087` (c): the march starts at a station proved to have a section. Where the
    // edge's middle plane holds none (its planes fold over the link: the balls lie only in
    // planes nearer its ends, as on fuzz body b27's edge 28 below the past-an-end cutoff),
    // the whole run is the centre curve's from the start, whose middle station is proved on
    // it: the pin traces the centre curve from its end sections. A start off the middle
    // (row `PT15e`), a conic centre, and the first-station reads ([`FirstStation`],
    // [`AtFirst`], the edge's own middle section) keep the edge's planes. Such a run ends at
    // the link's ends: past them the spine is its fit's continuation, not the centre curve,
    // and its planes may fold before a knot shows it (b27's r 1.9 crept to [`MAX_SPANS`] past
    // both ends, 37 s), where the pin runs its extension on the centre curve itself.
    let centre_lims = [lims[0].max(ta), lims[1].min(tb)];
    let centre_start = first.is_none() && !centred && !R::SOLVED && R::first_on().is_none();
    let traced = match first_at(&tracer, budget) {
        Ok(at_first) => match marched(&tracer, at_first, lims, budget) {
            Err(first @ (TraceError::Folds { .. } | TraceError::Stalled { .. })) => {
                match on_centre(lims, false, budget) {
                    Some(r) => r.map_err(|_| first),
                    None => return Err(first),
                }
            }
            r => r,
        },
        Err(none @ TraceError::Station { .. }) if centre_start => {
            on_centre(centre_lims, true, budget).unwrap_or(Err(none))
        }
        Err(err) => Err(err),
    };
    // a foot off its face at the first station may lie on a smooth neighbour of that face
    // the whole length of the link (row BL16u, [`neighbour`]); a rail on its support
    // continued ([`trace_past`]) is never swapped, the other may be (row BL63)
    let slots: &[usize] = match &traced {
        Err(TraceError::StartsOutside { face, .. }) if reading.faces.first() == Some(face) => &[0],
        Err(TraceError::StartsOutside { .. }) => &[1],
        Err(TraceError::Station { .. }) => &[0, 1],
        _ => &[],
    };
    let on_face = |k: usize| tracer.past.get(k) == Some(&false);
    if !neighbours || !slots.iter().any(|&k| on_face(k)) || true_feet.is_some() || law.is_some() {
        return traced;
    }
    let start = neighbour::Start {
        reading: &reading,
        tm,
        seeds,
        near: nears,
        lims,
        reach,
        joins,
        size,
        section,
    };
    for &k in slots.iter().filter(|&&k| on_face(k)) {
        if let Some(run) = neighbour::on_neighbour(&tracer, &start, k, budget, stop)? {
            return Ok(R::ran(run));
        }
    }
    traced
}

/// The first station of `tracer`'s blend at `tm`, on the root seeded at `seeds`, else at the
/// feet of the points `again` where given. Where no section is found, a ball wider than a
/// face by its definition is named (the pin's `ball_wider_than_a_face_along_the_edge`), else
/// [`TraceError::Station`].
#[allow(clippy::too_many_arguments)]
fn first_station(
    tracer: &Tracer<'_>,
    reading: &crate::chain::Reading,
    tm: f64,
    seeds: [Point2; 2],
    again: Option<[Point3; 2]>,
    size: &DefSize,
    section: &Section,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Station, TraceError> {
    let e = tracer.edge;
    budget.charge(1)?;
    match tracer.blend.station_from(tm, seeds) {
        Ok(first) => Ok(first),
        Err(cause) => {
            // no section found at all: a ball wider than a face by its definition is named
            // (the pin's `ball_wider_than_a_face_along_the_edge`)
            let refused = match wider_than_a_face(tracer, reading.faces, seeds, size, section) {
                Some((face, offset, fits)) => TraceError::TooTight {
                    edge: e,
                    face,
                    offset,
                    fits,
                },
                None => TraceError::Station { edge: e, cause },
            };
            let Some(nears) = again else {
                return Err(refused);
            };
            let mut seeds = seeds;
            for ((s, near), slot) in tracer.blend.supports().iter().zip(nears).zip(&mut seeds) {
                budget.charge(1)?;
                match s.surface().invert(near, Some(*slot), None, budget, stop) {
                    Ok(f) => *slot = f.foot().at,
                    Err(_) => return Err(refused),
                }
            }
            tracer.blend.station_from(tm, seeds).map_err(|_| refused)
        }
    }
}

/// The march of `tracer`'s blend both ways from its first station at `tm` to `lims` (or the
/// joins), its first feet within `reach` of the edge, and the run it traces from the first
/// station `first` ([`first_station`]); `seeds` stand for a rail with no traced curve.
#[allow(clippy::too_many_arguments)]
fn march_run<R: Reach>(
    tracer: &Tracer<'_>,
    reading: &crate::chain::Reading,
    tm: f64,
    first: Station,
    seeds: [Point2; 2],
    [lims, [reach, _]]: [[f64; 2]; 2],
    joins: [Option<VertexId>; 2],
    size: DefSize,
    section: Section,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<R::Out, TraceError> {
    let e = tracer.edge;
    let [start_join, end_join] = joins;
    let [s0, s1] = tracer.blend.supports();
    for (k, face) in reading.faces.iter().enumerate() {
        let surface = tracer.face(k)?.surface();
        let uv = first.uv().get(k).copied().unwrap_or(Point2::ORIGIN);
        let foot = first.feet().get(k).copied().unwrap_or(reading.p);
        let offset = first.offsets().get(k).copied().unwrap_or(0.0);
        let kk = curvature_toward(surface, uv, first.centre() - foot);
        if 1.0 - offset * kk < -FOCAL {
            return Err(TraceError::TooTight {
                edge: e,
                face: *face,
                offset,
                fits: 1.0 / kk,
            });
        }
    }
    // past the ball's regularity, a rail on the far side of its arc's axis is no blend of
    // the edge (the pin's `RailPastAxis`, #2546)
    if let Some(rail) = crate::meridian::rail_below_resolution(
        tracer.body,
        e,
        &tracer.blend,
        tm,
        tracer.tol,
        budget,
        stop,
    )? && rail.past_axis
    {
        return Err(TraceError::RailPastAxis {
            edge: e,
            fits: rail.fits,
        });
    }
    // the contact read before it is told against the faces (row `PF996`)
    if let Some(out) = R::solved(reading.faces, first) {
        return Ok(out);
    }
    for (k, (foot, face)) in first.feet().iter().zip(reading.faces).enumerate() {
        if !((*foot - reading.p).length() <= reach) {
            return Err(TraceError::StartsOutside { edge: e, face });
        }
        let uv = first.uv().get(k).copied().unwrap_or(Point2::ORIGIN);
        match tracer.point_side(k, uv)? {
            UvSide::Inside | UvSide::Near => {}
            UvSide::Outside => return Err(TraceError::StartsOutside { edge: e, face }),
        }
    }
    // the first station is on both faces: a trace that asks no more ends here (row `PF987`)
    if let Some(out) = R::first_on() {
        return Ok(out);
    }
    budget.charge(1)?;
    let mut start_joint = None;
    // the first station on a knot line, or within its rate probe of one: the march leaves
    // the joint there both ways, on the far piece forward and the near piece back
    // (research 80, `BL45c` decision 3)
    // a march its box test would hold far under the rails' own steps is the pin's sampled
    // trace from its first knot (row `BB1b`)
    let contracted;
    let (tracer, knot) = match tracer.rail_knot(&first, Approach::Above) {
        Ok(k0) if tracer.contracted(&k0) => {
            contracted = Tracer {
                blend: tracer.blend.clone(),
                sampled: Some(Owed::TraceContraction),
                ..*tracer
            };
            let knot = contracted.rail_knot(&first, Approach::Above);
            (&contracted, knot)
        }
        knot => (tracer, knot),
    };
    let (k0, start) = match knot {
        Ok(k0) => {
            let line = k0.rate_knot_line().and_then(|_| {
                let r = 0.5 * JOINT_REACH;
                tracer.blend.crossed_line(k0.ahead(-r), k0.ahead(r))
            });
            let tc = line.map_or(tm, |l| {
                let i = 2 * l.support + usize::from(l.axis == ParamAxis::V);
                let (x, v) = (
                    k0.x().get(i).copied().unwrap_or(f64::NAN),
                    k0.velocity().get(i).copied().unwrap_or(f64::NAN),
                );
                let lead = (l.knot - x) / v;
                if lead.abs() <= JOINT_REACH {
                    tm + lead
                } else {
                    tm
                }
            });
            (Some(k0), line.map(|l| (l, tc, k0.ahead(tc - tm), None)))
        }
        Err(cause @ RailError::KnotLine { .. }) => {
            let near = |x: Ivl, m: f64| {
                let r = (x.hi - x.lo).max(1e-9 * (1.0 + m.abs()));
                [m - r, m + r]
            };
            let [p, q] = first.uv();
            let [u1, v1, u2, v2] = first.proved();
            let ([a0, b0], [a1, b1], [a2, b2], [a3, b3]) =
                (near(u1, p.x), near(v1, p.y), near(u2, q.x), near(v2, q.y));
            let line = tracer
                .blend
                .crossed_line(
                    [Point2::new(a0, a1), Point2::new(a2, a3)],
                    [Point2::new(b0, b1), Point2::new(b2, b3)],
                )
                .ok_or(TraceError::Rail { edge: e, cause })?;
            (None, Some((line, tm, first.uv(), Some(cause))))
        }
        Err(cause) => return Err(TraceError::Rail { edge: e, cause }),
    };
    let joint = match start {
        Some((line, tc, seed, cause)) => {
            budget.charge(6)?;
            match (tracer.blend.rail_joint(line, tc, seed, 1.0), cause) {
                (Ok(joint), _) => Some(joint),
                (Err(_), Some(cause)) => return Err(TraceError::Rail { edge: e, cause }),
                // the march from the first knot meets the line as any knot's would
                (Err(_), None) => None,
            }
        }
        None => None,
    };
    let (fwd, bwd) = match (joint, k0) {
        (Some(joint), _) => {
            if tracer.folds(&joint.near_knot) || tracer.folds(&joint.far_knot) {
                return Err(TraceError::Folds { edge: e, t: tm });
            }
            start_joint = Some(joint.net);
            let ahead = tracer.on(joint.far, joint.far_end);
            let back = tracer.on(joint.near, joint.near_end);
            (
                ahead.march(&joint.far_knot, 1.0, lims[1], end_join, budget, stop)?,
                back.march(&joint.near_knot, -1.0, lims[0], start_join, budget, stop)?,
            )
        }
        (None, Some(k0)) => {
            if tracer.folds(&k0) {
                return Err(TraceError::Folds { edge: e, t: tm });
            }
            (
                tracer.march(&k0, 1.0, lims[1], end_join, budget, stop)?,
                tracer.march(&k0, -1.0, lims[0], start_join, budget, stop)?,
            )
        }
        (None, None) => return Err(TraceError::Stopped),
    };

    let mut spans: Vec<RailSpan> = bwd.spans.iter().rev().copied().collect();
    spans.extend(fwd.spans.iter().copied());
    let joints: Vec<NetJoint> = bwd
        .joints
        .iter()
        .rev()
        .chain(start_joint.iter())
        .chain(fwd.joints.iter())
        .copied()
        .collect();
    let vanish = |leg: &Leg, i: usize| {
        leg.close
            .and_then(|_| tracer.vanish.get(i).copied().flatten())
    };
    let end_of = |leg: &Leg, j: usize, join: Option<VertexId>, i: usize| -> (f64, TraceEnd) {
        match leg.exits.get(j).copied().flatten() {
            Some(bracket) => (bracket[1], TraceEnd::Boundary { bracket }),
            None if let Some((t, vertex)) = vanish(leg, i) => (t, TraceEnd::Vanishes { vertex }),
            None if let (Some(vertex), false) =
                (tracer.zeros.get(i).copied().flatten(), leg.out) =>
            {
                (leg.reached, TraceEnd::Vanishes { vertex })
            }
            None => match (join, leg.out) {
                (Some(vertex), false) => (leg.reached, TraceEnd::Join { vertex }),
                _ => (leg.reached, TraceEnd::RunsOut { t: leg.reached }),
            },
        }
    };
    let mut rails = [[tm; 2]; 2];
    let mut ends = [[TraceEnd::RunsOut { t: tm }; 2]; 2];
    let mut curves = Vec::with_capacity(2);
    for (j, (run, end)) in rails.iter_mut().zip(ends.iter_mut()).enumerate() {
        let (lo, e0) = end_of(&bwd, j, start_join, 0);
        let (hi, e1) = end_of(&fwd, j, end_join, 1);
        *run = [lo, hi];
        *end = [e0, e1];
        let seed = seeds.get(j).copied().unwrap_or(Point2::ORIGIN);
        let c = match rail_curve_closed(&spans, &own_closes(&bwd, &fwd, [e0, e1]), j) {
            Some(c) => c,
            None => placeholder(seed)?,
        };
        curves.push(c);
    }
    let [c0, c1] =
        <[Curve2; 2]>::try_from(curves).map_err(|_| TraceError::NotTwoFaces { edge: e })?;
    let blend = Blend::new(
        [
            Support::new(s0.shared().clone(), s0.side(), c0),
            Support::new(s1.shared().clone(), s1.side(), c1),
        ],
        tracer.blend.spine().clone(),
        size,
        section,
    )
    .map_err(|cause| TraceError::Blend { cause })?;
    let exact = blend.exact();
    Ok(R::ran(Run {
        edge: e,
        faces: reading.faces,
        blend,
        spans,
        rails,
        ends,
        exact,
        closed: None,
        joints,
        closes: [bwd.close, fwd.close],
        past: tracer.past,
        sampled: tracer.sampled,
        lims,
        tol: tracer.tol,
        swapped: tracer.swapped,
        stalls: [bwd.stall, fwd.stall],
    }))
}

/// The closing pieces a rail runs on over: a leg's where the rail vanishes at its end.
fn own_closes(bwd: &Leg, fwd: &Leg, ends: [TraceEnd; 2]) -> Vec<TangentClose> {
    [(bwd, ends[0]), (fwd, ends[1])]
        .into_iter()
        .filter_map(|(leg, end)| match end {
            TraceEnd::Vanishes { .. } => leg.close,
            _ => None,
        })
        .collect()
}

/// At each of the run's ends `ts` where the faces of `e` meet tangentially, the edge's
/// parameter and vertex there: the round vanishes at it (research 80 `BL52d`). Where such
/// an end is also a join the chain runs on through a tangent vertex, which no run here
/// meets: refused ([`TraceError::TangentEnd`]).
fn vanishing(
    body: &Brep,
    e: EdgeId,
    ts: [f64; 2],
    joins: [Option<VertexId>; 2],
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<[Option<(f64, VertexId)>; 2], TraceError> {
    let edge = body.edge(e).ok_or(TraceError::NoEdge { edge: e })?;
    let vertices = [edge.start().id(), edge.end().id()];
    let mut out = [None, None];
    for (i, slot) in out.iter_mut().enumerate() {
        let (Some(&t), Some(&v)) = (ts.get(i), vertices.get(i)) else {
            continue;
        };
        if tangent_end(body, e, t, within, budget, stop)? {
            if joins.get(i).copied().flatten().is_some() {
                return Err(TraceError::TangentEnd { edge: e, t });
            }
            *slot = Some((t, v));
        }
    }
    Ok(out)
}

/// Whether the faces of `e` meet tangentially at its parameter `t`: each face's direction
/// into it lies in the other's tangent plane, and the two run on into each other (the
/// first-order test of [`decide_sides`] reading [`TraceError::Smooth`], taken at the end).
/// `within` bounds the sine of the angle between them: the blend's tolerance over its size, so
/// the round's rails, the size times that angle apart, meet at the end within the tolerance
/// (the pin's point section where the rails end closer than `approx_tol_3d`,
/// `create_surface_from_curves`). An end on an earlier round's traced edge reads off tangent by
/// that edge's accuracy, 2e-8 on the winged plate's (row PF901). What is marked here is only
/// tried: the closing piece is certified to the tolerance itself ([`Tracer::close`]). A
/// reading that fails there (no foot) is not taken as tangent: the march decides as before.
fn tangent_end(
    body: &Brep,
    e: EdgeId,
    t: f64,
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let r = match read(body, e, t, budget, stop) {
        Ok(r) => r,
        Err(x @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(x),
        Err(_) => return Ok(false),
    };
    let [n0, n1] = r.n;
    let [b0, b1] = r.into;
    Ok(b1.dot(n0).abs() <= within && b0.dot(n1).abs() <= within && b0.dot(b1) <= 0.0)
}

/// The solved stations a step's end is aimed at a formula's line by ([`Tracer::up_to_a_break`]).
const LINE_STEPS: usize = 6;

/// How far along `t` past a knot a march looks for the knot line its rate's probe met
/// where its step is empty ([`Tracer::cross`]): the probe's length.
const JOINT_REACH: f64 = 1.0 / 1024.0;

/// How many times a march halves a step whose span meets a knot line it cannot cross
/// there before the refusal stands: the span's box is wider than the rails' path, so a
/// line it touches may be met only closer in, or crossed only from closer to it.
const JOINT_HALVINGS: u32 = 12;

/// The centre march's step, as a share of the edge's length.
const CENTRE_STEPS: f64 = 256.0;

/// The ball's centre at offsets `o` off both supports, on the plane through `a` normal to
/// `n`, from the start `x`: the feet of `x` on the supports, the corner of their tangent
/// planes moved out by `o` and the plane, repeated until it stays (the corrector of a
/// surface-intersection march, Patrikalakis-Maekawa section 5.8.2). Its unit tangent
/// `m0 x m1` comes with it. None where a foot is not found or the planes have no corner.
#[allow(clippy::too_many_arguments)]
fn centre_on(
    supports: &[Support; 2],
    uv: &mut [Point2; 2],
    o: [f64; 2],
    mut x: Point3,
    a: Point3,
    n: Vec3,
    scale: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<(Point3, Vec3)> {
    for _ in 0..32 {
        let mut m = [Vec3::ZERO; 2];
        let mut d = [0.0; 3];
        for (k, s) in supports.iter().enumerate() {
            budget.charge(1).ok()?;
            let slot = uv.get_mut(k)?;
            let foot = s
                .surface()
                .invert(x, Some(*slot), None, budget, stop)
                .ok()?
                .foot()
                .at;
            *slot = foot;
            let mk = s.surface().normal(foot, ABOVE)?.as_vec() * s.side().sign();
            let f = s.surface().point(foot);
            *m.get_mut(k)? = mk;
            *d.get_mut(k)? = (f - Point3::ORIGIN).dot(mk) + o.get(k)?;
        }
        let [m0, m1] = m;
        let [d0, d1, _] = d;
        let d2 = (a - Point3::ORIGIN).dot(n);
        let t = m0.cross(m1);
        let det = n.dot(t);
        if !(det.abs() > 1e-9 * n.length() * t.length()) || !(t.length() > 1e-6) {
            return None;
        }
        let next = Point3::ORIGIN + (m1.cross(n) * d0 + n.cross(m0) * d1 + t * d2) * (1.0 / det);
        let moved = (next - x).length();
        x = next;
        if moved <= 1e-13 * scale {
            return Some((x, t.normalized()?.as_vec()));
        }
    }
    None
}

/// A spine through the ball's centres along edge `e` (row `BL44`), used where the edge's own
/// stations' planes fold. An open link (`ring` false, row `PF1029`) is marched the same way
/// from the centre in the edge's normal plane at `ta` until it passes the one at `tb`, which
/// it ends on, and parametrized by arc length over `[ta, tb]`; the rest of this is the ring's. The centre curve, where the supports' offsets by the
/// centre's `offsets` meet, is marched once round from the centre at the edge's start
/// `ta` (predictor along its tangent, [`centre_on`] as corrector in the plane normal to it)
/// and parametrized by its arc length, scaled so one lap spans the edge's period
/// `[ta, tb]`, closed on its first point: the ring's vertex has one centre at both ends.
/// Its normal planes are the centre curve's own: they meet the centre curve once each, so
/// its stations run on. Each station is still the
/// exact ball in its plane, and the march checks the fold again along it. A foot not
/// found, a wedge with no corner or a march that does not close is named as the fold.
#[allow(clippy::too_many_arguments)]
fn centre_spine(
    curve: &Curve,
    [ta, tb]: [f64; 2],
    ring: bool,
    supports: &[Support; 2],
    uv_seed: [Point2; 2],
    offsets: [f64; 2],
    e: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Centres, TraceError> {
    let refuse = |t: f64| TraceError::Folds { edge: e, t };
    if !ring {
        return open_centre_spine(curve, [ta, tb], supports, uv_seed, offsets, budget, stop)
            .ok_or_else(|| refuse(ta));
    }
    let period = tb - ta;
    let mid = curve.jet::<1>(ta, Approach::Above);
    let n = (0..=8).fold(0.0, |l, i| {
        let t = ta + period * f64::from(i) / 8.0;
        l + curve.jet::<1>(t, Approach::Above).d[0].length() * period / 8.0
    });
    let h = n / CENTRE_STEPS;
    let scale = n.max(1.0);
    let mut uv = uv_seed;
    let (x0, mut tan) = centre_on(
        supports, &mut uv, offsets, mid.point, mid.point, mid.d[0], scale, budget, stop,
    )
    .ok_or_else(|| refuse(ta))?;
    if tan.dot(mid.d[0]) < 0.0 {
        tan = -tan;
    }
    // one lap: (arc length, centre, unit tangent)
    let mut lap = vec![(0.0, x0, tan)];
    let mut feet = vec![uv];
    let mut x = x0;
    let mut s = 0.0;
    let most = 4 * CENTRE_STEPS as usize;
    loop {
        let pred = x + tan * h;
        let (y, t1) = centre_on(
            supports, &mut uv, offsets, pred, pred, tan, scale, budget, stop,
        )
        .ok_or_else(|| refuse(ta))?;
        let t1 = if t1.dot(tan) < 0.0 { -t1 } else { t1 };
        s += (y - x).length();
        x = y;
        tan = t1;
        feet.push(uv);
        let back = x0 - x;
        if lap.len() > 8 && back.dot(tan) > 0.0 && back.length() <= 1.5 * h {
            s += back.length();
            break;
        }
        lap.push((s, x, tan));
        if lap.len() > most {
            return Err(refuse(ta));
        }
    }
    let rate = s / period;
    // the lap by the edge's parameter, closed on its first point and tangent
    let mut ts = Vec::with_capacity(lap.len() + 1);
    let mut pts = Vec::with_capacity(lap.len() + 1);
    let mut ends = Vec::with_capacity(lap.len() + 1);
    for (si, xi, ti) in lap
        .iter()
        .chain(lap.first().map(|(_, x, t)| (s, *x, *t)).iter())
    {
        ts.push(ta + si / rate);
        pts.push(xi.to_array());
        ends.push(*ti * rate);
    }
    let (Some(d_lo), Some(d_hi)) = (ends.first(), ends.last()) else {
        return Err(refuse(ta));
    };
    let fit = scx_nurbs::fit::interpolate(
        &pts,
        &ts,
        3,
        &scx_nurbs::fit::End::Tangent {
            d1: d_lo.to_array(),
        },
        &scx_nurbs::fit::End::Tangent {
            d1: d_hi.to_array(),
        },
    )
    .map_err(|_| refuse(ta))?
    .into_curve()
    .map_err(|_| refuse(ta))?;
    Ok(Centres {
        spine: Curve::Nurbs(Arc::new(fit)),
        feet,
    })
}

/// Row `PF1087` (b), decided before the march: the round on the centre curve whose ball rolls
/// over a smooth seam of a face part way along the link. Where a foot of one of the spine's
/// centres `feet` (in the order marched) lies outside its face, the face's smooth seam nearest
/// that foot is the one the rail crosses, and the round past it rolls on onto the face beyond,
/// the pin's partial roll-over (`fillet_solver` p5 `ProcessRollOver`, `Recovery::segments`:
/// the run split at the crossing and traced on with the face beyond as its support). That
/// split is not built: [`TraceError::RollOn`] names the edge, the seam and the face beyond.
/// `None` where every foot is on (or near) its face, or a foot off its face has no smooth
/// seam to cross: the march decides those as before.
fn rolls_over(
    tracer: &Tracer<'_>,
    faces: [FaceId; 2],
    feet: &[[Point2; 2]],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<TraceError>, TraceError> {
    for uv in feet {
        for (k, (&face, &at)) in faces.iter().zip(uv).enumerate() {
            if tracer.point_side(k, at)? != UvSide::Outside {
                continue;
            }
            let foot = tracer.face(k)?.surface().point(at);
            let other = faces.get(1 - k).copied().unwrap_or(face);
            let mut nearest: Option<(f64, EdgeId, FaceId)> = None;
            for (seam, beyond) in neighbour::smooth_neighbours(tracer, face, other, budget, stop)? {
                let Some(scx_brep::EdgeShape::Curve { curve, interval }) =
                    tracer.body.edge(seam).map(scx_brep::Edge::shape)
                else {
                    continue;
                };
                budget.charge(1)?;
                let domain = Extent1d::new(interval.min(), interval.max());
                let d = match curve.invert_within(foot, domain.as_ref(), budget, stop) {
                    Ok(Inversion::Inside(f) | Inversion::Outside(f)) => f.distance,
                    Err(CurveError::Exhausted(x)) => return Err(TraceError::Exhausted(x)),
                    Err(CurveError::Stopped) => return Err(TraceError::Stopped),
                    Err(_) => continue,
                };
                if nearest.is_none_or(|(n, _, _)| d < n) {
                    nearest = Some((d, seam, beyond));
                }
            }
            return Ok(nearest.map(|(_, boundary, face)| TraceError::RollOn {
                edge: tracer.edge,
                boundary,
                face,
            }));
        }
    }
    Ok(None)
}

/// A spine through the ball's centres ([`centre_spine`]) and the feet, on the two supports,
/// of every centre it was marched through, in its order.
struct Centres {
    spine: Curve,
    feet: Vec<[Point2; 2]>,
}

/// [`centre_spine`] of an open link: the centres from the edge's normal plane at `ta` to
/// the one at `tb`, by arc length over `[ta, tb]`, leaving and reaching them square to the
/// edge's own planes there. The march stops at
/// the step that would pass the end plane, and the end's centre is found in that plane from
/// the last centre (or is the last centre, within a step of the plane, where the supports
/// turn tangent at the end). `None` where a centre is not found or the march does not reach
/// the end.
fn open_centre_spine(
    curve: &Curve,
    [ta, tb]: [f64; 2],
    supports: &[Support; 2],
    uv_seed: [Point2; 2],
    offsets: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Option<Centres> {
    let span = tb - ta;
    let n = (0..=8).fold(0.0, |l, i| {
        let t = ta + span * f64::from(i) / 8.0;
        l + curve.jet::<1>(t, Approach::Above).d[0].length() * span / 8.0
    });
    let h = n / CENTRE_STEPS;
    let scale = n.max(1.0);
    let (start, end) = (
        curve.jet::<1>(ta, Approach::Above),
        curve.jet::<1>(tb, Approach::Below),
    );
    let mut uv = uv_seed;
    let (x0, mut tan) = centre_on(
        supports,
        &mut uv,
        offsets,
        start.point,
        start.point,
        start.d[0],
        scale,
        budget,
        stop,
    )?;
    if tan.dot(start.d[0]) < 0.0 {
        tan = -tan;
    }
    let mut path = vec![(0.0, x0, tan)];
    let mut feet = vec![uv];
    let (mut x, mut s) = (x0, 0.0);
    let most = 4 * CENTRE_STEPS as usize;
    loop {
        let pred = x + tan * h;
        if (pred - end.point).dot(end.d[0]) >= 0.0 {
            // the end's centre, in the edge's plane at `tb`, from the last one; where the
            // supports turn tangent there (a round running on into an earlier one) it is not
            // found, and the last centre, within a step of that plane, is the end
            if let Some((y, t1)) = centre_on(
                supports, &mut uv, offsets, x, end.point, end.d[0], scale, budget, stop,
            ) {
                let t1 = if t1.dot(tan) < 0.0 { -t1 } else { t1 };
                s += (y - x).length();
                path.push((s, y, t1));
                feet.push(uv);
            } else {
                let off = (x - end.point).dot(end.d[0]) / end.d[0].length();
                if !(off.abs() <= h) || path.len() < 2 {
                    return None;
                }
            }
            break;
        }
        let (y, t1) = centre_on(
            supports, &mut uv, offsets, pred, pred, tan, scale, budget, stop,
        )?;
        let t1 = if t1.dot(tan) < 0.0 { -t1 } else { t1 };
        s += (y - x).length();
        x = y;
        tan = t1;
        path.push((s, x, tan));
        feet.push(uv);
        if path.len() > most {
            return None;
        }
    }
    // a last step shorter than a tenth of one is folded into the one before it
    if let [.., (sa, _, _), (sb, _, _)] = path.as_slice()
        && path.len() > 2
        && sb - sa < 0.1 * h
    {
        let last = path.pop()?;
        let prev = path.last_mut()?;
        *prev = last;
    }
    if !(s > 0.0) {
        return None;
    }
    let rate = s / span;
    let ts: Vec<f64> = path.iter().map(|(si, _, _)| ta + si / rate).collect();
    let pts: Vec<[f64; 3]> = path.iter().map(|(_, xi, _)| xi.to_array()).collect();
    // its end planes are the edge's own there, so the link's end sections are the ones its
    // neighbours and caps meet
    let unit = |d: Vec3| d * (1.0 / d.length());
    let (d_lo, d_hi) = (unit(start.d[0]) * rate, unit(end.d[0]) * rate);
    let fit = scx_nurbs::fit::interpolate(
        &pts,
        &ts,
        3,
        &scx_nurbs::fit::End::Tangent {
            d1: d_lo.to_array(),
        },
        &scx_nurbs::fit::End::Tangent {
            d1: d_hi.to_array(),
        },
    )
    .ok()?
    .into_curve()
    .ok()?;
    Some(Centres {
        spine: Curve::Nurbs(Arc::new(fit)),
        feet,
    })
}

/// How far past its ends, in its parameter, a curve leaving `low` against its derivative
/// and `high` along it can be continued before the continuations meet (the pin's
/// `closing_extension`, WR-609's lesson): the tangent lines are nearest the lengths
/// `((B - A) x b) . n / n . n` and `((B - A) x a) . n / n . n` on, `n = a x b`, each taken
/// to the parameter by its end's speed, the lesser returned. `None` where they do not both
/// run on towards the meeting (a line, an arc of at most half a turn), are parallel, or the
/// curve is closed.
fn closing_extension(low: (Point3, Vec3), high: (Point3, Vec3)) -> Option<f64> {
    let ((pa, da), (pb, db)) = (low, high);
    let (sa, sb) = (da.length(), db.length());
    if !(sa > 0.0 && sb > 0.0) {
        return None;
    }
    let w = pb - pa;
    if !(w.length() > ROUNDING * (1.0 + pa.to_vec().length())) {
        return None;
    }
    let a = da * (-1.0 / sa);
    let b = db * (1.0 / sb);
    let n = a.cross(b);
    let nn = n.dot(n);
    if !(nn > 0.0) {
        return None;
    }
    let s = w.cross(b).dot(n) / nn;
    let t = w.cross(a).dot(n) / nn;
    (s > 0.0 && t > 0.0).then(|| (s / sa).min(t / sb))
}

/// The factor the next step may be of the previous one, whose span's certified bound was
/// `bound`: `(aim / bound)^(1/4)`, at most 2. A span's bound grows at least as the step's
/// fourth power (the Hermite remainder), so this aims the next span at `aim` from the
/// evidence of the last: its fourth coefficient enclosed over its whole box, which can be
/// far above the knot's. The factor is continuous in the bound, so a span just under the
/// aim does not let the next double past it. Decided before the next span is solved; the
/// previous span stands with its bound (R16), it is not redone.
///
/// A step of `asked` that was cut short at a break says nothing of a longer one than was
/// asked, which was aimed at `aim` already: the next may be that long, and no longer.
fn grow(aim: f64, Last { took, asked, bound }: Last) -> f64 {
    let most = if took < asked { asked } else { 2.0 * took };
    if bound.is_finite() && bound > 0.0 {
        (took * fmath::powf(aim / bound, 0.25)).min(most)
    } else if bound == 0.0 {
        most
    } else {
        0.5 * took
    }
}

/// The last span a march made: its length, the length the step rules asked for where a break
/// cut it short, and its certified bound.
#[derive(Clone, Copy, Debug)]
struct Last {
    took: f64,
    asked: f64,
    bound: f64,
}

impl Last {
    /// The span `s`, its step of `asked` where `cut_short`.
    fn of(s: &RailSpan, asked: f64, cut_short: bool) -> Self {
        let [a, b] = s.t();
        let took = (b - a).abs();
        Self {
            took,
            asked: if cut_short { asked } else { took },
            bound: worst(s),
        }
    }
}

/// The side a march along `dir` reads the spine from at a span's end; it reads the next
/// span's start from the other ([`RailKnot::side`]).
fn arriving(dir: f64) -> Approach {
    if dir > 0.0 {
        Approach::Below
    } else {
        Approach::Above
    }
}

/// A span's certified bound in space, over both rails.
fn worst(span: &RailSpan) -> f64 {
    let [a, b] = span.bound();
    a.max(b)
}

/// Where a constant round's ball is wider than one of its faces by the face's definition,
/// that face, the ball's radius and the face's radius, the lesser where both are (the pin's
/// `ball_wider_than_a_face_along_the_edge`, `narrower_than_the_ball_by_definition` and
/// `BlendQuadric::narrower_than_a_ball`): a sphere, or a torus by its tube, with the ball's
/// centre (from the foot at `seeds`, along the normal on the support's side) past its centre
/// or its tube's circle by more than the tolerance. Such a face curves toward the ball by one
/// over its radius at every point, so no ball of that radius touches it without cutting into
/// it, and one of a radius below the face's fits. `None` for any other face or size, for a
/// ball on the outer side, and for one no wider than the face (as wide collapses its offset,
/// judged elsewhere). The pin reads a surface of revolution that is a sphere or a torus too;
/// here a procedural face is not judged.
fn wider_than_a_face(
    tracer: &Tracer<'_>,
    faces: [FaceId; 2],
    seeds: [Point2; 2],
    size: &DefSize,
    section: &Section,
) -> Option<(FaceId, f64, f64)> {
    let (DefSize::Constant(r), Section::Circle) = (size, section) else {
        return None;
    };
    let r = r.mm();
    let mut least: Option<(FaceId, f64, f64)> = None;
    for ((s, uv), face) in tracer.blend.supports().iter().zip(seeds).zip(faces) {
        let surface = s.surface();
        let Some(n) = surface.normal(uv, ABOVE) else {
            continue;
        };
        let p = surface.point(uv);
        let off = n.as_vec() * (s.side().sign() * r);
        // the face's centre (a sphere's, or the nearest point of a torus's tube circle) and
        // its radius
        let (centre, radius) = match surface {
            Surface::Sphere(x) => (x.frame().origin(), x.radius().mm()),
            Surface::Torus(x) => {
                let f = x.frame();
                let d = p - f.origin();
                let flat = d - f.z().as_vec() * d.dot(f.z().as_vec());
                let rho = flat.length();
                if !(rho > 0.0) {
                    continue;
                }
                (f.origin() + flat * (x.major().mm() / rho), x.minor().mm())
            }
            _ => continue,
        };
        let to = centre - p;
        let gap = to.length();
        if !(gap > 0.0) {
            continue;
        }
        // how far the ball's centre lies toward the face's centre: past it by more than the
        // tolerance where wider
        if off.dot(to) / gap - radius > tracer.tol && least.is_none_or(|(_, _, w)| radius < w) {
            least = Some((face, r, radius));
        }
    }
    least
}

/// The largest principal curvature of `surface` at `uv` toward `to` (positive where the
/// surface bends towards that side): the largest root `k` of `det(II - k I) = 0` with the
/// normal turned to `to` (the pin's `sm_LargestCurvatureTowardBall`). Zero where the surface
/// has no normal or degenerate partials there: nothing is refused on a reading that fails.
fn curvature_toward(surface: &Surface, uv: Point2, to: Vec3) -> f64 {
    let Some(n) = surface.normal(uv, ABOVE) else {
        return 0.0;
    };
    let n = n.as_vec();
    let n = if n.dot(to) < 0.0 { -n } else { n };
    let jet = surface.jet::<2>(uv, ABOVE);
    let (Some(su), Some(sv), Some(suu), Some(suv), Some(svv)) = (
        jet.get(1, 0),
        jet.get(0, 1),
        jet.get(2, 0),
        jet.get(1, 1),
        jet.get(0, 2),
    ) else {
        return 0.0;
    };
    let (e, f, g) = (su.dot(su), su.dot(sv), sv.dot(sv));
    let (l, m, nn) = (suu.dot(n), suv.dot(n), svv.dot(n));
    let c = e * g - f * f;
    if !(c > 0.0) {
        return 0.0;
    }
    let a = l * nn - m * m;
    let b = e * nn + g * l - 2.0 * f * m;
    let disc = b * b - 4.0 * a * c;
    let k = 0.5 * (b + disc.max(0.0).sqrt()) / c;
    if k.is_finite() { k } else { 0.0 }
}

/// How fast the spine's unit tangent turns at `t` on `side`, per unit of `t`:
/// `|C' x C''| / |C'|^2` (infinite where the spine has no direction).
fn spine_turn(spine: &Curve, t: f64, side: Approach) -> f64 {
    let j = spine.jet::<2>(t, side);
    let [d1, d2] = j.d;
    let s2 = d1.length_squared();
    let w = d1.cross(d2).length() / s2;
    if w.is_nan() { f64::INFINITY } else { w }
}

/// How fast a support's unit normal turns along a rail moving at `duv` through the point of
/// `jet`, per unit of `t`: at most `|n'| / |n|` with `n = S_u x S_v` (infinite where the
/// surface has no normal there).
fn normal_turn(jet: &SurfaceJet<Vec3, 2>, duv: [f64; 2]) -> f64 {
    let g = |i, j| {
        jet.get(i, j)
            .unwrap_or(Vec3::new(f64::NAN, f64::NAN, f64::NAN))
    };
    let (su, sv) = (g(1, 0), g(0, 1));
    let [du, dv] = duv;
    let dsu = g(2, 0) * du + g(1, 1) * dv;
    let dsv = g(1, 1) * du + g(0, 2) * dv;
    let n = su.cross(sv);
    let w = (dsu.cross(sv) + su.cross(dsv)).length() / n.length();
    if w.is_nan() { f64::INFINITY } else { w }
}

/// A rail standing in before the trace has built one: the line through the seed.
/// The support of closed edge `e` whose own seam its rails must cross ([`seam_crossed`]),
/// with that seam edge: `None` for an edge whose rails cross no support's seam.
pub(crate) fn seam_of_edge(body: &Brep, e: EdgeId) -> Option<(FaceId, EdgeId)> {
    let faces: Vec<FaceId> = body.edge(e)?.fins().map(|f| f.face).collect();
    let pair = <[FaceId; 2]>::try_from(faces).ok()?;
    let face = seam_crossed(body, e, pair)?;
    body.face(face)?.loops().find_map(|lp| {
        lp.uses().find_map(|u| {
            let x = u.record().edge;
            (x != e && lp.uses().filter(|w| w.record().edge == x).count() == 2).then_some((face, x))
        })
    })
}

/// The face of `faces` whose own seam a rail along closed edge `e` must cross
/// ([`TraceError::AtSeam`]): a NURBS face with no period, whose loop holding `e` holds another
/// edge twice. That edge cuts the face, so `e` runs in `uv` from one side of the cut to the
/// other, and so does each rail beside it (its strip to the edge lies in the face), yet
/// closes on itself in space: it meets the cut. Topology and the surface's kind only, so a
/// rail that would stop at the seam is refused before its march.
/// The pin's support for a chamfer on the closed edge `e` along the offset face surface `s`
/// (`prepare_closed_chamfer_supports`): [`Offset::closed_chamfer_support`]'s net and its
/// certified bound, the fit capped at the body's tolerance `tol` as the pin's. `None` for any
/// other section, edge or surface, and where the offset keeps itself as the support.
///
/// # Errors
///
/// [`TraceError::Support`] where no net is proved within the offset's bound, the budget's and
/// the stop's.
fn closed_chamfer_support(
    body: &Brep,
    e: EdgeId,
    s: &Surface,
    section: Section,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(NurbsSurface<3>, f64)>, TraceError> {
    let closed = body
        .edge(e)
        .is_some_and(|edge| edge.start().id() == edge.end().id());
    let Surface::Procedural(p) = s else {
        return Ok(None);
    };
    let Definition::Offset(o) = p.definition() else {
        return Ok(None);
    };
    if section != Section::Chord || !closed {
        return Ok(None);
    }
    o.closed_chamfer_support(tol, budget, stop)
        .map_err(|cause| TraceError::Support { edge: e, cause })
}

fn seam_crossed(body: &Brep, e: EdgeId, faces: [FaceId; 2]) -> Option<FaceId> {
    faces.into_iter().find(|&f| {
        laps_cut(body, e, f)
            && body.face(f).is_some_and(|face| {
                let d = face.surface().domain();
                d.u.period().is_none() && d.v.period().is_none()
            })
    })
}

/// Whether the closed edge `e` runs once round the NURBS face `f` across its own cut (an edge
/// its loop holds twice), as [`seam_crossed`] reads it, whether or not the net has its period.
fn laps_cut(body: &Brep, e: EdgeId, f: FaceId) -> bool {
    body.edge(e)
        .is_some_and(|edge| edge.start().id() == edge.end().id())
        && body.face(f).is_some_and(|face| {
            matches!(face.surface(), Surface::Nurbs(_))
                && face.loops().any(|lp| {
                    let twice = |x: EdgeId| lp.uses().filter(|u| u.record().edge == x).count() == 2;
                    lp.uses().any(|u| u.record().edge == e)
                        && lp
                            .uses()
                            .any(|u| u.record().edge != e && twice(u.record().edge))
                })
        })
}

/// `cell`, which crosses the end of `domain` along `axis` (length `l`), as its two halves
/// named inside the domain: the part before the end, and the part past it moved back by `l`.
/// `None` for a cell that does not cross an end.
fn seam_halves(cell: Extent2d, axis: ParamAxis, l: f64, domain: Extent2d) -> Option<[Extent2d; 2]> {
    let (lo, hi, d) = match axis {
        ParamAxis::U => (cell.x_min(), cell.x_max(), domain.x_interval()),
        ParamAxis::V => (cell.y_min(), cell.y_max(), domain.y_interval()),
    };
    let (cut, back) = if lo < d.max() && d.max() < hi {
        (d.max(), -l)
    } else if lo < d.min() && d.min() < hi {
        (d.min(), l)
    } else {
        return None;
    };
    let part = |a: f64, b: f64, by: f64| match axis {
        ParamAxis::U => Extent2d::from_bounds(a + by, cell.y_min(), b + by, cell.y_max()),
        ParamAxis::V => Extent2d::from_bounds(cell.x_min(), a + by, cell.x_max(), b + by),
    };
    let (near, past) = if back < 0.0 {
        (part(lo, cut, 0.0)?, part(cut, hi, back)?)
    } else {
        (part(cut, hi, 0.0)?, part(lo, cut, back)?)
    };
    Some([near, past])
}

/// A seed blend's rail before it is traced: the seed at every spine parameter, so the
/// blend's class ([`Blend::exact`], read at the spine's middle) reads the seed's point
/// (row `PF35`: a line through the seed read a point the spine's middle parameter off it,
/// and a ring's outer rim took its inner rim's round).
fn placeholder(seed: Point2) -> Result<Curve2, TraceError> {
    closed::constant2(seed).ok_or(TraceError::Stopped)
}

/// The spans a march takes up to a joint, each with the tracer it was proved on and the knot
/// it ends at, and the joint.
type Crossed<'a> = (Vec<(Tracer<'a>, RailKnot, RailSpan)>, RailJoint);

impl<'a> Tracer<'a> {
    fn face(&self, j: usize) -> Result<scx_brep::Face<'_>, TraceError> {
        let id = self
            .faces
            .get(j)
            .copied()
            .ok_or(TraceError::NotTwoFaces { edge: self.edge })?;
        self.body
            .face(id)
            .ok_or(TraceError::NotTwoFaces { edge: self.edge })
    }

    /// `cell` moved by whole periods of face `j`'s surface towards the face's uv box.
    fn wrap(&self, j: usize, cell: Extent2d) -> Result<Extent2d, TraceError> {
        let unrolled = self.unrolled.get(j).copied().flatten();
        Ok(wrapped(self.face(j)?, cell, unrolled))
    }

    fn point_side(&self, j: usize, uv: Point2) -> Result<UvSide, TraceError> {
        if self.past.get(j).copied().unwrap_or(false) {
            return Ok(UvSide::Inside);
        }
        // a face whose region cannot tell the point is near its boundary there
        side_on(self.face(j)?, uv, self.unrolled.get(j).copied().flatten())
    }

    fn cell_side(&self, j: usize, cell: Extent2d) -> Result<UvSide, TraceError> {
        if self.past.get(j).copied().unwrap_or(false) {
            return Ok(UvSide::Inside);
        }
        let c = self.wrap(j, cell)?;
        let face = self.face(j)?;
        // a cell across an unrolled support's seam is its two halves, each named on the
        // face: inside (or outside) where both are
        if let Some((axis, l)) = self.unrolled.get(j).copied().flatten()
            && let Surface::Nurbs(n) = face.surface()
            && let Some(halves) = seam_halves(c, axis, l, n.domain())
        {
            let sides = halves.map(|h| face.side_of_cell(h).unwrap_or(UvSide::Near));
            return Ok(match sides {
                [UvSide::Inside, UvSide::Inside] => UvSide::Inside,
                [UvSide::Outside, UvSide::Outside] => UvSide::Outside,
                _ => UvSide::Near,
            });
        }
        Ok(face.side_of_cell(c).unwrap_or(UvSide::Near))
    }

    /// The span between two knots, in increasing parameter.
    fn span(&self, a: &RailKnot, b: &RailKnot) -> Result<RailSpan, RailError> {
        let (a, b) = if a.t() < b.t() { (a, b) } else { (b, a) };
        match &self.entry {
            Some(j) if a.t() == j.t || b.t() == j.t => self.blend.rail_span_at(a, b, j),
            _ if self.sampled() => self.blend.rail_span_sampled(a, b),
            _ => self.blend.rail_span(a, b),
        }
    }

    /// Whether this trace is the pin's sampled one: a rail unrolled across its face's own
    /// seam (research 80 `SE1j`), or a march whose box test holds its steps far under the
    /// rails' own ([`Tracer::contracted`], row `BB1b`). Its knots and spans are solved and
    /// measured in `f64` ([`Blend::rail_knot_sampled`], [`Blend::rail_span_sampled`]), and
    /// its face is recorded as owing [`Run::sampled`].
    fn sampled(&self) -> bool {
        self.sampled.is_some()
    }

    /// The rail knot at the station `s`, the spine read from `side`: certified, or sampled on
    /// a sampled trace.
    fn rail_knot(&self, s: &Station, side: Approach) -> Result<RailKnot, RailError> {
        if self.sampled() {
            self.blend.rail_knot_sampled(s)
        } else {
            let k = self.blend.rail_knot(s, side)?;
            self.joined(&k)?;
            Ok(k)
        }
    }

    /// The knot `k`, at a knot of the spine, for the span on its other side
    /// ([`Blend::rail_knot_across`]).
    fn rail_knot_across(&self, k: &RailKnot) -> Result<RailKnot, RailError> {
        let k = self.blend.rail_knot_across(k)?;
        self.joined(&k)?;
        Ok(k)
    }

    /// Refuses the knot `k` where its feet jump by more than the tolerance across a kink of
    /// the spine: a span with an end there has a bound over the tolerance at any length.
    fn joined(&self, k: &RailKnot) -> Result<(), RailError> {
        let jump = self.blend.rail_jump(k);
        if jump > self.tol {
            Err(RailError::SpineKink { t: k.t(), jump })
        } else {
            Ok(())
        }
    }

    /// This tracer on `blend`, a span with an end at `entry`'s parameter owing it.
    fn on(&self, blend: Blend, entry: JointEnd) -> Self {
        Tracer {
            blend,
            entry: Some(entry),
            ..*self
        }
    }

    /// The march's step from `cur` towards `t1` (along `dir`) across the one knot line the
    /// rails meet there, as the pin crosses a `C0` knot with a sided station (research 80,
    /// `BL45c` decision 3): the [`RailJoint`] past `cur`, the tracer on its near piece and
    /// its spans from `cur` to the joint (one, but for knots of the spine
    /// between). `None` where the line is not found or the joint
    /// is not proved (the caller's refusal stands).
    fn cross(
        &self,
        cur: &RailKnot,
        t1: f64,
        dir: f64,
        budget: &mut Budget,
    ) -> Result<Option<Crossed<'a>>, TraceError> {
        // a step that stops at the spine's knot may stop just short of a line there
        let past = if self.blend.at_spine_knot(t1) {
            JOINT_REACH
        } else {
            0.0
        };
        let reach = (t1 - cur.t()).abs().max(JOINT_REACH) + past;
        let from = cur.station().uv();
        let Some(line) = self.blend.crossed_line(from, cur.ahead(dir * reach)) else {
            return Ok(None);
        };
        // the crossing predicted along the crossed unknown's stored rate
        let i = 2 * line.support + usize::from(line.axis == ParamAxis::V);
        let (x, v) = (
            cur.x().get(i).copied().unwrap_or(f64::NAN),
            cur.velocity().get(i).copied().unwrap_or(f64::NAN),
        );
        let lead = (line.knot - x) / v;
        let tc = cur.t()
            + if lead * dir >= 0.0 && lead.abs() <= reach {
                lead
            } else {
                dir * reach
            };
        budget.charge(6)?;
        let Ok(joint) = self
            .blend
            .rail_joint(line, tc, cur.ahead(tc - cur.t()), dir)
        else {
            return Ok(None);
        };
        if !((joint.t - cur.t()) * dir > 0.0) {
            return Ok(None);
        }
        let mut spans = Vec::new();
        let mut from = *cur;
        // the spine's knots between, each the end of a span on the near piece: the crossed
        // unknown's rate keeps its sign over every one, so the line is met at the joint only
        while let Some(k) = self.blend.spine_knot_between(from.t(), joint.t) {
            let near = self.on(
                joint.near.clone(),
                JointEnd {
                    t: k,
                    by: [0.0; 4],
                    ..joint.near_end
                },
            );
            budget.charge(4)?;
            let Ok(st) = near.blend.station_from(k, from.ahead(k - from.t())) else {
                return Ok(None);
            };
            let Ok(knot) = near.rail_knot(&st, arriving(dir)) else {
                return Ok(None);
            };
            let Ok(span) = near.span(&from, &knot) else {
                return Ok(None);
            };
            let Ok(next) = near.rail_knot_across(&knot) else {
                return Ok(None);
            };
            spans.push((near, knot, span));
            from = next;
        }
        let near = self.on(joint.near.clone(), joint.near_end);
        budget.charge(2)?;
        let Ok(span) = near.span(&from, &joint.near_knot) else {
            return Ok(None);
        };
        spans.push((near, joint.near_knot, span));
        Ok(Some((spans, joint)))
    }

    /// The next step's length from `k`, the least of three rules decided at the knot:
    ///
    /// - the Hermite remainder `h^4 / 16 |x_4|` aimed at a share of the tolerance, per
    ///   unknown, through the support's partials there;
    /// - the turn: the spine's tangent and each support's normal along the rail turn by at
    ///   most [`TURN`] over the span, so the span's Krawczyk box sees the system's Jacobian
    ///   vary by a bounded share;
    /// - the contraction: [`RailKnot::rate`] times the step at most [`CONTRACTION`], so the
    ///   span's box test, run on the box its feet sweep, contracts.
    ///
    /// The march then caps it by the previous span ([`grow`]). A span the test still refuses
    /// is a typed error; it is not retried smaller.
    fn step(&self, k: &RailKnot) -> f64 {
        self.own_step(k).min(CONTRACTION / k.rate())
    }

    /// The step the rails' own shape asks at `k`: the Hermite remainder at [`AIM`] of the
    /// tolerance and the turn at [`TURN`], without the box test's contraction limit.
    fn own_step(&self, k: &RailKnot) -> f64 {
        let x = k.x();
        let dx = k.velocity();
        let fourth = k.fourth();
        let aim = AIM * self.tol;
        let mut h = f64::INFINITY;
        let mut rate = spine_turn(self.blend.spine(), k.t(), k.side());
        for (j, support) in self.blend.supports().iter().enumerate() {
            let at = |v: [f64; 4], i: usize| v.get(2 * j + i).copied().unwrap_or(0.0);
            let uv = Point2::new(at(x, 0), at(x, 1));
            let jet = support.surface().jet::<2>(uv, ABOVE);
            let partials = [jet.get(1, 0), jet.get(0, 1)];
            for (i, p) in partials.iter().enumerate() {
                let scale = p.map_or(f64::INFINITY, Vec3::length);
                let f = fourth.get(2 * j + i).copied().unwrap_or(f64::INFINITY);
                let hi = fmath::powf(16.0 * aim / (f * scale), 0.25);
                if hi.is_finite() || hi.is_nan() {
                    h = h.min(if hi.is_nan() { 0.0 } else { hi });
                }
            }
            rate = rate.max(normal_turn(&jet, [at(dx, 0), at(dx, 1)]));
        }
        if rate > 0.0 {
            h = h.min(TURN / rate);
        }
        h
    }

    /// Whether the certified march from the first knot `k0` is held by its box test alone to
    /// steps over [`CONTRACTED`] times shorter than the rails' own shape asks ([`own_step`],
    /// at most the edge's own length, so a rail on a plane, which asks no limit, is not):
    /// the station system's interval evaluation then overestimates by far more than the
    /// rails curve (a support whose centre lies far off, a sphere of radius 800 under a
    /// round of 2), and the march would take tens of thousands of certified knots where the
    /// pin's sampled trace (`blend::fillet_solver`) takes tens. Such a trace is the pin's
    /// (row `BB1b`, [`Owed::TraceContraction`]).
    ///
    /// So is one whose first knot's contraction step, taken [`MAX_SPANS`] times, falls short
    /// of the longer leg from the knot to the edge's ends (row `PF1077`): the march could not
    /// reach the end under its own cap, and would stop with [`TraceError::Stalled`]. A
    /// cylinder's rim rounded just short of its radius is one (a spindle torus, traced): its
    /// rail on the cap circles the axis at `R - r`, and the step shrinks with that distance
    /// (3e-6 at 1e-3), where its own shape asks only about a hundred times more.
    ///
    /// [`own_step`]: Tracer::own_step
    fn contracted(&self, k0: &RailKnot) -> bool {
        let own = self
            .own_step(k0)
            .min((self.edge_t[1] - self.edge_t[0]).abs());
        let step = CONTRACTION / k0.row_rate();
        let [a, b] = self.edge_t;
        let leg = (k0.t() - a).abs().max((b - k0.t()).abs());
        !self.sampled() && (CONTRACTED * step < own || step * (MAX_SPANS as f64) < leg)
    }

    fn station_at(
        &self,
        a: &RailKnot,
        b: &RailKnot,
        t: f64,
        budget: &mut Budget,
    ) -> Result<Station, TraceError> {
        budget.charge(1)?;
        self.blend
            .station_from(t, RailKnot::between(a, b, t))
            .map_err(|cause| TraceError::Station {
                edge: self.edge,
                cause,
            })
    }

    /// Whether rail `j`'s foot at `end`, the station at a join `v`, lies on a boundary edge
    /// of its face that ends at `v` and across which the face runs on smoothly (BL31): the
    /// rail continues onto the face across, which holds the join, so it does not leave
    /// there. Its crossing is a tangent contact with the surface across (a double root), so
    /// [`crate::leaves`] could never certify it; this is the plan's join, not an exit.
    fn on_seam_at_join(
        &self,
        j: usize,
        v: VertexId,
        end: &Station,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, TraceError> {
        let (Some(&face), Some(&foot)) = (self.faces.get(j), end.feet().get(j)) else {
            return Ok(false);
        };
        let Ok(cands) = crate::leave::candidates(self.body, self.edge, face) else {
            return Ok(false);
        };
        for c in cands.iter().filter(|c| c.ends.iter().any(|(w, _)| *w == v)) {
            budget.charge(1)?;
            let domain = Extent1d::new(c.interval[0], c.interval[1]);
            let near = match c.curve.invert_within(foot, domain.as_ref(), budget, stop) {
                Ok(Inversion::Inside(f)) => f.distance <= self.tol + c.accuracy,
                Err(CurveError::Exhausted(x)) => return Err(TraceError::Exhausted(x)),
                Err(CurveError::Stopped) => return Err(TraceError::Stopped),
                // off the edge's span, or no answer: not on the seam, the exit stands
                Ok(Inversion::Outside(_)) | Err(_) => false,
            };
            if !near {
                continue;
            }
            match crate::sides(self.body, c.edge, self.scale, budget, stop) {
                Err(TraceError::Smooth { .. }) => return Ok(true),
                Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(e),
                _ => {}
            }
        }
        Ok(false)
    }

    /// Whether the stations' planes fold at `k` (row `BL44`): `|C'|^2 - (P - C) . C''` not
    /// above zero, `C` the spine at `k`'s parameter and `P` the ball's centre. Differentiating
    /// the plane `(P - C(t)) . C'(t) = 0` along the centre's path, the centre's rate along
    /// it as the spine runs on has this sign: past zero the planes meet between the spine
    /// and the centre and the centre runs back. One spine jet per knot.
    fn folds(&self, k: &RailKnot) -> bool {
        let j = self.blend.spine().jet::<2>(k.t(), k.side());
        let [d1, d2] = j.d;
        let g = d1.length_squared() - (k.station().centre() - j.point).dot(d2);
        !(g > 0.0)
    }

    fn inside_edge(&self, t: f64) -> bool {
        let [a, b] = self.edge_t;
        a <= t && t <= b
    }

    /// Where the march toward a vanishing end ([`TraceEnd::Vanishes`]) stops short of it with
    /// `err`, the leg closed: a straight piece from `cur` to the vertex's feet, certified
    /// backward ([`Blend::tangent_close`]). Where that one is not certified, one from
    /// nearer the end ([`Tracer::approach`]). `err` where that end does not vanish or neither
    /// piece is certified. A piece shorter than the resolution is not kept: the leg closes
    /// from a station further back ([`Tracer::close_from_back`]).
    #[allow(clippy::too_many_arguments)]
    fn close(
        &self,
        cur: &RailKnot,
        dir: f64,
        mut leg: Leg,
        back: Option<&Back>,
        err: TraceError,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Leg, TraceError> {
        match self.closing(cur, dir, None, budget, stop)? {
            Closing::Closed(_, c) if self.short(c.from(), c.to()) => {
                self.close_from_back(dir, leg, (back, c.to()), err, budget, stop)
            }
            Closing::Closed(t_end, c) => {
                leg.reached = t_end;
                leg.close = Some(c);
                Ok(leg)
            }
            Closing::OffFace(..) | Closing::Unproved => {
                // past a joint the next stations are the far piece's tracer's
                if leg.joints.is_empty() && self.approach(cur, dir, &mut leg, budget, stop)? {
                    Ok(leg)
                } else {
                    Err(err)
                }
            }
        }
    }

    /// Where a step from `cur` toward a vanishing end failed, with both rails open: the leg
    /// closed from `cur` or, where no piece is certified there, from a station nearer the end.
    /// The stations are a quarter of what is left apart, or less where the span is not
    /// certified, so the piece kept is one of the longest there are: the round's net is hard
    /// to certify where its last station is near the end. A rail that crosses the run's own
    /// edge and stays within its accuracy has not left its face ([`Own`]). `false`, and the leg
    /// as it was, where [`APPROACH`] tries find none.
    fn approach(
        &self,
        cur: &RailKnot,
        dir: f64,
        leg: &mut Leg,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, TraceError> {
        let Some(t_end) = self.vanishes(dir) else {
            return Ok(false);
        };
        if leg.exits != [None, None] {
            return Ok(false);
        }
        let own = Own::new(self.body, self.edge, stop)?;
        let open = [true, true];
        let held = leg.spans.len();
        let mut cur = *cur;
        let mut share = APPROACH_SHARE;
        let mut moved = true;
        for _ in 0..APPROACH {
            stop.check()?;
            if moved {
                match self.closing(&cur, dir, None, budget, stop)? {
                    Closing::Closed(_, c) if self.short(c.from(), c.to()) => break,
                    Closing::Closed(t_end, c)
                        if self.closing_on_faces(&c, open, CELL_DEPTH, Some(&own), budget)? =>
                    {
                        leg.reached = t_end;
                        leg.close = Some(c);
                        return Ok(true);
                    }
                    _ => {}
                }
            }
            let t1 = cur.t() + share * (t_end - cur.t());
            let next = self
                .knot_free(&cur, t1)
                .and_then(|()| self.knot_at_once(&cur, t1, budget));
            let (knot, span) = match next {
                Ok((k, s)) if worst(&s) <= self.tol && !self.folds(&k) => (k, s),
                Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(e),
                Ok(_) | Err(_) => {
                    share *= 0.5;
                    moved = false;
                    continue;
                }
            };
            let mut leaves = false;
            for j in 0..2 {
                leaves |= self.exits_past(&own, j, &cur, &knot, &span, dir, budget, stop)?;
            }
            if leaves {
                break;
            }
            leg.spans.push(span);
            cur = knot;
            moved = true;
        }
        leg.spans.truncate(held);
        Ok(false)
    }

    /// Whether rail `j` leaves its face in the span `cur..knot` (along `dir`,
    /// [`Tracer::exit`]) other than by crossing the run's own edge and staying within its
    /// accuracy up to `knot`: read where it crosses, at `knot` and halfway between.
    #[allow(clippy::too_many_arguments)]
    fn exits_past(
        &self,
        own: &Own<'_>,
        j: usize,
        cur: &RailKnot,
        knot: &RailKnot,
        span: &RailSpan,
        dir: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, TraceError> {
        let Some((bracket, out)) = self.exit(j, cur, knot, span, dir, budget, stop)? else {
            return Ok(false);
        };
        let (a, b) = if dir > 0.0 { (cur, knot) } else { (knot, cur) };
        let mid = self.station_at(a, b, 0.5 * (bracket[1] + knot.t()), budget)?;
        let feet: Option<Vec<Point3>> = [&out, &mid, knot.station()]
            .iter()
            .map(|s| s.feet().get(j).copied())
            .collect();
        Ok(match feet {
            Some(feet) => !own.holds(&feet, budget)?,
            None => true,
        })
    }

    /// Whether either rail of a closing piece from the feet `from` to the end's `to` is
    /// shorter in space than the resolution.
    fn short(&self, from: [Point2; 2], to: [Point2; 2]) -> bool {
        let least = self.body.resolution().zone().mm();
        self.blend
            .supports()
            .iter()
            .zip(from.into_iter().zip(to))
            .any(|(s, (a, b))| {
                let s = s.surface();
                !(s.point(a).distance(s.point(b)) >= least)
            })
    }

    /// The leg whose march ran on to within the resolution of the vanishing end, closed from a
    /// station before that (row PF892), its spans past the station dropped, as the pin drops a
    /// traced point within the tolerance of the last (`FilletSolver::c2_clean_ends`). The
    /// station is `back`'s, where a closing piece was certified and only its rails' faces left
    /// to the march, else the last one whose piece is as long as the resolution. The piece is
    /// certified and every rail still open proved on its face along it, its cells cut to
    /// [`BACK_DEPTH`]. `err` where neither is, where a rail left its face past the station, or
    /// where no span of the leg is left.
    fn close_from_back(
        &self,
        dir: f64,
        mut leg: Leg,
        (back, to): (Option<&Back>, [Point2; 2]),
        err: TraceError,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Leg, TraceError> {
        let open = leg.exits.map(|x| x.is_none());
        let held = match back {
            Some(b)
                if b.exits == leg.exits
                    && !self.short(b.close.from(), to)
                    && self.closing_on_faces(&b.close, open, BACK_DEPTH, None, budget)? =>
            {
                Some((b.t_end, b.close, b.spans, b.joints))
            }
            _ => None,
        };
        let found = match held {
            Some(h) => Some(h),
            None => self.last_long(dir, &leg, to, open, budget, stop)?,
        };
        let Some((t_end, close, spans, joints)) = found else {
            return Err(err);
        };
        leg.spans.truncate(spans);
        leg.joints.truncate(joints);
        leg.reached = t_end;
        leg.close = Some(close);
        Ok(leg)
    }

    /// The closing piece from the last station of `leg` whose piece is no shorter than the
    /// resolution, with the end's parameter and the leg's spans and joints before it. `None`
    /// where a joint or an exit lies past that station, or its piece is not certified on the
    /// faces.
    fn last_long(
        &self,
        dir: f64,
        leg: &Leg,
        to: [Point2; 2],
        open: [bool; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(f64, TangentClose, usize, usize)>, TraceError> {
        for (n, span) in leg.spans.iter().enumerate().skip(1).rev() {
            stop.check()?;
            let [a, b] = span.t();
            let t = if dir > 0.0 { a } else { b };
            let past = |x: f64| (x - t) * dir >= 0.0;
            if leg.exits.iter().flatten().any(|x| past(x[1]))
                || leg.joints.iter().any(|j| past(j.t()))
            {
                return Ok(None);
            }
            let ends = span
                .controls()
                .map(|[c0, _, _, c3]| if dir > 0.0 { c0 } else { c3 });
            budget.charge(1)?;
            if self.short(ends, to) {
                continue;
            }
            budget.charge(2)?;
            let Ok(knot) = self
                .blend
                .station_from(t, ends)
                .map_err(drop)
                .and_then(|s| self.rail_knot(&s, arriving(-dir)).map_err(drop))
            else {
                return Ok(None);
            };
            return Ok(match self.closing(&knot, dir, None, budget, stop)? {
                Closing::Closed(t_end, c)
                    if self.closing_on_faces(&c, open, BACK_DEPTH, None, budget)? =>
                {
                    Some((t_end, c, n, leg.joints.len()))
                }
                _ => None,
            });
        }
        Ok(None)
    }

    /// The parameter of the vanishing end along `dir` ([`TraceEnd::Vanishes`]), if that end
    /// vanishes.
    fn vanishes(&self, dir: f64) -> Option<f64> {
        self.vanish
            .get(usize::from(dir > 0.0))
            .copied()
            .flatten()
            .map(|(t, _)| t)
    }

    /// The closing piece from `cur` to the vanishing end along `dir`, with the end's
    /// parameter ([`Closing`]). Each foot of the vertex is taken on its knot's own turn
    /// ([`same_turn`]). Where `on_faces` names the open rails, each is also proved on its
    /// face along the certified piece ([`Tracer::closing_on_faces`]).
    fn closing(
        &self,
        cur: &RailKnot,
        dir: f64,
        on_faces: Option<[bool; 2]>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Closing, TraceError> {
        let Some(t_end) = self.vanishes(dir) else {
            return Ok(Closing::Unproved);
        };
        let p = self.blend.spine().point(t_end);
        let x = cur.x();
        let mut end = [Point2::ORIGIN; 2];
        for (k, (s, slot)) in self.blend.supports().iter().zip(&mut end).enumerate() {
            budget.charge(1)?;
            let seed = Point2::new(
                x.get(2 * k).copied().unwrap_or(0.0),
                x.get(2 * k + 1).copied().unwrap_or(0.0),
            );
            match s.surface().invert(p, Some(seed), None, budget, stop) {
                Ok(f) => *slot = same_turn(f.foot().at, seed, s.surface().domain()),
                Err(_) => return Ok(Closing::Unproved),
            }
        }
        let Ok(c) = self.blend.tangent_close(cur, t_end, end, self.tol) else {
            return Ok(Closing::Unproved);
        };
        if let Some(open) = on_faces
            && !self.closing_on_faces(&c, open, CELL_DEPTH, None, budget)?
        {
            return Ok(Closing::OffFace(t_end, c));
        }
        Ok(Closing::Closed(t_end, c))
    }

    /// Whether each open rail of the closing piece `c`, from its knot's feet to the end's,
    /// stays on its face up to the end's tolerance ball (row PF22-e): its straight run in
    /// the face's parameters is cut in halves while a piece reads near the boundary, each
    /// piece proved inside, but for the last, at the end, once within the tolerance of the
    /// end's foot. With `own`, a piece whose ends and middle lie within that edge's accuracy of
    /// it is on the face too ([`Own`]). A piece outside, or one still near after its cuts ([`CLOSE_DEPTH`] at the
    /// end, `off` off it), is not proved: the march goes on and its exit tests decide.
    fn closing_on_faces(
        &self,
        c: &TangentClose,
        open: [bool; 2],
        off: u32,
        own: Option<&Own<'_>>,
        budget: &mut Budget,
    ) -> Result<bool, TraceError> {
        let (from, to) = (c.from(), c.to());
        for (j, s) in self.blend.supports().iter().enumerate() {
            if !open.get(j).copied().unwrap_or(false) {
                continue;
            }
            let (Some(&a), Some(&b)) = (from.get(j), to.get(j)) else {
                return Ok(false);
            };
            let lerp = |u: f64| a + (b - a) * u;
            let end = s.surface().point(b);
            let mut pieces = vec![(0.0_f64, 1.0_f64, CLOSE_DEPTH)];
            while let Some((s0, s1, depth)) = pieces.pop() {
                budget.charge(1)?;
                let (p, q) = (lerp(s0), lerp(s1));
                let Some(cell) =
                    Extent2d::from_bounds(p.x.min(q.x), p.y.min(q.y), p.x.max(q.x), p.y.max(q.y))
                else {
                    return Ok(false);
                };
                let side = self.cell_side(j, cell)?;
                if side != UvSide::Inside
                    && let Some(own) = own
                    && own.holds(
                        &[s0, 0.5 * (s0 + s1), s1].map(|u| s.surface().point(lerp(u))),
                        budget,
                    )?
                {
                    continue;
                }
                match side {
                    UvSide::Inside => {}
                    UvSide::Outside => return Ok(false),
                    UvSide::Near if s1 == 1.0 && s.surface().point(p).distance(end) <= self.tol => {
                    }
                    UvSide::Near if depth == 0 => return Ok(false),
                    UvSide::Near => {
                        // only the piece at the end is cut deep; one off it is cut as an
                        // exit's span is (`off`)
                        let m = 0.5 * (s0 + s1);
                        pieces.push((m, s1, depth - 1));
                        pieces.push((s0, m, (depth - 1).min(off)));
                    }
                }
            }
        }
        Ok(true)
    }

    /// The march from `k0` along `dir` to `limit`, or until both rails have left their
    /// faces.
    fn march(
        &self,
        k0: &RailKnot,
        dir: f64,
        limit: f64,
        join: Option<VertexId>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Leg, TraceError> {
        let mut here = Tracer {
            blend: self.blend.clone(),
            ..*self
        };
        let mut cur = *k0;
        let mut h_prev: Option<Last> = None;
        let mut open = [true, true];
        let mut leg = Leg {
            spans: Vec::new(),
            exits: [None, None],
            reached: k0.t(),
            out: false,
            joints: Vec::new(),
            close: None,
            stall: None,
        };
        // row `PF1087` (a): the leg creeps toward a limit point past the edge's end
        let mut creeps = false;
        // the step's cap while a knot line refuses it, and how often it has been halved
        let mut shorter: Option<(f64, u32)> = None;
        // row PF22-e: toward a vanishing end, how far off it the closing piece was last tried
        let ahead = |t: f64| self.vanishes(dir).map(|t_end| (t_end - t).abs());
        let mut tried = ahead(k0.t());
        let mut back: Option<Back> = None;
        while open.iter().any(|&o| o) && (limit - cur.t()) * dir > 0.0 {
            stop.check()?;
            // past a knot of the spine the next piece's derivatives
            if !here.sampled() && cur.side() == arriving(dir) && here.blend.at_spine_knot(cur.t()) {
                budget.charge(1)?;
                cur = match here.rail_knot_across(&cur) {
                    Ok(k) => k,
                    // as a step that fails there
                    Err(_) if !here.inside_edge(cur.t()) => {
                        leg.out = true;
                        break;
                    }
                    Err(cause) => {
                        return Err(TraceError::Rail {
                            edge: here.edge,
                            cause,
                        });
                    }
                };
                if here.folds(&cur) {
                    return Err(TraceError::Folds {
                        edge: here.edge,
                        t: cur.t(),
                    });
                }
            }
            let rem = (limit - cur.t()).abs();
            let mut h = here.step(&cur);
            if let Some(last) = h_prev {
                h = h.min(grow(AIM * here.tol, last));
            }
            // a knot line's refusal caps the step; where the rate's probe met the line and
            // gave none, the cap is the step (its span's proof still decides it)
            if let Some((cap, _)) = shorter {
                h = if h > 0.0 { h.min(cap) } else { cap };
            }
            // no step: where the rate's probe met a knot line, that is the cause, not the
            // empty span the march would ask for next (research 80, `BL45`)
            if !(h > 0.0)
                && let Some(cause) = cur.rate_knot_line()
            {
                let refused = TraceError::Rail {
                    edge: here.edge,
                    cause,
                };
                let t1 = cur.t();
                let cap = shorter.map_or(0.25 * JOINT_REACH, |(c, _)| 0.5 * c);
                here = here.cross_or_shorten(
                    &mut cur,
                    &mut leg,
                    &mut h_prev,
                    &mut shorter,
                    (open, 2.0 * cap, t1, dir),
                    refused,
                    budget,
                    stop,
                )?;
                continue;
            }
            if leg.spans.len() >= MAX_SPANS || creeps {
                // a rail has already left its face toward an end the plan settles by its
                // roll-on to an End: the trace runs out here, as the pin's goes on without
                // the end's section (#2406)
                let toward = usize::from(dir > 0.0);
                if here.runs_out.get(toward) == Some(&true) && leg.exits.iter().any(Option::is_some)
                {
                    leg.stall = Some([cur.t(), h]);
                    leg.out = true;
                    break;
                }
                return Err(TraceError::Stalled {
                    edge: here.edge,
                    t: cur.t(),
                    step: h,
                });
            }
            let t1 = if h >= rem { limit } else { cur.t() + dir * h };
            // a span ends at a break of what its proof reads
            let asked = (t1 - cur.t()).abs();
            let t1 = if here.sampled() {
                t1
            } else {
                here.up_to_a_break(&cur, t1, limit, budget)?
            };
            let cut_short = (t1 - cur.t()).abs() < asked;
            // a sampled trace reads its stations in `f64`, across a knot line as anywhere
            // (research 80 `SE1j`): the crossing is not refused, and no joint is proved
            if !here.sampled()
                && let Err(refused) = here.knot_free(&cur, t1)
            {
                here = here.cross_or_shorten(
                    &mut cur,
                    &mut leg,
                    &mut h_prev,
                    &mut shorter,
                    (open, h, t1, dir),
                    refused,
                    budget,
                    stop,
                )?;
                continue;
            }
            let next = here.knot_at(&cur, t1, budget);
            let (knot, span) = match next {
                Ok(x) => x,
                Err(
                    refused @ TraceError::Rail {
                        cause: RailError::KnotLine { .. },
                        ..
                    },
                ) => {
                    here = here.cross_or_shorten(
                        &mut cur,
                        &mut leg,
                        &mut h_prev,
                        &mut shorter,
                        (open, h, t1, dir),
                        refused,
                        budget,
                        stop,
                    )?;
                    continue;
                }
                Err(err) if !here.inside_edge(t1) => {
                    // past the edge's end the trace runs out where it cannot continue
                    let _ = err;
                    leg.out = !here.approach(&cur, dir, &mut leg, budget, stop)?;
                    break;
                }
                Err(err) => {
                    return self.close(&cur, dir, leg, back.as_ref(), err, budget, stop);
                }
            };
            shorter = None;
            // row `PF1087` (a): past the edge's end, a rail already off its face, the edge's
            // planes can turn tangent to the centre's path short of the leg's limit (a limit
            // point of the sections: the centre's rate along the spine, `g / (T . C')` with
            // `T` the centre curve's tangent, grows without bound while `g` stays positive, so
            // [`Tracer::folds`] never fires; b27's edge 28 at r 1.0 past both ends). Every
            // later span is shorter and the leg could only creep to [`MAX_SPANS`]: a span
            // whose feet each move less than the tolerance there ends the leg as that limit
            // would, at once.
            if !here.inside_edge(knot.t())
                && leg.exits.iter().any(Option::is_some)
                && cur
                    .station()
                    .feet()
                    .iter()
                    .zip(knot.station().feet())
                    .all(|(a, b)| (b - *a).length() < here.tol)
            {
                creeps = true;
            }
            // toward a vanishing end the system turns singular: a span whose certified
            // bound passes the tolerance is not kept where the closing piece from the last
            // knot is certified instead (research 80 `BL52d`)
            // row PF22-e: the steps shrink with the distance to such an end, so the closing
            // piece is also tried each time that distance halves; the march does not creep
            // the rest of the way in steps under the tolerance's own
            let halved = match (ahead(cur.t()), tried) {
                (Some(d), Some(last)) if d <= 0.5 * last => {
                    tried = Some(d);
                    true
                }
                _ => false,
            };
            let over = worst(&span) > here.tol;
            if halved || over {
                match self.closing(&cur, dir, (!over).then_some(open), budget, stop)? {
                    Closing::Closed(_, c) if self.short(c.from(), c.to()) => {
                        let refused = TraceError::Stalled {
                            edge: here.edge,
                            t: cur.t(),
                            step: h,
                        };
                        let from = (back.as_ref(), c.to());
                        return self.close_from_back(dir, leg, from, refused, budget, stop);
                    }
                    Closing::Closed(t_end, c) => {
                        leg.reached = t_end;
                        leg.close = Some(c);
                        return Ok(leg);
                    }
                    // a rail near its face's boundary toward the end stays there: the
                    // march's exit tests decide the rest of this leg, as before
                    Closing::OffFace(t_end, close) => {
                        tried = None;
                        back = Some(Back {
                            t_end,
                            close,
                            spans: leg.spans.len(),
                            joints: leg.joints.len(),
                            exits: leg.exits,
                        });
                    }
                    Closing::Unproved => {}
                }
            }
            if here.folds(&knot) {
                return Err(TraceError::Folds {
                    edge: here.edge,
                    t: knot.t(),
                });
            }
            // each open rail's exit in this span; the march is cut at the first along it,
            // and every rail whose exit is not past the cut ends there with its own bracket
            let mut found: [Option<([f64; 2], Station)>; 2] = [None, None];
            for (j, slot) in found.iter_mut().enumerate() {
                if open.get(j).copied().unwrap_or(false) {
                    *slot = here.exit(j, &cur, &knot, &span, dir, budget, stop)?;
                }
            }
            // a rail that reaches a join on the smooth edge its face continues across is
            // not leaving: it runs on onto the next link's face (BL31)
            if let Some(v) = join
                && t1 == limit
            {
                for (j, slot) in found.iter_mut().enumerate() {
                    if let Some((bracket, _)) = slot
                        && bracket[1] == limit
                        && here.on_seam_at_join(j, v, knot.station(), budget, stop)?
                    {
                        *slot = None;
                    }
                }
            }
            let mut first: Option<(usize, [f64; 2], Station)> = None;
            for (j, f) in found.iter().enumerate() {
                if let Some((bracket, st)) = f {
                    let earlier = first
                        .as_ref()
                        .is_none_or(|(_, b, _)| (bracket[1] - b[1]) * dir < 0.0);
                    if earlier {
                        first = Some((j, *bracket, *st));
                    }
                }
            }
            // where an exit cuts the span, what it says of the next step is still the whole
            // span's: the other rail goes on over the rest of it
            h_prev = Some(Last::of(&span, asked, cut_short && knot.t() == t1));
            if let Some((j, bracket, st)) = first {
                budget.charge(1)?;
                let kout =
                    here.rail_knot(&st, arriving(dir))
                        .map_err(|cause| TraceError::Rail {
                            edge: here.edge,
                            cause,
                        })?;
                if here.folds(&kout) {
                    return Err(TraceError::Folds {
                        edge: here.edge,
                        t: kout.t(),
                    });
                }
                budget.charge(2)?;
                let cut = here.span(&cur, &kout).map_err(|cause| TraceError::Rail {
                    edge: here.edge,
                    cause,
                })?;
                for (i, f) in found.iter().enumerate() {
                    let ends_here = match f {
                        Some((b, _)) if i != j => (b[1] - bracket[1]) * dir <= 0.0,
                        _ => i == j,
                    };
                    let bracket_i = f.as_ref().map_or(bracket, |(b, _)| *b);
                    if let (true, Some(x), Some(o)) =
                        (ends_here, leg.exits.get_mut(i), open.get_mut(i))
                    {
                        *x = Some(bracket_i);
                        *o = false;
                    }
                }
                leg.spans.push(cut);
                cur = kout;
            } else {
                leg.spans.push(span);
                cur = knot;
            }
            leg.reached = cur.t();
        }
        Ok(leg)
    }

    /// The march's answer to a step from `cur` refused at a knot line: the joint across it
    /// ([`Tracer::joint`], the tracer on the far piece), else the same tracer with the step
    /// capped at half of `h` ([`JOINT_HALVINGS`] times at most, then `refused`).
    #[allow(clippy::too_many_arguments)]
    fn cross_or_shorten(
        &self,
        cur: &mut RailKnot,
        leg: &mut Leg,
        h_prev: &mut Option<Last>,
        shorter: &mut Option<(f64, u32)>,
        (open, h, t1, dir): ([bool; 2], f64, f64, f64),
        refused: TraceError,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, TraceError> {
        let halved = shorter.map_or(0, |(_, n)| n);
        match self.joint(cur, leg, h_prev, open, t1, dir, refused, budget, stop)? {
            Some(far) => {
                *shorter = None;
                Ok(far)
            }
            None if halved < JOINT_HALVINGS && h > 0.0 => {
                *shorter = Some((0.5 * h, halved + 1));
                Ok(Tracer {
                    blend: self.blend.clone(),
                    ..*self
                })
            }
            None => Err(refused),
        }
    }

    /// The march's step across a knot line from `cur` towards `t1` ([`Tracer::cross`]):
    /// the near span pushed onto `leg`, `cur` moved to the far piece's knot at the joint,
    /// and the tracer on the far piece returned. `None` where no joint is proved from `cur`,
    /// or the near span leaves an open rail's face (the march shortens its step,
    /// [`JOINT_HALVINGS`], and meets the exit short of the line); `refused` where the far
    /// knot folds.
    #[allow(clippy::too_many_arguments)]
    fn joint(
        &self,
        cur: &mut RailKnot,
        leg: &mut Leg,
        h_prev: &mut Option<Last>,
        open: [bool; 2],
        t1: f64,
        dir: f64,
        refused: TraceError,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, TraceError> {
        let Some((spans, joint)) = self.cross(cur, t1, dir, budget)? else {
            return Ok(None);
        };
        let mut from = *cur;
        for (near, knot, span) in &spans {
            for (j, o) in open.iter().enumerate() {
                if *o
                    && near
                        .exit(j, &from, knot, span, dir, budget, stop)?
                        .is_some()
                {
                    // the rail leaves its face short of the line: the march shortens its
                    // step and meets the exit on this piece (SolidCraft #19691)
                    return Ok(None);
                }
            }
            from = *knot;
        }
        if self.folds(&joint.far_knot) {
            return Err(refused);
        }
        if let Some((_, _, span)) = spans.last() {
            let asked = (joint.t - cur.t()).abs();
            *h_prev = Some(Last::of(span, asked, spans.len() > 1));
        }
        leg.spans.extend(spans.iter().map(|(_, _, span)| *span));
        leg.joints.push(joint.net);
        leg.reached = joint.t;
        *cur = joint.far_knot;
        Ok(Some(self.on(joint.far, joint.far_end)))
    }

    /// The end of a step from `t0` towards `t1` where a knot of the spine is near: the way to
    /// the knot in equal steps, as few as [`STRETCH`] allows, so that the last is not the
    /// sliver left over. Knots past `limit` are not met.
    fn towards_spine_knot(&self, t0: f64, t1: f64, limit: f64) -> f64 {
        let most = STRETCH * (t1 - t0);
        let ahead = t0 + EVEN_STEPS * most;
        let ahead = if (limit - ahead) * most > 0.0 {
            ahead
        } else {
            limit
        };
        match self.blend.spine_knot_between(t0, ahead) {
            Some(k) => {
                let n = ((k - t0) / most).ceil();
                if n <= 1.0 { k } else { t0 + (k - t0) / n }
            }
            None => t1,
        }
    }

    /// Where a step from `cur` towards `t1` ends: at or evenly towards a knot of the spine, else
    /// where a foot meets a line its support's formulas change at, else `t1`. The knot is
    /// where the span has to end ([`Blend::rail_span`] refuses one across it). The line is an
    /// aim, met by a few solved stations: a span that runs on past one is proved with what
    /// that costs its bound, which an aim keeps at rounding.
    fn up_to_a_break(
        &self,
        cur: &RailKnot,
        t1: f64,
        limit: f64,
        budget: &mut Budget,
    ) -> Result<f64, TraceError> {
        let t1 = self.towards_spine_knot(cur.t(), t1, limit);
        let uvs = |[p, q]: [Point2; 2]| [p.x, p.y, q.x, q.y];
        let (x0, t0) = (cur.x(), cur.t());
        let Some((i, line, arc)) =
            self.blend
                .formula_line_between(x0, uvs(cur.ahead(t1 - t0)), 1e-9)
        else {
            return Ok(t1);
        };
        let at = |x: [f64; 4]| x.get(i).copied().unwrap_or(f64::NAN) - line;
        let (mut ta, mut ga) = (t0, at(x0));
        let mut t = t0 - ga / cur.velocity().get(i).copied().unwrap_or(f64::NAN);
        for _ in 0..LINE_STEPS {
            if !((t - t0) * (t1 - t) > 0.0) {
                return Ok(t1);
            }
            budget.charge(1)?;
            let Ok(st) = self.blend.station_from(t, cur.ahead(t - t0)) else {
                return Ok(t1);
            };
            let g = at(uvs(st.uv()));
            if g.abs() <= 1e-10 * arc {
                return Ok(t);
            }
            let next = t - g * (t - ta) / (g - ga);
            (ta, ga, t) = (t, g, next);
        }
        Ok(t1)
    }

    /// `Ok` unless the step from `cur` to `t1`, predicted along the rails' stored
    /// derivatives, crosses an interior knot line of a NURBS support: one span's series is
    /// read on one polynomial piece, so a crossing is refused by name before any proof, and
    /// never read as the trace running out (research 80, `BL8n` decision 3).
    fn knot_free(&self, cur: &RailKnot, t1: f64) -> Result<(), TraceError> {
        let ahead = cur.ahead(t1 - cur.t());
        let from = cur.station().uv();
        if self.blend.crosses_line(from, ahead) {
            let t = [cur.t().min(t1), cur.t().max(t1)];
            return Err(TraceError::Rail {
                edge: self.edge,
                cause: RailError::KnotLine { t },
            });
        }
        Ok(())
    }

    /// The certified knot at `t1` seeded from `cur`, and the span to it.
    fn knot_at(
        &self,
        cur: &RailKnot,
        t1: f64,
        budget: &mut Budget,
    ) -> Result<(RailKnot, RailSpan), TraceError> {
        if !self.sampled() {
            return self.knot_aimed(cur, t1, budget);
        }
        // a sampled trace halves a span whose measured deviation passes the tolerance, as
        // the pin's does (research 80 `SE1j`); a certified one aims its step
        let mut t1 = t1;
        for _ in 0..SAMPLED_HALVINGS {
            let (knot, span) = self.knot_at_once(cur, t1, budget)?;
            if worst(&span) <= self.tol {
                return Ok((knot, span));
            }
            t1 = 0.5 * (cur.t() + t1);
        }
        self.knot_at_once(cur, t1, budget)
    }

    /// [`Tracer::knot_at`] of a certified trace. A step past the one the contraction's rows
    /// allow summed as they are ([`RailKnot::row_rate`]) is a try: where its span is not
    /// proved, or its bound passes the tolerance, it is shortened, down to that step, whose
    /// answer is the march's. So what the march reads from a refusal (past the edge's end,
    /// that the rails run out) is never read from a step that was only too long. Toward a
    /// vanishing end a bound past the tolerance is kept: the march tries the closing piece.
    fn knot_aimed(
        &self,
        cur: &RailKnot,
        t1: f64,
        budget: &mut Budget,
    ) -> Result<(RailKnot, RailSpan), TraceError> {
        let dir = (t1 - cur.t()).signum();
        let least = CONTRACTION / cur.row_rate();
        // the least step's end: a try that ends there is the last one, whatever `h` rounds to
        let last = cur.t() + dir * least;
        let vanishes = self.vanishes(dir).is_some();
        let mut t1 = t1;
        for _ in 0..SAMPLED_HALVINGS {
            let h = (t1 - cur.t()).abs();
            let tried = self.knot_at_once(cur, t1, budget);
            // the part of the step to try next
            let part = match &tried {
                Ok((_, span)) if vanishes || worst(span) <= self.tol => return tried,
                Ok((_, span)) => fmath::powf(AIM * self.tol / worst(span), CUT_RATE).max(0.0625),
                // a knot line is crossed or shortened for by the march, and no shorter step
                // gets past a kink of the spine
                Err(TraceError::Rail {
                    cause: RailError::KnotLine { .. } | RailError::SpineKink { .. },
                    ..
                }) => return tried,
                Err(_) => 0.5,
            };
            if !(h > least) || t1 == last {
                return tried;
            }
            if part * h <= least {
                break;
            }
            t1 = cur.t() + dir * part * h;
        }
        self.knot_at_once(cur, last, budget)
    }

    /// [`Tracer::knot_at`]'s one try at `t1`.
    fn knot_at_once(
        &self,
        cur: &RailKnot,
        t1: f64,
        budget: &mut Budget,
    ) -> Result<(RailKnot, RailSpan), TraceError> {
        budget.charge(1)?;
        let st = self
            .blend
            .station_from(t1, cur.ahead(t1 - cur.t()))
            .map_err(|cause| TraceError::Station {
                edge: self.edge,
                cause,
            })?;
        let rail = |cause| TraceError::Rail {
            edge: self.edge,
            cause,
        };
        budget.charge(1)?;
        let knot = self.rail_knot(&st, arriving(t1 - cur.t())).map_err(rail)?;
        budget.charge(2)?;
        let span = self.span(cur, &knot).map_err(rail)?;
        if matches!(self.blend.size(), DefSize::Setbacks(_)) {
            budget.charge(2)?;
            self.in_wedge(&span)?;
        }
        Ok((knot, span))
    }

    /// Proves that a chamfer of held setbacks stays in the wedge over `span` (research 80
    /// row BL54): `(n_1 x n_2) . T` keeps one sign over the span, with each `n_k` the
    /// support's `S_u x S_v` enclosed over the rail's cell (which holds the exact foot's
    /// parameters) and `T` the spine's derivative enclosed over the span by its control
    /// hull ([`Curve::enclose_jet_over`]; the interval evaluator's box over a traced spine is
    /// too wide to settle the sign on an elliptic hole rim). The side signs
    /// and the normals' lengths only scale it, so a zero-free enclosure is the proof; spans
    /// meet at knots, so the sign is the seed's along the whole march.
    ///
    /// In a section the held chamfer measures each setback back from where the supports'
    /// tangent lines at the feet meet; that point is the wedge's corner while the lines
    /// cross the way the edge's own do, and is past the chord once they have turned through
    /// parallel, which is where this product passes zero.
    fn in_wedge(&self, span: &RailSpan) -> Result<(), TraceError> {
        let t = span.t();
        let (lo, hi) = if t[0] <= t[1] {
            (t[0], t[1])
        } else {
            (t[1], t[0])
        };
        let [s0, s1] = self.blend.supports();
        let [c0, c1] = span.cells();
        let turned = || TraceError::LeavesWedge {
            edge: self.edge,
            t: [lo, hi],
        };
        let (Some(n0), Some(n1)) = (s0.surface().normal_over(c0), s1.surface().normal_over(c1))
        else {
            return Err(turned());
        };
        let tan = if lo < hi {
            self.blend.spine().enclose_jet_over(lo, hi).d[0]
        } else {
            self.blend
                .spine()
                .jet_over::<Ivl, 1>(Ivl::new(lo, hi), Approach::Above)
                .d[0]
        };
        if wedge_kept(n0, n1, tan) {
            Ok(())
        } else {
            Err(turned())
        }
    }

    /// Where rail `j` first leaves its face in the span `cur..knot` (along `dir`): the
    /// bracket and the station at its outside end, or `None` where it stays on the face.
    fn exit(
        &self,
        j: usize,
        cur: &RailKnot,
        knot: &RailKnot,
        span: &RailSpan,
        dir: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<([f64; 2], Station)>, TraceError> {
        let cell = span.cells().get(j).copied();
        if let Some(c) = cell
            && self.cell_side(j, c)? == UvSide::Inside
        {
            return Ok(None);
        }
        let (a, b) = if dir > 0.0 { (cur, knot) } else { (knot, cur) };
        // toward the vertex where the law runs to zero, the rail and the face's corner narrow
        // together: the span is read by halves of what is left, until the foot is at the
        // vertex to the tolerance
        let end = self
            .edge_t
            .into_iter()
            .zip(self.zeros)
            .find_map(|(t, v)| v.filter(|_| t == knot.t()))
            .and_then(|v| self.body.vertex(v));
        if let Some(v) = end {
            let mut from = *cur.station();
            for _ in 0..64 {
                let near = from
                    .feet()
                    .get(j)
                    .is_none_or(|f| f.distance(v.point()) <= self.tol);
                let m = 0.5 * (from.t() + knot.t());
                if near || m == from.t() || m == knot.t() {
                    break;
                }
                let to = self.station_at(a, b, m, budget)?;
                let (t0, t1) = (from.t(), m);
                let x = self.first_exit(j, a, b, t0, t1, to, CELL_DEPTH, budget, stop)?;
                if x.is_some() {
                    return Ok(x);
                }
                from = to;
            }
            return Ok(None);
        }
        self.first_exit(
            j,
            a,
            b,
            cur.t(),
            knot.t(),
            *knot.station(),
            CELL_DEPTH,
            budget,
            stop,
        )
    }

    /// The first point of `from..to` (along the march; `from` on the face) where rail `j`
    /// is proved outside its face, bracketed; `end` is the station at `to` where known.
    #[allow(clippy::too_many_arguments)]
    fn first_exit(
        &self,
        j: usize,
        a: &RailKnot,
        b: &RailKnot,
        from: f64,
        to: f64,
        end: Station,
        depth: u32,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<([f64; 2], Station)>, TraceError> {
        budget.charge(1)?;
        let sub = [from.min(to), from.max(to)];
        let side = match self.blend.rail_cells(a, b, sub) {
            Some(cells) => match cells.get(j) {
                Some(c) => self.cell_side(j, *c)?,
                None => UvSide::Near,
            },
            None => UvSide::Near,
        };
        let uv = |s: &Station| s.uv().get(j).copied().unwrap_or(Point2::ORIGIN);
        match side {
            UvSide::Inside => Ok(None),
            UvSide::Outside => self.bracket(j, a, b, from, to, end, budget).map(Some),
            UvSide::Near if depth == 0 => {
                if end.t() == to
                    && self.point_side(j, uv(&end))? == UvSide::Outside
                    && !self.along_boundary(j, a, b, from, &end, budget, stop)?
                {
                    self.bracket(j, a, b, from, to, end, budget).map(Some)
                } else {
                    Ok(None)
                }
            }
            UvSide::Near => {
                let m = 0.5 * (from + to);
                let sm = self.station_at(a, b, m, budget)?;
                if let Some(x) = self.first_exit(j, a, b, from, m, sm, depth - 1, budget, stop)? {
                    return Ok(Some(x));
                }
                self.first_exit(j, a, b, m, to, end, depth - 1, budget, stop)
            }
        }
    }

    /// Whether rail `j` runs along a boundary edge of its face over the span from `from` to
    /// `end` (row `MR1j`): the feet at both ends lie within the tolerance (and the edge's
    /// accuracy) of one boundary edge, by that edge's own inversion in space. The
    /// point-in-face test reads a foot's rounded parameters against the loops exactly, so a
    /// rail that runs along a boundary edge (a round as wide as the face beside it, whose
    /// rail is that face's other rim) reads in or out by rounding alone, and which depends on
    /// where the body stands. Along the edge it is on the face to the tolerance, as the
    /// edge's own points are. A rail that crosses the edge (its foot at `from` away from it)
    /// still exits here; one that leaves the edge later is proved off a span later.
    #[allow(clippy::too_many_arguments)]
    fn along_boundary(
        &self,
        j: usize,
        a: &RailKnot,
        b: &RailKnot,
        from: f64,
        end: &Station,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, TraceError> {
        let Some(&face) = self.faces.get(j) else {
            return Ok(false);
        };
        let Some(&foot) = end.feet().get(j) else {
            return Ok(false);
        };
        let Ok(cands) = crate::leave::candidates(self.body, self.edge, face) else {
            return Ok(false);
        };
        let mut start = None;
        for c in &cands {
            if !self.near_edge(c, foot, budget, stop)? {
                continue;
            }
            if start.is_none() {
                start = Some(self.station_at(a, b, from, budget)?);
            }
            let Some(first) = start.as_ref().and_then(|s| s.feet().get(j).copied()) else {
                return Ok(false);
            };
            if self.near_edge(c, first, budget, stop)? {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Whether `foot` lies within the tolerance (and the edge's accuracy) of candidate `c`'s
    /// edge, over the edge's span.
    fn near_edge(
        &self,
        c: &crate::leave::Candidate<'_>,
        foot: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, TraceError> {
        budget.charge(1)?;
        let domain = Extent1d::new(c.interval[0], c.interval[1]);
        match c.curve.invert_within(foot, domain.as_ref(), budget, stop) {
            Ok(Inversion::Inside(f)) => Ok(f.distance <= self.tol + c.accuracy),
            Err(CurveError::Exhausted(x)) => Err(TraceError::Exhausted(x)),
            Err(CurveError::Stopped) => Err(TraceError::Stopped),
            Ok(Inversion::Outside(_)) | Err(_) => Ok(false),
        }
    }

    /// Halves `[from, to]` (rail `j` on its face at `from`, proved off it somewhere in the
    /// span) until the feet at its ends are within the tolerance: the bracket and the
    /// station at its outside end. The halves that [`Self::skip_halves`] can foretell are not
    /// solved.
    ///
    /// Where the rail leaves the face more than once in the span, halving finds one of the
    /// exits, not always the first, and never a way back onto the face: the inside end is
    /// never proved off the face, the outside end always is.
    #[allow(clippy::too_many_arguments)]
    fn bracket(
        &self,
        j: usize,
        a: &RailKnot,
        b: &RailKnot,
        from: f64,
        to: f64,
        end: Station,
        budget: &mut Budget,
    ) -> Result<([f64; 2], Station), TraceError> {
        let foot = |s: &Station| s.feet().get(j).copied();
        let uv = |s: &Station| s.uv().get(j).copied().unwrap_or(Point2::ORIGIN);
        let mut lo = self.station_at(a, b, from, budget)?;
        let mut hi = if end.t() == to {
            end
        } else {
            self.station_at(a, b, to, budget)?
        };
        // the outside end must be proved off the face; where `to` is not, the first point
        // proved off lies between (the cell said so): halve towards it
        let mut skipped = false;
        for _ in 0..64 {
            let gap = match (foot(&lo), foot(&hi)) {
                (Some(p), Some(q)) => (q - p).length(),
                _ => 0.0,
            };
            let hi_out = self.point_side(j, uv(&hi))? == UvSide::Outside;
            if hi_out && gap <= self.tol {
                break;
            }
            if hi_out && !skipped {
                skipped = true;
                if let Some(ends) = self.skip_halves(j, [a, b], [&lo, &hi], gap, budget)? {
                    [lo, hi] = ends;
                    continue;
                }
            }
            let m = 0.5 * (lo.t() + hi.t());
            if m == lo.t() || m == hi.t() {
                break;
            }
            let sm = self.station_at(a, b, m, budget)?;
            if self.point_side(j, uv(&sm))? == UvSide::Outside {
                hi = sm;
            } else if hi_out {
                lo = sm;
            } else {
                // neither end proved off: the cell's outside part lies beyond the middle
                lo = sm;
            }
        }
        Ok(([lo.t(), hi.t()], hi))
    }

    /// The span halving `ends` (rail `j` proved off its face at the second, `gap` from the
    /// first) comes to just before its feet are within the tolerance, with only a few
    /// stations solved: a station costs some hundred times a point's test on the face.
    ///
    /// Each half is taken by the side of the rail interpolated at its middle, and the span
    /// they come to is proved: not proved off the face at its first end and off it at its
    /// second. An end on the other side than foretold is kept, with how far the interpolation
    /// was from it, and the halves are taken again. `None` where that fails four times, and
    /// halving goes on from `ends`.
    fn skip_halves(
        &self,
        j: usize,
        [a, b]: [&RailKnot; 2],
        ends: [&Station; 2],
        gap: f64,
        budget: &mut Budget,
    ) -> Result<Option<[Station; 2]>, TraceError> {
        let halves = fmath::log2(gap / self.tol).floor();
        if !(4.0..48.0).contains(&halves) {
            return Ok(None);
        }
        let uv = |s: &Station| s.uv().get(j).copied().unwrap_or(Point2::ORIGIN);
        let between = |t: f64| {
            let [p, q] = RailKnot::between(a, b, t);
            if j == 0 { p } else { q }
        };
        let mut known: Vec<(f64, bool)> = Vec::new();
        let mut aside = Vec2::ZERO;
        for _ in 0..4 {
            let [mut lo, mut hi] = ends.map(Station::t);
            for _ in 0..halves as u32 {
                let m = 0.5 * (lo + hi);
                let off = match known.iter().find(|k| k.0 == m) {
                    Some(k) => k.1,
                    None => self.point_side(j, between(m) + aside)? == UvSide::Outside,
                };
                if off {
                    hi = m;
                } else {
                    lo = m;
                }
            }
            let mut solve = |t: f64| match ends.iter().find(|e| e.t() == t) {
                Some(&&end) => Ok(end),
                None => self.station_at(a, b, t, budget),
            };
            let first = solve(lo)?;
            if self.point_side(j, uv(&first))? == UvSide::Outside {
                known.push((lo, true));
                aside = uv(&first) - between(lo);
                continue;
            }
            let second = solve(hi)?;
            if self.point_side(j, uv(&second))? == UvSide::Outside {
                // a rail much slower here than over the span was within the tolerance sooner
                let slow = match (first.feet().get(j), second.feet().get(j)) {
                    (Some(&p), Some(&q)) => (q - p).length() <= 0.6 * self.tol,
                    _ => true,
                };
                return Ok((!slow).then_some([first, second]));
            }
            known.push((hi, false));
            aside = uv(&second) - between(hi);
        }
        Ok(None)
    }
}

/// Whether `(n_0 x n_1) . tan` is certified clear of zero over the enclosures given: the
/// supports' normals at the feet and the spine's tangent keep the section's wedge turned
/// one way (`Tracer::in_wedge`).
fn wedge_kept(n0: Vec3<Ivl>, n1: Vec3<Ivl>, tan: Vec3<Ivl>) -> bool {
    let d = n0.cross(n1).dot(tan);
    d.lo > 0.0 || d.hi < 0.0
}

/// `at` moved by whole periods of `domain` to the turn nearest `to`; a direction without a
/// period is left as it is. An inversion answers in the domain's own window, so the foot of
/// a vertex on the surface's seam can come back a whole period from the knot beside it.
fn same_turn(at: Point2, to: Point2, domain: UvDomain) -> Point2 {
    let near = |x: f64, to: f64, d: ParamDomain| match d.period() {
        Some(p) => x + p * ((to - x) / p).round(),
        None => x,
    };
    Point2::new(near(at.x, to.x, domain.u), near(at.y, to.y, domain.v))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    /// The rim of a cylinder whose side is its NURBS image over one turn crosses the side's
    /// seam edge, which [`seam_of_edge`] names with the side; the rim of the analytic
    /// (periodic) side crosses no support's seam (research 80, `SE1h`).
    #[test]
    fn a_rim_on_a_nurbs_side_names_the_seam_it_crosses() {
        use scx_brep::{Document, EdgeShape};
        use scx_num::frame::Frame;
        use std::sync::Arc;
        let (doc, h) = (Document::default(), 4.0);
        let body = scx_testkit::bodies::made::cylinder(
            &Frame::WORLD,
            Length::from_mm(5.0),
            Length::from_mm(h),
            &doc,
        )
        .unwrap()
        .body;
        let rim_of = |b: &Brep| {
            b.edges()
                .find(|e| {
                    e.start().id() == e.end().id()
                        && matches!(e.shape(), EdgeShape::Curve { curve, interval }
                            if (curve.point(interval.mid()).z - h).abs() < 1e-9)
                })
                .unwrap()
                .id()
        };
        assert_eq!(seam_of_edge(&body, rim_of(&body)), None);
        let side = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap()
            .id();
        let face = body.face(side).unwrap();
        let turn = face.surface().domain().u.period().unwrap();
        let over = Extent2d::from_bounds(0.0, 0.0, turn, h).unwrap();
        let image = face.surface().to_nurbs(&over).unwrap();
        let mut draft = body.clone().into_draft();
        draft.face_mut(side).unwrap().surface = Surface::Nurbs(Arc::new(image));
        let body = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let rim = rim_of(&body);
        let (face, seam) = seam_of_edge(&body, rim).unwrap();
        assert_eq!(face, side);
        let face = body.face(side).unwrap();
        assert!(
            face.loops()
                .any(|lp| lp.uses().filter(|u| u.record().edge == seam).count() == 2)
        );
    }

    /// A foot keeps its bits within half a period of its knot, takes the whole periods it is
    /// further off, and never moves along a direction without a period.
    #[test]
    fn a_foot_goes_to_its_knots_turn() {
        let flat = ParamDomain::Unbounded;
        let turn = ParamDomain::periodic(4.0, 0.0).unwrap();
        let uv = UvDomain::new(turn, flat);
        let at = |x: f64, to: f64| same_turn(Point2::new(x, 9.0), Point2::new(to, 0.0), uv);
        for (x, to, want) in [
            (0.1, 0.3, 0.1),
            (0.1, 2.0, 0.1),
            (0.1, 2.2, 4.1),
            (3.9, 0.0, -0.1),
            (0.0, 3.75, 4.0),
            (0.0, 11.75, 12.0),
            (0.0, -8.25, -8.0),
        ] {
            let got = at(x, to);
            assert!((got.x - want).abs() < 1e-15, "{x} by {to}: {got:?}");
            assert_eq!(got.y.to_bits(), 9.0_f64.to_bits());
        }
        assert_eq!(at(0.1, 2.0).x.to_bits(), 0.1_f64.to_bits());
        let swapped = same_turn(
            Point2::new(9.0, 0.0),
            Point2::new(0.0, 3.75),
            UvDomain::new(flat, turn),
        );
        assert_eq!(swapped, Point2::new(9.0, 4.0));
    }

    /// A tracer of `blend` with nothing of the body read but `face`, for both rails.
    fn bare(body: &Brep, face: FaceId, blend: Blend) -> Tracer<'_> {
        Tracer {
            body,
            edge: body.edges().next().unwrap().id(),
            faces: [face; 2],
            blend,
            edge_t: [0.0, 6.0],
            tol: 1e-5,
            scale: 0.1,
            entry: None,
            vanish: [None; 2],
            runs_out: [false; 2],
            past: [false; 2],
            unrolled: [None; 2],
            swapped: [None; 2],
            zeros: [None; 2],
            sampled: None,
        }
    }

    /// A ball of 0.1 in the corner of the floor and a wall, its foot on the floor the first
    /// rail: `(t, 0.9)` along a plane wall, or `0.9` at the angle `t` inside a round one.
    fn cornered(round: bool) -> (Blend, fn(f64) -> [Point2; 2]) {
        use scx_curve::{Circle, Line, Line2};
        use scx_num::frame::{Frame, Sense};
        use scx_num::vector2d::Vec2;
        use scx_surface::{Cylinder, Plane};
        let mm = Length::from_mm;
        let x = Vec3::new(1.0, 0.0, 0.0);
        let at = Point3::new(0.0, 1.0, 0.0);
        let (wall, side, spine, seed): (_, _, _, fn(f64) -> [Point2; 2]) = if round {
            (
                Surface::Cylinder(Cylinder::new(Frame::WORLD, mm(1.0), Sense::Forward).unwrap()),
                Side::Back,
                Curve::Circle(Circle::new(Frame::WORLD, mm(1.0), Sense::Forward).unwrap()),
                |t| {
                    let (s, c) = fmath::sin_cos(t);
                    [Point2::new(0.9 * c, 0.9 * s), Point2::new(t, 0.1)]
                },
            )
        } else {
            let f = Frame::new(at, Vec3::new(0.0, -1.0, 0.0), x).unwrap();
            (
                Surface::Plane(Plane::new(f)),
                Side::Front,
                Curve::Line(Line::new(at, x).unwrap()),
                |t| [Point2::new(t, 0.9), Point2::new(t, 0.1)],
            )
        };
        let on = |s: Surface, side: Side| {
            let rail = Line2::new(Point2::ORIGIN, Vec2::new(1.0, 0.0)).unwrap();
            Support::new(Arc::new(s), side, Curve2::Line(rail))
        };
        let blend = Blend::new(
            [
                on(Surface::Plane(Plane::new(Frame::WORLD)), Side::Front),
                on(wall, side),
            ],
            spine,
            DefSize::Constant(mm(0.1)),
            Section::Circle,
        )
        .unwrap();
        (blend, seed)
    }

    /// A prism on `outline`, and its face whose parameters are the outline's plane's.
    fn floor(outline: &[[f64; 2]]) -> (Brep, FaceId) {
        use scx_num::frame::Frame;
        use scx_planar::{Region, Segment};
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let mut cx = plain.cx(&doc);
        let p = |i: usize| {
            let [x, y] = outline[i % outline.len()];
            Point2::new(x, y)
        };
        let sides = (0..outline.len())
            .map(|i| Segment::line(p(i), p(i + 1)))
            .collect();
        let region = Region::new(sides, vec![], doc.resolution()).unwrap();
        let span = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(1.0));
        let body = scx_make::extrude(&region, &Frame::WORLD, span, &mut cx)
            .unwrap()
            .body;
        let face = body
            .faces()
            .find(|f| {
                let q = f.surface().point(Point2::new(0.25, 0.5));
                matches!(f.surface(), Surface::Plane(_))
                    && (q.x - 0.25).abs() + (q.y - 0.5).abs() < 1e-12
            })
            .unwrap()
            .id();
        (body, face)
    }

    /// The bracket of the floor rail's exit in `[from, to]`, proved as the search promises:
    /// its ends' feet within the tolerance, the far one off the face; and the stations solved.
    fn bracketed(t: &Tracer<'_>, seed: fn(f64) -> [Point2; 2], span: [f64; 2]) -> ([f64; 2], u64) {
        let station = |at: f64| t.blend.station_from(at, seed(at)).unwrap();
        let [from, to] = span;
        let [a, b] = [(from, Approach::Above), (to, Approach::Below)]
            .map(|(at, side)| t.rail_knot(&station(at), side).unwrap());
        let mut budget = Budget::unlimited();
        let (got, end) = t
            .bracket(0, &a, &b, from, to, station(to), &mut budget)
            .unwrap();
        assert_eq!(end.t(), got[1]);
        assert!(
            got[0] >= from && got[0] <= got[1] && got[1] <= to,
            "{got:?}"
        );
        assert!(station(got[0]).feet()[0].distance(end.feet()[0]) <= t.tol);
        assert_eq!(t.point_side(0, end.uv()[0]).unwrap(), UvSide::Outside);
        (got, budget.used())
    }

    /// The bracket halving alone finds, every half solved.
    fn halved(t: &Tracer<'_>, seed: fn(f64) -> [Point2; 2], span: [f64; 2]) -> [f64; 2] {
        let station = |at: f64| t.blend.station_from(at, seed(at)).unwrap();
        let [mut lo, mut hi] = span;
        while station(lo).feet()[0].distance(station(hi).feet()[0]) > t.tol {
            let m = 0.5 * (lo + hi);
            if t.point_side(0, station(m).uv()[0]).unwrap() == UvSide::Outside {
                hi = m;
            } else {
                lo = m;
            }
        }
        [lo, hi]
    }

    /// A rail that leaves its face into a slot, comes back and leaves again at the face's end,
    /// all in one bracket: the exit found is the one halving finds, to the last digit, and
    /// never the way back in.
    #[test]
    fn a_bracket_over_a_slot_ends_where_the_rail_leaves_the_face() {
        let (mut slot_found, mut end_found) = (0, 0);
        for round in [false, true] {
            let (blend, seed) = cornered(round);
            for wide in [0.3, 0.05, 0.002] {
                for k in 0..12 {
                    // along x: the slot from `s` to `s + wide`, then the face's end
                    let s = 0.31 + 0.03 * f64::from(k);
                    let (outline, span, exits): (Vec<[f64; 2]>, _, _) = if round {
                        // the angle runs against x: the slot is left at its far side first
                        let angle = |x: f64| fmath::acos(x / 0.9);
                        (
                            vec![
                                [0.2, 0.0],
                                [2.0, 0.0],
                                [2.0, 2.0],
                                [s + wide, 2.0],
                                [s + wide, 0.1],
                                [s, 0.1],
                                [s, 2.0],
                                [0.2, 2.0],
                            ],
                            [0.2, 1.55],
                            [angle(s + wide), angle(s), angle(0.2)],
                        )
                    } else {
                        (
                            vec![
                                [0.0, 0.0],
                                [1.5, 0.0],
                                [1.5, 2.0],
                                [s + wide, 2.0],
                                [s + wide, 0.1],
                                [s, 0.1],
                                [s, 2.0],
                                [0.0, 2.0],
                            ],
                            [0.1, 1.7],
                            [s, s + wide, 1.5],
                        )
                    };
                    let (body, face) = floor(&outline);
                    let t = bare(&body, face, blend.clone());
                    let (got, solved) = bracketed(&t, seed, span);
                    let [out, back, end] = exits;
                    let holds = |x: f64| got[0] - 1e-9 <= x && x <= got[1] + 1e-9;
                    assert!(holds(out) || holds(end), "{got:?} of {exits:?}");
                    assert!(!holds(back), "{got:?} of {exits:?}");
                    assert_eq!(got, halved(&t, seed, span));
                    slot_found += usize::from(holds(out));
                    end_found += usize::from(holds(end));
                    assert!(solved <= 10, "{solved} stations");
                }
            }
        }
        assert!(slot_found > 0 && end_found > 0);
    }

    /// A rail along its face's side within the tolerance: crossing it at a slope of 1e-6, off
    /// it by a hair the whole way, and on it to the last digit. The search ends, where halving
    /// ends.
    #[test]
    fn a_bracket_along_the_faces_side_ends() {
        let (blend, seed) = cornered(false);
        let span = [1.0, 9.0];
        for tilt in [5e-6, 5e-8, 5e-10] {
            for x in [2.0, 5.1, 8.7] {
                // the side falls past the rail at `x`
                let side = |at: f64| 0.9 + tilt * (x - at);
                let (body, face) = floor(&[
                    [0.0, 0.0],
                    [10.0, 0.0],
                    [10.0, side(10.0)],
                    [0.0, side(0.0)],
                ]);
                let t = bare(&body, face, blend.clone());
                let (got, _) = bracketed(&t, seed, span);
                assert_eq!(got, halved(&t, seed, span));
                // a side known to 1e-15 is met to that over the slope
                let off = 1e-14 / tilt;
                assert!(
                    got[0] - off <= x && x <= got[1] + off,
                    "{got:?}, {x} at {tilt}"
                );
            }
        }
        for (below, ends) in [(1e-6, true), (1e-9, true), (0.0, false)] {
            let y = 0.9 - below;
            let (body, face) = floor(&[[0.0, 0.0], [10.0, 0.0], [10.0, y], [0.0, y]]);
            let t = bare(&body, face, blend.clone());
            if ends {
                // off its face from the start
                let (got, _) = bracketed(&t, seed, span);
                assert!(got[0] == span[0], "{got:?}");
            } else {
                let station = |at: f64| blend.station_from(at, seed(at)).unwrap();
                let [a, b] = [(1.0, Approach::Above), (9.0, Approach::Below)]
                    .map(|(at, side)| t.rail_knot(&station(at), side).unwrap());
                let mut budget = Budget::unlimited();
                let got = t.bracket(0, &a, &b, 1.0, 9.0, station(9.0), &mut budget);
                // never proved off its face: halved to the last digit of the span's end
                let (got, _) = got.unwrap();
                assert!(got[1] == 9.0 && got[0] > 9.0 - 1e-14, "{got:?}");
                assert!(budget.used() <= 65);
            }
        }
    }

    /// Toward a vanishing end a rail that crosses the run's own edge has not left its face
    /// while it stays within the edge's accuracy: here the zone, as the edge records none. One
    /// further out has, and so has one that crosses the edge at a slope, or another edge.
    #[test]
    fn a_rail_within_its_own_edges_accuracy_has_not_left_its_face() {
        let (blend, seed) = cornered(false);
        let station = |at: f64| blend.station_from(at, seed(at)).unwrap();
        let stop = Stop::default();
        // the face's side falls from 3e-5 past the rail at x = 1 to `past` short of it at 5
        let leaves = |past: f64, other: bool| {
            let side = |x: f64| 0.9 + 3e-5 - (3e-5 + past) * (x - 1.0) / 4.0;
            let (body, face) = floor(&[[0.0, 0.0], [6.0, 0.0], [6.0, side(6.0)], [0.0, side(0.0)]]);
            let zone = body.resolution().zone().mm();
            // the edge of the prism's end at z = 0, where the floor's rail runs
            let along = |y: [f64; 2]| {
                let on = |p: Point3| p.z == 0.0 && y[0] < p.y && p.y < y[1];
                let mut edges = body.edges();
                let e = edges.find(|e| on(e.start().point()) && on(e.end().point()));
                e.unwrap().id()
            };
            let mut t = bare(&body, face, blend.clone());
            t.edge = along(if other { [-0.5, 0.5] } else { [0.5, 1.5] });
            let own = Own::new(&body, t.edge, &stop).unwrap();
            assert_eq!(own.accuracy, zone);
            let [a, b] = [(1.0, Approach::Above), (5.0, Approach::Below)]
                .map(|(at, side)| t.rail_knot(&station(at), side).unwrap());
            let span = t.span(&a, &b).unwrap();
            let mut budget = Budget::unlimited();
            let exit = t.exit(0, &a, &b, &span, 1.0, &mut budget, &stop).unwrap();
            assert!(exit.is_some(), "crosses at {past}");
            t.exits_past(&own, 0, &a, &b, &span, 1.0, &mut budget, &stop)
                .unwrap()
        };
        let zone = scx_brep::Document::default().resolution().zone().mm();
        assert!(!leaves(0.86 * zone, false));
        assert!(!leaves(0.99 * zone, false));
        assert!(leaves(1.01 * zone, false));
        assert!(leaves(0.1, false));
        // the same crossing of an edge that is not the run's own
        assert!(leaves(1.01 * zone, true));
    }

    /// A ball of 0.1 rolling on a plane about a round wall. Inside a cylinder of 1 the rail
    /// goes all the way round: a step of most of a turn is not certified as asked, and its
    /// shorter one is. Outside a sphere of 1 whose centre is as high as the ball's, the
    /// ball's centre runs on the circle of 1.1, and the planes `x = t` past it hold no
    /// station: the steps shorten up to there and the last is refused.
    #[test]
    fn a_step_too_long_is_shortened_and_a_rail_that_runs_out_is_refused() {
        use scx_curve::{Circle, Line, Line2};
        use scx_num::frame::{Frame, Sense};
        use scx_num::vector2d::Vec2;
        use scx_nurbs::{KnotVector, NurbsCurve};
        use scx_surface::{Cylinder, Plane, Sphere};
        let mm = Length::from_mm;
        let x = Vec3::new(1.0, 0.0, 0.0);
        let body = scx_testkit::bodies::made::cylinder(
            &Frame::WORLD,
            mm(1.0),
            mm(1.0),
            &scx_brep::Document::default(),
        )
        .unwrap()
        .body;
        let face = body.faces().next().unwrap().id();
        let tracer = |wall: Surface, side: Side, spine: Curve| {
            let on = |s: Surface, side: Side| {
                let rail = Line2::new(Point2::ORIGIN, Vec2::new(1.0, 0.0)).unwrap();
                Support::new(Arc::new(s), side, Curve2::Line(rail))
            };
            let floor = Surface::Plane(Plane::new(Frame::WORLD));
            let blend = Blend::new(
                [on(floor, Side::Front), on(wall, side)],
                spine,
                DefSize::Constant(mm(0.1)),
                Section::Circle,
            )
            .unwrap();
            bare(&body, face, blend)
        };
        let knot = |t: &Tracer<'_>, at: f64, seed: [Point2; 2]| {
            t.rail_knot(&t.blend.station_from(at, seed).unwrap(), Approach::Above)
                .unwrap()
        };
        // within the tolerance, or no longer than the step the rows as they are allow
        let kept = |t: &Tracer<'_>, cur: &RailKnot, (next, span): &(RailKnot, RailSpan)| {
            let least = CONTRACTION / cur.row_rate();
            worst(span) <= t.tol || next.t() - cur.t() <= least * (1.0 + 1e-12) + f64::EPSILON
        };
        let mut budget = Budget::unlimited();

        let wall = Cylinder::new(Frame::WORLD, mm(1.0), Sense::Forward).unwrap();
        let round = Circle::new(Frame::WORLD, mm(1.0), Sense::Forward).unwrap();
        let t = tracer(Surface::Cylinder(wall), Side::Back, Curve::Circle(round));
        let (s, c) = fmath::sin_cos(1.0);
        let start = knot(
            &t,
            1.0,
            [Point2::new(0.9 * c, 0.9 * s), Point2::new(1.0, 0.1)],
        );
        assert!(t.knot_at_once(&start, 4.5, &mut budget).is_err());
        let next = t.knot_at(&start, 4.5, &mut budget).unwrap();
        assert!(next.0.t() > 1.0 && next.0.t() < 4.5, "{}", next.0.t());
        assert!(kept(&t, &start, &next));
        // a step over the wall's quarter turn is aimed to end on it, where the parameter
        // changes formula, and one that starts there or ends short of it is as asked
        let quarter = core::f64::consts::FRAC_PI_2;
        let aimed = t.up_to_a_break(&start, 2.0, 10.0, &mut budget).unwrap();
        assert!((aimed - quarter).abs() < 1e-8, "{aimed}");
        let mut on = start;
        while on.t() < aimed {
            on = t.knot_at(&on, aimed, &mut budget).unwrap().0;
        }
        assert_eq!(t.up_to_a_break(&on, 2.0, 10.0, &mut budget).unwrap(), 2.0);
        assert_eq!(
            t.up_to_a_break(&start, 1.5, 10.0, &mut budget).unwrap(),
            1.5
        );

        // a step whose bound is just over the tolerance is shortened by a little, not halved:
        // the half step's bound lets the next one double, which is over again, and so on,
        // two tries to each half step
        let mut t = t;
        let (s, c) = fmath::sin_cos(0.1);
        let mut cur = knot(
            &t,
            0.1,
            [Point2::new(0.9 * c, 0.9 * s), Point2::new(0.1, 0.1)],
        );
        let h = 2.0 * CONTRACTION / cur.row_rate();
        let one = budget.used();
        let (_, span) = t.knot_at_once(&cur, 0.1 + h, &mut budget).unwrap();
        let one = budget.used() - one;
        t.tol = worst(&span) / 1.1;
        let (mut next, mut steps, before) = (h, 0, budget.used());
        while cur.t() < 0.1 + 8.0 * h {
            let (k, span) = t.knot_at(&cur, cur.t() + next, &mut budget).unwrap();
            assert!(worst(&span) <= t.tol);
            next = grow(AIM * t.tol, Last::of(&span, next, false));
            cur = k;
            steps += 1;
        }
        let tries = (budget.used() - before) / one;
        assert!(
            steps <= 10 && tries <= 18,
            "{steps} steps, {tries} tries for 8 even steps"
        );

        // towards a knot of the spine the steps are even and none is a sliver, and a knot past
        // the march's limit is not met; where the spine turns there by more than the
        // tolerance no step gets past it
        let floor = Surface::Plane(Plane::new(
            Frame::new(Point3::ORIGIN, Vec3::new(0.0, 1.0, 0.0), x).unwrap(),
        ));
        let kinked = |slope: f64| {
            let points = vec![[0.0, 0.11, 0.1], [1.0, 0.11, 0.1], [2.0, 0.11 + slope, 0.1]];
            let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap();
            let spine = NurbsCurve::new(knots, points, None).unwrap();
            tracer(floor.clone(), Side::Front, Curve::Nurbs(Arc::new(spine)))
        };
        let t = kinked(1e-4);
        let to = |h: f64, limit: f64| t.towards_spine_knot(0.0, h, limit);
        for (h, step) in [(1.5, 1.0), (0.95, 1.0), (0.8, 0.5), (0.3, 0.25), (0.1, 0.1)] {
            assert!((to(h, 2.0) - step).abs() < 1e-15, "{h}: {}", to(h, 2.0));
        }
        assert_eq!(to(0.95, 0.97), 0.95);
        let start = |t: &Tracer<'_>| knot(t, 0.9, [Point2::new(0.9, 0.1), Point2::new(0.9, -0.1)]);
        assert!(t.knot_at(&start(&t), 1.0, &mut budget).is_ok());
        // the feet jump by a hundredth of the slope here
        for (part, over) in [(0.99, false), (1.01, true), (200.0, true)] {
            let want = part * t.tol;
            let k = kinked(100.0 * want);
            let got = k.knot_at(&start(&k), 1.0, &mut budget);
            assert_eq!(got.is_err(), over, "{part}");
            if let Err(e) = got {
                assert!(matches!(
                    e,
                    TraceError::Rail {
                        cause: RailError::SpineKink { t: 1.0, jump },
                        ..
                    } if (jump - want).abs() < 1e-3 * want
                ));
            }
        }

        let up = Frame::new(Point3::new(0.0, 0.0, 0.1), Vec3::new(0.0, 0.0, 1.0), x).unwrap();
        let ball = Sphere::new(up, mm(1.0), Sense::Forward).unwrap();
        let line = Line::new(Point3::ORIGIN, x).unwrap();
        let t = tracer(Surface::Sphere(ball), Side::Front, Curve::Line(line));
        let y = (1.21_f64 - 0.25).sqrt();
        // a sphere's parameters run over [0, 1]: the turn, and half way between its poles
        let turn = fmath::atan2(y, 0.5) / core::f64::consts::TAU;
        let mut cur = knot(&t, 0.5, [Point2::new(0.5, y), Point2::new(turn, 0.5)]);
        let mut steps = 0;
        while let Ok(next) = t.knot_at(&cur, 1.5, &mut budget) {
            let at = next.0.t();
            assert!(at > cur.t() && at < 1.1, "{at}");
            assert!(kept(&t, &cur, &next), "{at} from {}", cur.t());
            cur = next.0;
            steps += 1;
            assert!(steps < 500, "no end by {}", cur.t());
        }
        assert!(cur.t() > 1.0, "{} after {steps}", cur.t());
    }

    /// Two equal pipes `R = 8` joined in a tee, the main about `z` and the branch about `x`,
    /// and one of the half ellipses they meet in: its ends are where the pipes touch.
    fn tee() -> (Brep, EdgeId) {
        use scx_boolean::{BooleanOp, boolean};
        use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
        use scx_num::frame::Frame;
        let mm = Length::from_mm;
        let doc = scx_brep::Document::default();
        let (x, z) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        // each pipe's seam is off the edge taken and its ends
        let pipe = |from: Point3, axis: Vec3, seam: Vec3, h: f64| {
            let f = Frame::new(from, axis, seam).unwrap();
            scx_testkit::bodies::made::cylinder(&f, mm(8.0), mm(h), &doc)
                .unwrap()
                .body
        };
        let main = pipe(Point3::new(0.0, 0.0, -20.0), z, -x, 40.0);
        let branch = pipe(Point3::ORIGIN, x, z, 20.0);
        let (stop, settings) = (Stop::new(), Settings::default());
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let body = boolean(&main, &branch, BooleanOp::Union, &mut cx)
            .unwrap()
            .body;
        let mut budget = Budget::unlimited();
        let edge = body
            .edges()
            .map(scx_brep::Edge::id)
            .find(|&e| {
                curve_of(&body, e).is_ok_and(|(_, [a, b])| {
                    [a, b]
                        .into_iter()
                        .all(|t| tangent_end(&body, e, t, 5e-6, &mut budget, &stop).unwrap())
                })
            })
            .unwrap();
        (body, edge)
    }

    /// An end is tangent where the sine of the faces' angle there is no more than the tolerance
    /// over the size: at it and a hair over, not a hair under (row PF901). The edge is a
    /// prism's, its sides turned from each other by 1e-7.
    #[test]
    fn an_end_is_tangent_where_the_rails_meet_within_the_tolerance() {
        use scx_testkit::bodies::made::{self, Region, Segment, Span};
        let turn = 1e-7;
        let at = [
            [0.0, 0.0],
            [10.0, 0.0],
            [20.0, 10.0 * turn],
            [20.0, 10.0],
            [0.0, 10.0],
        ]
        .map(|[x, y]| Point2::new(x, y));
        let sides = (0..5)
            .map(|i| Segment::line(at[i], at[(i + 1) % 5]))
            .collect();
        let doc = scx_brep::Document::default();
        let region = Region::new(sides, vec![], doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(5.0));
        let body = made::extrude(&region, &scx_num::frame::Frame::WORLD, span, &doc)
            .unwrap()
            .body;
        let (e, t) = body
            .edges()
            .find_map(|e| {
                let (c, [a, b]) = curve_of(&body, e.id()).ok()?;
                let p = c.point(0.5 * (a + b));
                ((p - Point3::new(10.0, 0.0, 2.5)).length() < 1e-9).then_some((e.id(), b))
            })
            .unwrap();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let r = read(&body, e, t, &mut budget, &stop).unwrap();
        let ([n0, n1], [b0, b1]) = (r.n, r.into);
        let sine = b1.dot(n0).abs().max(b0.dot(n1).abs());
        assert!((sine - turn).abs() < 1e-14, "{sine}");
        for (within, tangent) in [
            (sine.next_down(), false),
            (sine, true),
            (sine.next_up(), true),
        ] {
            let got = tangent_end(&body, e, t, within, &mut budget, &stop).unwrap();
            assert_eq!(got, tangent, "{within}");
        }
    }

    /// The body with its resolution `r`.
    fn at_resolution(body: &Brep, r: f64) -> Brep {
        let doc = scx_brep::Document::with_resolution(
            scx_num::units::Resolution::new(Length::from_mm(r)).unwrap(),
        );
        body.clone()
            .into_draft()
            .finish(&doc)
            .map_err(|u| u.cause)
            .unwrap()
            .0
    }

    /// The shorter rail of a closing piece, in space.
    fn length(blend: &Blend, c: &TangentClose) -> f64 {
        let at = |k: usize, p: Point2| blend.supports()[k].surface().point(p);
        (0..2)
            .map(|k| at(k, c.from()[k]).distance(at(k, c.to()[k])))
            .fold(f64::INFINITY, f64::min)
    }

    /// A round of two equal pipes closes where they touch (row PF892). From a leg of the
    /// march, a closing piece as long as the resolution is kept to the bit; one a hair
    /// shorter gives way to the piece from the station held, or where none is, from the last
    /// station far enough off, with the spans past it dropped and the rails of the new piece
    /// proved on their faces. A leg with no such station is refused.
    #[test]
    fn a_round_closes_with_no_piece_shorter_than_the_resolution() {
        let (body, e) = tee();
        let stop = Stop::new();
        let mut budget = Budget::unlimited();
        let chain = Chain::new(&body, &[e]).unwrap();
        let traced = trace(
            &body,
            &chain,
            &Size::Radius(Length::from_mm(1.0)),
            Section::Circle,
            Length::from_mm(5e-6),
            &mut budget,
            &stop,
        )
        .unwrap();
        let run = &traced.runs()[0];
        let least = body.resolution().zone().mm();
        for c in run.closes().iter().flatten() {
            assert!(length(run.blend(), c) >= least);
        }
        let (_, edge_t) = curve_of(&body, e).unwrap();
        let t = Tracer {
            body: &body,
            edge: e,
            faces: run.faces(),
            blend: run.blend().clone(),
            edge_t,
            tol: 5e-6,
            scale: 1.0,
            entry: None,
            vanish: vanishing(
                &body,
                e,
                edge_t,
                [None; 2],
                5e-6,
                &mut Budget::unlimited(),
                &stop,
            )
            .unwrap(),
            past: [false; 2],
            unrolled: [None; 2],
            swapped: [None; 2],
            zeros: [None; 2],
            runs_out: [false; 2],
            sampled: None,
        };
        // the run's leg up the edge, and on past its closing piece until what is left is under
        // the resolution
        let natural = run.closes()[1].unwrap();
        let long = run.spans().len();
        let mut spans = run.spans().to_vec();
        let ends = spans[long - 1].controls().map(|[.., q]| q);
        let at = t.blend.station_from(spans[long - 1].t()[1], ends).unwrap();
        let mut cur = t.rail_knot(&at, Approach::Below).unwrap();
        let mut knots = vec![cur];
        let mut left = f64::INFINITY;
        while left >= least {
            let (next, span) = t
                .knot_at(&cur, 0.5 * (cur.t() + edge_t[1]), &mut budget)
                .unwrap();
            spans.push(span);
            knots.push(next);
            cur = next;
            let Closing::Closed(_, c) = t.closing(&cur, 1.0, None, &mut budget, &stop).unwrap()
            else {
                panic!("{}", cur.t());
            };
            left = length(&t.blend, &c);
        }
        let leg = |n: usize| Leg {
            spans: spans[..n].to_vec(),
            exits: [None; 2],
            reached: 0.0,
            out: false,
            joints: Vec::new(),
            close: None,
            stall: None,
        };
        let refused = || TraceError::Stalled {
            edge: e,
            t: 0.0,
            step: 0.0,
        };
        // the leg's closing from its last station, at the resolution `r`
        let mut close = |r: f64, leg: Leg, back: Option<&Back>| {
            let at = leg.spans.last().unwrap().t()[1];
            let body = at_resolution(&body, r);
            let from = knots.iter().find(|k| k.t() == at).unwrap();
            let t = Tracer {
                body: &body,
                blend: t.blend.clone(),
                ..t
            };
            t.close(from, 1.0, leg, back, refused(), &mut budget, &stop)
        };
        let n = long + 2;
        let last = close(least, leg(n), None).unwrap().close.unwrap();
        let before = close(least, leg(n - 1), None).unwrap().close.unwrap();
        let size = length(&t.blend, &last);
        assert!(size > least && length(&t.blend, &before) > size);

        // under, at and over the resolution: the remainder stands where it is as long
        for r in [size.next_down(), size] {
            let kept = close(r, leg(n), None).unwrap();
            assert_eq!((kept.spans.len(), kept.close), (n, Some(last)));
        }
        let back = Back {
            t_end: edge_t[1],
            close: natural,
            spans: long,
            joints: 0,
            exits: [None; 2],
        };
        let over = size.next_up();
        let long_back = close(over, leg(n), None).unwrap();
        assert_eq!(long_back.spans, spans[..n - 1]);
        assert_eq!(long_back.reached, edge_t[1]);
        let c = long_back.close.unwrap();
        assert!(length(&t.blend, &c) >= over);
        assert!((c.t()[0] - before.t()[0]).abs() == 0.0 && c.gap() <= 5e-6);
        // the station held is taken before it, and not where a rail has left its face since
        let held = close(over, leg(n), Some(&back)).unwrap();
        assert_eq!((held.spans.len(), held.close), (long, Some(natural)));
        let gone = Back {
            exits: [Some([0.0; 2]), None],
            ..back
        };
        let passed = close(over, leg(n), Some(&gone)).unwrap();
        assert_eq!(passed.spans.len(), n - 1);

        // the whole march's remainder, under the body's own resolution
        let whole = close(least, leg(spans.len()), None).unwrap();
        assert!(length(&t.blend, &whole.close.unwrap()) >= least);
        assert!(whole.spans.len() < spans.len());

        // no station to go back to: one span, and one past which a rail left its face
        let mut short = leg(n);
        short.spans.drain(..n - 1);
        assert_eq!(close(over, short, None).err(), Some(refused()));
        let mut left = leg(n);
        left.exits[0] = Some([cur.t(); 2]);
        assert_eq!(close(over, left, None).err(), Some(refused()));
    }

    /// Two section normals at the feet, the second turned by `turn` (an enclosure) about the
    /// spine's tangent `z`: the wedge is kept where every turn in the enclosure is on one
    /// side of parallel, and not where the enclosure reaches parallel (row BL54), whichever
    /// way the spine runs.
    #[test]
    fn a_wedge_is_kept_only_where_the_normals_cannot_turn_parallel() {
        let iv = |lo: f64, hi: f64| Ivl::new(lo, hi);
        let pt = Ivl::from;
        let section = |turn: Ivl| {
            // sin is increasing over the small turns used here, and their cos above 0.9
            let (s, c) = (iv(fmath::sin(turn.lo), fmath::sin(turn.hi)), iv(0.9, 1.0));
            (
                Vec3::new(pt(0.0), pt(1.0), pt(0.0)),
                Vec3::new(s, c, pt(0.0)),
            )
        };
        for z in [1.0, -1.0] {
            let tan = Vec3::new(pt(0.0), pt(0.0), pt(z));
            let (a, b) = section(iv(0.1, 0.3));
            assert!(wedge_kept(a, b, tan));
            let (a, b) = section(iv(-0.3, -0.1));
            assert!(wedge_kept(a, b, tan));
            for turn in [iv(-0.1, 0.2), iv(0.0, 0.2), iv(-0.2, 0.0)] {
                let (a, b) = section(turn);
                assert!(!wedge_kept(a, b, tan));
            }
            // a spine tangent whose enclosure reaches square to the section is no proof either
            let tilt = Vec3::new(pt(0.0), pt(0.0), iv(-0.5, 1.0));
            let (a, b) = section(iv(0.1, 0.3));
            assert!(!wedge_kept(a, b, tilt));
        }
    }

    /// A cusp between a plane and a wall of radius `R` tangent to it: the ball of radius `r`
    /// touching both sits `sqrt((R + r)^2 - (R - r)^2) = sqrt(4 R r)` back from the edge,
    /// and the faces' curvature gap is `1 / R`; an equal chamfer takes the ball of its
    /// distance, and the sizes a cusp does not define are refused.
    #[test]
    fn a_cusp_seats_its_ball_where_the_faces_part_by_its_diameter() {
        let (big, r) = (21.0, 2.0);
        let mm = Length::from_mm;
        let round = in_cusp(&Size::Radius(mm(r)), Section::Circle, 1.0 / big).unwrap();
        let back = (4.0 * big * r).sqrt();
        assert!(
            round
                .setbacks
                .iter()
                .all(|s| (s - back).abs() <= 1e-12 * back)
        );
        assert_eq!(round.offsets, [r; 2]);
        let cut = Size::Chamfer(Chamfer::Equal(mm(r)));
        assert_eq!(in_cusp(&cut, Section::Chord, 1.0 / big), Some(round));
        assert_eq!(in_cusp(&cut, Section::Circle, 1.0 / big), None);
        assert_eq!(
            in_cusp(&Size::ChordWidth(mm(r)), Section::Chord, 1.0 / big),
            None
        );
        assert_eq!(
            in_cusp(&Size::Radius(mm(r)), Section::Chord, 1.0 / big),
            None
        );
        assert_eq!(in_cusp(&Size::Radius(mm(r)), Section::Circle, 0.0), None);
    }

    /// The unit circle's point and derivative at angle `a`.
    fn on_circle(a: f64) -> (Point3, Vec3) {
        let (s, c) = fmath::sin_cos(a);
        (Point3::new(c, s, 0.0), Vec3::new(-s, c, 0.0))
    }

    #[test]
    fn a_line_that_does_not_turn_back_has_no_meeting() {
        let d = Vec3::new(1.0, 0.0, 0.0);
        let low = (Point3::new(0.0, 0.0, 0.0), d);
        let high = (Point3::new(5.0, 0.0, 0.0), d);
        assert_eq!(closing_extension(low, high), None);
    }

    #[test]
    fn an_arc_of_at_most_half_a_turn_keeps_its_extension() {
        assert_eq!(closing_extension(on_circle(0.0), on_circle(2.0)), None);
        assert_eq!(
            closing_extension(on_circle(0.0), on_circle(core::f64::consts::PI)),
            None
        );
    }

    #[test]
    fn an_arc_past_half_a_turn_meets_where_its_tangents_cross() {
        // three quarters of a turn: the tangents at angles 0 and 3 pi / 2 meet at (1, -1),
        // a unit length (and parameter) past each end
        let c = closing_extension(on_circle(0.0), on_circle(1.5 * core::f64::consts::PI));
        assert!((c.unwrap() - 1.0).abs() < 1e-12);
    }

    #[test]
    fn a_closed_curve_is_not_extended_to_a_meeting() {
        let tau = core::f64::consts::TAU;
        assert_eq!(closing_extension(on_circle(0.0), on_circle(tau)), None);
    }
}
