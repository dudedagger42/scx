// Written for solidcorex. Apache-2.0.
//! The exact pcurve writer (research 63 §6.5 BR5, §6.11): each use of a face gets the
//! closed-form pcurve [`pcurve_of`] gives its edge's curve on the face's surface, moved by
//! whole periods into the window its loop needs, and each collapsed edge at a pole the
//! pole's segment in uv. Where no closed form exists the writer refuses by name,
//! [`PcurveWriteError::NeedsFit`]: fitting is the fitted writer's (BR9), not this one's.
//!
//! What it writes is exact, so a use's `bound` is `None` (63 §6.2: exact kinds carry
//! no record and no proof), with two exceptions. [`Draft::write_pcurves_projecting`]'s
//! (research 74 §40): a use whose curve stands near the surface but not on it gets its
//! projection's pcurve, and its bound records the certified gap that leaves. And an edge
//! that records its own accuracy (a traced section's distance from the true intersection,
//! `QK3c`): its exact form is the chart's of a curve that far off, so the use records that
//! distance through [`chart_gap`], on the edge's basis. A form that stands off the surface,
//! inside its edge's reach, records its certified distance ([`standing_off`]), and one not proved
//! within it is refused, [`PcurveWriteError::PastReach`]; `None` is only for one exact up to
//! rounding (01 §2.1). What is accepted is within the body's resolution: `pcurve_of`'s
//! lifting check runs at the approximation tolerance, half the zone, at 9 parameters. A line
//! or a conic misses sinusoidally, at most `1 / cos(pi / 8)` of the larger sampled miss between
//! two of them, so its pcurve is within the zone everywhere. A spline may do anything there: it
//! is bounded over the whole edge ([`between_samples`]), and one that no
//! bound decides owes [`Owed::CurveOnSurface`].
//!
//! The rules it keeps (07 §3 rule 5, 63 §6.7, the checks of [`finish`](crate::finish)):
//!
//! - **Periods.** A loop's first use with a curve keeps `pcurve_of`'s base window; each
//!   next one is moved by the whole periods that close the gap to the use before. What a
//!   whole period cannot close (beyond the two ends' budgets, taken to uv by the surface's
//!   speed) is refused, [`PcurveWriteError::PoleNeedsEdge`] where the joint is at a pole
//!   and [`PcurveWriteError::LoopOpen`] elsewhere. A loop that comes back a whole period
//!   away winds round the surface and needs a seam edge, [`PcurveWriteError::Winds`],
//!   unless it passed a pole twice and one pass took a whole turn: that pass is then no
//!   turn (`unturned`, BO24). A loop on a NURBS net that lies on one copy of it is written on
//!   the net's own (`onto_own_copy`).
//! - **Poles.** A collapsed edge whose vertex is a pole of the surface (a sphere's two, a
//!   cone's apex, a horn torus's touch on its axis) gets the segment along `u` at the pole's `v` from where the loop
//!   arrives to where it leaves, over `[0, 1]`, in the direction that keeps the face on
//!   the left: toward `-u` when the face lies below the `v` the loop arrives at, `+u` above. Its length
//!   is moved by whole periods into `(0, period]`, a zero gap being a whole turn. A pcurve
//!   never runs along a pole's line itself (no dog-leg) and never passes a pole inside a
//!   use (`pcurve_of` refuses a meridian across one, [`PcurveWriteError::CrossesPole`]).
//!   A NURBS net that has its period has such poles too, where a side across it is one
//!   point; the segment runs along that side, `v` as well as `u`. A collapsed edge elsewhere
//!   is the point where the loop stands.
//! - **Inner loops.** Each loop after the first is moved by whole periods so its centre is
//!   nearest the first loop's.

use core::fmt;
use std::collections::BTreeMap;
use std::sync::Arc;

use scx_curve::{AngleAxis, AngleLine2, AngleWave2, Curve, Curve2, Line2};
use scx_num::budget::Exhausted;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Cert, Claim, Method, Owed, Reads, Recorded};
use scx_num::domain::{ParamDomain, UvDomain};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Point3;
use scx_nurbs::fit::FitError;
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{
    Aim, Bracket, GapError, PcurveAim, PcurveError, PcurveFitError, Pole, Short, Standing, Surface,
    pcurve_edge_gap, pcurve_of_projection, pcurve_standing, spline_off_plane, spline_pcurve,
    standing_of,
};

use crate::check::jumps;
use crate::document::Document;
use crate::draft::Draft;
use crate::error::Absent;
use crate::id::{EdgeId, FaceId};
use crate::op::Raise;
use crate::record::{EdgeShape, EdgeUse, FaceRecord, LoopRecord, UseGeom};
use crate::use_proof::{OnSurface, UseProof};

/// Why the writer gave no pcurves. Nothing is written when it errs.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum PcurveWriteError {
    /// The draft holds no such face or edge.
    Absent(Absent),
    /// The edge's curve is not attached yet.
    Pending {
        /// The edge.
        edge: EdgeId,
    },
    /// The edge's curve lies on the surface but has no exact pcurve there (no closed form
    /// for the pair, or a near configuration the closed form misses, or a curve within
    /// the edge's reach of the surface but not within the approximation tolerance): it
    /// needs a fitted one (BR9).
    NeedsFit {
        /// The edge.
        edge: EdgeId,
    },
    /// The edge's curve leaves the surface: at its parameter `at`, the farthest sample, it is
    /// `miss` (mm) from it, beyond the edge's reach.
    OffSurface {
        /// The edge.
        edge: EdgeId,
        /// The curve's parameter.
        at: f64,
        /// The distance from the surface, in mm.
        miss: f64,
    },
    /// A sphere's meridian passes a pole at `at` inside the edge: split the edge there.
    CrossesPole {
        /// The edge.
        edge: EdgeId,
        /// The curve's parameter at the pole.
        at: f64,
    },
    /// `pcurve_of` refused the edge's arguments (an interval of no length).
    Pcurve {
        /// The edge.
        edge: EdgeId,
        /// Its cause.
        cause: PcurveError,
    },
    /// Use `at` of loop `lp` does not start where the use before it ends, by `gap` in uv,
    /// and no whole period closes it.
    LoopOpen {
        /// The loop.
        lp: usize,
        /// The use.
        at: usize,
        /// The gap left, in uv (the larger coordinate).
        gap: f64,
    },
    /// Use `at` of loop `lp` meets the use before it at a pole across the pole's line: the
    /// loop needs a collapsed edge there (a pole is a vertex with a collapsed edge).
    PoleNeedsEdge {
        /// The loop.
        lp: usize,
        /// The use.
        at: usize,
    },
    /// Loop `lp` comes back a whole period from where it starts: it winds round the
    /// surface and needs a seam edge.
    Winds {
        /// The loop.
        lp: usize,
    },
    /// [`Draft::exact_face_loops`]: the face's first loop, loop `lp`, runs clockwise in uv
    /// seen from the front. The outer loop must be counter-clockwise and only inner loops
    /// clockwise (01 §2.1), so written so the loops would bound holes in the whole domain,
    /// not a face. Wind the loop the other way (reverse its uses and their senses), or flip
    /// the surface's sense.
    Reversed {
        /// The loop.
        lp: usize,
    },
    /// Loop `lp` has no use with a curve, so nothing places it in uv.
    NoCurveUse {
        /// The loop.
        lp: usize,
    },
    /// Use `at` of loop `lp` is a collapsed edge after another one: the writer gives one
    /// pole segment per joint.
    CollapsedRun {
        /// The loop.
        lp: usize,
        /// The use.
        at: usize,
    },
    /// The fitting writer could not fit the edge's pcurve ([`Draft::fitted_loops`]).
    Fit {
        /// The edge.
        edge: EdgeId,
        /// Why.
        cause: FitCause,
    },
    /// The gap a projected pcurve leaves from its edge's curve has no finite certified
    /// bound ([`Draft::write_pcurves_projecting`]): the search was stopped, or ended with
    /// nothing proved, or the geometry cannot be enclosed.
    Gap {
        /// The edge.
        edge: EdgeId,
        /// Its cause.
        cause: GapError,
    },
    /// The edge's pcurve, given or an exact form, is not proved within the edge's reach (its
    /// accuracy, or the zone) of its curve: `gap` lies past the reach or still straddles it
    /// where the search ended. No smaller record is written for it.
    PastReach {
        /// The edge.
        edge: EdgeId,
        /// The certified gap.
        gap: Bracket,
    },
}

impl PcurveWriteError {
    /// [`ErrorKind::Unsupported`] for what a fitted or a further writer would give
    /// ([`Self::NeedsFit`], [`Self::NoCurveUse`], [`Self::CollapsedRun`],
    /// [`Self::PastReach`]), and for a pcurve cause of that kind; [`ErrorKind::Refused`] for the rest, which the caller
    /// fixes in the topology (split, add a seam or a pole edge) or the geometry.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::NeedsFit { .. }
            | Self::NoCurveUse { .. }
            | Self::CollapsedRun { .. }
            | Self::PastReach { .. } => ErrorKind::Unsupported,
            Self::Pcurve { cause, .. } => cause.kind(),
            Self::Gap { cause, .. } => cause.kind(),
            Self::Fit { cause, .. } => cause.kind(),
            Self::Absent(_)
            | Self::Pending { .. }
            | Self::OffSurface { .. }
            | Self::CrossesPole { .. }
            | Self::LoopOpen { .. }
            | Self::PoleNeedsEdge { .. }
            | Self::Reversed { .. }
            | Self::Winds { .. } => ErrorKind::Refused,
        }
    }

    /// The cause's stable name (62 D6).
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Absent(a) => a.name(),
            Self::Pending { .. } => "pcurve_edge_pending",
            Self::NeedsFit { .. } => "pcurve_needs_fit",
            Self::OffSurface { .. } => "pcurve_off_surface",
            Self::CrossesPole { .. } => "pcurve_crosses_pole",
            Self::Pcurve { cause, .. } => cause.name(),
            Self::LoopOpen { .. } => "pcurve_loop_open",
            Self::PoleNeedsEdge { .. } => "pcurve_pole_needs_edge",
            Self::Winds { .. } => "pcurve_loop_winds",
            Self::Reversed { .. } => "pcurve_loop_reversed",
            Self::NoCurveUse { .. } => "pcurve_no_curve_use",
            Self::CollapsedRun { .. } => "pcurve_collapsed_run",
            Self::Gap { .. } => "pcurve_gap_unbounded",
            Self::PastReach { .. } => "pcurve_past_reach",
            Self::Fit { cause, .. } => cause.name(),
        }
    }
}

impl fmt::Display for PcurveWriteError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::Absent(a) => write!(f, "{a}"),
            Self::Pending { edge } => write!(f, "edge {edge} has no curve yet"),
            Self::NeedsFit { edge } => {
                write!(f, "edge {edge} has no exact pcurve: it needs a fitted one")
            }
            Self::OffSurface { edge, at, miss } => write!(
                f,
                "edge {edge} leaves the surface: {miss} mm from it at {at}"
            ),
            Self::CrossesPole { edge, at } => {
                write!(f, "edge {edge} crosses a pole at {at}: split it there")
            }
            Self::Pcurve { edge, cause } => write!(f, "edge {edge}: {cause}"),
            Self::LoopOpen { lp, at, gap } => write!(
                f,
                "loop {lp}: use {at} starts {gap} in uv from where the use before ends"
            ),
            Self::PoleNeedsEdge { lp, at } => write!(
                f,
                "loop {lp}: use {at} meets the use before across a pole: add a collapsed edge"
            ),
            Self::Winds { lp } => {
                write!(f, "loop {lp} winds round the surface: add a seam edge")
            }
            Self::Reversed { lp } => write!(
                f,
                "loop {lp} is the face's first loop but runs clockwise in uv: wind it the other way"
            ),
            Self::NoCurveUse { lp } => write!(f, "loop {lp} has no use with a curve"),
            Self::CollapsedRun { lp, at } => {
                write!(f, "loop {lp}: use {at} is a second collapsed edge in a row")
            }
            Self::Gap { edge, cause } => write!(
                f,
                "edge {edge}: the gap of its projected pcurve has no certified bound: {cause}"
            ),
            Self::PastReach { edge, gap } => write!(
                f,
                "edge {edge}: its pcurve is {} to {} mm off its curve, not proved within its reach",
                gap.lower(),
                gap.upper()
            ),
            Self::Fit { edge, cause } => write!(f, "edge {edge}: no fitted pcurve: {cause}"),
        }
    }
}

impl core::error::Error for PcurveWriteError {}

impl From<Absent> for PcurveWriteError {
    fn from(a: Absent) -> Self {
        Self::Absent(a)
    }
}

impl Draft {
    /// The loop records of a face on `surface` whose loops run through `loops`' edges in
    /// their senses (the first loop the outer one), every use given its exact pcurve as
    /// the [module](self) says, every `bound` `None` but a recorded edge's ([`chart_gap`]) and that of
    /// a form off the surface ([`standing_off`]).
    /// For [`Draft::add_face`].
    ///
    /// # Errors
    ///
    /// [`PcurveWriteError`]: an edge the draft does not hold or whose curve is pending, an
    /// edge with no exact pcurve ([`PcurveWriteError::NeedsFit`], Unsupported) or off the
    /// surface, and a loop the rules cannot place in uv.
    pub fn exact_loops(
        &self,
        surface: &Surface,
        loops: &[Vec<(EdgeId, Sense)>],
        doc: &Document,
    ) -> Result<Vec<LoopRecord>, PcurveWriteError> {
        let res = doc.resolution();
        let out = loops
            .iter()
            .enumerate()
            .map(|(lp, uses)| self.loop_uses(surface, lp, uses, res, &mut Mode::Exact(&[])))
            .collect::<Result<Vec<_>, _>>()?;
        placed(surface, out)
    }

    /// [`Draft::exact_loops`], resolving only the uses `kept` does not hold already and
    /// keeping those it resolves: the same records. A caller rewriting one face after each
    /// change to a few of its edges calls [`KeptUses::take`] on each edge it changed (its
    /// curve, its interval or its ends) and resolves those again, where `exact_loops`
    /// resolves every use of the face each time (PF34: a helix wall's joins, each written
    /// over the whole face, made the union quadratic in the turns). `kept` serves one face
    /// and one document.
    ///
    /// # Errors
    ///
    /// As [`Draft::exact_loops`].
    pub fn exact_loops_kept(
        &self,
        surface: &Surface,
        loops: &[Vec<(EdgeId, Sense)>],
        doc: &Document,
        kept: &mut KeptUses,
    ) -> Result<Vec<LoopRecord>, PcurveWriteError> {
        let res = doc.resolution();
        let mut out = Vec::with_capacity(loops.len());
        for (lp, uses) in loops.iter().enumerate() {
            let mut items = Vec::with_capacity(uses.len());
            for &(edge, sense) in uses {
                let key = (edge, sense == Sense::Forward);
                if let Some(i) = kept.items.get(&key) {
                    items.push(i.clone());
                } else {
                    let i = self.item(surface, edge, sense, res, &mut Mode::Exact(&[]))?;
                    kept.items.insert(key, i.clone());
                    items.push(i);
                }
            }
            out.push(place_items(surface, lp, &items, res)?);
        }
        placed(surface, out)
    }

    /// [`Draft::exact_loops`] for a face whose first loop is its outer loop: the same
    /// records, except that a first loop running clockwise in uv (seen from the front) is
    /// refused, [`PcurveWriteError::Reversed`], where `exact_loops` writes it as given.
    ///
    /// `exact_loops` is orientation-agnostic on purpose: an importer writes a face's loops
    /// as its file gives them, asks [`FaceRecord::is_bounded_region`], and turns the face
    /// when the loops prove it inside out, and a caller that sorts loops into faces writes
    /// each alone. A builder that knows its loops (a polygon it wound itself) gets from this
    /// the refusal a wrongly wound one would otherwise only meet later, as a face of holes
    /// in the whole domain that cuts nothing (BO16's note). The refusal is the face
    /// boundary's certified sign; a loop whose sign does not show (a sliver) is passed
    /// on to the body's check.
    ///
    /// # Errors
    ///
    /// As [`Draft::exact_loops`]; [`PcurveWriteError::Reversed`] for the first loop.
    pub fn exact_face_loops(
        &self,
        surface: &Surface,
        loops: &[Vec<(EdgeId, Sense)>],
        doc: &Document,
    ) -> Result<Vec<LoopRecord>, PcurveWriteError> {
        let records = self.exact_loops(surface, loops, doc)?;
        refuse_reversed(surface, records)
    }

    /// One loop of a face on `surface` through `uses`' edges in their senses, written
    /// alone: as [`Draft::exact_loops`] writes it as a face's only loop, with the centre
    /// [`placed`] needs to set it among the face's other loops. So `exact_loops` of some
    /// loops is `placed` of each one's `exact_loop`, and a caller that needs each loop
    /// alone first (to sort loops into faces) writes each once.
    ///
    /// # Errors
    ///
    /// As [`Draft::exact_loops`] for one loop.
    pub fn exact_loop(
        &self,
        surface: &Surface,
        uses: &[(EdgeId, Sense)],
        doc: &Document,
    ) -> Result<ExactLoop, PcurveWriteError> {
        self.loop_uses(surface, 0, uses, doc.resolution(), &mut Mode::Exact(&[]))
    }

    /// The uses of `face` resolved for [`Draft::exact_loops_kept`] on its own surface: each
    /// exact, as [`Draft::exact_loops`] writes them, where the exact writer has every one;
    /// else (a joined top, with edges up to a zone off its plane, or a fitted pcurve's
    /// edge) the pcurves and recorded
    /// bounds the face holds, as they are. One or the other for the whole face, so its uses
    /// are placed in uv together. A rewrite of the face after a change to some of its edges
    /// then needs no exact pcurve for the others. A caller giving the face another surface
    /// starts from [`KeptUses::new`]. `None` for a face the draft does not hold.
    #[must_use]
    pub fn kept_uses(&self, face: FaceId, doc: &Document) -> Option<KeptUses> {
        let res = doc.resolution();
        let view = self.face(face)?;
        let surface = view.surface();
        // A pole's segment is made from its neighbours, which may move.
        let uses: Vec<_> = view
            .record()
            .loops
            .iter()
            .flat_map(|l| &l.uses)
            .filter_map(|u| {
                let UseGeom::Pcurve { curve, interval } = &u.geom else {
                    return None;
                };
                let edge = self.edge(u.edge)?;
                matches!(edge.shape(), Some(EdgeShape::Curve { .. }))
                    .then_some((u, edge, curve, *interval))
            })
            .collect();
        let mut kept = KeptUses::new();
        let mut held = false;
        for (u, _, _, _) in &uses {
            let Ok(item) = self.item(surface, u.edge, u.sense, res, &mut Mode::Exact(&[])) else {
                held = true;
                break;
            };
            kept.items.insert((u.edge, u.sense == Sense::Forward), item);
        }
        if held {
            kept = KeptUses::new();
            for (u, edge, curve, interval) in uses {
                let kind = Kind::Curve {
                    pc: curve.clone(),
                    interval,
                    projected: false,
                    bound: u.bound.clone(),
                    proof: None,
                };
                let item = Item::new(&edge, u.sense, kind, res.zone().mm());
                kept.items.insert((u.edge, u.sense == Sense::Forward), item);
            }
        }
        Some(kept)
    }

    /// Writes every use of `face` with its exact pcurve from its edge, as
    /// [`Draft::exact_loops`] gives for the face's own surface, edges and senses; the
    /// uses' edges and senses, and so the fins, stay as they are. All or nothing.
    ///
    /// # Errors
    ///
    /// [`PcurveWriteError::Absent`] for a face the draft does not hold; otherwise as
    /// [`Draft::exact_loops`]. The face is unchanged on error.
    pub fn write_pcurves(&mut self, face: FaceId, doc: &Document) -> Result<(), PcurveWriteError> {
        let view = self.face(face).ok_or_else(|| Absent {
            entity: face.into(),
        })?;
        let surface = view.surface().clone();
        let loops: Vec<Vec<(EdgeId, Sense)>> = view
            .record()
            .loops
            .iter()
            .map(|l| l.uses.iter().map(|u| (u.edge, u.sense)).collect())
            .collect();
        let written = self.exact_loops(&surface, &loops, doc)?;
        // Through `edit_face`, so a loop written as it was keeps its boxes; the fins have
        // nothing to follow, the edges and senses being the same.
        self.edit_face(face, |rec| {
            for (l, w) in rec.loops.iter_mut().zip(written) {
                for (u, w) in l.uses.iter_mut().zip(w.uses) {
                    u.geom = w.geom;
                    u.bound = w.bound;
                }
            }
        })
        .ok_or_else(|| Absent {
            entity: face.into(),
        })?;
        Ok(())
    }

    /// Writes every use of `face` as [`Draft::write_pcurves`] does, except a use whose
    /// edge's curve has no exact pcurve on the face's surface but stands within `within`
    /// of it: that one gets the pcurve of the curve's closest-point projection onto the
    /// surface ([`pcurve_of_projection`]), and its bound records the certified gap the
    /// pcurve's image leaves from the curve, `|S(p(t)) - C(t)|` (the claim
    /// [`Claim::PcurveOnSurface`], by interval search, to a width of `1/64` of the zone).
    /// The face's geometry is not moved. Each such use is returned with its gap, in loop
    /// order; every other use is exact, its bound `None` (a recorded edge's as the
    /// [module](self) says), except one written again to the
    /// same bits, of an edge whose curve is the same bits, which keeps its certified bound
    /// and is not searched or returned again. A caller that proved the curve
    /// within `within` of the face (a stitch's coincidence) names that distance; whether a
    /// gap past the edge's reach is a raise is the caller's to say. All or nothing.
    ///
    /// A face whose loops span more than a period (a surface's axis put slightly off the
    /// seam's line, or a refit sphere's or torus's meridians off their circles) has its
    /// seam written as one iso line pair where the uses joining it stand: a seam whose
    /// pcurves are not iso lines first gets its near form (a meridian or parallel within
    /// the seam's reach, [`scx_surface::near_form`]), and the uses joining it are turned
    /// along the period to meet it. The pair and the turned uses are the curves' pcurves
    /// only to within a gap, so each is certified and returned as a projected use is. No
    /// other face is changed.
    ///
    /// The search runs on `budget`: one that runs out, or meets the precision floor, still
    /// leaves a certified bracket, and its upper end is what is recorded.
    ///
    /// # Errors
    ///
    /// As [`Draft::write_pcurves`], and [`PcurveWriteError::Gap`] where a projected use's
    /// gap has no finite certified bound (`stop` set, nothing proved, or a geometry the
    /// search cannot enclose). The face is unchanged on error.
    pub fn write_pcurves_projecting(
        &mut self,
        face: FaceId,
        doc: &Document,
        within: Length,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Projected>, PcurveWriteError> {
        let view = self.face(face).ok_or_else(|| Absent {
            entity: face.into(),
        })?;
        let surface = view.surface().clone();
        let loops: Vec<Vec<(EdgeId, Sense)>> = view
            .record()
            .loops
            .iter()
            .map(|l| l.uses.iter().map(|u| (u.edge, u.sense)).collect())
            .collect();
        // A use written again to the same bits, of an edge whose curve is the same bits,
        // keeps its certified bound: the gap is of the same curves. Only the gap this
        // writer searched (`PcurveOnSurface` by interval) is kept: an exact form's chart
        // bound (`QK3c`, the edge's own record carried over) is not that gap, and a
        // measured one would stand in for the certified search (`QK3d`).
        let before: Vec<Vec<Option<Bounded>>> = view
            .record()
            .loops
            .iter()
            .map(|l| {
                l.uses
                    .iter()
                    .map(|u| {
                        let b = u.bound.clone()?;
                        let Basis::Certified(Cert {
                            claim: Claim::PcurveOnSurface,
                            method: Method::Interval,
                            ..
                        }) = b.basis
                        else {
                            return None;
                        };
                        let Some(EdgeShape::Curve { curve, .. }) =
                            self.edge(u.edge).and_then(super::view::Edge::shape)
                        else {
                            return None;
                        };
                        Some((u.edge, curve.clone(), u.geom.clone(), b))
                    })
                    .collect()
            })
            .collect();
        let res = doc.resolution();
        let mut flags = Vec::with_capacity(loops.len());
        let mut alone = Vec::with_capacity(loops.len());
        for (lp, uses) in loops.iter().enumerate() {
            let mut l = self.loop_uses(&surface, lp, uses, res, &mut Mode::Project(within.mm()))?;
            flags.push(core::mem::take(&mut l.projected));
            alone.push(l);
        }
        let mut written = placed(&surface, alone)?;
        // A circle off the face by up to the reach: its closed form, for a wrapping seam.
        let near = |e: EdgeId, over: Extent1d| {
            let Some(EdgeShape::Curve { curve, .. }) =
                self.edge(e).and_then(super::view::Edge::shape)
            else {
                return None;
            };
            scx_surface::near_form(curve, &surface, over, within)
        };
        for (lp, i) in seam_pair(&surface, &mut written, &near) {
            if let Some(f) = flags.get_mut(lp).and_then(|f| f.get_mut(i)) {
                *f = true;
            }
        }
        let width = res.zone().mm() / 64.0;
        let mut out = Vec::new();
        let mut bounds: Vec<Vec<Option<Arc<Recorded>>>> = Vec::with_capacity(written.len());
        for ((l, flags), was) in written.iter().zip(&flags).zip(&before) {
            let mut lb = Vec::with_capacity(l.uses.len());
            for (i, (u, &projected)) in l.uses.iter().zip(flags).enumerate() {
                let (
                    true,
                    UseGeom::Pcurve {
                        curve: pc,
                        interval,
                    },
                ) = (projected, &u.geom)
                else {
                    lb.push(u.bound.clone());
                    continue;
                };
                let edge = u.edge;
                let Some(EdgeShape::Curve { curve, .. }) =
                    self.edge(edge).and_then(super::view::Edge::shape)
                else {
                    return Err(PcurveWriteError::Pending { edge });
                };
                if let Some(Some((e, c, g, b))) = was.get(i)
                    && *e == edge
                    && c == curve
                    && *g == u.geom
                {
                    lb.push(Some(Arc::clone(b)));
                    continue;
                }
                let gap = certified_gap(&surface, pc, curve, interval, width, budget, stop)
                    .map_err(|cause| PcurveWriteError::Gap { edge, cause })?;
                let bound = Length::from_mm(gap.upper());
                let acc = Accuracy::new(bound).ok_or(PcurveWriteError::Gap {
                    edge,
                    cause: GapError::NotFinite,
                })?;
                lb.push(Some(Arc::new(Recorded {
                    acc,
                    basis: Basis::Certified(Cert {
                        claim: Claim::PcurveOnSurface,
                        bound,
                        method: Method::Interval,
                        reads: Reads::NONE,
                    }),
                })));
                out.push(Projected { edge, gap });
            }
            bounds.push(lb);
        }
        self.edit_face(face, |rec| {
            for ((l, w), b) in rec.loops.iter_mut().zip(written).zip(bounds) {
                for ((u, w), b) in l.uses.iter_mut().zip(w.uses).zip(b) {
                    u.geom = w.geom;
                    u.bound = b;
                }
            }
        })
        .ok_or_else(|| Absent {
            entity: face.into(),
        })?;
        Ok(out)
    }

    /// Loop `lp`'s uses, and the centre of their starts in uv. A use with no exact pcurve
    /// is refused under [`Mode::Exact`]; under [`Mode::Project`] one whose curve stands
    /// within that distance (mm) of the surface is given its projection's, and marked;
    /// under [`Mode::Fit`] it is fitted, and its bound recorded on the use.
    fn loop_uses(
        &self,
        surface: &Surface,
        lp: usize,
        uses: &[(EdgeId, Sense)],
        res: Resolution,
        mode: &mut Mode<'_>,
    ) -> Result<ExactLoop, PcurveWriteError> {
        let mut items = Vec::with_capacity(uses.len());
        for &(edge, sense) in uses {
            items.push(self.item(surface, edge, sense, res, mode)?);
        }
        place_items(surface, lp, &items, res)
    }

    /// One use's edge, resolved: its raw pcurve or its pole, and its ends' budgets.
    fn item(
        &self,
        surface: &Surface,
        edge: EdgeId,
        sense: Sense,
        res: Resolution,
        mode: &mut Mode<'_>,
    ) -> Result<Item, PcurveWriteError> {
        let zone = res.zone().mm();
        let view = self.edge(edge).ok_or_else(|| Absent {
            entity: edge.into(),
        })?;
        let shape = view.shape().ok_or(PcurveWriteError::Pending { edge })?;
        let re = reach(view.accuracy(), zone);
        let start = match sense {
            Sense::Forward => view.start(),
            Sense::Reversed => view.end(),
        }
        .map(|v| (v.point(), reach(v.accuracy(), zone)));
        let given = match &*mode {
            Mode::Fit(f) => f
                .given
                .iter()
                .find(|g| g.edge == edge && g.sense == sense)
                .cloned(),
            _ => None,
        };
        let kind = match shape {
            EdgeShape::Curve { curve, interval } => {
                let interval = *interval;
                // The pin's glue keeps a NURBS curve's recorded trim curve on a NURBS face
                // (`glue_edges_general`); it drops the curve onto the surface (`pcurve_of`'s
                // iso line) only where it builds one anew.
                let kept = match (&given, curve, surface) {
                    (Some(g), Curve::Nurbs(_), Surface::Nurbs(_)) => Some(g),
                    _ => None,
                };
                let (pc, projected, bound, proof) = if let Some(g) = kept {
                    let bound = given_bound(g, surface, curve, interval, zone, re)?;
                    (g.pcurve.clone(), false, bound, None)
                } else {
                    let exact = pcurve_standing(curve, surface, interval, res);
                    match (exact, mode) {
                        // An exact form of a curve recorded off the true intersection: its gap
                        // is the chart's of the curve's distance from the surface (QK3c).
                        (Ok((pc, standing)), mode) => {
                            let bound = view.accuracy().and_then(|r| on_chart_of(surface, r));
                            // A curve proved near the surface: its exact form's gap is the
                            // chart's of that distance. A recorded edge's use has its bound.
                            let proof = bound
                                .is_none()
                                .then(|| mode.near())
                                .into_iter()
                                .flatten()
                                .find_map(|n| n.bound_for(curve, &interval, surface))
                                .and_then(|off| chart_gap(surface, off));
                            // A form the curve stands off says by how much, inside the
                            // resolution too (01 §2.1): the volume is closed across it.
                            let bound = match standing {
                                Standing::Near if bound.is_none() => {
                                    let gap = match proof {
                                        Some(gap) => gap,
                                        None => standing_off(
                                            edge, surface, &pc, curve, interval, zone, re,
                                        )?,
                                    };
                                    certified(gap)
                                }
                                // On it at the samples: a spline may leave it between them.
                                Standing::Exact if bound.is_none() && proof.is_none() => {
                                    between_bound(edge, surface, &pc, curve, interval, zone, re)?
                                }
                                _ => bound,
                            };
                            (pc, false, bound, proof)
                        }
                        (
                            Err(
                                PcurveError::NoClosedForm { .. }
                                | PcurveError::Inexact { .. }
                                | PcurveError::NotOnSurface { .. }
                                | PcurveError::CrossesPole { .. },
                            ),
                            Mode::Project(within),
                        ) => {
                            let within = Length::from_mm(*within);
                            let pc = pcurve_of_projection(curve, surface, interval, res, within)
                                .map_err(|cause| refusal(edge, cause, re))?;
                            (pc, true, None, None)
                        }
                        (Err(cause), Mode::Fit(fitter)) => {
                            // Only what the exact writer would call `NeedsFit` is fitted.
                            let PcurveWriteError::NeedsFit { .. } = refusal(edge, cause, re) else {
                                return Err(refusal(edge, cause, re));
                            };
                            if let Some(g) = given {
                                let bound = given_bound(&g, surface, curve, interval, zone, re)?;
                                (g.pcurve, false, bound, None)
                            } else {
                                let rec = view.accuracy().map(|r| r.acc.length().mm());
                                let target = Target { zone, re, rec };
                                // A curve off the surface: its projection's exact form
                                // first (PF46).
                                let off = matches!(cause, PcurveError::NotOnSurface { .. });
                                let exact = off
                                    .then(|| {
                                        fitter
                                            .projected(edge, curve, surface, interval, res, target)
                                    })
                                    .flatten();
                                let f = match exact {
                                    Some(found) => found,
                                    None => {
                                        fitter.fit(edge, curve, surface, interval, res, target)?
                                    }
                                };
                                (f.pc, false, f.recorded, f.proof)
                            }
                        }
                        (Err(cause), _) => return Err(refusal(edge, cause, re)),
                    }
                };
                Kind::Curve {
                    pc,
                    interval,
                    projected,
                    bound,
                    proof,
                }
            }
            EdgeShape::Collapsed => {
                let pole = start.and_then(|(p, rv)| {
                    poles(surface)
                        .into_iter()
                        .flatten()
                        .any(|pole| (pole.point - p).length() <= zone + re + rv)
                        .then_some(ParamAxis::U)
                });
                match given {
                    Some(g) if pole.is_none() => Kind::Curve {
                        pc: g.pcurve,
                        interval: g.interval,
                        projected: false,
                        bound: g.bound,
                        proof: None,
                    },
                    _ => Kind::Collapsed {
                        pole: pole.or_else(|| match (surface, start) {
                            (Surface::Nurbs(n), Some((p, rv))) => net_pole(n, p, zone + re + rv),
                            _ => None,
                        }),
                    },
                }
            }
        };
        Ok(Item::new(&view, sense, kind, zone))
    }
}

/// Whether the exact pcurve of `curve` over `interval` on `surface` turns further round a
/// closed direction than a body's check follows: its samples would jump a period
/// ([`GeometryCause::PeriodJump`](crate::GeometryCause::PeriodJump)), so no edge of a body
/// may run along all of it. A thread's crest cut by the rod's seam once a turn is such a
/// curve when its pieces would run on into one edge; a caller joining edges asks this of the
/// joined curve first and keeps the pieces. `false` where `curve` has no exact pcurve there,
/// which the writer then refuses on its own.
#[must_use]
pub fn turns_past_check(
    surface: &Surface,
    curve: &Curve,
    interval: Extent1d,
    res: Resolution,
) -> bool {
    let domain = surface.domain();
    if domain.u.period().is_none() && domain.v.period().is_none() {
        return false;
    }
    pcurve_standing(curve, surface, interval, res).is_ok_and(|(pc, _)| jumps(domain, &pc, interval))
}

/// A recorded accuracy's reach: `zone`, or the record where it is past that.
fn reach(r: Option<&Recorded>, zone: f64) -> f64 {
    r.map_or(zone, |r| r.acc.length().mm().max(zone))
}

/// [`Draft::loop_uses`]' placing: the uses `items` of loop `lp` placed in uv, each pcurve
/// shifted by whole periods to start where the one before ends.
fn place_items(
    surface: &Surface,
    lp: usize,
    items: &[Item],
    res: Resolution,
) -> Result<ExactLoop, PcurveWriteError> {
    let zone = res.zone().mm();
    let domain = surface.domain();
    let periods = [domain.u.period(), domain.v.period()];
    let n = items.len();
    let first = items
        .iter()
        .position(|i| matches!(i.kind, Kind::Curve { .. }))
        .ok_or(PcurveWriteError::NoCurveUse { lp })?;
    let mut placed: Vec<Option<(UseGeom, [Point2; 2])>> = vec![None; n];
    // Where the loop stands, the budget of the end that stands there, and the last
    // pcurve's middle (which side of a pole the face lies on).
    let mut at: Option<(Point2, f64)> = None;
    let mut side = Point2::ORIGIN;
    for j in 0..n {
        let k = (first + j) % n;
        let Some(item) = items.get(k) else { continue };
        let geom = match &item.kind {
            Kind::Curve { pc, interval, .. } => {
                let mut pc = pc.clone();
                let [start, _] = use_ends(&pc, *interval, item.sense);
                if let Some((end, budget)) = at {
                    let m = whole(end - start, periods);
                    if m != [0.0, 0.0] {
                        pc = shifted(&pc, m, periods)
                            .ok_or(PcurveWriteError::NeedsFit { edge: item.edge })?;
                    }
                    let [start, _] = use_ends(&pc, *interval, item.sense);
                    joint(surface, end, start, budget + item.start_budget, lp, k)?;
                }
                let ends = use_ends(&pc, *interval, item.sense);
                side = pc.point(0.5 * (interval.min() + interval.max()));
                at = Some((ends[1], item.end_budget));
                (
                    UseGeom::Pcurve {
                        curve: pc,
                        interval: *interval,
                    },
                    ends,
                )
            }
            Kind::Collapsed { pole } => {
                let Some((start, _)) = at else {
                    return Err(PcurveWriteError::NoCurveUse { lp });
                };
                // A run of collapsed uses (a pole met twice, as where a face's seam
                // crosses its pole) shares the turn to the next placed or curve use
                // evenly: each use of the run its part, the last ending at the target.
                let mut run = 1_u32;
                let mut next = (k + 1) % n;
                let target = loop {
                    match (items.get(next).map(|i| &i.kind), placed.get(next)) {
                        (_, Some(Some((_, [s, _])))) => break *s,
                        (Some(Kind::Curve { pc, interval, .. }), _) => {
                            let nx = items.get(next).map_or(Sense::Forward, |i| i.sense);
                            break use_ends(pc, *interval, nx)[0];
                        }
                        (Some(Kind::Collapsed { .. }), _) if (run as usize) < n => {
                            run += 1;
                            next = (next + 1) % n;
                        }
                        _ => return Err(PcurveWriteError::CollapsedRun { lp, at: next }),
                    }
                };
                // The loop then stands at this use's end, with its budget, as `finish`
                // measures the next joint.
                // Which side of the pole's line the face is on, against the `v` the loop
                // arrives at: the pole's own, or a period from it where `v` is periodic (a
                // horn torus's). Along `v` (a net's pole at a side of `u`) the left is the
                // other side.
                let turn = match (pole, periods) {
                    (Some(ParamAxis::U), [Some(period), _]) => {
                        let sign = if side.y < start.y { -1.0 } else { 1.0 };
                        let du = toward(target.x - start.x, period, sign) / f64::from(run);
                        Some(Vec2::new(du, 0.0))
                    }
                    (Some(ParamAxis::V), [_, Some(period)]) => {
                        let sign = if side.x < start.x { 1.0 } else { -1.0 };
                        let dv = toward(target.y - start.y, period, sign) / f64::from(run);
                        Some(Vec2::new(0.0, dv))
                    }
                    _ => None,
                };
                if let Some(turn) = turn {
                    let end = start + turn;
                    at = Some((end, item.end_budget));
                    (
                        pole_segment(start, end, item.sense, item.edge)?,
                        [start, end],
                    )
                } else {
                    at = Some((start, item.end_budget));
                    (UseGeom::Point(start), [start, start])
                }
            }
        };
        if let Some(slot) = placed.get_mut(k) {
            *slot = Some(geom);
        }
    }
    // The loop closes: the last end back at the first start, within no whole period.
    let first_start = placed
        .get(first)
        .and_then(|p| p.as_ref())
        .map(|(_, [s, _])| *s);
    if let (Some((mut end, budget)), Some(start)) = (at, first_start) {
        let w = whole(end - start, periods);
        if w != [0.0, 0.0] {
            end = unturned(items, &mut placed, first, w, periods)
                .ok_or(PcurveWriteError::Winds { lp })??;
        }
        let b = items.get(first).map_or(zone, |i| i.start_budget);
        joint(surface, end, start, budget + b, lp, first)?;
    }
    if matches!(surface, Surface::Nurbs(_)) && periods != [None, None] {
        let ends: Vec<Point2> = placed.iter().flatten().flat_map(|(_, e)| *e).collect();
        let m = onto_own_copy(&domain, &ends);
        if m != [0.0, 0.0] {
            for (item, (geom, ends)) in items.iter().zip(placed.iter_mut().flatten()) {
                *geom = moved(geom, m, periods)
                    .ok_or(PcurveWriteError::NeedsFit { edge: item.edge })?;
                let d = Vec2::new(
                    m[0] * periods[0].unwrap_or(0.0),
                    m[1] * periods[1].unwrap_or(0.0),
                );
                *ends = ends.map(|e| e + d);
            }
        }
    }
    let mut sum = Vec2::ZERO;
    let mut out = Vec::with_capacity(n);
    let mut projected = Vec::with_capacity(n);
    let mut proofs = Vec::with_capacity(n);
    for (item, p) in items.iter().zip(placed) {
        let Some((geom, [s, _])) = p else { continue };
        sum += Vec2::new(s.x, s.y);
        let mut u = EdgeUse::new(item.edge, item.sense, geom);
        if let Kind::Curve { bound, .. } = &item.kind {
            u.bound.clone_from(bound);
        }
        out.push(u);
        projected.push(matches!(
            item.kind,
            Kind::Curve {
                projected: true,
                ..
            }
        ));
        proofs.push(match item.kind {
            Kind::Curve { proof, .. } => proof,
            Kind::Collapsed { .. } => None,
        });
    }
    let centre = Point2::new(sum.x / n as f64, sum.y / n as f64);
    Ok(ExactLoop {
        record: LoopRecord::new(out),
        centre,
        projected,
        proofs,
    })
}

/// The uses [`Draft::exact_loops_kept`] resolved on one face, by edge and whether forward.
#[derive(Debug, Default)]
pub struct KeptUses {
    items: BTreeMap<(EdgeId, bool), Item>,
}

impl KeptUses {
    /// None kept.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Takes out what is kept of `edge`'s uses: its curve, interval or ends changed.
    #[must_use]
    pub fn take(&mut self, edge: EdgeId) -> Self {
        Self {
            items: [true, false]
                .into_iter()
                .filter_map(|forward| self.items.remove_entry(&(edge, forward)))
                .collect(),
        }
    }

    /// Keeps `uses` again, in place of what is kept of those uses now: the change they were
    /// taken out for was undone.
    pub fn put_back(&mut self, uses: Self) {
        self.items.extend(uses.items);
    }
}

/// A use as the writer resolved it.
#[derive(Debug, Clone)]
struct Item {
    edge: EdgeId,
    sense: Sense,
    kind: Kind,
    /// The 3-D budget of the use's start and of its end: its own reach (the zone, or a
    /// fitted bound past it), its edge's and its vertex's.
    start_budget: f64,
    end_budget: f64,
}

impl Item {
    /// `edge`'s use in `sense` resolved to `kind`, with its ends' budgets.
    fn new(
        edge: &crate::view::Edge<'_, crate::view::Drafting<'_>>,
        sense: Sense,
        kind: Kind,
        zone: f64,
    ) -> Self {
        let own = match &kind {
            Kind::Curve { bound, .. } => reach(bound.as_deref(), zone),
            Kind::Collapsed { .. } => zone,
        } + reach(edge.accuracy(), zone);
        let budget = |v: Option<crate::view::Vertex<'_, crate::view::Drafting<'_>>>| {
            own + v.map_or(0.0, |v| reach(v.accuracy(), zone))
        };
        let (start, end) = match sense {
            Sense::Forward => (edge.start(), edge.end()),
            Sense::Reversed => (edge.end(), edge.start()),
        };
        Self {
            edge: edge.id(),
            sense,
            kind,
            start_budget: budget(start),
            end_budget: budget(end),
        }
    }
}

#[derive(Debug, Clone)]
enum Kind {
    /// An edge with a curve: its pcurve as `pcurve_of` gives it, in the base window, or
    /// (`projected`) as `pcurve_of_projection` does, or as the fitting writer fitted it,
    /// with the `bound` it records on the use, and the gap the writer proved of `pc`
    /// ([`UseProof`]) where it proved one.
    Curve {
        pc: Curve2,
        interval: Extent1d,
        projected: bool,
        bound: Option<Arc<Recorded>>,
        proof: Option<Length>,
    },
    /// A collapsed edge; `pole` is the axis the pole's line runs along in uv, when its
    /// vertex is a pole of the surface.
    Collapsed { pole: Option<ParamAxis> },
}

/// The writer's refusal for a pcurve cause on `edge`, whose reach is `re`: a curve near
/// the surface (within `re`) with no exact pcurve needs a fitted one; one farther leaves it.
fn refusal(edge: EdgeId, cause: PcurveError, re: f64) -> PcurveWriteError {
    match cause {
        PcurveError::NoClosedForm { .. } | PcurveError::Inexact { .. } => {
            PcurveWriteError::NeedsFit { edge }
        }
        PcurveError::NotOnSurface { miss, .. } if miss <= re => PcurveWriteError::NeedsFit { edge },
        PcurveError::NotOnSurface { at, miss } => PcurveWriteError::OffSurface { edge, at, miss },
        PcurveError::CrossesPole { at } => PcurveWriteError::CrossesPole { edge, at },
        cause => PcurveWriteError::Pcurve { edge, cause },
    }
}

/// The certified gap of a projected pcurve from its edge's curve, to `width`; a search
/// ended by the budget or the precision floor gives the bracket it reached, which is still
/// certified, while a stop or a bracket with no finite upper end is the error.
fn certified_gap(
    surface: &Surface,
    pc: &Curve2,
    curve: &Curve,
    over: &Extent1d,
    width: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Bracket, GapError> {
    match pcurve_edge_gap(surface, pc, curve, over, Aim::Width(width), budget, stop) {
        Err(GapError::Undecided {
            reached,
            why: Short::Exhausted(_) | Short::Precision,
        }) if reached.upper().is_finite() => Ok(reached),
        r => r,
    }
}

/// How far a pcurve's edge curve stands off it over the whole use, certified, where that is
/// more than rounding ([`Standing::Near`]). A line or conic on an analytic surface is
/// searched to a thousandth of the zone; with a spline in it the gap is only proved within
/// the zone, which costs a fraction of that and is all the check asks; one not proved there
/// is searched to a sixty-fourth of the zone. The answer is the bracket's upper end.
///
/// # Errors
///
/// [`PcurveWriteError::PastReach`] for a gap past the edge's reach `re`, or whose search ended
/// before either answer, and
/// [`PcurveWriteError::Gap`] for one with no bound.
fn standing_off(
    edge: EdgeId,
    surface: &Surface,
    pc: &Curve2,
    curve: &Curve,
    interval: Extent1d,
    zone: f64,
    re: f64,
) -> Result<Length, PcurveWriteError> {
    let work = gap_work(pc, curve);
    let spline = matches!(curve, Curve::Nurbs(_))
        || matches!(surface, Surface::Nurbs(_) | Surface::Procedural(_));
    let search = |aim| {
        let (mut budget, stop) = (Budget::new(work), Stop::new());
        match pcurve_edge_gap(surface, pc, curve, &interval, aim, &mut budget, &stop) {
            Ok(gap) | Err(GapError::Undecided { reached: gap, .. }) => Ok(gap),
            Err(cause) => Err(PcurveWriteError::Gap { edge, cause }),
        }
    };
    let fine = zone / 64.0;
    // A surface held by its definition is read through its net, so no bracket of its gap is
    // narrower than the net's recorded bound on either side. Where that is past the width asked
    // for, no less is asked, and only a gap proved within the reach is taken: the wider bracket
    // lets nothing further off through.
    if let Surface::Procedural(p) = surface
        && p.exact_net().is_none()
        && 2.0 * p.bound() > fine
    {
        let (width, reach) = (fine + 2.0 * p.bound(), zone.max(re));
        let mut gap = search(Aim::Decide {
            allowance: zone,
            width,
        })?;
        if gap.upper() > reach && gap.lower() <= reach && gap.width() > width {
            gap = search(Aim::Width(width))?;
        }
        return if gap.upper() <= reach {
            Ok(Length::from_mm(gap.upper()))
        } else {
            Err(PcurveWriteError::PastReach { edge, gap })
        };
    }
    let mut gap = search(if spline {
        Aim::Against(zone)
    } else {
        Aim::Width(zone / 1024.0)
    })?;
    if spline && gap.upper() > zone && gap.lower() <= re {
        gap = search(Aim::Width(fine))?;
    }
    if gap.upper() <= zone || (gap.lower() <= re && gap.width() <= fine) {
        Ok(Length::from_mm(gap.upper()))
    } else {
        Err(PcurveWriteError::PastReach { edge, gap })
    }
}

/// The points a use's gap search evaluates at most.
fn gap_work(pc: &Curve2, curve: &Curve) -> u64 {
    /// Points evaluated at most, besides `PER_KNOT`. Over the corpora the median search takes
    /// 29 and the longest 1028, a spline's as well: its spans are bounded in closed form. A
    /// search that runs out gives no bound.
    const WORK: u64 = 4096;
    /// And as many for each knot of the edge and its pcurve: a search reads every span (four
    /// points, or one closed bound) before it can bound anything, and a traced edge may have
    /// tens of thousands.
    const PER_KNOT: u64 = 8;
    let knots = match curve {
        Curve::Nurbs(n) => n.knots().len(),
        _ => 0,
    } + match pc {
        Curve2::Nurbs(n) => n.knots().len(),
        _ => 0,
    };
    WORK.saturating_add(PER_KNOT.saturating_mul(knots as u64))
}

/// How a spline edge stands to a pcurve that meets it to rounding at
/// the samples of [`Standing::Exact`], between them ([`between_samples`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Between {
    /// Within a thousandth of the zone of it everywhere, the width a line or conic's own gap
    /// is searched to.
    Exact,
    /// Proved within this distance of it.
    Within(Length),
    /// Proved farther from it than the reach at some point.
    Off(Bracket),
    /// Neither: the search ended first.
    Undecided,
    /// Not looked at here: a line or a conic, which the writer's own rule bounds where it
    /// makes the form (the module's sinusoidal miss on an analytic surface, the certified iso
    /// of a NURBS face's conic row). It proves nothing by itself.
    NotHere,
}

/// Whether `curve` stays within `reach` of `pc`'s image on `surface` over all of `over`,
/// for a pcurve found on it at samples alone (research 91, row 1). Nine samples say nothing
/// of a spline between them, which has as many freedoms as control points. A spline on a
/// plane is bounded by its control points, on any other surface, a NURBS or procedural one
/// too, by [`pcurve_edge_gap`]. A curve that is no spline is [`Between::NotHere`].
#[must_use]
pub fn between_samples(
    surface: &Surface,
    pc: &Curve2,
    curve: &Curve,
    over: Extent1d,
    zone: Length,
    reach: Length,
) -> Between {
    if !matches!(curve, Curve::Nurbs(_)) {
        return Between::NotHere;
    }
    let (zone, reach) = (zone.mm(), reach.mm());
    let fine = zone / 1024.0;
    let judge = |upper: f64| {
        if upper <= fine {
            Some(Between::Exact)
        } else if upper <= reach {
            Some(Between::Within(Length::from_mm(upper)))
        } else {
            None
        }
    };
    if let Surface::Plane(plane) = surface
        && let Some(found) = spline_off_plane(curve, pc, plane, over).and_then(|d| judge(d.mm()))
    {
        return found;
    }
    let search = |aim| {
        let (mut budget, stop) = (Budget::new(gap_work(pc, curve)), Stop::new());
        match pcurve_edge_gap(surface, pc, curve, &over, aim, &mut budget, &stop) {
            Ok(gap) | Err(GapError::Undecided { reached: gap, .. }) => Some(gap),
            Err(_) => None,
        }
    };
    let width = zone / 64.0;
    let mut gap = search(Aim::Decide {
        allowance: fine,
        width,
    });
    // a search that finds it past the fine distance ends there, its upper end anywhere
    if gap.is_some_and(|g| g.lower() > fine && g.lower() <= reach && g.upper() > reach) {
        gap = search(Aim::Decide {
            allowance: reach,
            width,
        })
        .or(gap);
    }
    match gap {
        Some(gap) => match judge(gap.upper()) {
            Some(found) => found,
            None if gap.lower() > reach => Between::Off(gap),
            None => Between::Undecided,
        },
        None => Between::Undecided,
    }
}

/// The record of a use whose curve is on its pcurve at the samples ([`between_samples`]).
///
/// # Errors
///
/// [`PcurveWriteError::PastReach`] for a curve proved past the edge's reach `re` between them.
fn between_bound(
    edge: EdgeId,
    surface: &Surface,
    pc: &Curve2,
    curve: &Curve,
    interval: Extent1d,
    zone: f64,
    re: f64,
) -> Result<Option<Arc<Recorded>>, PcurveWriteError> {
    let [zone, reach] = [zone, re].map(Length::from_mm);
    match between_samples(surface, pc, curve, interval, zone, reach) {
        // a line or conic's form is bounded where it was made
        Between::Exact | Between::NotHere => Ok(None),
        Between::Within(gap) => Ok(certified(gap)),
        Between::Off(gap) => Err(PcurveWriteError::PastReach { edge, gap }),
        Between::Undecided => Ok(undecided(reach)),
    }
}

/// The record of a use whose curve was seen within `reach` of its pcurve at samples and
/// proved neither there nor off it between them ([`Between::Undecided`]).
#[must_use]
pub fn undecided(reach: Length) -> Option<Arc<Recorded>> {
    let basis = Basis::Sampled {
        owed: Owed::CurveOnSurface,
    };
    Accuracy::new(reach).map(|acc| Arc::new(Recorded { acc, basis }))
}

/// A use's record of a certified gap.
fn certified(gap: Length) -> Option<Arc<Recorded>> {
    let cert = crate::use_proof::certificate(gap);
    Accuracy::new(cert.bound).map(|acc| {
        Arc::new(Recorded {
            acc,
            basis: Basis::Certified(cert),
        })
    })
}

/// The record of a given pcurve of a curve edge: its own, or where it has none and the curve
/// stands off it by more than rounding, its gap ([`standing_off`]). An edge recorded on one
/// of its faces only leaks more volume than one recorded on neither.
///
/// A given pcurve is the face's own trim, read as the file has it. The pin keeps it unmeasured
/// and holds the edge to its tube: every point of the curve within the edge's tolerance plus
/// the face's (its validity doc section 5.2, Edge test 13). So its reach here is the edge's
/// `re` plus the face's, the zone: a trim whose image stands off the curve past the edge's own
/// reach but inside that tube is taken, with its certified gap as its bound.
fn given_bound(
    g: &Given,
    surface: &Surface,
    curve: &Curve,
    interval: Extent1d,
    zone: f64,
    re: f64,
) -> Result<Option<Arc<Recorded>>, PcurveWriteError> {
    if g.bound.is_some() {
        return Ok(g.bound.clone());
    }
    let tube = re + zone;
    match standing_of(&g.pcurve, curve, surface, interval) {
        Standing::Exact => between_bound(g.edge, surface, &g.pcurve, curve, interval, zone, tube),
        Standing::Near => {
            standing_off(g.edge, surface, &g.pcurve, curve, interval, zone, tube).map(certified)
        }
    }
}

/// The largest gap `|S(p(t)) - C(t)|` that [`pcurve_of`]'s pcurve leaves on `surface` for a
/// curve standing at most `off` from it (`QK3c`), or `None` for a surface with no such rule.
/// Its forms are the surface's nearest-point projection (a plane's orthogonal one, a
/// cylinder's, sphere's or torus's radial one), whose gap is the curve's distance from the
/// surface, except a cone's, whose ruling and chart keep the height and so miss along the
/// parallel, `off / cos` of the half-angle (`pcurve_of_projection` gives the same account).
#[must_use]
pub fn chart_gap(surface: &Surface, off: Length) -> Option<Length> {
    let factor = match surface {
        Surface::Plane(_) | Surface::Cylinder(_) | Surface::Sphere(_) | Surface::Torus(_) => 1.0,
        Surface::Cone(c) => scx_num::fmath::hypot(1.0, c.slope()),
        _ => return None,
    };
    Some(Length::from_mm(off.mm() * factor))
}

/// The bound of an exact form's pcurve of an edge recorded as `edge` (`QK3c`): the edge's
/// accuracy through [`chart_gap`], on the edge's own basis (a certified curve gives a
/// certified [`Claim::PcurveOnSurface`] by the same method, reading the whole body); `None` where the
/// surface has no rule.
fn on_chart_of(surface: &Surface, edge: &Recorded) -> Option<Arc<Recorded>> {
    let bound = chart_gap(surface, edge.acc.length())?;
    let with = |c: Cert| Cert {
        claim: Claim::PcurveOnSurface,
        bound: chart_gap(surface, c.bound).unwrap_or(bound),
        method: c.method,
        reads: Reads::NONE,
    };
    let basis = match edge.basis {
        Basis::Certified(c) => Basis::Certified(with(c)),
        Basis::Unproven(c) => Basis::Unproven(with(c)),
        b => b,
    };
    Some(Arc::new(Recorded {
        acc: Accuracy::new(bound)?,
        basis,
    }))
}

/// A use's edge, the edge's curve, the use's geometry and its certified bound, as a face
/// was last written: a rewrite to the same bits keeps the bound.
type Bounded = (EdgeId, Curve, UseGeom, Arc<Recorded>);

/// A use [`Draft::write_pcurves_projecting`] gave its curve's projection, with the
/// certified gap its pcurve's image leaves from the curve (mm); its upper end is the use's
/// recorded bound.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Projected {
    /// The use's edge.
    pub edge: EdgeId,
    /// The gap's certified bracket.
    pub gap: Bracket,
}

/// The surface's poles: a sphere's two, a cone's apex, a horn torus's touch on its axis.
fn poles(surface: &Surface) -> [Option<Pole>; 2] {
    match surface {
        Surface::Sphere(s) => s.poles().map(Some),
        Surface::Cone(c) => [Some(c.pole()), None],
        Surface::Torus(t) => [t.pole(), None],
        _ => [None, None],
    }
}

/// The axis along which a side of the net `n` is the one point `p` within `reach` (mm), where
/// the net has its period along that axis: the pole of a turned net. A side is the control
/// line at a clamped end of the knots, and lies in the hull of its control points. A net with
/// no period has none here: its loop does not say how far round the pole it goes.
fn net_pole(n: &NurbsSurface<3>, p: Point3, reach: f64) -> Option<ParamAxis> {
    let net = n.points();
    let at = |i: usize, j: usize| {
        net.get(i, j)
            .is_some_and(|&[x, y, z]| (Point3::new(x, y, z) - p).length() <= reach)
    };
    let (rows, cols) = (net.nrows(), net.ncols());
    [ParamAxis::U, ParamAxis::V].into_iter().find(|&along| {
        let across = match along {
            ParamAxis::U => ParamAxis::V,
            ParamAxis::V => ParamAxis::U,
        };
        n.period(along).is_some()
            && n.knot_vector(across).is_clamped()
            && match along {
                ParamAxis::U => [0, cols - 1].iter().any(|&j| (0..rows).all(|i| at(i, j))),
                ParamAxis::V => [0, rows - 1].iter().any(|&i| (0..cols).all(|j| at(i, j))),
            }
    })
}

/// Where a use in `sense` over `interval` of `pc` starts and ends.
pub(crate) fn use_ends(pc: &Curve2, interval: Extent1d, sense: Sense) -> [Point2; 2] {
    let (a, b) = (pc.point(interval.min()), pc.point(interval.max()));
    match sense {
        Sense::Forward => [a, b],
        Sense::Reversed => [b, a],
    }
}

/// Where `pc` stands across direction `d` (`0` for `u`), if it is an iso line there: a
/// [`Line2`] whose direction has no `d` component, or an [`AngleLine2`] of no rate whose
/// angle runs along the other direction (a cylinder's ruling, a sphere's or torus's
/// meridian, a torus's parallel).
fn iso_at(pc: &Curve2, d: usize) -> Option<f64> {
    match pc {
        Curve2::Line(l) => {
            let (o, v) = (l.origin(), l.direction());
            let (c, across) = if d == 0 { (o.x, v.x) } else { (o.y, v.y) };
            (across == 0.0).then_some(c)
        }
        Curve2::AngleLine(a) => {
            let along = if d == 0 { AngleAxis::V } else { AngleAxis::U };
            (a.axis() == along && a.rate() == 0.0).then_some(a.other())
        }
        _ => None,
    }
}

/// The iso line `pc` ([`iso_at`] in `d`) put at `to` across `d`, the rest of it as it was.
fn iso_moved(pc: &Curve2, d: usize, to: f64) -> Option<Curve2> {
    iso_at(pc, d)?;
    match pc {
        Curve2::Line(l) => {
            let o = l.origin();
            let o = if d == 0 {
                Point2::new(to, o.y)
            } else {
                Point2::new(o.x, to)
            };
            Line2::new(o, l.direction()).ok().map(Curve2::Line)
        }
        Curve2::AngleLine(a) => {
            AngleLine2::new(a.arcs(), a.axis(), a.start(), a.sense(), to, a.rate())
                .ok()
                .map(Curve2::AngleLine)
        }
        _ => None,
    }
}

/// A seam written as one iso line pair, where the face's uses would span more than a
/// period across it. A face that turns once round a closed direction meets itself along a
/// seam edge, used twice, once each way; where its pcurves are not iso lines across that
/// direction a period apart, or not where the uses joining them stand, the face spans more
/// than a turn and the body's check refuses it. A use of the pair that is not an iso line
/// ([`iso_at`]: constant there) is given `near`'s closed form of its edge, when that is
/// one: a circle standing off the face by up to the projection's reach is a meridian or
/// parallel (scx-surface `near_form`) where its exact pcurve went through the chart. The
/// pair is put at `c` and `c` plus the whole periods between them, `c` the mean, over both
/// uses, of where the uses before and after each one meet it; then each use joining the
/// pair that runs along the direction (a parallel, a cap's circle: [`along_to`], after
/// `near` as for the pair) is turned along it to meet the pair where it now stands, so no
/// row of the face is wider than the period by its ends' mismatch. Gives the changed uses
/// as (loop, use), for their gaps to be certified as a projection's are (75 §13.81b).
///
/// Only a face whose loops span more than a period there (`check::past_a_period`, on the
/// check's own samples) is changed: no other can cover a place twice. One that does span more
/// may still cover each place once, where the pair wiggles alike a period apart; it is put on
/// iso lines all the same, the simpler form of the same seam.
fn seam_pair(
    surface: &Surface,
    loops: &mut [LoopRecord],
    near: &dyn Fn(EdgeId, Extent1d) -> Option<Curve2>,
) -> Vec<(usize, usize)> {
    let domain = surface.domain();
    let periods = [domain.u.period(), domain.v.period()];
    let mut moved = Vec::new();
    // No edge used twice, once each way, in one loop: no seam, nothing to change, and the
    // check's samples are not taken.
    let seamed = loops.iter().any(|l| {
        l.uses.iter().enumerate().any(|(i, a)| {
            l.uses
                .iter()
                .skip(i + 1)
                .any(|b| b.edge == a.edge && b.sense != a.sense)
        })
    });
    if !seamed || periods.iter().all(Option::is_none) {
        return moved;
    }
    // Taken again only after a change.
    let mut past: Option<[bool; 2]> = None;
    // A direction's change can widen the other (its uses along that one turned), so the
    // directions are taken again while one still wraps, at most twice round.
    for (d, period) in periods.iter().enumerate().cycle().take(4) {
        let Some(period) = *period else { continue };
        let at = |p: Point2| if d == 0 { p.x } else { p.y };
        let ends = |u: &EdgeUse| match &u.geom {
            UseGeom::Point(p) => [*p, *p],
            UseGeom::Pcurve { curve, interval } => use_ends(curve, *interval, u.sense),
        };
        let w = *past.get_or_insert_with(|| crate::check::past_a_period(domain, loops));
        if !w.get(d).copied().unwrap_or(false) {
            continue;
        }
        past = None;
        // A use's pcurve, or `near`'s closed form of its edge lifted to where it stands.
        let refit = |u: &EdgeUse| -> Option<Curve2> {
            let UseGeom::Pcurve { curve, interval } = &u.geom else {
                return None;
            };
            let n = near(u.edge, *interval)?;
            let gap = curve.point(interval.min()) - n.point(interval.min());
            shifted(&n, whole(gap, periods), periods)
        };
        let iso = |u: &EdgeUse| -> Option<(f64, Option<Curve2>)> {
            let UseGeom::Pcurve { curve, .. } = &u.geom else {
                return None;
            };
            if let Some(c) = iso_at(curve, d) {
                return Some((c, None));
            }
            let n = refit(u)?;
            iso_at(&n, d).map(|c| (c, Some(n)))
        };
        // The seam pairs: (loop, use) of each of an edge's two uses, both iso.
        let mut pairs = Vec::new();
        for (lp, l) in loops.iter().enumerate() {
            for (i, a) in l.uses.iter().enumerate() {
                let Some(ia) = iso(a) else { continue };
                for (j, b) in l.uses.iter().enumerate().skip(i + 1) {
                    if b.edge == a.edge
                        && b.sense != a.sense
                        && let Some(ib) = iso(b)
                    {
                        pairs.push((lp, (i, ia.clone()), (j, ib)));
                    }
                }
            }
        }
        for (lp, (i, (ci, ni)), (j, (cj, nj))) in pairs {
            let Some(l) = loops.get_mut(lp) else { continue };
            let n = l.uses.len();
            let met = |l: &LoopRecord, k: usize, c: f64| {
                let before = l.uses.get((k + n - 1) % n).map_or(c, |u| at(ends(u)[1]));
                let after = l.uses.get((k + 1) % n).map_or(c, |u| at(ends(u)[0]));
                let near = |x: f64| x - (((x - c) / period).round() * period);
                0.5 * (near(before) + near(after))
            };
            let k = ((cj - ci) / period).round() * period;
            let c = 0.5 * (met(l, i, ci) + met(l, j, cj) - k);
            for (idx, to, form) in [(i, c, ni), (j, c + k, nj)] {
                let Some(UseGeom::Pcurve { curve, .. }) = l.uses.get_mut(idx).map(|u| &mut u.geom)
                else {
                    continue;
                };
                if let Some(form) = form {
                    *curve = form;
                }
                if let Some(m) = iso_moved(curve, d, to) {
                    *curve = m;
                }
                moved.push((lp, idx));
                // The uses before and after, turned along `d` to meet it at `to`.
                for (nb, end) in [((idx + n - 1) % n, 1), ((idx + 1) % n, 0)] {
                    let Some(u) = l.uses.get(nb).cloned() else {
                        continue;
                    };
                    let UseGeom::Pcurve {
                        curve: pc,
                        interval,
                    } = &u.geom
                    else {
                        continue;
                    };
                    let t = match (end, u.sense) {
                        (1, Sense::Forward) | (0, Sense::Reversed) => interval.max(),
                        _ => interval.min(),
                    };
                    let here = at(pc.point(t));
                    let goal = to + ((here - to) / period).round() * period;
                    if here == goal {
                        continue;
                    }
                    let turned =
                        along_to(pc, d, t, goal).or_else(|| along_to(&refit(&u)?, d, t, goal));
                    if let (Some(turned), Some(u)) = (turned, l.uses.get_mut(nb)) {
                        u.geom = UseGeom::Pcurve {
                            curve: turned,
                            interval: *interval,
                        };
                        moved.push((lp, nb));
                    }
                }
            }
        }
    }
    moved.sort_unstable();
    moved.dedup();
    moved
}

/// `pc` turned along direction `d` to stand at `goal` there at `t`, if it runs along `d`:
/// a [`Line2`] with no component across `d`, moved along it; an [`AngleLine2`] of no rate
/// whose angle runs along `d`, its start angle moved (by secant steps on the arc
/// parameter, which has no closed inverse) until `t` lands within rounding of `goal`.
fn along_to(pc: &Curve2, d: usize, t: f64, goal: f64) -> Option<Curve2> {
    let at = |p: Point2| if d == 0 { p.x } else { p.y };
    match pc {
        Curve2::Line(l) => {
            let v = l.direction();
            if (if d == 0 { v.y } else { v.x }) != 0.0 {
                return None;
            }
            let step = goal - at(l.point(t));
            let o = l.origin()
                + if d == 0 {
                    Vec2::new(step, 0.0)
                } else {
                    Vec2::new(0.0, step)
                };
            Line2::new(o, v).ok().map(Curve2::Line)
        }
        Curve2::AngleLine(a) => {
            let along = if d == 0 { AngleAxis::U } else { AngleAxis::V };
            // A single arc's start is its own place on the arc, not a turn to move by.
            if a.axis() != along || a.rate() != 0.0 || a.arcs().is_mobius() {
                return None;
            }
            let with = |start: f64| {
                AngleLine2::new(a.arcs(), a.axis(), start, a.sense(), a.other(), 0.0).ok()
            };
            let miss = |l: &AngleLine2| goal - at(l.point(t));
            let mut line = *a;
            for _ in 0..8 {
                let m = miss(&line);
                if m == 0.0 {
                    break;
                }
                // The arc parameter's rate in the angle, by the jet along `t`.
                let v = line.jet::<1>(t, Approach::Above).d[0];
                let rate = if d == 0 { v.x } else { v.y } * line.sense().sign();
                if rate == 0.0 || !rate.is_finite() {
                    return None;
                }
                let next = with(line.start() + m / rate)?;
                if miss(&next).abs() >= m.abs() {
                    break;
                }
                line = next;
            }
            Some(Curve2::AngleLine(line))
        }
        _ => None,
    }
}

/// The whole periods nearest `gap`, per direction; 0 where a direction is not periodic.
fn whole(gap: Vec2, periods: [Option<f64>; 2]) -> [f64; 2] {
    let w = |g: f64, p: Option<f64>| p.map_or(0.0, |p| (g / p).round());
    [w(gap.x, periods[0]), w(gap.y, periods[1])]
}

/// `pc` moved by `m[i]` whole periods along u and v; `None` for a kind that has no exact
/// move here (one `pcurve_of` gives only on a plane, which has no period). A NURBS
/// pcurve (a fitted one) moves its control points, exact up to their rounding.
pub fn shifted(pc: &Curve2, m: [f64; 2], periods: [Option<f64>; 2]) -> Option<Curve2> {
    let tau = core::f64::consts::TAU;
    let d = Vec2::new(
        m[0] * periods[0].unwrap_or(0.0),
        m[1] * periods[1].unwrap_or(0.0),
    );
    match pc {
        Curve2::Line(l) => Line2::new(l.origin() + d, l.direction())
            .ok()
            .map(Curve2::Line),
        Curve2::AngleLine(a) => {
            // The angle moves by whole turns, the other coordinate by the period itself.
            let (turns, other) = match a.axis() {
                AngleAxis::U => (m[0], d.y),
                AngleAxis::V => (m[1], d.x),
            };
            AngleLine2::new(
                a.arcs(),
                a.axis(),
                a.start() + turns * tau,
                a.sense(),
                a.other() + other,
                a.rate(),
            )
            .ok()
            .map(Curve2::AngleLine)
        }
        Curve2::AngleWave(w) => {
            let (c, s) = w.amplitudes();
            AngleWave2::new(
                w.arcs(),
                w.start() + m[0] * tau,
                w.sense(),
                w.mean() + d.y,
                c,
                s,
            )
            .ok()
            .map(Curve2::AngleWave)
        }
        // The chart's periods are the surface's.
        Curve2::OnChart(o) => o.shifted(m).ok().map(Curve2::from),
        Curve2::Nurbs(n) => {
            let points = n
                .points()
                .iter()
                .map(|&[x, y]| [x + d.x, y + d.y])
                .collect();
            NurbsCurve::new(
                n.knot_vector().clone(),
                points,
                n.weights().map(<[f64]>::to_vec),
            )
            .ok()
            .map(|c| Curve2::Nurbs(Arc::new(c)))
        }
        _ => None,
    }
}

/// The joint from `end` to `start` holds within `budget` (3-D) taken to uv by the
/// surface's larger speed at `end`, or away from a pole by each direction's own speed
/// ([`crate::check::joint_off_pole`]), as `finish` checks it; otherwise the use `at` of loop
/// `lp` is refused, across a pole's line when `end` lifts to a pole.
fn joint(
    surface: &Surface,
    end: Point2,
    start: Point2,
    budget: f64,
    lp: usize,
    at: usize,
) -> Result<(), PcurveWriteError> {
    let gap = (end.x - start.x).abs().max((end.y - start.y).abs());
    if gap == 0.0 {
        return Ok(());
    }
    let jet = surface.jet::<1>(end, [Approach::Above; 2]);
    let len = |d: Option<scx_num::vector3d::Vec3>| d.map_or(0.0, scx_num::vector3d::Vec3::length);
    let speed = len(jet.get(1, 0)).max(len(jet.get(0, 1)));
    let allowed = if speed > 0.0 { budget / speed } else { 0.0 };
    if gap <= allowed || crate::check::joint_off_pole(surface, end, start, budget) {
        return Ok(());
    }
    let p = surface.point(end);
    let at_pole = poles(surface)
        .into_iter()
        .flatten()
        .any(|pole| (pole.point - p).length() <= budget);
    Err(if at_pole {
        PcurveWriteError::PoleNeedsEdge { lp, at }
    } else {
        PcurveWriteError::LoopOpen { lp, at, gap }
    })
}

/// `gap` moved by whole `period`s to the sign of `sign`, in `(0, period]` in size: the
/// length of a pole segment.
fn toward(gap: f64, period: f64, sign: f64) -> f64 {
    let g = gap * sign;
    let mut m = g - period * (g / period).floor();
    // A gap a rounding short of a whole period is a whole period; one a rounding past zero
    // is zero, and a segment of zero is the whole turn.
    if m > period * (1.0 - 1e-12) || m < period * 1e-12 {
        m = period;
    }
    m * sign
}

/// A loop that passes one pole twice (a cut ending at the pole the face's own pole use
/// also stands on: BO24's fitted sections through a sphere's pole) gets a whole turn at
/// the pass where its ends meet at one angle ([`toward`] reads a gap of zero as the whole
/// turn), and then winds by `w`. That pass is made no turn instead, and the uses after it
/// in the walk move back by `w` periods. Gives the loop's new end; `None` when no pole
/// segment turns by exactly `w`.
fn unturned(
    items: &[Item],
    placed: &mut [Option<(UseGeom, [Point2; 2])>],
    first: usize,
    w: [f64; 2],
    periods: [Option<f64>; 2],
) -> Option<Result<Point2, PcurveWriteError>> {
    let n = items.len();
    let d = Vec2::new(
        -w[0] * periods[0].unwrap_or(0.0),
        -w[1] * periods[1].unwrap_or(0.0),
    );
    let order = (0..n).map(|j| (first + j) % n);
    let turn = order.clone().position(|k| {
        matches!(
            items.get(k).map(|i| &i.kind),
            Some(Kind::Collapsed { pole: Some(_) })
        ) && matches!(placed.get(k), Some(Some((_, [s, e]))) if whole(*e - *s, periods) == w)
    })?;
    let mut end = None;
    for (j, k) in order.enumerate().skip(turn) {
        let (Some(item), Some(Some((geom, ends)))) = (items.get(k), placed.get_mut(k)) else {
            continue;
        };
        if j == turn {
            *geom = UseGeom::Point(ends[0]);
            ends[1] = ends[0];
        } else {
            *geom = match moved(geom, [-w[0], -w[1]], periods) {
                Some(g) => g,
                None => return Some(Err(PcurveWriteError::NeedsFit { edge: item.edge })),
            };
            *ends = [ends[0] + d, ends[1] + d];
        }
        end = Some(ends[1]);
    }
    end.map(Ok)
}

/// The whole periods that take a loop whose uses run between `ends` onto the net's own knots:
/// 0 in a direction where the loop runs over the cut, or is there already. A net is read past
/// its cut only by going round, and its spans end at its knots, so a loop that a pole's turn
/// or its first use left on the next copy is written on the net's own.
fn onto_own_copy(domain: &UvDomain, ends: &[Point2]) -> [f64; 2] {
    let turns = |d: ParamDomain, at: fn(&Point2) -> f64| {
        let ParamDomain::Periodic { period, base, .. } = d else {
            return 0.0;
        };
        let (lo, hi) = ends
            .iter()
            .map(at)
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), x| {
                (l.min(x), h.max(x))
            });
        let k = ((0.5 * (lo + hi) - base) / period).floor();
        // What an end may stand past the copy's by: the roundings of the shifts.
        let slack = 1e-12 * period;
        let start = base + k * period;
        if k.is_finite() && start - slack <= lo && hi <= start + period + slack {
            -k
        } else {
            0.0
        }
    };
    [turns(domain.u, |p| p.x), turns(domain.v, |p| p.y)]
}

/// The pole segment from `start` to `end` in the use's direction, over `[0, 1]`.
pub(crate) fn pole_segment(
    start: Point2,
    end: Point2,
    sense: Sense,
    edge: EdgeId,
) -> Result<UseGeom, PcurveWriteError> {
    let (origin, dir) = match sense {
        Sense::Forward => (start, end - start),
        Sense::Reversed => (end, start - end),
    };
    let line = Line2::new(origin, dir).map_err(|_| PcurveWriteError::NeedsFit { edge })?;
    let interval = Extent1d::new(0.0, 1.0).ok_or(PcurveWriteError::NeedsFit { edge })?;
    Ok(UseGeom::Pcurve {
        curve: Curve2::Line(line),
        interval,
    })
}

/// One loop's uses with their exact pcurves, written alone by [`Draft::exact_loop`], and
/// the centre of their starts in uv.
#[derive(Debug, Clone, PartialEq)]
pub struct ExactLoop {
    record: LoopRecord,
    centre: Point2,
    /// Which uses (in the record's order) carry a projection's pcurve.
    projected: Vec<bool>,
    /// The gap the writer proved of each use's pcurve (in the record's order), if any.
    proofs: Vec<Option<Length>>,
}

impl ExactLoop {
    /// The loop as written alone: a face's only loop.
    #[must_use]
    pub const fn record(&self) -> &LoopRecord {
        &self.record
    }

    /// The loop as written alone, owned.
    #[must_use]
    pub fn into_record(self) -> LoopRecord {
        self.record
    }
}

/// The loop records of a face on `surface` whose loops, each written alone, are `loops`
/// (the first the outer one): each loop after the first moved by whole periods so its
/// centre is nearest the first's, as [`Draft::exact_loops`] places them.
///
/// # Errors
///
/// [`PcurveWriteError::NeedsFit`] for a use whose pcurve cannot be moved by a period.
pub fn placed(
    surface: &Surface,
    mut loops: Vec<ExactLoop>,
) -> Result<Vec<LoopRecord>, PcurveWriteError> {
    nearest_first(&mut loops, &surface.domain())?;
    Ok(loops.into_iter().map(ExactLoop::into_record).collect())
}

/// `records` as they are, unless the first loop runs clockwise in uv (the face's loops would
/// bound holes in the whole domain, which no finished face is: [`PcurveWriteError::Reversed`]).
/// A cheap polyline area decides whether to look; the refusal itself is the face
/// boundary's certified sign ([`FaceRecord::is_bounded_region`]), so a sliver or a loop whose
/// sign does not show is passed on to `finish`'s check, never refused here.
fn refuse_reversed(
    surface: &Surface,
    records: Vec<LoopRecord>,
) -> Result<Vec<LoopRecord>, PcurveWriteError> {
    let Some(first) = records.first() else {
        return Ok(records);
    };
    if polyline_area(first) >= 0.0 {
        return Ok(records);
    }
    let shell = crate::id::ShellId::from_raw(0);
    let mut face = FaceRecord::new(surface.clone(), [shell, shell], records);
    if face.is_bounded_region() == Some(false) {
        return Err(PcurveWriteError::Reversed { lp: 0 });
    }
    Ok(core::mem::take(&mut face.loops))
}

/// The signed area, in uv, of the polygon through a loop's uses' end points and, along each
/// curved pcurve, eight samples (positive counter-clockwise). A guide to the loop's
/// orientation, not a bound.
fn polyline_area(lp: &LoopRecord) -> f64 {
    let mut pts: Vec<Point2> = Vec::with_capacity(lp.uses.len() * 2);
    for u in &lp.uses {
        match &u.geom {
            UseGeom::Point(p) => pts.push(*p),
            UseGeom::Pcurve { curve, interval } => {
                let n = if matches!(curve, Curve2::Line(_)) {
                    1
                } else {
                    8
                };
                for k in 0..n {
                    let f = f64::from(k) / f64::from(n);
                    let t = match u.sense {
                        Sense::Forward => interval.min() + (interval.max() - interval.min()) * f,
                        Sense::Reversed => interval.max() - (interval.max() - interval.min()) * f,
                    };
                    pts.push(curve.point(t));
                }
            }
        }
    }
    let mut twice = 0.0;
    for (i, a) in pts.iter().enumerate() {
        let b = pts.get((i + 1) % pts.len()).unwrap_or(a);
        twice += a.x * b.y - b.x * a.y;
    }
    0.5 * twice
}

/// Moves each loop after the first by whole periods so its centre is nearest the first's.
fn nearest_first(loops: &mut [ExactLoop], domain: &UvDomain) -> Result<(), PcurveWriteError> {
    let periods = [domain.u.period(), domain.v.period()];
    let Some(c0) = loops.first().map(|l| l.centre) else {
        return Ok(());
    };
    for ExactLoop {
        record: LoopRecord { uses },
        centre: c,
        ..
    } in loops.iter_mut().skip(1)
    {
        let m = whole(c0 - *c, periods);
        if m == [0.0, 0.0] {
            continue;
        }
        for u in uses.iter_mut() {
            u.geom =
                moved(&u.geom, m, periods).ok_or(PcurveWriteError::NeedsFit { edge: u.edge })?;
        }
        *c += Vec2::new(
            m[0] * periods[0].unwrap_or(0.0),
            m[1] * periods[1].unwrap_or(0.0),
        );
    }
    Ok(())
}

/// A use's image on `surface` moved by `m` whole periods along u and v, as [`placed`] moves
/// a loop after the first (a direction with no period does not move). `None` for a pcurve
/// whose kind has no exact move by a period.
#[must_use]
pub fn moved_by_periods(surface: &Surface, geom: &UseGeom, m: [f64; 2]) -> Option<UseGeom> {
    let domain = surface.domain();
    moved(geom, m, [domain.u.period(), domain.v.period()])
}

/// `geom` moved by `m` whole `periods` along u and v.
fn moved(geom: &UseGeom, m: [f64; 2], periods: [Option<f64>; 2]) -> Option<UseGeom> {
    let d = Vec2::new(
        m[0] * periods[0].unwrap_or(0.0),
        m[1] * periods[1].unwrap_or(0.0),
    );
    Some(match geom {
        UseGeom::Point(p) => UseGeom::Point(*p + d),
        UseGeom::Pcurve { curve, interval } => UseGeom::Pcurve {
            curve: shifted(curve, m, periods)?,
            interval: *interval,
        },
    })
}

/// How [`Draft::loop_uses`] treats a use with no exact pcurve.
enum Mode<'a> {
    /// It refuses ([`PcurveWriteError::NeedsFit`]). An exact form of a curve that one of
    /// these proves near the surface gets a [`UseProof`].
    Exact(&'a [OnSurface]),
    /// It projects a curve within this distance (mm), [`Draft::write_pcurves_projecting`].
    Project(f64),
    /// It fits, [`Draft::fitted_loops`].
    Fit(Fitter<'a>),
}

impl Mode<'_> {
    /// The curves proved near the surface, for the exact forms.
    fn near(&self) -> &[OnSurface] {
        match self {
            Self::Exact(near) => near,
            Self::Fit(f) => f.near,
            Self::Project(_) => &[],
        }
    }
}

/// What a writer wrote of a face's loops ([`Draft::exact_loops_proved`],
/// [`Draft::fitted_loops_proved`]).
#[derive(Debug, Clone, PartialEq)]
pub struct Written {
    /// The loop records, for [`Draft::add_face`].
    pub records: Vec<LoopRecord>,
    /// The edges fitted, as [`Draft::fitted_loops`] reports them.
    pub fitted: Vec<FittedUse>,
    /// What the writer proved of the uses it wrote, for the body's check.
    pub proofs: Vec<UseProof>,
}

/// The fitting writer's state over one face: the budget, the fits made so far (an edge
/// used twice, a seam, is fitted once) and what it reports.
struct Fitter<'a> {
    budget: &'a mut Budget,
    stop: &'a Stop,
    given: &'a [Given],
    /// As [`Mode::Exact`]'s, for the uses with an exact form.
    near: &'a [OnSurface],
    done: Vec<(EdgeId, Fit)>,
    out: Vec<FittedUse>,
}

/// One edge's fit on the face: its pcurve, the bound recorded on the use, and the bound
/// proved where every span came within the aim.
#[derive(Clone)]
struct Fit {
    pc: Curve2,
    recorded: Option<Arc<Recorded>>,
    proof: Option<Length>,
}

/// D10's parts for one edge (mm): the zone, the edge's reach (its recorded accuracy or
/// the zone) and its recorded accuracy if it has one.
#[derive(Clone, Copy)]
struct Target {
    zone: f64,
    re: f64,
    rec: Option<f64>,
}

impl Fitter<'_> {
    /// `curve`'s pcurve on `surface` over `interval` as the exact form of its nearest-point
    /// projection (`pcurve_of_projection`: a cylinder's ruling for a line along its axis),
    /// its gap certified within D10's sum (the edge's reach and the zone), so no edge's
    /// accuracy is raised: for a curve off the surface by up to the tolerance, where a
    /// spline aimed at half the zone cannot come within it (PF46, the pin's #23685). `None`
    /// where there is no such form or its gap is not certified within the sum; the caller
    /// fits.
    fn projected(
        &mut self,
        edge: EdgeId,
        curve: &Curve,
        surface: &Surface,
        interval: Extent1d,
        res: Resolution,
        t: Target,
    ) -> Option<Fit> {
        if let Some((_, done)) = self.done.iter().find(|d| d.0 == edge) {
            return Some(done.clone());
        }
        // Exact forms only: a line or conic on an analytic surface. A spline curve, or a spline
        // or procedural surface has none, and its chart's projection costs a fit's work
        // before the fit (a fillet's spline rail on a cylinder).
        let analytic = !matches!(curve, Curve::Nurbs(_))
            && !matches!(surface, Surface::Nurbs(_) | Surface::Procedural(_));
        if !analytic {
            return None;
        }
        let sum = t.re + t.zone;
        let pc = pcurve_of_projection(curve, surface, interval, res, Length::from_mm(sum)).ok()?;
        let gap = certified_gap(
            surface,
            &pc,
            curve,
            &interval,
            t.zone / 64.0,
            self.budget,
            self.stop,
        )
        .ok()?;
        let bound = gap.upper();
        if bound.is_nan() || bound > sum {
            return None;
        }
        let acc = Accuracy::new(Length::from_mm(bound))?;
        // The curve is off the surface (`pcurve_of` refused it), so the use says by how much,
        // inside the zone too (01 §2.1).
        let basis = Basis::Certified(crate::use_proof::certificate(Length::from_mm(bound)));
        let recorded = Some(Arc::new(Recorded { acc, basis }));
        self.out.push(FittedUse {
            edge,
            bound,
            proved: true,
            fits: 0,
            raise: None,
        });
        let fit = Fit {
            pc,
            recorded,
            proof: Some(Length::from_mm(bound)),
        };
        self.done.push((edge, fit.clone()));
        Some(fit)
    }

    /// `curve`'s pcurve on `surface` over `interval`, fitted to D10's aim: the
    /// approximation tolerance (half the zone) plus the edge's recorded accuracy (a face
    /// records none: its surface is exact). A curve off the surface by a certified `G` within the edge's reach and
    /// the zone is fitted once more at the aim plus `G` (D10's third part). A search the
    /// cap ends first still leaves certified span gaps: their largest is recorded,
    /// `Unproven`.
    fn fit(
        &mut self,
        edge: EdgeId,
        curve: &Curve,
        surface: &Surface,
        interval: Extent1d,
        res: Resolution,
        t: Target,
    ) -> Result<Fit, PcurveWriteError> {
        if let Some((_, done)) = self.done.iter().find(|d| d.0 == edge) {
            return Ok(done.clone());
        }
        let fail = |cause| PcurveWriteError::Fit { edge, cause };
        let aim = t.zone / 2.0 + t.rec.unwrap_or(0.0);
        let mut g = 0.0;
        let mut first = true;
        let (fit, proved) = loop {
            let within = aim + g;
            let r = spline_pcurve(
                curve,
                surface,
                interval,
                PcurveAim::within(within),
                res,
                self.budget,
                self.stop,
            );
            match r {
                Ok(f) => break (f, true),
                Err(PcurveFitError::Missed { fit, .. }) if fit.bound.is_finite() => {
                    break (*fit, false);
                }
                Err(PcurveFitError::OffSurface { bracket })
                    if first && bracket.upper() <= t.re + t.zone =>
                {
                    first = false;
                    g = bracket.upper();
                }
                Err(PcurveFitError::CrossesPole { at }) => {
                    return Err(PcurveWriteError::CrossesPole { edge, at });
                }
                Err(cause) => return Err(fail(FitCause::from_fit(&cause))),
            }
        };
        let bound = fit.bound;
        let acc = Accuracy::new(Length::from_mm(bound)).ok_or_else(|| fail(FitCause::NotFinite))?;
        let cert = Cert {
            claim: Claim::PcurveOnSurface,
            bound: Length::from_mm(bound),
            method: Method::Interval,
            reads: Reads::NONE,
        };
        let basis = if proved {
            Basis::Certified(cert)
        } else {
            Basis::Unproven(cert)
        };
        // A fit is never exact, so its use says by how much inside the zone too (01 §2.1).
        let recorded = Some(Arc::new(Recorded { acc, basis }));
        // Lost accuracy is a raise past D10's sum, or wherever the bound is unproven.
        let sum = t.re + t.zone + g;
        let raise = (!proved || bound > sum)
            .then(|| Accuracy::new(Length::from_mm(t.re)))
            .flatten()
            .map(|before| Raise {
                entity: edge.into(),
                before,
                after: acc,
            });
        let pc = fit.curve();
        self.out.push(FittedUse {
            edge,
            bound,
            proved,
            fits: fit.fits,
            raise,
        });
        // A proved fit's bound is the use's proof, recorded or not.
        let proof = proved.then(|| Length::from_mm(bound));
        let fit = Fit {
            pc,
            recorded,
            proof,
        };
        self.done.push((edge, fit.clone()));
        Ok(fit)
    }
}

/// A use's pcurve its caller already holds ([`Draft::fitted_loops`]): the operand's own
/// pcurve of a boundary piece, or the pcurve the general intersector traced and certified
/// beside a section's 3D curve, on the same parameter (`BO23c`). The fitting writer takes it
/// where it would otherwise fit: for a use of a curve edge with no exact pcurve, and for a
/// collapsed edge at no pole the writer knows (a NURBS face's pole line), in place of the
/// point it would write. It is moved by whole periods and joined like any other use;
/// `bound` is recorded on the use as it is; a curve edge's with none gets the gap the writer
/// finds, if it has one.
#[derive(Debug, Clone, PartialEq)]
pub struct Given {
    /// The edge.
    pub edge: EdgeId,
    /// The use's sense.
    pub sense: Sense,
    /// Its pcurve on the face's surface, over the edge's parameter (a collapsed edge's over
    /// its own interval).
    pub pcurve: Curve2,
    /// The interval a collapsed edge's pcurve runs over; a curve edge's use runs over its
    /// edge's interval.
    pub interval: Extent1d,
    /// The record it carries, `None` where its caller knows of none.
    pub bound: Option<Arc<Recorded>>,
}

/// An edge the fitting writer fitted ([`Draft::fitted_loops`]), once however many uses it
/// has on the face.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FittedUse {
    /// The edge.
    pub edge: EdgeId,
    /// The certified gap of its pcurve's image from its curve, `|S(p(t)) - C(t)|` (mm):
    /// the largest of the fit's span bounds.
    pub bound: f64,
    /// Whether every span came within the aim (`Certified`); otherwise the search's cap
    /// ended it first and the bound is recorded `Unproven` (77 §1.3).
    pub proved: bool,
    /// How many fits the search made.
    pub fits: usize,
    /// The edge's raise, where the bound is unproven or past D10's sum (the edge's reach,
    /// the zone and a certified off-surface gap).
    pub raise: Option<Raise>,
}

/// Why the fitting writer could not fit a pcurve: [`PcurveFitError`]'s causes, less the
/// fit itself (a search the cap ended is recorded, not refused).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum FitCause {
    /// The interval is a single parameter or not finite.
    EmptyInterval {
        /// Its start.
        at: f64,
    },
    /// The aim is not a positive distance (an accuracy not finite).
    Aim {
        /// The distance.
        within: f64,
    },
    /// The curve is off the surface past the aim, by `bracket`.
    OffSurface {
        /// The distance's bracket.
        bracket: Bracket,
    },
    /// The face is procedural.
    ProceduralFace,
    /// The curve's uv on a NURBS face jumps at `at`.
    Jumps {
        /// The curve's parameter.
        at: f64,
    },
    /// A search inside the fit failed.
    Defect {
        /// What failed.
        reason: &'static str,
    },
    /// The curve's angle has no line near it ([`PcurveFitError::WideBand`]).
    WideBand,
    /// The curve ends on the surface's axis at `at`.
    PoleTangent {
        /// The curve's parameter.
        at: f64,
    },
    /// The curve, its uv or the fit's bound is not finite.
    NotFinite,
    /// The fit's own cause.
    Fit(FitError),
    /// The budget ran out with no certified span.
    Exhausted(Exhausted),
    /// The caller stopped it.
    Stopped,
    /// The search ended with no finite bound.
    Missed,
}

impl FitCause {
    fn from_fit(e: &PcurveFitError) -> Self {
        match *e {
            PcurveFitError::EmptyInterval { at } => Self::EmptyInterval { at },
            PcurveFitError::Aim { within } => Self::Aim { within },
            PcurveFitError::OffSurface { bracket } => Self::OffSurface { bracket },
            PcurveFitError::ProceduralFace => Self::ProceduralFace,
            PcurveFitError::Jumps { at } => Self::Jumps { at },
            PcurveFitError::Defect { reason } => Self::Defect { reason },
            PcurveFitError::WideBand => Self::WideBand,
            PcurveFitError::PoleTangent { at } => Self::PoleTangent { at },
            PcurveFitError::Fit(f) => Self::Fit(f),
            PcurveFitError::Exhausted(x) => Self::Exhausted(x),
            PcurveFitError::Stopped => Self::Stopped,
            PcurveFitError::Missed { .. } => Self::Missed,
            // A pole crossing is the writer's own `CrossesPole`, mapped before this.
            PcurveFitError::CrossesPole { .. } => Self::Defect {
                reason: "pole crossing past the exact writer",
            },
            _ => Self::NotFinite,
        }
    }

    /// The cause's kind (research 62 §10).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::EmptyInterval { .. }
            | Self::Aim { .. }
            | Self::OffSurface { .. }
            | Self::Jumps { .. }
            | Self::PoleTangent { .. }
            | Self::NotFinite => ErrorKind::Refused,
            // A curve whose angle no line is near (`PcurveFitError::WideBand`) is the fitter's
            // limit, not a fault in the caller's topology (BO40a).
            Self::ProceduralFace | Self::Missed | Self::WideBand => ErrorKind::Unsupported,
            Self::Fit(e) => e.kind(),
            Self::Defect { .. } => ErrorKind::Defect,
            Self::Exhausted(_) => ErrorKind::Exhausted,
            Self::Stopped => ErrorKind::Cancelled,
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::EmptyInterval { .. } => "fit_pcurve_interval_empty",
            Self::Aim { .. } => "fit_pcurve_bad_aim",
            Self::OffSurface { .. } => "fit_pcurve_off_surface",
            Self::ProceduralFace => "fit_pcurve_procedural_face",
            Self::Jumps { .. } => "fit_pcurve_jumps",
            Self::Defect { .. } => "fit_pcurve_defect",
            Self::WideBand => "fit_pcurve_wide_band",
            Self::PoleTangent { .. } => "fit_pcurve_pole_tangent",
            Self::NotFinite => "fit_pcurve_not_finite",
            Self::Fit(e) => e.name(),
            Self::Exhausted(_) => "fit_pcurve_exhausted",
            Self::Stopped => "fit_pcurve_stopped",
            Self::Missed => "fit_pcurve_missed",
        }
    }
}

impl fmt::Display for FitCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::EmptyInterval { at } => write!(f, "interval at {at} is empty"),
            Self::Aim { within } => write!(f, "aim {within} is not a positive distance"),
            Self::OffSurface { bracket } => write!(
                f,
                "curve is off the surface by {}..{} mm, past the aim",
                bracket.lower(),
                bracket.upper()
            ),
            Self::ProceduralFace => f.write_str("fit on a procedural face is not built"),
            Self::Jumps { at } => write!(f, "curve's uv on the NURBS face jumps at {at}"),
            Self::Defect { reason } => write!(f, "fit failed inside: {reason}"),
            Self::WideBand => f.write_str("curve's angle has no line near it"),
            Self::PoleTangent { at } => write!(f, "curve ends on the surface's axis at {at}"),
            Self::NotFinite => f.write_str("curve, uv or bound is not finite"),
            Self::Fit(e) => write!(f, "{e}"),
            Self::Exhausted(_) => f.write_str("budget ran out with no certified span"),
            Self::Stopped => f.write_str("stopped"),
            Self::Missed => f.write_str("search ended with no finite bound"),
        }
    }
}

impl Draft {
    /// The loop records of a face on `surface` as [`Draft::exact_loops`] writes them,
    /// except a use whose edge has no exact pcurve there (what `exact_loops` refuses as
    /// [`PcurveWriteError::NeedsFit`]): that one gets a B-spline pcurve fitted to D10's
    /// aim ([`spline_pcurve`]; research 77 §FT6, BR9), and its bound records the fit's
    /// certified gap, `Certified`, or `Unproven` where the search's cap ended it first,
    /// whenever that is past the zone. Each fitted edge is returned once, in loop order,
    /// with its raise where the gap is past D10's sum or unproven. A use with an exact
    /// pcurve does no fitting work: it is written as `exact_loops` writes it. A use
    /// `given` names (by edge and sense) takes its [`Given`] pcurve instead of a fit.
    ///
    /// # Errors
    ///
    /// As [`Draft::exact_loops`], less `NeedsFit`, and [`PcurveWriteError::Fit`] where the
    /// fit itself refuses (a NURBS face's uv that jumps, a procedural face, `stop` set
    /// before any span was certified).
    pub fn fitted_loops(
        &self,
        surface: &Surface,
        loops: &[Vec<(EdgeId, Sense)>],
        given: &[Given],
        doc: &Document,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Vec<LoopRecord>, Vec<FittedUse>), PcurveWriteError> {
        let (alone, fitted) = self.fitted_loops_alone(surface, loops, given, doc, budget, stop)?;
        Ok((placed(surface, alone)?, fitted))
    }

    /// As [`Draft::fitted_loops`], with the proofs of the uses written ([`UseProof`]): a
    /// proved fit's, and an exact form's of a curve one of `near` proves near `surface`.
    ///
    /// # Errors
    ///
    /// As [`Draft::fitted_loops`].
    #[allow(clippy::too_many_arguments)]
    pub fn fitted_loops_proved(
        &self,
        surface: &Surface,
        loops: &[Vec<(EdgeId, Sense)>],
        given: &[Given],
        near: &[OnSurface],
        doc: &Document,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Written, PcurveWriteError> {
        let (alone, fitted) =
            self.fitted_loops_near(surface, loops, given, near, *doc, budget, stop)?;
        self.placed_proved(surface, alone, fitted)
    }

    /// As [`Draft::exact_loops`], with the proofs of the uses written ([`UseProof`]): an
    /// exact form's of a curve one of `near` proves near `surface`.
    ///
    /// # Errors
    ///
    /// As [`Draft::exact_loops`].
    pub fn exact_loops_proved(
        &self,
        surface: &Surface,
        loops: &[Vec<(EdgeId, Sense)>],
        near: &[OnSurface],
        doc: &Document,
    ) -> Result<Written, PcurveWriteError> {
        let res = doc.resolution();
        let alone = loops
            .iter()
            .enumerate()
            .map(|(lp, uses)| self.loop_uses(surface, lp, uses, res, &mut Mode::Exact(near)))
            .collect::<Result<Vec<_>, _>>()?;
        self.placed_proved(surface, alone, Vec::new())
    }

    /// [`placed`] of `alone`, with a proof of each use the writer proved, bound to the values
    /// it was written with.
    fn placed_proved(
        &self,
        surface: &Surface,
        alone: Vec<ExactLoop>,
        fitted: Vec<FittedUse>,
    ) -> Result<Written, PcurveWriteError> {
        // Of each use as written, before placing: a loop that placing moves by a period
        // has new pcurves, which the proofs do not answer, so the check proves them.
        let mut proofs = Vec::new();
        for l in &alone {
            for (u, gap) in l.record.uses.iter().zip(&l.proofs) {
                let (Some(gap), UseGeom::Pcurve { curve: pc, .. }) = (gap, &u.geom) else {
                    continue;
                };
                let Some(EdgeShape::Curve { curve, interval }) =
                    self.edge(u.edge).and_then(super::view::Edge::shape)
                else {
                    continue;
                };
                proofs.push(UseProof::new(
                    u.edge,
                    surface.clone(),
                    curve.clone(),
                    *interval,
                    pc.clone(),
                    *gap,
                ));
            }
        }
        let records = placed(surface, alone)?;
        Ok(Written {
            records,
            fitted,
            proofs,
        })
    }

    /// Each of `loops` written alone, as [`Draft::exact_loop`] writes one, except that a
    /// use with no exact pcurve is fitted as [`Draft::fitted_loops`] fits it; an edge used
    /// in several of the loops (a cut both pieces of a face run along) is fitted once.
    /// So `fitted_loops` of some loops is [`placed`] of these, and a caller that sorts
    /// loops into faces first (the Boolean's trace) writes each loop once.
    ///
    /// # Errors
    ///
    /// As [`Draft::fitted_loops`], less the placing.
    pub fn fitted_loops_alone(
        &self,
        surface: &Surface,
        loops: &[Vec<(EdgeId, Sense)>],
        given: &[Given],
        doc: &Document,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Vec<ExactLoop>, Vec<FittedUse>), PcurveWriteError> {
        self.fitted_loops_near(surface, loops, given, &[], *doc, budget, stop)
    }

    /// [`Draft::fitted_loops_alone`], an exact form proved where `near` proves its curve.
    #[allow(clippy::too_many_arguments)]
    fn fitted_loops_near(
        &self,
        surface: &Surface,
        loops: &[Vec<(EdgeId, Sense)>],
        given: &[Given],
        near: &[OnSurface],
        doc: Document,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Vec<ExactLoop>, Vec<FittedUse>), PcurveWriteError> {
        let res = doc.resolution();
        let mut mode = Mode::Fit(Fitter {
            budget,
            stop,
            given,
            near,
            done: Vec::new(),
            out: Vec::new(),
        });
        let mut alone = Vec::with_capacity(loops.len());
        for (lp, uses) in loops.iter().enumerate() {
            alone.push(self.loop_uses(surface, lp, uses, res, &mut mode)?);
        }
        let Mode::Fit(fitter) = mode else {
            unreachable!("the mode is set to fit above")
        };
        Ok((alone, fitter.out))
    }

    /// Writes every use of `face` as [`Draft::fitted_loops`] gives for the face's own
    /// surface, edges and senses; the uses' edges and senses stay as they are. All or nothing.
    ///
    /// # Errors
    ///
    /// [`PcurveWriteError::Absent`] for a face the draft does not hold; otherwise as
    /// [`Draft::fitted_loops`]. The face is unchanged on error.
    pub fn write_pcurves_fitting(
        &mut self,
        face: FaceId,
        doc: &Document,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<FittedUse>, PcurveWriteError> {
        let view = self.face(face).ok_or_else(|| Absent {
            entity: face.into(),
        })?;
        let surface = view.surface().clone();
        let loops: Vec<Vec<(EdgeId, Sense)>> = view
            .record()
            .loops
            .iter()
            .map(|l| l.uses.iter().map(|u| (u.edge, u.sense)).collect())
            .collect();
        let (written, fitted) = self.fitted_loops(&surface, &loops, &[], doc, budget, stop)?;
        self.edit_face(face, |rec| {
            for (l, w) in rec.loops.iter_mut().zip(written) {
                for (u, w) in l.uses.iter_mut().zip(w.uses) {
                    u.geom = w.geom;
                    u.bound = w.bound;
                }
            }
        })
        .ok_or_else(|| Absent {
            entity: face.into(),
        })?;
        Ok(fitted)
    }
}
