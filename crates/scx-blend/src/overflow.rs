// Written for solidcorex. Apache-2.0.
//! Blend overflow (research 80, row `BL16`): where a rail leaves its face, the round is
//! built across, never refused for it.
//!
//! **Construction.** The round keeps its definition (the same supports, size and section)
//! and is trimmed where it meets the face across the one it overflows: the supports run on
//! past their faces' edges and the face it rolled off is consumed. This is the pin's cliff
//! overflow (`fillet_cliff_overflow`) as the one behaviour, with its flag retired. The
//! blending literature (Vida, Martin and Várady's survey; Hoschek and Lasser's blending
//! chapter) and Parasolid's documentation separate this overflow, which keeps the round's
//! cross-section, from the one that rolls the ball along the far edge (a different
//! definition, Open here). It keeps the round analytic, so
//! [`MadeFace::blend`](crate::MadeFace::blend) stays the definition the face is.
//!
//! **Built now (analytic).** An [`Overflow::Off`] chain of one line edge `E` between two
//! planes, where the face `F` the rail leaves is a strip of four line edges `E, s0, E2,
//! s1` with `E2` along `E`, and each end of `E` is an end face (a plane at a vertex of three
//! edges). The round's surface is its cylinder; its rail on the face it keeps is a line,
//! its other rail the line where the cylinder crosses the plane across `E2` (the closed form
//! `B ± w sqrt(r² - h²)`, the root on the ball's arc between its feet), and it is cut by the
//! end planes. Convex and concave edges are one topology: the face across is trimmed back
//! or run on to the crossing.
//!
//! **Rims (row `BL36`).** A closed circular rim between a plane and a coaxial cylinder band,
//! rolled off the band onto a plane square to the axis (a disc's or a hole's rim whose round
//! runs past its wall): the strip's closed forms in one meridian, swept about the axis. The
//! round is its torus; its rails are the circle on the kept plane and the circle where the
//! torus crosses the plane across; its seam is the ball's arc at the rim's vertex. The band
//! and its seam edge are consumed and the far rim is replaced by the crossing. Every other
//! edge of the body must stay clear of the `(rho, z)` box the roll changes.
//!
//! **Tangent roll-over (rows `BL25`, `PF80`).** Where the strip's far edge `E2` runs on
//! smoothly into the face beyond (a rounded rim, a boss, an earlier round), the ball rolls
//! over onto it along the whole edge, as the pin's whole-length tangent roll-over does
//! (`roll_over_tangent_edges`: the support beyond replaces the strip's before the trace).
//! The plan decides it and the trace puts that side on the face beyond
//! ([`crate::tangent_roll`]); here each such side is a [`Roll`] with no closed form, whose
//! strip is consumed in the same topology (its far edge replaced by the traced rail, its
//! side edges and far vertices removed, the face across re-ended at the round's ends, or at
//! a join onto the next strip rolled off). Its round is the chain's traced face; a face beyond
//! whose offset by the ball is not proved unfolded over the whole face (a convex ball larger
//! than the cylinder it would roll inside) is not rolled onto, and the ball off its strip is
//! refused as [`RollWhy::Folds`] (the pin refuses the size as without the roll-over).
//!
//! **Checks.** Every refusal is decided before the draft is written, by name
//! ([`RollWhy`]): each region the roll changes (on the kept face, the face across and each
//! end face) is a convex quad, and no other edge of that face may cross it; each new end
//! must lie on the edge it trims.
//!
//! **Open.** [`Overflow::Leaves`] (a rail leaving partway) is built by the crease trim
//! (`crease.rs`, row `BL36c`) when every overflow of the plan is a convex straight-edge
//! leave between planes; here it is still refused as [`RollWhy::Partway`] for the plans
//! that trim does not take. An [`Overflow::Off`] this roll refuses (other than
//! [`RollWhy::Blocked`]) goes to the same trim (row `BL36d`). Strips of curved edges and
//! curved supports go to the NURBS rows.

// `!(x <= bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use core::fmt;
use std::sync::Arc;

use scx_brep::{Brep, Draft, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::{Curve, Curve2, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::analytic::{self, Intersection};
use scx_surface::blend::{Blend, ExactRound, Section, Size, Support};
use scx_surface::{Closed, Plane, Surface, pcurve_of};

use crate::chain::{decide_sides, read};
use crate::{
    BlendAsk, BlendFace, CornerKind, EndKind, FaceEnd, FaceRail, GeomError, InsertError, JoinKind,
    Leave, Overflow, Plan, PlanError, Rib,
};

/// The share of each side an end face's box is widened by before its cut.
const PAD: f64 = 0.25;

/// Why an overflow is not built yet (every one is row `BL16`'s, named for the step that
/// takes it).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum RollWhy {
    /// A rail leaves its face partway along the edge ([`Overflow::Leaves`]): the face across
    /// must be cut where the rail leaves it.
    Partway,
    /// The chain is more than one edge.
    Chain,
    /// The chain's bend is not one the crease trim takes: a mix of convex and concave chains,
    /// or a concave chain cut other than at end planes and mitres (the crease trim adds a
    /// concave round's region, row `BL36d`).
    Concave,
    /// A face the roll changes is not a plane.
    NotPlane {
        /// The face.
        face: FaceId,
    },
    /// An edge the roll trims or checks against is not a line.
    NotLine {
        /// The edge.
        edge: EdgeId,
    },
    /// The face the rail leaves is not a strip of four edges whose far edge runs along the
    /// rounded one (for a closed rim: not a coaxial cylinder band of the rim, a far rim and
    /// at most a seam line).
    NotStrip {
        /// The face.
        face: FaceId,
    },
    /// A vertex the roll re-ends has more than three edges, or the chain's end there is not
    /// on an end face.
    Crowded {
        /// The vertex.
        vertex: VertexId,
    },
    /// The ball's arc between its feet does not cross the face across the strip once.
    NoCrossing,
    /// The new boundary on `face` would cross another of its edges, or a new end falls off
    /// the edge it trims (as where both rails leave their faces).
    Blocked {
        /// The face.
        face: FaceId,
    },
    /// Another chain's edge bounds a face the roll changes: their order is not settled.
    Interacts {
        /// The other chain.
        chain: usize,
    },
    /// The round is not the analytic cylinder the roll is built on.
    NotExact,
    /// The ask is not a circular round of a radius (chords, chamfers and chord widths
    /// overflow in a later step).
    Section,
    /// The corner at the vertex is neither a turn of two rounds nor an end face the crease
    /// trim cuts its round at (row `BL36c`).
    Corner {
        /// The vertex.
        vertex: VertexId,
    },
    /// The two rounds turning at the vertex are not mirror images in their mitre plane, so
    /// no plane closes them (row `BL36c`).
    NotMirror {
        /// The vertex.
        vertex: VertexId,
    },
    /// A rail of a round ending at an end face crosses that face's plane off the face's
    /// edges at the vertex: the rail ends elsewhere, so the face is not its cap (row `BL36c`).
    Cap {
        /// The vertex.
        vertex: VertexId,
    },
    /// The edge is too short for its round's two end planes: they cross within its section
    /// (row `BL36c`).
    Short {
        /// The edge.
        edge: EdgeId,
    },
    /// The face a round is off runs on smoothly across `edge` into the next face: the ball
    /// rolls over onto it there (the pin's tangent rollover, a different definition from the
    /// crease trim's cliff), row `BL36d`.
    Rollover {
        /// The smooth edge.
        edge: EdgeId,
    },
    /// The ball, off its face past a smooth edge, would roll over onto `face` beyond, whose
    /// offset by the ball is not proved unfolded (a convex ball larger than the round beyond,
    /// inside which it would roll): no ball of the asked size rolls on there (row `PF80`,
    /// the pin's `carried`). A refusal of the asked size, not a step to come.
    Folds {
        /// The face beyond.
        face: FaceId,
    },
    /// Taking the blend's region away leaves more separate solids than the body had: what
    /// stood only on the part cut off (a boss on the corner of an end face) would be left
    /// loose (row `PF819`). A refusal of the asked size, not a step to come.
    Loose {
        /// The edge.
        edge: EdgeId,
    },
    /// The ball of a concave round rolling on the far edge of the face it is off (row
    /// `LP1-NG2`) has its foot on the kept `face`'s surface but off the face itself, past its
    /// boundary (the pin's `rolled_rails_on_their_faces`): no ball of the asked size touches
    /// both there. A refusal of the asked size, not a step to come.
    OffFace {
        /// The kept face.
        face: FaceId,
    },
}

impl RollWhy {
    /// Whether the overflow is refused as asked (no round of that size exists there), not
    /// left to a later step.
    #[must_use]
    pub const fn refuses(self) -> bool {
        matches!(
            self,
            Self::Folds { .. } | Self::Loose { .. } | Self::OffFace { .. }
        )
    }
}

impl fmt::Display for RollWhy {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Partway => write!(f, "a rail leaves its face partway along the edge"),
            Self::Chain => write!(f, "the chain is more than one edge"),
            Self::Concave => write!(f, "the chain is concave"),
            Self::NotPlane { .. } => write!(f, "the face is not a plane"),
            Self::NotLine { .. } => write!(f, "the edge is not a line"),
            Self::NotStrip { .. } => write!(f, "the face is not a strip along the edge"),
            Self::Crowded { .. } => {
                write!(f, "the vertex is not a corner of three edges")
            }
            Self::NoCrossing => write!(f, "the ball does not cross the face across once"),
            Self::Blocked { .. } => write!(f, "the new boundary on the face is blocked"),
            Self::Interacts { chain } => write!(f, "chain {chain} changes the same faces"),
            Self::NotExact => write!(f, "the round is not its cylinder"),
            Self::Section => write!(f, "the ask is not a circular round of a radius"),
            Self::Corner { .. } => {
                write!(
                    f,
                    "the corner at the vertex is no turn of two rounds or end face"
                )
            }
            Self::NotMirror { .. } => {
                write!(
                    f,
                    "the rounds at the vertex are not mirror images in their mitre"
                )
            }
            Self::Cap { .. } => {
                write!(f, "a rail does not end on the end face at the vertex")
            }
            Self::Short { .. } => write!(f, "the edge is too short for its end planes"),
            Self::Folds { .. } => write!(
                f,
                "the face beyond the smooth edge does not carry the ball: its offset folds"
            ),
            Self::Rollover { .. } => {
                write!(
                    f,
                    "the face the round is off runs on smoothly across the edge"
                )
            }
            Self::Loose { .. } => {
                write!(f, "the part cut off leaves a piece of the body loose")
            }
            Self::OffFace { .. } => {
                write!(
                    f,
                    "the ball rolling on the far edge touches the kept face off its boundary"
                )
            }
        }
    }
}

/// One overflow built across: the round of chain [`Roll::chain`]'s one edge, continued past
/// the face [`Roll::off`] it rolled off and trimmed on the face [`Roll::onto`] across it.
/// A closed-form roll carries its round ([`Roll::face`]); a side the plan rolled over and
/// traced on the face beyond (row `PF80`, [`crate::tangent_roll`]) carries only the strip's
/// changes, its round being the chain's traced face.
#[derive(Debug, Clone, PartialEq)]
pub struct Roll {
    chain: usize,
    edge: EdgeId,
    off: FaceId,
    onto: FaceId,
    far: EdgeId,
    far_reversed: bool,
    /// The strip's side edges (a band's seam, if it has one).
    sides: Vec<EdgeId>,
    /// The far edge's vertices.
    far_ends: Vec<VertexId>,
    /// The face across's edges re-ended at the far vertices (none for a band).
    trims: Vec<EdgeId>,
    /// The end faces, each with the side edge it lets go (none for a band, nor at a join
    /// onto the next strip rolled off).
    ends: Vec<(FaceId, EdgeId)>,
    /// The rounded edge's end vertices, where the trims' new ends are made.
    at: [VertexId; 2],
    /// The closed form's round and face; `None` for a traced roll.
    closed: Option<(Blend, BlendFace)>,
}

impl Roll {
    /// The chain's index in [`Plan::chains`].
    #[must_use]
    pub const fn chain(&self) -> usize {
        self.chain
    }

    /// The rounded edge.
    #[must_use]
    pub const fn edge(&self) -> EdgeId {
        self.edge
    }

    /// The face the rail leaves, consumed by the round.
    #[must_use]
    pub const fn off(&self) -> FaceId {
        self.off
    }

    /// The face across it, trimmed back (or run on) to the round's crossing.
    #[must_use]
    pub const fn onto(&self) -> FaceId {
        self.onto
    }

    /// The round's definition: between the kept face and the one it rolled off, continued;
    /// `None` for a traced roll.
    #[must_use]
    pub fn blend(&self) -> Option<&Blend> {
        self.closed.as_ref().map(|c| &c.0)
    }

    /// The face: rail 0 on the kept face, rail 1 the crossing on [`Roll::onto`], cut by the
    /// end faces; `None` for a traced roll, whose face is the chain's.
    #[must_use]
    pub fn face(&self) -> Option<&BlendFace> {
        self.closed.as_ref().map(|c| &c.1)
    }
}

/// The overflows of a plan, each built across in plan order ([`plan_overflow`]).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct OverflowPlan {
    rolls: Vec<Roll>,
}

impl OverflowPlan {
    /// The rolls, in plan order.
    #[must_use]
    pub fn rolls(&self) -> &[Roll] {
        &self.rolls
    }

    /// Chain `chain`'s roll in closed form, where it overflows.
    #[must_use]
    pub fn roll(&self, chain: usize) -> Option<&Roll> {
        self.rolls
            .iter()
            .find(|r| r.chain == chain && r.closed.is_some())
    }

    /// The edge on `face` a rail of `edge` takes the place of, and whether it runs against
    /// the rail: the far edge on a roll's face across, else `edge` itself.
    pub(crate) fn replaced(&self, face: FaceId, edge: EdgeId) -> (EdgeId, bool) {
        self.rolls
            .iter()
            .find(|r| r.edge == edge && r.onto == face)
            .map_or((edge, false), |r| (r.far, r.far_reversed))
    }

    /// Whether a roll removes `edge` with the face it rolled off.
    pub(crate) fn removes(&self, edge: EdgeId) -> bool {
        self.rolls
            .iter()
            .any(|r| r.sides.contains(&edge) || r.far == edge)
    }

    /// Each re-end a roll adds: the face across's edge at a far vertex, that vertex, and the
    /// old vertex of the rounded edge its new end is made at.
    pub(crate) fn reends(&self) -> Vec<(EdgeId, VertexId, VertexId)> {
        let mut out = Vec::with_capacity(2 * self.rolls.len());
        for r in &self.rolls {
            for ((u, w), v) in r.trims.iter().zip(r.far_ends.iter().copied()).zip(r.at) {
                // two strips joined at `v` share the edge between their faces across
                if !out.contains(&(*u, w, v)) {
                    out.push((*u, w, v));
                }
            }
        }
        out
    }

    /// Clears the draft for the rolls before their rails are written: each face rolled off
    /// goes, and each end face lets go of the strip's side edge.
    pub(crate) fn clear(&self, draft: &mut Draft) -> Result<(), InsertError> {
        for r in &self.rolls {
            draft
                .remove_face(r.off)
                .ok_or(InsertError::Loop { face: r.off })?;
            for &(g, s) in &r.ends {
                draft
                    .edit_face(g, |rec| {
                        for l in &mut rec.loops {
                            l.uses.retain(|u| u.edge != s);
                        }
                    })
                    .ok_or(InsertError::Loop { face: g })?;
            }
        }
        Ok(())
    }

    /// Removes what the rolls leave unused: the strips' far and side edges and far vertices.
    pub(crate) fn sweep(&self, draft: &mut Draft) {
        // two strips joined share a side edge and a far vertex, removed once
        let mut edges = Vec::new();
        let mut vertices = Vec::new();
        for r in &self.rolls {
            for x in core::iter::once(r.far).chain(r.sides.iter().copied()) {
                if !edges.contains(&x) {
                    edges.push(x);
                    draft.remove_edge(x);
                }
            }
            for w in r.far_ends.iter().copied() {
                if !vertices.contains(&w) {
                    vertices.push(w);
                    draft.remove_vertex(w);
                }
            }
        }
    }
}

/// Whether `leave` of the chain's run `run` is at a smooth vertex's cap ([`EndKind::AtSmooth`],
/// row `BL10`) or a set-back join of unequal rounds (row `BL14e`), and past it: its window
/// starts at or beyond the vertex's spine parameter.
pub(crate) fn past_cap(body: &Brep, plan: &Plan, chain: usize, run: usize, leave: &Leave) -> bool {
    past(body, plan, chain, run, leave, |v, edge| {
        // a join of unequal rounds is set back from the vertex (row `BL14e`): past it the
        // round is cut away, as at a cap
        match plan.corner(v).map(crate::Corner::kind) {
            Some(
                CornerKind::End(EndKind::AtSmooth { .. }) | CornerKind::Join(JoinKind::Unequal),
            ) => true,
            // a crowded end's free cap (rows BL14i, BL38a)
            Some(CornerKind::End(EndKind::OnEndFace)) => {
                matches!(crate::free_cap::free_cap(body, plan, v, edge), Ok(Some(_)))
            }
            _ => false,
        }
    })
}

/// Whether `leave` of the chain's run `run` is past a concave N x N corner (row `PT67h`, the
/// pin's `FilletCornerKind::ConcaveNByN`): its window starts at or beyond the vertex's spine
/// parameter. The corner's face cuts the rail off at its crossing on the face before the
/// vertex, so the part past it is never built; the pin has no overflow there.
pub(crate) fn past_nxn(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    chain: usize,
    run: usize,
    leave: &Leave,
) -> bool {
    past(body, plan, chain, run, leave, |v, _| {
        plan.corner(v)
            .is_some_and(|c| crate::corner::concave_nxn(plan, asks, c))
    })
}

/// Whether a rail of the plan leaves past `v` (row `PT67h`): an [`Overflow::Leaves`] whose
/// window starts at or beyond `v`'s spine parameter.
pub(crate) fn leaves_past(body: &Brep, plan: &Plan, v: VertexId) -> bool {
    plan.overflows().iter().any(|o| match *o {
        Overflow::Leaves { chain, run, leave } => {
            past(body, plan, chain, run, &leave, |at, _| at == v)
        }
        _ => false,
    })
}

/// Whether `leave` of the chain's run `run` lies past the vertex it leaves at, a vertex `at`
/// accepts (given with the run's edge).
fn past(
    body: &Brep,
    plan: &Plan,
    chain: usize,
    run: usize,
    leave: &Leave,
    at: impl FnOnce(VertexId, EdgeId) -> bool,
) -> bool {
    let Some(r) = plan
        .chains()
        .get(chain)
        .and_then(crate::Planned::trace)
        .and_then(|t| t.runs().get(run))
    else {
        return false;
    };
    let Some(edge) = body.edge(r.edge()) else {
        return false;
    };
    let EdgeShape::Curve { interval, .. } = edge.shape() else {
        return false;
    };
    let end = leave.end();
    let v = if end == 0 {
        edge.start().id()
    } else {
        edge.end().id()
    };
    let [a, b] = leave.t();
    at(v, r.edge())
        && if end == 0 {
            a.max(b) <= interval.min()
        } else {
            a.min(b) >= interval.max()
        }
}

/// The plan's overflows built across, in plan order (rows `BL16`, research 80): each
/// [`Overflow::Off`] chain's roll, solved in closed form from the body and the plan (an off
/// chain has no trace, so this reads the body, not the trace's leaves). An
/// [`Overflow::Unsettled`] run is left to the faces' step, which refuses it.
///
/// # Errors
///
/// [`InsertError::Unrolled`] with its [`RollWhy`] for an overflow not built yet, and a
/// [`InsertError::Geom`] or [`InsertError::Plan`] cause where a closed form or the reading
/// fails.
pub fn plan_overflow(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    tol: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<OverflowPlan, InsertError> {
    let mut rolls = Vec::new();
    for o in plan.overflows() {
        let refuse = |why| InsertError::Unrolled {
            overflow: Box::new(*o),
            why,
        };
        match *o {
            Overflow::Unsettled { .. } => {}
            // a rail leaving past a smooth vertex's cap is cut off by the cap (row BL10)
            Overflow::Leaves { chain, run, leave } if past_cap(body, plan, chain, run, &leave) => {}
            // a rail leaving past a concave N x N corner is cut off by its face (row PT67h)
            Overflow::Leaves { chain, run, leave }
                if past_nxn(body, plan, asks, chain, run, &leave) => {}
            // an end's overflow is found after the faces are solved, never in a plan
            Overflow::Leaves { .. } | Overflow::End { .. } => {
                return Err(refuse(RollWhy::Partway));
            }
            Overflow::Off { chain, edge, face } => {
                budget.charge(1)?;
                let at = At {
                    body,
                    plan,
                    chain,
                    edge,
                    off: face,
                    tol,
                    res,
                };
                match at.roll(asks, budget, stop)? {
                    Ok(r) => rolls.push(r),
                    Err(why) => return Err(refuse(why)),
                }
            }
        }
    }
    // the sides traced on the face beyond (row PF80): the strip each rolled off goes, its
    // far edge replaced by the rail
    for r in plan.rolled_over() {
        let Some(chain) = plan
            .chains()
            .iter()
            .position(|c| c.chain().links().iter().any(|l| l.edge() == r.edge))
        else {
            continue;
        };
        let o = Overflow::Off {
            chain,
            edge: r.edge,
            face: r.off,
        };
        let refuse = |why| InsertError::Unrolled {
            overflow: Box::new(o),
            why,
        };
        budget.charge(1)?;
        let at = At {
            body,
            plan,
            chain,
            edge: r.edge,
            off: r.off,
            tol,
            res,
        };
        let strip = match at.strip()? {
            Ok(x) if x.far == r.far && x.onto == r.onto => x,
            Ok(_) => return Err(refuse(RollWhy::NotStrip { face: r.off })),
            Err(why) => return Err(refuse(why)),
        };
        rolls.push(Roll {
            chain,
            edge: r.edge,
            off: r.off,
            onto: r.onto,
            far: r.far,
            far_reversed: strip.far_reversed,
            sides: strip.s.to_vec(),
            far_ends: strip.w.to_vec(),
            trims: strip.u.to_vec(),
            ends: strip
                .g
                .iter()
                .zip(strip.s)
                .filter_map(|(g, s)| g.map(|g| (g, s)))
                .collect(),
            at: strip.v,
            closed: None,
        });
    }
    Ok(OverflowPlan { rolls })
}

/// One off chain being rolled.
struct At<'a> {
    body: &'a Brep,
    plan: &'a Plan,
    chain: usize,
    edge: EdgeId,
    off: FaceId,
    tol: f64,
    res: Resolution,
}

/// A strip's topology ([`At::strip`]): per end of the edge, its vertex `v`, the side edge
/// `s`, the far vertex `w`, the edge `t` on the kept face and `u` on the face across, and the
/// end face `g` (`t` and `g` none at a join onto the next strip rolled off); the far edge,
/// whether it runs against the edge, and the face across.
struct StripAt {
    v: [VertexId; 2],
    s: [EdgeId; 2],
    w: [VertexId; 2],
    far: EdgeId,
    far_reversed: bool,
    t: [Option<EdgeId>; 2],
    u: [EdgeId; 2],
    g: [Option<FaceId>; 2],
    onto: FaceId,
}

/// What the roll is refused for, or the error it stops on.
type Rolled = Result<Result<Roll, RollWhy>, InsertError>;

/// `Err(why)` out of a [`Rolled`].
macro_rules! why {
    ($e:expr) => {
        match $e {
            Ok(x) => x,
            Err(why) => return Ok(Err(why)),
        }
    };
}

impl At<'_> {
    fn geom(&self, cause: GeomError) -> InsertError {
        InsertError::Geom {
            chain: self.chain,
            cause,
        }
    }

    fn pcurve(&self, c: &Curve, s: &Surface, over: Extent1d) -> Result<Curve2, InsertError> {
        pcurve_of(c, s, over, self.res).map_err(|cause| {
            self.geom(GeomError::Pcurve {
                edge: self.edge,
                cause,
            })
        })
    }

    fn ends(&self, e: EdgeId) -> Result<[VertexId; 2], RollWhy> {
        self.body
            .edge(e)
            .map(scx_brep::Edge::ends)
            .ok_or(RollWhy::NotLine { edge: e })
    }

    fn line(&self, e: EdgeId) -> Result<(Line, Extent1d), RollWhy> {
        match self.body.edge(e).map(scx_brep::Edge::shape) {
            Some(EdgeShape::Curve {
                curve: Curve::Line(l),
                interval,
            }) => Ok((*l, *interval)),
            _ => Err(RollWhy::NotLine { edge: e }),
        }
    }

    /// The edge's two end points.
    fn segment(&self, e: EdgeId) -> Result<[Point3; 2], RollWhy> {
        let (l, i) = self.line(e)?;
        Ok([l.point(i.min()), l.point(i.max())])
    }

    fn plane(&self, f: FaceId) -> Result<Plane, RollWhy> {
        match self.body.face(f).map(scx_brep::Face::surface) {
            Some(Surface::Plane(p)) => Ok(*p),
            _ => Err(RollWhy::NotPlane { face: f }),
        }
    }

    fn surface(&self, f: FaceId) -> Result<Surface, RollWhy> {
        self.plane(f).map(Surface::Plane)
    }

    fn point(&self, v: VertexId) -> Result<Point3, RollWhy> {
        self.body
            .vertex(v)
            .map(scx_brep::Vertex::point)
            .ok_or(RollWhy::Crowded { vertex: v })
    }

    /// Every edge of `f`'s loops.
    fn face_edges(&self, f: FaceId) -> Vec<EdgeId> {
        let mut out: Vec<EdgeId> = self.body.face(f).map_or_else(Vec::new, |face| {
            face.uses().map(|u| u.record().edge).collect()
        });
        out.sort_unstable();
        out.dedup();
        out
    }

    fn faces_of(&self, e: EdgeId) -> Vec<FaceId> {
        self.body
            .edge(e)
            .map_or_else(Vec::new, |x| x.fins().map(|f| f.face).collect())
    }

    /// `v`'s edges, refused unless three.
    fn three(&self, v: VertexId) -> Result<Vec<EdgeId>, RollWhy> {
        let mut es: Vec<EdgeId> = self
            .body
            .vertex(v)
            .map_or_else(Vec::new, |x| x.edges().map(scx_brep::Edge::id).collect());
        es.sort_unstable();
        es.dedup();
        if es.len() == 3 {
            Ok(es)
        } else {
            Err(RollWhy::Crowded { vertex: v })
        }
    }

    /// The one edge of `among` other than `not` that ends at `v`.
    fn at(&self, among: &[EdgeId], not: &[EdgeId], v: VertexId) -> Result<EdgeId, RollWhy> {
        let got: Vec<EdgeId> = among
            .iter()
            .copied()
            .filter(|x| !not.contains(x) && self.ends(*x).is_ok_and(|e| e.contains(&v)))
            .collect();
        match got.as_slice() {
            [x] => Ok(*x),
            _ => Err(RollWhy::Crowded { vertex: v }),
        }
    }

    /// The strip the face rolled off is along the chain's one edge, and its neighbours: the side
    /// edges, the far edge and its vertices, the corners' edges on the kept face and the face
    /// across, the end faces and the face across (the strip's topology, which a closed-form
    /// roll and a traced one change alike).
    fn strip(&self) -> Result<Result<StripAt, RollWhy>, InsertError> {
        let (body, e, off) = (self.body, self.edge, self.off);
        let [v0, v1] = why!(self.ends(e));
        // the strip: E, s0 at v0, E2, s1 at v1
        let strip = self.face_edges(off);
        let one_loop = body.face(off).is_some_and(|f| f.loops().len() == 1);
        if !(one_loop && strip.len() == 4 && strip.contains(&e)) {
            return Ok(Err(RollWhy::NotStrip { face: off }));
        }
        let s0 = why!(self.at(&strip, &[e], v0));
        let s1 = why!(self.at(&strip, &[e], v1));
        let far = strip.iter().copied().find(|x| ![e, s0, s1].contains(x));
        let Some(far) = far else {
            return Ok(Err(RollWhy::NotStrip { face: off }));
        };
        let other_end = |s: EdgeId, v: VertexId| -> Result<VertexId, RollWhy> {
            match self.ends(s)? {
                [a, b] if a == v && b != v => Ok(b),
                [a, b] if b == v && a != v => Ok(a),
                _ => Err(RollWhy::NotStrip { face: off }),
            }
        };
        let w0 = why!(other_end(s0, v0));
        let w1 = why!(other_end(s1, v1));
        let far_ends = why!(self.ends(far));
        let far_reversed = if far_ends == [w0, w1] {
            false
        } else if far_ends == [w1, w0] {
            true
        } else {
            return Ok(Err(RollWhy::NotStrip { face: off }));
        };
        for v in [v0, v1] {
            why!(self.three(v));
        }
        let onto = self.faces_of(far).into_iter().find(|f| *f != off);
        let Some(onto) = onto else {
            return Ok(Err(RollWhy::NotStrip { face: off }));
        };
        // each end: an end face at v, with t on the kept face and u on the face across, or
        // (row `PF80`) a join of the chain onto the next strip rolled off, whose side edge
        // both strips share and whose far edge meets this one's at w beside u, the edge
        // between the two faces across
        let mut t = [None; 2];
        let mut u = [e; 2];
        let mut g = [None; 2];
        for (k, (v, (s, w))) in [(v0, (s0, w0)), (v1, (s1, w1))].into_iter().enumerate() {
            let c = self.plan.corner(v);
            let next = self.faces_of(s).into_iter().find(|f| *f != off);
            let Some(next) = next else {
                return Ok(Err(RollWhy::NotStrip { face: off }));
            };
            let joined = c.is_some_and(|c| matches!(c.kind(), CornerKind::Join(_)))
                && self.plan.rolled_over().iter().any(|r| r.off == next);
            let (uk, tk, gk) = if joined {
                let next_edges = self.face_edges(next);
                let at_w = why!(self.edges_at(w));
                let next_far = at_w
                    .iter()
                    .copied()
                    .find(|x| *x != s && next_edges.contains(x));
                let rest: Vec<EdgeId> = at_w
                    .iter()
                    .copied()
                    .filter(|x| ![s, far].contains(x) && Some(*x) != next_far)
                    .collect();
                let (4, Some(_), [uk]) = (at_w.len(), next_far, rest.as_slice()) else {
                    return Ok(Err(RollWhy::Crowded { vertex: w }));
                };
                if !self.faces_of(*uk).contains(&onto) {
                    return Ok(Err(RollWhy::NotStrip { face: off }));
                }
                (*uk, None, None)
            } else {
                let ok = c.is_some_and(|c| {
                    c.kind() == CornerKind::End(EndKind::OnEndFace)
                        && c.others().len() == 2
                        && c.others().contains(&s)
                });
                let tk = c.and_then(|c| c.others().iter().copied().find(|x| *x != s));
                let (true, Some(tk)) = (ok, tk) else {
                    return Ok(Err(RollWhy::Crowded { vertex: v }));
                };
                let es = why!(self.three(w));
                let uk = why!(self.at(&es, &[s, far], w));
                let bounds = |x: EdgeId| self.faces_of(x).contains(&next);
                if !(bounds(tk) && bounds(uk)) {
                    return Ok(Err(RollWhy::NotStrip { face: off }));
                }
                (uk, Some(tk), Some(next))
            };
            if let (Some(us), Some(ts), Some(gs)) = (u.get_mut(k), t.get_mut(k), g.get_mut(k)) {
                *us = uk;
                *ts = tk;
                *gs = gk;
            }
        }
        // another chain changing these faces comes first or after: not settled
        for (c, other) in self.plan.chains().iter().enumerate() {
            if c == self.chain {
                continue;
            }
            for link in other.chain().links() {
                let x = link.edge();
                let fs = self.faces_of(x);
                let ends = self.ends(x).unwrap_or([v0, v0]);
                let touches = fs
                    .iter()
                    .any(|f| [off, onto].contains(f) || g.contains(&Some(*f)))
                    || ends.iter().any(|v| [w0, w1].contains(v));
                if touches {
                    return Ok(Err(RollWhy::Interacts { chain: c }));
                }
            }
        }
        Ok(Ok(StripAt {
            v: [v0, v1],
            s: [s0, s1],
            w: [w0, w1],
            far,
            far_reversed,
            t,
            u,
            g,
            onto,
        }))
    }

    /// `v`'s edges, each once.
    fn edges_at(&self, v: VertexId) -> Result<Vec<EdgeId>, RollWhy> {
        let mut es: Vec<EdgeId> = self
            .body
            .vertex(v)
            .ok_or(RollWhy::Crowded { vertex: v })?
            .edges()
            .map(scx_brep::Edge::id)
            .collect();
        es.sort_unstable();
        es.dedup();
        Ok(es)
    }

    fn roll(&self, asks: &[BlendAsk], budget: &mut Budget, stop: &Stop) -> Rolled {
        let (body, e, off, tol) = (self.body, self.edge, self.off, self.tol);
        let planned = self
            .plan
            .chains()
            .get(self.chain)
            .ok_or_else(|| self.geom(GeomError::NoChain { chain: self.chain }))?;
        if planned.chain().links().len() == 1 && planned.chain().is_closed() {
            return self.rim(planned, asks, budget, stop);
        }
        if planned.chain().links().len() != 1 || planned.chain().is_closed() {
            return Ok(Err(RollWhy::Chain));
        }
        let ask = asks
            .get(planned.ask())
            .ok_or_else(|| InsertError::Plan(PlanError::NoEdges { ask: planned.ask() }))?;
        let (Some(r), Section::Circle) = (ask.size.radius(), ask.section) else {
            return Ok(Err(RollWhy::Section));
        };
        let rr = r.mm();
        let (l, span) = why!(self.line(e));
        let StripAt {
            v: [v0, v1],
            s: [s0, s1],
            w: [w0, w1],
            far,
            far_reversed,
            t,
            u,
            g,
            onto,
        } = why!(self.strip()?);
        let ([Some(t0), Some(t1)], [Some(g0), Some(g1)]) = (t, g) else {
            return Ok(Err(RollWhy::Chain));
        };
        let (t, g) = ([t0, t1], [g0, g1]);
        // the feet: the ball's centre is `rr` off both planes on their sides
        let tm = span.mid();
        let reading = read(body, e, tm, budget, stop)
            .map_err(|cause| InsertError::Plan(PlanError::trace(planned.ask(), cause)))?;
        let (sides, _) = decide_sides(body, e, &reading, rr)
            .map_err(|cause| InsertError::Plan(PlanError::trace(planned.ask(), cause)))?;
        let kon = match reading.faces {
            [a, b] if b == off && a != off => 0,
            [a, b] if a == off && b != off => 1,
            _ => return Ok(Err(RollWhy::NotStrip { face: off })),
        };
        let on = reading.faces.get(kon).copied().unwrap_or(off);
        let [n0, n1] = reading.n;
        let [g0s, g1s] = sides.map(scx_surface::blend::Side::sign);
        let gram = n0.dot(n1);
        let det = 1.0 - gram * gram;
        if !(det.abs() > 1e-12) {
            return Ok(Err(RollWhy::NotExact));
        }
        let alpha = rr * (g0s - gram * g1s) / det;
        let beta = rr * (g1s - gram * g0s) / det;
        let lift = n0 * alpha + n1 * beta;
        let (f0, f1) = (lift - n0 * (g0s * rr), lift - n1 * (g1s * rr));
        let pm = l.point(tm);
        let axis = pm + lift;
        let dir = l.direction();
        let du = dir / dir.length();
        let (lift_on, lift_off) = if kon == 0 { (f0, f1) } else { (f1, f0) };
        let rail_on = why!(Line::new(l.origin() + lift_on, dir).map_err(|_| RollWhy::NotExact));
        let rail_off = why!(Line::new(l.origin() + lift_off, dir).map_err(|_| RollWhy::NotExact));
        let (cross, n3) =
            why!(self.plane_crossing(onto, off, axis, du, pm, lift, [lift_on, lift_off], &l));
        // the new ends, where each rail meets the end planes
        let [g0, g1] = g;
        let gp = [why!(self.plane(g0)), why!(self.plane(g1))];
        let meet = |line: &Line, p: &Plane| -> Result<f64, RollWhy> {
            let n: Vec3 = p.frame().z().into();
            let den = line.direction().dot(n);
            let t = (p.frame().origin() - line.origin()).dot(n) / den;
            if den.abs() > 1e-9 && t.is_finite() {
                Ok(t)
            } else {
                Err(RollWhy::Blocked { face: off })
            }
        };
        let [ga, gb] = gp;
        let [t0, t1] = t;
        let [u0, u1] = u;
        let over = |line: &Line| -> Result<Extent1d, RollWhy> {
            let (a, b) = (meet(line, &ga)?, meet(line, &gb)?);
            Extent1d::new(a, b)
                .filter(|x| x.length() > tol)
                .ok_or(RollWhy::Blocked { face: g0 })
        };
        let o_on = why!(over(&rail_on));
        let o_x = why!(over(&cross));
        let rail_pts = [rail_on.point(o_on.min()), rail_on.point(o_on.max())];
        let cross_pts = [cross.point(o_x.min()), cross.point(o_x.max())];
        let [p0, p1, q0, q1] = [
            why!(self.point(v0)),
            why!(self.point(v1)),
            why!(self.point(w0)),
            why!(self.point(w1)),
        ];
        let [r0, r1] = rail_pts;
        let [c0, c1] = cross_pts;
        // the regions the roll changes, clear of every other edge of their faces
        let n_on: Vec3 = why!(self.plane(on)).frame().z().into();
        why!(self.clear_of(on, n_on, [p0, p1, r1, r0], &[e, t0, t1]));
        why!(self.clear_of(onto, n3, [q0, q1, c1, c0], &[far, u0, u1]));
        let corners = [
            (g0, ga, [r0, p0, q0, c0], [s0, t0, u0], [v0, w0]),
            (g1, gb, [r1, p1, q1, c1], [s1, t1, u1], [v1, w1]),
        ];
        for (gk, pk, quad, [sk, tk, uk], [vk, wk]) in corners {
            let n: Vec3 = pk.frame().z().into();
            let [rk, _, _, ck] = quad;
            why!(self.clear_of(gk, n, quad, &[sk, tk, uk]));
            // each new end on the edge it trims: t from v, u from w (run on past w allowed)
            why!(self.lies_on(tk, vk, rk, false, on));
            why!(self.lies_on(uk, wk, ck, true, onto));
        }
        // the definition, continued: supports in the order kept, rolled off
        let s_on = why!(self.surface(on));
        let s_off = why!(self.surface(off));
        let side_on = sides
            .get(kon)
            .copied()
            .unwrap_or(scx_surface::blend::Side::Front);
        let side_off = sides
            .get(1 - kon)
            .copied()
            .unwrap_or(scx_surface::blend::Side::Front);
        let c_on = Curve::Line(rail_on);
        let c_off = Curve::Line(rail_off);
        let c_x = Curve::Line(cross);
        let all = Extent1d::new(span.min().min(o_on.min()), span.max().max(o_on.max()))
            .ok_or_else(|| self.geom(GeomError::Empty { edge: e }))?;
        let supports = [
            Support::new(
                Arc::new(s_on.clone()),
                side_on,
                self.pcurve(&c_on, &s_on, all)?,
            ),
            Support::new(
                Arc::new(s_off.clone()),
                side_off,
                self.pcurve(&c_off, &s_off, all)?,
            ),
        ];
        let blend = why!(
            Blend::new(supports, Curve::Line(l), Size::Constant(r), Section::Circle)
                .map_err(|_| RollWhy::NotExact)
        );
        let Some(round @ ExactRound::Cylinder(cyl)) = blend.exact() else {
            return Ok(Err(RollWhy::NotExact));
        };
        let za: Vec3 = cyl.frame().z().into();
        let off_axis = axis - cyl.frame().origin();
        let off_axis = off_axis - za * off_axis.dot(za);
        if !(off_axis.length() <= tol && (cyl.radius().mm() - rr).abs() <= tol) {
            return Ok(Err(RollWhy::NotExact));
        }
        let surface = round.surface();
        let s_onto = why!(self.surface(onto));
        let rails = [
            FaceRail {
                face: on,
                on_blend: self.pcurve(&c_on, &surface, o_on)?,
                on_support: self.pcurve(&c_on, &s_on, o_on)?,
                curve: c_on,
                over: o_on,
                closed_form: true,
                bound: Some(0.0),
                pole: false,
            },
            FaceRail {
                face: onto,
                on_blend: self.pcurve(&c_x, &surface, o_x)?,
                on_support: self.pcurve(&c_x, &s_onto, o_x)?,
                curve: c_x,
                over: o_x,
                closed_form: true,
                bound: Some(0.0),
                pole: false,
            },
        ];
        let mut ends = Vec::with_capacity(2);
        for (v, gk, rk, ck) in [(v0, g0, r0, c0), (v1, g1, r1, c1)] {
            budget.charge(1)?;
            let rib = self.cut(&surface, &rails, gk, [rk, ck])?;
            ends.push(FaceEnd::Cut {
                vertex: v,
                face: gk,
                rib,
            });
        }
        let ends: [FaceEnd; 2] = ends
            .try_into()
            .map_err(|_| self.geom(GeomError::Empty { edge: e }))?;
        Ok(Ok(Roll {
            chain: self.chain,
            edge: e,
            off,
            onto,
            far,
            far_reversed,
            sides: vec![s0, s1],
            far_ends: vec![w0, w1],
            trims: u.to_vec(),
            ends: vec![(g0, s0), (g1, s1)],
            at: [v0, v1],
            closed: Some((
                blend,
                BlendFace {
                    edge: e,
                    surface,
                    exact: Some(round),
                    proof: None,
                    sampled: None,
                    rails,
                    ends,
                    turned: [None, None],
                },
            )),
        }))
    }

    /// A closed circular rim rolled off a coaxial cylinder band onto the plane across it
    /// (row `BL36`): the rim of a disc or a hole whose round runs past the wall. The round is
    /// its torus; rail 0 the circle on the kept plane, rail 1 the circle where the torus
    /// crosses the plane across (the strip's closed form in the meridian, swept about the
    /// axis); its seam the ball's arc between them at the rim's vertex. The band (and its
    /// seam edge) is consumed and the far rim is replaced by the crossing.
    fn rim(
        &self,
        planned: &crate::Planned,
        asks: &[BlendAsk],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Rolled {
        let (body, e, off, tol) = (self.body, self.edge, self.off, self.tol);
        let ask = asks
            .get(planned.ask())
            .ok_or_else(|| InsertError::Plan(PlanError::NoEdges { ask: planned.ask() }))?;
        let (Some(r), Section::Circle) = (ask.size.radius(), ask.section) else {
            return Ok(Err(RollWhy::Section));
        };
        let rr = r.mm();
        let (c, span) = why!(self.circle(e));
        let [v0, _] = why!(self.ends(e));
        let fr = c.frame();
        let (o, a): (Point3, Vec3) = (fr.origin(), fr.z().into());
        let not_band = RollWhy::NotStrip { face: off };
        // the band: a cylinder about the rim's axis of its radius, bounded by the rim, a far
        // rim and at most a seam line
        let Some(Surface::Cylinder(cy)) = body.face(off).map(scx_brep::Face::surface) else {
            return Ok(Err(RollWhy::NotPlane { face: off }));
        };
        let cz: Vec3 = cy.frame().z().into();
        let co = cy.frame().origin() - o;
        if !((cy.radius().mm() - c.radius().mm()).abs() <= tol
            && cz.cross(a).length() <= 1e-9
            && (co - a * co.dot(a)).length() <= tol)
        {
            return Ok(Err(not_band));
        }
        let band = self.face_edges(off);
        let mut far = None;
        let mut seam = None;
        for x in band.iter().copied().filter(|x| *x != e) {
            match self.body.edge(x).map(scx_brep::Edge::shape) {
                Some(EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }) if seam.is_none() => seam = Some(x),
                Some(EdgeShape::Curve {
                    curve: Curve::Circle(_),
                    ..
                }) if far.is_none() => far = Some(x),
                _ => return Ok(Err(not_band)),
            }
        }
        let Some(far) = far else {
            return Ok(Err(not_band));
        };
        let (c2, _) = why!(self.circle(far));
        let f2 = c2.frame();
        let d2 = f2.origin() - o;
        let z_far = d2.dot(a);
        if !((c2.radius().mm() - c.radius().mm()).abs() <= tol
            && Vec3::from(f2.z()).cross(a).length() <= 1e-9
            && (d2 - a * z_far).length() <= tol)
        {
            return Ok(Err(not_band));
        }
        let [w0, w1] = why!(self.ends(far));
        if w0 != w1 {
            return Ok(Err(not_band));
        }
        if let Some(s) = seam
            && !(self
                .ends(s)
                .is_ok_and(|x| x.contains(&v0) && x.contains(&w0)))
        {
            return Ok(Err(not_band));
        }
        let onto = self.faces_of(far).into_iter().find(|f| *f != off);
        let Some(onto) = onto else {
            return Ok(Err(not_band));
        };
        // another chain changing these faces comes first or after: not settled
        let on_face = self.faces_of(e).into_iter().find(|f| *f != off);
        for (k, other) in self.plan.chains().iter().enumerate() {
            if k == self.chain {
                continue;
            }
            for link in other.chain().links() {
                let fs = self.faces_of(link.edge());
                if fs
                    .iter()
                    .any(|f| *f == off || *f == onto || Some(*f) == on_face)
                {
                    return Ok(Err(RollWhy::Interacts { chain: k }));
                }
            }
        }
        // the meridian at the rim's middle: the strip's closed forms
        let tm = span.mid();
        let reading = read(body, e, tm, budget, stop)
            .map_err(|cause| InsertError::Plan(PlanError::trace(planned.ask(), cause)))?;
        let (sides, _) = decide_sides(body, e, &reading, rr)
            .map_err(|cause| InsertError::Plan(PlanError::trace(planned.ask(), cause)))?;
        let kon = match reading.faces {
            [x, y] if y == off && x != off => 0,
            [x, y] if x == off && y != off => 1,
            _ => return Ok(Err(not_band)),
        };
        let on = reading.faces.get(kon).copied().unwrap_or(off);
        let p_on = why!(self.plane(on));
        let p3 = why!(self.plane(onto));
        let (n_on, n3): (Vec3, Vec3) = (p_on.frame().z().into(), p3.frame().z().into());
        if !(n_on.cross(a).length() <= 1e-9 && n3.cross(a).length() <= 1e-9) {
            return Ok(Err(RollWhy::NotPlane { face: onto }));
        }
        let [n0, n1] = reading.n;
        let [g0s, g1s] = sides.map(scx_surface::blend::Side::sign);
        let gram = n0.dot(n1);
        let det = 1.0 - gram * gram;
        if !(det.abs() > 1e-12) {
            return Ok(Err(RollWhy::NotExact));
        }
        let alpha = rr * (g0s - gram * g1s) / det;
        let beta = rr * (g1s - gram * g0s) / det;
        let lift = n0 * alpha + n1 * beta;
        let (ft0, ft1) = (lift - n0 * (g0s * rr), lift - n1 * (g1s * rr));
        let pm = c.point(tm);
        let centre = pm + lift;
        let (lift_on, lift_off) = if kon == 0 { (ft0, ft1) } else { (ft1, ft0) };
        let h = (centre - p3.frame().origin()).dot(n3);
        let s2 = rr * rr - h * h;
        if !(s2 > tol * rr) {
            return Ok(Err(RollWhy::NoCrossing));
        }
        // the crossing in the meridian: `B ± w sqrt(r² - h²)`, w the radial way
        let base = centre - n3 * h;
        let du = {
            let d = (pm - o) - a * (pm - o).dot(a);
            a.cross(d)
        };
        let Some(du) = du.normalized() else {
            return Ok(Err(RollWhy::NotExact));
        };
        let w = du.cross(n3);
        let (a_on, a_off) = (lift_on - lift, lift_off - lift);
        let on_arc = |x: Point3| {
            let v = x - centre;
            let (aa, ab, bb) = (a_on.dot(a_on), a_on.dot(a_off), a_off.dot(a_off));
            let (va, vb) = (v.dot(a_on), v.dot(a_off));
            let d = aa * bb - ab * ab;
            let c1 = (va * bb - vb * ab) / d;
            let c2 = (vb * aa - va * ab) / d;
            c1 >= -1e-9 && c2 >= -1e-9
        };
        let roots = [base + w * s2.sqrt(), base - w * s2.sqrt()];
        let hits: Vec<Point3> = roots.into_iter().filter(|x| on_arc(*x)).collect();
        let [x] = hits.as_slice() else {
            return Ok(Err(RollWhy::NoCrossing));
        };
        // (rho, z) about the rim's axis
        let rz = |q: Point3| {
            let d = q - o;
            let z = d.dot(a);
            ((d - a * z).length(), z)
        };
        let (rho_on, z_on) = rz(pm + lift_on);
        let (rho_off, z_off) = rz(pm + lift_off);
        let (rho_x, z_x) = rz(*x);
        let (rho_c, z_c) = rz(centre);
        let rho_e = c.radius().mm();
        if !(rho_on > tol && rho_x > tol && (z_x - z_far).abs() <= 4.0 * tol) {
            return Ok(Err(RollWhy::NoCrossing));
        }
        let ring = |rho: f64, z: f64| -> Result<scx_curve::Circle, RollWhy> {
            let frame =
                scx_num::frame::Frame::new(o + a * z, a, fr.x().into()).ok_or(RollWhy::NotExact)?;
            scx_curve::Circle::new(frame, Length::from_mm(rho), c.sense())
                .map_err(|_| RollWhy::NotExact)
        };
        let c_on = Curve::Circle(why!(ring(rho_on, z_on)));
        let c_off = Curve::Circle(why!(ring(rho_off, z_off)));
        let c_x = Curve::Circle(why!(ring(rho_x, z_x)));
        // the region the roll changes, clear of every other edge of the body
        let rho_lo = rho_e.min(rho_on).min(rho_x);
        let rho_hi = rho_e.max(rho_on).max(rho_x);
        let (z_lo, z_hi) = (z_on.min(z_x), z_on.max(z_x));
        let skip = [Some(e), Some(far), seam];
        for x in body.edges() {
            if skip.contains(&Some(x.id())) {
                continue;
            }
            let EdgeShape::Curve { curve, interval } = x.shape() else {
                continue;
            };
            let enters = match curve {
                Curve::Line(l) => seg_enters(
                    [l.point(interval.min()), l.point(interval.max())],
                    (o, a),
                    [rho_lo, rho_hi],
                    [z_lo, z_hi],
                    tol,
                ),
                Curve::Circle(k) => {
                    let d = k.frame().origin() - o;
                    let z = d.dot(a);
                    if !(Vec3::from(k.frame().z()).cross(a).length() <= 1e-9
                        && (d - a * z).length() <= tol)
                    {
                        return Ok(Err(RollWhy::NotLine { edge: x.id() }));
                    }
                    let rho = k.radius().mm();
                    rho > rho_lo + tol && rho < rho_hi - tol && z >= z_lo - tol && z <= z_hi + tol
                }
                _ => return Ok(Err(RollWhy::NotLine { edge: x.id() })),
            };
            if enters {
                return Ok(Err(RollWhy::Blocked { face: onto }));
            }
        }
        // the definition, continued: supports in the order kept, rolled off
        let s_on = Surface::Plane(p_on);
        let s_off = Surface::Cylinder(*cy);
        let side = |k: usize| {
            sides
                .get(k)
                .copied()
                .unwrap_or(scx_surface::blend::Side::Front)
        };
        let supports = [
            Support::new(
                Arc::new(s_on.clone()),
                side(kon),
                self.pcurve(&c_on, &s_on, span)?,
            ),
            Support::new(
                Arc::new(s_off.clone()),
                side(1 - kon),
                self.pcurve(&c_off, &s_off, span)?,
            ),
        ];
        let blend = why!(
            Blend::new(
                supports,
                Curve::Circle(c),
                Size::Constant(r),
                Section::Circle
            )
            .map_err(|_| RollWhy::NotExact)
        );
        let Some(round @ ExactRound::Torus(tor)) = blend.exact() else {
            return Ok(Err(RollWhy::NotExact));
        };
        let (rho_t, z_t) = rz(tor.frame().origin());
        if !(rho_t <= tol
            && (z_t - z_c).abs() <= tol
            && Vec3::from(tor.frame().z()).cross(a).length() <= 1e-9
            && (tor.major().mm() - rho_c).abs() <= tol
            && (tor.minor().mm() - rr).abs() <= tol)
        {
            return Ok(Err(RollWhy::NotExact));
        }
        let surface = round.surface();
        let s_onto = Surface::Plane(p3);
        let rails = [
            FaceRail {
                face: on,
                on_blend: self.pcurve(&c_on, &surface, span)?,
                on_support: self.pcurve(&c_on, &s_on, span)?,
                curve: c_on,
                over: span,
                closed_form: true,
                bound: Some(0.0),
                pole: false,
            },
            FaceRail {
                face: onto,
                on_blend: self.pcurve(&c_x, &surface, span)?,
                on_support: self.pcurve(&c_x, &s_onto, span)?,
                curve: c_x,
                over: span,
                closed_form: true,
                bound: Some(0.0),
                pole: false,
            },
        ];
        // the seam: the ball's arc at the rim's vertex, from the kept rail to the crossing
        budget.charge(1)?;
        let pv = c.point(span.min());
        let Some(radial) = ((pv - o) - a * (pv - o).dot(a)).normalized() else {
            return Ok(Err(RollWhy::NotExact));
        };
        let at = |rho: f64, z: f64| o + radial * rho + a * z;
        let (bc, f0, f1) = (at(rho_c, z_c), at(rho_on, z_on), at(rho_x, z_x));
        let (va, vb) = (f0 - bc, f1 - bc);
        let angle = scx_num::fmath::atan2(va.cross(vb).length(), va.dot(vb));
        let frame = why!(scx_num::frame::Frame::new(bc, va.cross(vb), va).ok_or(RollWhy::NotExact));
        let arc = why!(
            scx_curve::Circle::new(frame, r, scx_num::frame::Sense::Forward)
                .map_err(|_| RollWhy::NotExact)
        );
        let over =
            Extent1d::new(0.0, angle).ok_or_else(|| self.geom(GeomError::Empty { edge: e }))?;
        let curve = Curve::Circle(arc);
        let rib = Rib {
            grown: None,
            on_blend: self.pcurve(&curve, &surface, over)?,
            curve,
            over,
            on_face: None,
            sampled: None,
        };
        let far_reversed = turn(&c2).dot(turn(&c)) < 0.0;
        Ok(Ok(Roll {
            chain: self.chain,
            edge: e,
            off,
            onto,
            far,
            far_reversed,
            sides: seam.into_iter().collect(),
            far_ends: vec![w0],
            trims: Vec::new(),
            ends: Vec::new(),
            at: [v0, v0],
            closed: Some((
                blend,
                BlendFace {
                    edge: e,
                    surface,
                    exact: Some(round),
                    proof: None,
                    sampled: None,
                    rails,
                    ends: [
                        FaceEnd::Join {
                            vertex: v0,
                            rib: rib.clone(),
                        },
                        FaceEnd::Join { vertex: v0, rib },
                    ],
                    turned: [None, None],
                },
            )),
        }))
    }

    fn circle(&self, e: EdgeId) -> Result<(scx_curve::Circle, Extent1d), RollWhy> {
        match self.body.edge(e).map(scx_brep::Edge::shape) {
            Some(EdgeShape::Curve {
                curve: Curve::Circle(c),
                interval,
            }) => Ok((*c, *interval)),
            _ => Err(RollWhy::NotLine { edge: e }),
        }
    }

    /// Refused unless the convex quad `quad` on face `f` (normal `n`) is crossed by no edge
    /// of `f` but `skip`, which must all be lines; touching its boundary is no crossing.
    fn clear_of(
        &self,
        f: FaceId,
        n: Vec3,
        quad: [Point3; 4],
        skip: &[EdgeId],
    ) -> Result<(), RollWhy> {
        let blocked = RollWhy::Blocked { face: f };
        let m = convex_inward(quad, n).ok_or(blocked)?;
        for x in self.face_edges(f) {
            if skip.contains(&x) {
                continue;
            }
            let [a, b] = self.segment(x)?;
            if crosses(&quad, &m, a, b, self.tol) {
                return Err(blocked);
            }
        }
        Ok(())
    }

    /// Refused unless `p` lies on line edge `x` from its end `v` (past its far end is not
    /// allowed; before `v` only where `run_on`), not at `v`.
    fn lies_on(
        &self,
        x: EdgeId,
        v: VertexId,
        p: Point3,
        run_on: bool,
        f: FaceId,
    ) -> Result<(), RollWhy> {
        let blocked = RollWhy::Blocked { face: f };
        let [a, b] = self.segment(x)?;
        let ends = self.ends(x)?;
        let (from, to) = if ends.first() == Some(&v) {
            (a, b)
        } else {
            (b, a)
        };
        let d = to - from;
        let len2 = d.dot(d);
        let lam = (p - from).dot(d) / len2;
        let off_line = (from + d * lam - p).length();
        let eps = self.tol / len2.sqrt();
        let along = if run_on {
            lam.abs() > eps && lam < 1.0 - eps
        } else {
            lam > eps && lam < 1.0 - eps
        };
        if along && off_line <= 4.0 * self.tol {
            Ok(())
        } else {
            Err(blocked)
        }
    }

    /// The round cut by end face `g`: the closed-form piece through `ends`, between them.
    fn cut(
        &self,
        surface: &Surface,
        rails: &[FaceRail; 2],
        g: FaceId,
        ends: [Point3; 2],
    ) -> Result<Rib, InsertError> {
        let general = self.geom(GeomError::RibNeedsGeneral {
            edge: self.edge,
            face: g,
        });
        let face = self.body.face(g).ok_or_else(|| general.clone())?;
        let gs = face.surface();
        let Surface::Plane(gp) = gs else {
            return Err(general);
        };
        // the end face's box and the new ends on it (a run-on end lies outside the face)
        let fr = gp.frame();
        let uv = |p: Point3| {
            let d = p - fr.origin();
            Point2::new(d.dot(fr.x().into()), d.dot(fr.y().into()))
        };
        let mut pts: Vec<Point2> = ends.iter().map(|p| uv(*p)).collect();
        if let Some(b) = face.uv_box() {
            let (x, y) = (b.x_interval(), b.y_interval());
            pts.push(Point2::new(x.min(), y.min()));
            pts.push(Point2::new(x.max(), y.max()));
        }
        let fe = bounds(&pts)
            .and_then(|b| padded(&b))
            .ok_or_else(|| general.clone())?;
        let mut on = Vec::with_capacity(6);
        for r in rails {
            let o = r.over();
            for t in [o.min(), o.mid(), o.max()] {
                on.push(r.on_blend().point(t));
            }
        }
        let re = bounds(&on)
            .and_then(|b| padded(&b))
            .ok_or_else(|| general.clone())?;
        let reach = 4.0 * self.tol;
        let Closed::Solved(Intersection::Pieces { curves, .. }) =
            analytic::intersect(surface, &re, gs, &fe, [Accuracy::ZERO; 2], self.res)
        else {
            return Err(general);
        };
        for piece in curves {
            // A near pair's curve is no section to the zone, and a rib records no distance.
            if piece.near > Length::ZERO {
                continue;
            }
            let feet = ends.map(|q| piece.curve.invert(q, None).ok().map(|i| *i.foot()));
            let [Some(a), Some(b)] = feet else { continue };
            if !(a.distance <= reach && b.distance <= reach) {
                continue;
            }
            let (ta, mut tb) = (a.at, b.at);
            if matches!(piece.curve, Curve::Circle(_) | Curve::Ellipse(_)) {
                let tau = core::f64::consts::TAU;
                while tb - ta > 0.5 * tau {
                    tb -= tau;
                }
                while ta - tb > 0.5 * tau {
                    tb += tau;
                }
            }
            let Some(over) = Extent1d::new(ta.min(tb), ta.max(tb)).filter(|x| x.length() > 0.0)
            else {
                continue;
            };
            let on_blend = self.pcurve(&piece.curve, surface, over)?;
            let on_face = self.pcurve(&piece.curve, gs, over)?;
            return Ok(Rib {
                grown: None,
                curve: piece.curve,
                over,
                on_blend,
                on_face: Some(on_face),
                sampled: None,
            });
        }
        Err(general)
    }
}

impl At<'_> {
    /// Where the round of the strip crosses the plane across it (the plane case of
    /// [`At::roll`]): `B ± w sqrt(r² - h²)`, the root on the ball's arc between its feet,
    /// and the plane's normal.
    #[allow(clippy::too_many_arguments)]
    fn plane_crossing(
        &self,
        onto: FaceId,
        off: FaceId,
        axis: Point3,
        du: Vec3,
        pm: Point3,
        lift: Vec3,
        [lift_on, lift_off]: [Vec3; 2],
        l: &Line,
    ) -> Result<(Line, Vec3), RollWhy> {
        let rr = (lift_on - lift).length();
        let tol = self.tol;
        let p3 = self.plane(onto)?;
        let n3: Vec3 = p3.frame().z().into();
        let q3 = p3.frame().origin();
        if !(n3.dot(du).abs() <= 1e-9) {
            return Err(RollWhy::NotStrip { face: off });
        }
        let h = (axis - q3).dot(n3);
        let s2 = rr * rr - h * h;
        if !(s2 > tol * rr) {
            return Err(RollWhy::NoCrossing);
        }
        let base = axis - n3 * h;
        let w = du.cross(n3);
        let (a_on, a_off) = (lift_on - lift, lift_off - lift);
        let on_arc = |x: Point3| {
            let v = x - axis;
            let (aa, ab, bb) = (a_on.dot(a_on), a_on.dot(a_off), a_off.dot(a_off));
            let (va, vb) = (v.dot(a_on), v.dot(a_off));
            let d = aa * bb - ab * ab;
            let c1 = (va * bb - vb * ab) / d;
            let c2 = (vb * aa - va * ab) / d;
            c1 >= -1e-9 && c2 >= -1e-9
        };
        let roots = [base + w * s2.sqrt(), base - w * s2.sqrt()];
        let hits: Vec<Point3> = roots.into_iter().filter(|x| on_arc(*x)).collect();
        let [x] = hits.as_slice() else {
            return Err(RollWhy::NoCrossing);
        };
        let cross =
            Line::new(l.origin() + (*x - pm), l.direction()).map_err(|_| RollWhy::NotExact)?;
        Ok((cross, n3))
    }
}

/// Each side's inward normal of the convex quad `q` in the plane of normal `n`, or `None`
/// where it is not convex (or folds to a line).
fn convex_inward(q: [Point3; 4], n: Vec3) -> Option<[Vec3; 4]> {
    let [a, b, c, d] = q;
    let sides = [b - a, c - b, d - c, a - d];
    let [s0, s1, s2, s3] = sides;
    let turns = [s0.cross(s1), s1.cross(s2), s2.cross(s3), s3.cross(s0)].map(|t| t.dot(n));
    let sign = if turns.iter().all(|t| *t > 0.0) {
        1.0
    } else if turns.iter().all(|t| *t < 0.0) {
        -1.0
    } else {
        return None;
    };
    Some(sides.map(|s| n.cross(s) * sign))
}

/// Whether segment `a b` runs into the open quad `q` (inward normals `m`) deeper than `tol`
/// (Cyrus-Beck clipping).
fn crosses(q: &[Point3; 4], m: &[Vec3; 4], a: Point3, b: Point3, tol: f64) -> bool {
    let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
    let d = b - a;
    for (qk, mk) in q.iter().zip(m) {
        let margin = tol * mk.length();
        let num = mk.dot(a - *qk) - margin;
        let den = mk.dot(d);
        if den == 0.0 {
            if num <= 0.0 {
                return false;
            }
            continue;
        }
        let at = -num / den;
        if den > 0.0 {
            lo = lo.max(at);
        } else {
            hi = hi.min(at);
        }
        if lo >= hi {
            return false;
        }
    }
    lo < hi
}

/// The box of `points`.
fn bounds(points: &[Point2]) -> Option<Extent2d> {
    let (mut lo, mut hi) = (
        Point2::new(f64::INFINITY, f64::INFINITY),
        Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY),
    );
    for p in points {
        lo = Point2::new(lo.x.min(p.x), lo.y.min(p.y));
        hi = Point2::new(hi.x.max(p.x), hi.y.max(p.y));
    }
    Extent2d::from_bounds(lo.x, lo.y, hi.x, hi.y)
}

/// `b` widened by [`PAD`] of each side (and a little where a side has no width).
fn padded(b: &Extent2d) -> Option<Extent2d> {
    let (x, y) = (b.x_interval(), b.y_interval());
    let px = PAD * x.length() + 1e-6;
    let py = PAD * y.length() + 1e-6;
    Extent2d::from_bounds(x.min() - px, y.min() - py, x.max() + px, y.max() + py)
}

/// The way a circle runs about its frame's axis.
fn turn(c: &scx_curve::Circle) -> Vec3 {
    let z: Vec3 = c.frame().z().into();
    match c.sense() {
        scx_num::frame::Sense::Forward => z,
        scx_num::frame::Sense::Reversed => -z,
    }
}

/// Whether segment `ends` enters the open annulus `rho` in `(lo, hi)` about the axis
/// `(o, a)` (`a` unit) within the closed slab `z` in `[z_lo, z_hi]`, each by `tol`. Along a
/// line `z` is linear and the radial offset `r0 + s dr` is too, so `rho` is least at the
/// clamped foot `s = -(r0 . dr) / |dr|²` and most at an end of the piece in the slab.
fn seg_enters(
    ends: [Point3; 2],
    (o, a): (Point3, Vec3),
    [lo, hi]: [f64; 2],
    [z_lo, z_hi]: [f64; 2],
    tol: f64,
) -> bool {
    let [p, q] = ends;
    let (d0, dd) = (p - o, q - p);
    let (z0, dz) = (d0.dot(a), dd.dot(a));
    let (r0, dr) = (d0 - a * z0, dd - a * dz);
    let (mut s0, mut s1) = (0.0_f64, 1.0_f64);
    if dz.abs() <= f64::EPSILON {
        if z0 < z_lo - tol || z0 > z_hi + tol {
            return false;
        }
    } else {
        let (a0, a1) = ((z_lo - tol - z0) / dz, (z_hi + tol - z0) / dz);
        s0 = s0.max(a0.min(a1));
        s1 = s1.min(a0.max(a1));
        if s0 > s1 {
            return false;
        }
    }
    let rho = |s: f64| (r0 + dr * s).length();
    let dd2 = dr.dot(dr);
    let foot = if dd2 > 0.0 {
        (-r0.dot(dr) / dd2).clamp(s0, s1)
    } else {
        s0
    };
    let most = rho(s0).max(rho(s1));
    let least = rho(foot).min(rho(s0)).min(rho(s1));
    most > lo + tol && least < hi - tol
}
