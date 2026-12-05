// Written for solidcorex. Apache-2.0.
//! Beads for a set of picked joints on one or several parts (research 86 task WE2, row
//! `LP3-A`: the pin's `beads_among`).
//!
//! [`beads`] lays a bead along every picked joint with one crown (a weld has one profile).
//! A joint is an edge of one part ([`BeadJoint::Edge`], built as [`bead`](crate::bead()) builds it) or two
//! faces, of one part or two, along a curve where they meet ([`BeadJoint::Faces`]: a gusset
//! on a plate against a tube is three joints, gusset and plate, gusset and tube, tube and
//! plate). Each bead is a function of its own joint, its parts and the crown alone, so the
//! beads are the same whatever order the joints are listed in or what else is picked, and
//! the failures are reported as a set, not as the first one met.
//!
//! Beads meet at a corner where their joints' ends lie within the weld's fit (0.01 mm, the
//! pin's `WELD_FIT_TOLERANCE`) of each other, not only at a vertex two edges share. The
//! corners are built as the pin's `corner_beads` builds them (row `PF530`,
//! [`crate::corner`]): two joints that run on share one square end; an inside corner at 90°
//! or more is joined as it is; below 90° each bead is cut at the other's wall, its toes
//! behind that wall counting as on their face; an outside corner is closed by the first
//! bead's end section turned about the floor's normal to the second's. The beads of a
//! corner group (joints linked through corners) are joined into one body by
//! `scx_boolean`, one [`Weld`]; a joint that meets no other is a [`Weld`] of its own bead.
//! A corner none of these builds is refused as [`BeadsError::Corner`] with its cause.

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{Cx, Done, Outcome, Report};
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_make::MakeError;
use scx_num::extent1d::Extent1d;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_planar::PlanarError;
use std::borrow::Cow;

use crate::bead::{Bead, Joint, NoItems, bead_cut};
use crate::corner::{self, CornerEnd, CornerWhy, WallCut};
use crate::error::{BeadError, JointFailure};
use crate::run::{BeadEnd, BeadRun};
use crate::section::{Crown, Legs};

/// Where one bead of [`beads`] lies.
#[derive(Debug, Clone, PartialEq)]
pub enum BeadJoint {
    /// An edge of `parts[part]`, as [`bead`](crate::bead()) takes it.
    Edge {
        /// The part the edge is of.
        part: usize,
        /// The edge, its legs and the face the first leg runs along.
        joint: Joint,
    },
    /// Face `faces[0]` of `parts[parts[0]]` and face `faces[1]` of `parts[parts[1]]` along
    /// `curve` over `interval`, a piece of the line where the two faces meet (as their
    /// intersection gives it): a bead between two parts.
    Faces {
        /// The parts the two faces are of, in order.
        parts: [usize; 2],
        /// The two faces, the first the one the first leg runs along.
        faces: [FaceId; 2],
        /// The legs, two distances.
        legs: Legs,
        /// Where the two faces meet.
        curve: Curve,
        /// The piece of `curve` the bead runs along.
        interval: Extent1d,
    },
}

impl BeadJoint {
    /// The parts its two faces are on, in order.
    #[must_use]
    pub const fn parts(&self) -> [usize; 2] {
        match self {
            Self::Edge { part, .. } => [*part; 2],
            Self::Faces { parts, .. } => *parts,
        }
    }

    /// Its curve's ends and its unit directions away from them, at its start and at its end;
    /// `None` for an edge not in its part or with no curve, or a curve with no tangent at an
    /// end (the bead refuses those itself).
    fn ends(&self, parts: &[&Brep], chain: &[EdgeId]) -> Option<[(Point3, Option<Vec3>); 2]> {
        let (curve, interval) = match self {
            Self::Edge { part, .. } => {
                let (curve, interval, _) = crate::bead::reach(parts.get(*part)?, chain)?;
                (curve, interval)
            }
            Self::Faces {
                curve, interval, ..
            } => (curve, *interval),
        };
        let end = |t: f64, away: f64, side: Approach| {
            let j = curve.jet::<1>(t, side);
            let [d] = j.d;
            (j.point, d.normalized().map(|u| u.as_vec() * away))
        };
        Some([
            end(interval.min(), 1.0, Approach::Above),
            end(interval.max(), -1.0, Approach::Below),
        ])
    }

    /// Its bead, along `chain` for an edge ([`crate::bead::reach`]), toes inside `cuts`
    /// counting as on their faces.
    fn bead(
        &self,
        parts: &[&Brep],
        chain: &[EdgeId],
        crown: Crown,
        run: &BeadRun,
        cuts: &[WallCut],
        cx: &mut Cx<'_>,
    ) -> Result<Bead, BeadError> {
        match self {
            Self::Edge { part, joint } => match parts.get(*part) {
                Some(body) => bead_cut(body, *joint, chain, crown, run, cuts, cx),
                None => Err(BeadError::Defect(crate::error::BeadDefect::Frame)),
            },
            Self::Faces {
                parts: [a, b],
                faces,
                legs,
                curve,
                interval,
            } => match (parts.get(*a), parts.get(*b)) {
                (Some(pa), Some(pb)) => crate::foot::bead_between(
                    [pa, pb],
                    *faces,
                    *legs,
                    curve,
                    *interval,
                    crown,
                    run,
                    cuts,
                    cx,
                ),
                _ => Err(BeadError::Defect(crate::error::BeadDefect::Frame)),
            },
        }
    }

    /// Its legs, two distances, mm; `None` for legs given otherwise.
    fn distances(&self) -> Option<[f64; 2]> {
        let legs = match self {
            Self::Edge { joint, .. } => joint.legs,
            Self::Faces { legs, .. } => *legs,
        };
        match legs {
            Legs::Distances(d) => Some(d.map(Length::mm)),
            _ => None,
        }
    }

    /// Its bead's end at its start (`at_start`) or its end, as a corner reads it.
    fn end(
        &self,
        parts: &[&Brep],
        chain: &[EdgeId],
        crown: Crown,
        at_start: bool,
        cx: &Cx<'_>,
    ) -> Result<crate::foot::EndReading, BeadError> {
        let none = || BeadError::Defect(crate::error::BeadDefect::Frame);
        match self {
            Self::Edge { part, joint } => {
                let body = parts.get(*part).ok_or_else(none)?;
                crate::foot::end_of_edge(body, *joint, chain, crown, at_start, cx)
            }
            Self::Faces {
                parts: [a, b],
                faces,
                legs,
                curve,
                interval,
            } => {
                let (pa, pb) = (
                    parts.get(*a).ok_or_else(none)?,
                    parts.get(*b).ok_or_else(none)?,
                );
                crate::foot::end_of_faces(
                    [pa, pb],
                    *faces,
                    *legs,
                    curve,
                    *interval,
                    crown,
                    at_start,
                    cx,
                )
            }
        }
    }
}

/// The beads of one joint, or of joints linked through corners, as one body.
#[derive(Debug, Clone)]
pub enum Weld {
    /// A joint that meets no other at a corner, and its bead.
    Alone {
        /// The joint's index in the call.
        joint: usize,
        /// Its bead.
        bead: Bead,
    },
    /// Joints linked through corners: their beads cut at the walls they run into, the
    /// outside corners' wraps added, all joined into one body.
    Corners {
        /// The joints' indices in the call, in order.
        joints: Vec<usize>,
        /// The joined body (no changes: every entity is new) and the work done.
        done: Done<NoItems>,
    },
}

impl Weld {
    /// The joints whose beads it holds, in index order.
    #[must_use]
    pub fn joints(&self) -> Cow<'_, [usize]> {
        match self {
            Self::Alone { joint, .. } => Cow::Owned(vec![*joint]),
            Self::Corners { joints, .. } => Cow::Borrowed(joints),
        }
    }
}

impl Outcome for Weld {
    fn body(&self) -> &Brep {
        match self {
            Self::Alone { bead, .. } => &bead.done.body,
            Self::Corners { done, .. } => &done.body,
        }
    }

    fn changes(&self) -> Cow<'_, Changes> {
        match self {
            Self::Alone { bead, .. } => Cow::Borrowed(&bead.done.changes),
            Self::Corners { done, .. } => Cow::Borrowed(&done.changes),
        }
    }

    fn into_body(self) -> Brep {
        match self {
            Self::Alone { bead, .. } => bead.done.body,
            Self::Corners { done, .. } => done.body,
        }
    }
}

/// Why a corner's pieces did not build or join: the kernel's or a boolean's refusal.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum CornerBuild {
    /// A cut's block or a wrap had no frame: the corner's directions do not span one.
    Frame,
    /// A cut's block was not made.
    Block(MakeError),
    /// A wrap's profile is not a region.
    Profile(PlanarError),
    /// A wrap was not turned.
    Wrap(MakeError),
    /// A cut or a join was refused.
    Boolean(BooleanError),
}

impl core::fmt::Display for CornerBuild {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Frame => write!(f, "the corner's directions span no frame"),
            Self::Block(e) => write!(f, "a cut's block was not made: {e}"),
            Self::Profile(e) => write!(f, "a wrap's profile is not a region: {e}"),
            Self::Wrap(e) => write!(f, "a wrap was not turned: {e}"),
            Self::Boolean(e) => write!(f, "a cut or join was refused: {e}"),
        }
    }
}

/// How near two joints' ends lie to meet at a corner, mm: the weld's fit (the pin's
/// `WELD_FIT_TOLERANCE`).
const MEET: f64 = 0.01;

/// Why no beads were made.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum BeadsError {
    /// No joint was picked.
    NoJoints,
    /// A joint names a part that is not given (the first such joint).
    NoPart {
        /// The joint's index.
        joint: usize,
        /// The part it names.
        part: usize,
    },
    /// An edge of a part is picked twice (the smallest such part and edge): its bead would
    /// be made twice.
    TwiceListed {
        /// The part.
        part: usize,
        /// The edge.
        edge: EdgeId,
    },
    /// Some joints have no bead, each with its cause, sorted by joint. Nothing is built for
    /// the others: the call is all or nothing.
    Joints(Vec<JointFailure>),
    /// Beads meet at a corner this build does not make: the ends of `joints` lie within
    /// the weld's fit of `at` (the least of them by x, then y, then z), refused for `why`.
    /// The least such corner by its point.
    Corner {
        /// The corner's point.
        at: Point3,
        /// The joints meeting there, in index order.
        joints: Vec<usize>,
        /// Why it is not built.
        why: CornerWhy,
    },
    /// A corner's cut, wrap or join failed (the corner's point and the joints of its
    /// group).
    CornerBuild {
        /// The corner's point, or the group's first corner's for a join.
        at: Point3,
        /// The group's joints, in index order.
        joints: Vec<usize>,
        /// What failed (boxed: a boolean's error is large).
        cause: Box<CornerBuild>,
    },
    /// The caller stopped the work.
    Stopped,
}

impl BeadsError {
    /// A stable name for the cause.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NoJoints => "no_joints",
            Self::NoPart { .. } => "no_part",
            Self::TwiceListed { .. } => "twice_listed",
            Self::Joints(_) => "joints",
            Self::Corner { .. } => "corner",
            Self::CornerBuild { .. } => "corner_build",
            Self::Stopped => "stopped",
        }
    }

    /// The largest crown that builds on every joint that failed only for its crown: the
    /// smallest fit over the failures (above `floor`, the resolution's zone), so one retry
    /// with it clears them all. `None` when no joint failed for its crown, or a joint failed
    /// for another cause too (a retry would not build).
    #[must_use]
    pub fn largest_sagitta(&self, floor: Length) -> Option<Length> {
        let Self::Joints(all) = self else {
            return None;
        };
        let mut least: Option<Length> = None;
        for f in all {
            let BeadError::Refused(r) = &f.error else {
                return None;
            };
            let fit = r.largest_sagitta(floor)?;
            if least.is_none_or(|l| fit.mm() < l.mm()) {
                least = Some(fit);
            }
        }
        least
    }
}

impl core::fmt::Display for BeadsError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::NoJoints => write!(f, "no joint is picked"),
            Self::NoPart { joint, part } => {
                write!(f, "joint {joint} names part {part}, which is not given")
            }
            Self::TwiceListed { part, .. } => {
                write!(f, "an edge of part {part} is picked twice")
            }
            Self::Joints(all) => {
                write!(f, "{} joint(s) have no bead:", all.len())?;
                for j in all {
                    write!(f, " joint {}: {};", j.joint, j.error)?;
                }
                Ok(())
            }
            Self::Corner { at, joints, why } => write!(
                f,
                "{} beads meet at ({}, {}, {}); their corner is not built ({})",
                joints.len(),
                at.x,
                at.y,
                at.z,
                why.name()
            ),
            Self::CornerBuild { at, cause, .. } => write!(
                f,
                "the beads' corner at ({}, {}, {}) did not build: {cause}",
                at.x, at.y, at.z
            ),
            Self::Stopped => write!(f, "stopped"),
        }
    }
}

impl core::error::Error for BeadsError {}

/// The welds along `joints` on `parts`: a joint that meets no other at a corner is a
/// [`Weld::Alone`] of its bead, built as [`bead`](crate::bead()) builds an edge's and by toes along its
/// curve between faces; joints linked through corners are one [`Weld::Corners`], their
/// beads cut and wrapped as the corners need and joined (the module docs). All take
/// `crown`, and `run`'s spans and ends along each joint (the pin's `spans` and `ends`, one
/// for every joint; as [`bead`](crate::bead()) takes them). The welds come in order of each one's first joint; a joint's bead does not
/// depend on the order of the joints, only on the corners its ends meet.
///
/// # Errors
///
/// - [`BeadsError::NoJoints`], [`BeadsError::NoPart`], [`BeadsError::TwiceListed`].
/// - [`BeadsError::Corner`] for a corner not built, with its cause, read from the joints'
///   ends before any bead is built: among them named spans ([`CornerWhy::Spans`]) and a
///   tapered or rounded end there ([`CornerWhy::ShapedEnd`]).
/// - [`BeadsError::Joints`] with every joint whose bead (or end at a corner) is refused,
///   sorted by joint.
/// - [`BeadsError::CornerBuild`] where a corner's cut, wrap or join fails.
/// - [`BeadsError::Stopped`] when `cx.stop` is set (the one cause that depends on timing).
///
/// A refused call returns no welds; every part is only read.
pub fn beads(
    parts: &[&Brep],
    joints: &[BeadJoint],
    crown: Crown,
    run: &BeadRun,
    cx: &mut Cx<'_>,
) -> Result<Vec<Weld>, BeadsError> {
    if joints.is_empty() {
        return Err(BeadsError::NoJoints);
    }
    for (i, j) in joints.iter().enumerate() {
        if let Some(&part) = j.parts().iter().find(|&&p| p >= parts.len()) {
            return Err(BeadsError::NoPart { joint: i, part });
        }
    }
    let mut edges: Vec<(usize, EdgeId)> = joints
        .iter()
        .filter_map(|j| match j {
            BeadJoint::Edge { part, joint } => Some((*part, joint.edge)),
            BeadJoint::Faces { .. } => None,
        })
        .collect();
    edges.sort_unstable();
    if let Some(&(part, edge)) = edges
        .iter()
        .zip(edges.iter().skip(1))
        .find_map(|(a, b)| (a == b).then_some(a))
    {
        return Err(BeadsError::TwiceListed { part, edge });
    }
    let units = units(parts, joints);
    built(parts, &units, crown, run, cx)
        .map(|welds| over_welds(welds, &units))
        .map_err(|e| over_error(e, &units))
}

/// The beads of `units` ([`beads`] after its checks), in the units' indices.
fn built(
    parts: &[&Brep],
    units: &[Unit],
    crown: Crown,
    run: &BeadRun,
    cx: &mut Cx<'_>,
) -> Result<Vec<Weld>, BeadsError> {
    let corners = corners(parts, units)?;
    let sagitta = match crown {
        Crown::Flat => 0.0,
        Crown::Convex(h) => h.mm(),
        Crown::Concave(h) => -h.mm(),
    };
    // every corner read and planned before any bead is built: its cuts on each bead and
    // its wraps, with the ends the wraps turn
    let mut cuts: Vec<Vec<WallCut>> = vec![Vec::new(); units.len()];
    let mut failed: Vec<JointFailure> = Vec::new();
    let mut refused: Option<(Point3, Vec<usize>, CornerWhy)> = None;
    let mut planned: Vec<(Point3, Vec<CornerEnd>, Vec<corner::Wrap>)> = Vec::new();
    for c in &corners {
        let mut ends = Vec::with_capacity(c.ends.len());
        // the corner pieces join whole runs, square where they meet (the pin's `beads_among`
        // and `corner_beads`)
        let [first, last] = run.ends();
        let shaped = |at_start| (if at_start { first } else { last }) != BeadEnd::Square;
        let mut why = if run.named_spans() {
            Some(CornerWhy::Spans)
        } else if c.ends.iter().any(|&(_, at_start)| shaped(at_start)) {
            Some(CornerWhy::ShapedEnd)
        } else {
            None
        };
        for &(j, at_start) in &c.ends {
            if why.is_some() {
                break;
            }
            let Some(unit) = units.get(j) else { continue };
            let joint = &unit.joint;
            let Some(legs) = joint.distances() else {
                why = Some(CornerWhy::Legs);
                break;
            };
            match joint.end(parts, &unit.edges, crown, at_start, cx) {
                Ok(end) => ends.push(CornerEnd {
                    joint: j,
                    parts: joint.parts(),
                    legs,
                    end,
                }),
                Err(BeadError::Stopped) => return Err(BeadsError::Stopped),
                Err(error) => {
                    if !failed.iter().any(|f| f.joint == j) {
                        failed.push(JointFailure { joint: j, error });
                    }
                }
            }
        }
        let why = match why {
            Some(w) => Some(w),
            None if ends.len() != c.ends.len() => continue,
            None => match corner::plan(c.at, &ends, sagitta) {
                Ok(plan) => {
                    for (e, cut) in plan.cuts {
                        if let Some(list) = ends.get(e).and_then(|e| cuts.get_mut(e.joint)) {
                            list.push(cut);
                        }
                    }
                    planned.push((c.at, ends, plan.wraps));
                    None
                }
                Err(w) => Some(w),
            },
        };
        if let Some(why) = why {
            let lower = refused.as_ref().is_none_or(|(l, _, _)| less(c.at, *l));
            if lower {
                refused = Some((c.at, c.joints(), why));
            }
        }
    }
    if let Some((at, joints, why)) = refused {
        return Err(BeadsError::Corner { at, joints, why });
    }
    let mut made: Vec<Option<Bead>> = Vec::with_capacity(units.len());
    for (i, unit) in units.iter().enumerate() {
        if failed.iter().any(|f| f.joint == i) {
            made.push(None);
            continue;
        }
        let mine = cuts.get(i).map_or(&[][..], Vec::as_slice);
        match unit.joint.bead(parts, &unit.edges, crown, run, mine, cx) {
            Ok(b) => made.push(Some(b)),
            Err(BeadError::Stopped) => return Err(BeadsError::Stopped),
            Err(error) => {
                failed.push(JointFailure { joint: i, error });
                made.push(None);
            }
        }
    }
    if !failed.is_empty() {
        failed.sort_by_key(|f| f.joint);
        return Err(BeadsError::Joints(failed));
    }
    weld_groups(units.len(), &corners, made, &cuts, &planned, cx)
}

/// The welds: each corner group's beads (joints linked through corners) cut at the walls
/// they run into and joined with the group's wraps (the pin's `corner_beads` after its
/// checks), every other joint's bead alone; in order of each weld's first joint.
fn weld_groups(
    count: usize,
    corners: &[Found],
    made: Vec<Option<Bead>>,
    cuts: &[Vec<WallCut>],
    planned: &[(Point3, Vec<CornerEnd>, Vec<corner::Wrap>)],
    cx: &mut Cx<'_>,
) -> Result<Vec<Weld>, BeadsError> {
    // each joint takes the smallest joint index it is linked to through a corner
    let mut group: Vec<usize> = (0..count).collect();
    for c in corners {
        let js = c.joints();
        let Some(low) = js.iter().filter_map(|&j| group.get(j).copied()).min() else {
            continue;
        };
        let highs: Vec<usize> = js.iter().filter_map(|&j| group.get(j).copied()).collect();
        for g in &mut group {
            if highs.contains(g) {
                *g = low;
            }
        }
    }
    let mut beads: Vec<Option<Bead>> = made;
    let mut welds = Vec::new();
    for lead in 0..count {
        if group.get(lead) != Some(&lead) {
            continue;
        }
        let members: Vec<usize> = (0..count)
            .filter(|&j| group.get(j) == Some(&lead))
            .collect();
        let Some(first) = beads.get_mut(lead).and_then(Option::take) else {
            continue;
        };
        if members.len() == 1 {
            welds.push(Weld::Alone {
                joint: lead,
                bead: first,
            });
            continue;
        }
        let at = corners
            .iter()
            .find(|c| c.ends.iter().any(|e| e.0 == lead))
            .map_or(Point3::new(0.0, 0.0, 0.0), |c| c.at);
        let fail = |cause| BeadsError::CornerBuild {
            at,
            joints: members.clone(),
            cause: Box::new(cause),
        };
        let mut work = 0_u64;
        let mut last: Option<Report<scx_boolean::NoItems>> = None;
        let mut joined: Option<Brep> = None;
        for &j in &members {
            let bead = if j == lead {
                Some(first.clone())
            } else {
                beads.get_mut(j).and_then(Option::take)
            };
            let Some(bead) = bead else { continue };
            work += bead.done.report.work;
            let mut body = bead.done.body;
            for cut in cuts.get(j).map_or(&[][..], Vec::as_slice) {
                let block = cut.block(cx).map_err(|f| {
                    fail(match f {
                        corner::PieceFault::Make(m) => CornerBuild::Block(m),
                        corner::PieceFault::Profile(p) => CornerBuild::Profile(p),
                        corner::PieceFault::Frame => CornerBuild::Frame,
                    })
                })?;
                let done = boolean(&body, &block, BooleanOp::Subtract, cx)
                    .map_err(|e| fail(CornerBuild::Boolean(e)))?;
                work += done.report.work;
                body = done.body;
                last = Some(done.report);
            }
            joined = Some(match joined {
                None => body,
                Some(sum) => {
                    let done = boolean(&sum, &body, BooleanOp::Union, cx)
                        .map_err(|e| fail(CornerBuild::Boolean(e)))?;
                    work += done.report.work;
                    let b = done.body;
                    last = Some(done.report);
                    b
                }
            });
        }
        for (_, ends, wraps) in planned.iter().filter(|(_, ends, _)| {
            ends.first()
                .is_some_and(|e| group.get(e.joint) == Some(&lead))
        }) {
            for w in wraps {
                let Some(e) = ends.get(w.end) else { continue };
                let piece = corner::wrap(e, w, cx).map_err(|f| {
                    fail(match f {
                        corner::PieceFault::Profile(p) => CornerBuild::Profile(p),
                        corner::PieceFault::Make(m) => CornerBuild::Wrap(m),
                        corner::PieceFault::Frame => CornerBuild::Frame,
                    })
                })?;
                let Some(sum) = joined.take() else { continue };
                let done = boolean(&sum, &piece, BooleanOp::Union, cx)
                    .map_err(|e| fail(CornerBuild::Boolean(e)))?;
                work += done.report.work;
                joined = Some(done.body);
                last = Some(done.report);
            }
        }
        let Some(body) = joined else { continue };
        let report = match last {
            Some(r) => Report {
                warnings: r.warnings,
                skipped: Vec::new(),
                raised: r.raised,
                work,
            },
            None => Report::empty(work),
        };
        welds.push(Weld::Corners {
            joints: members,
            done: Done::new(body, Changes::default(), report),
        });
    }
    Ok(welds)
}

/// Whether `p` comes before `q` by x, then y, then z.
fn less(p: Point3, q: Point3) -> bool {
    (p.x, p.y, p.z).partial_cmp(&(q.x, q.y, q.z)) == Some(core::cmp::Ordering::Less)
}

/// Ends that meet at a corner: its point (the least of them by x, then y, then z) and each
/// end as its joint's index and whether it is the joint's start.
struct Found {
    at: Point3,
    ends: Vec<(usize, bool)>,
}

impl Found {
    /// The joints meeting there, in index order.
    fn joints(&self) -> Vec<usize> {
        let mut js: Vec<usize> = self.ends.iter().map(|e| e.0).collect();
        js.sort_unstable();
        js.dedup();
        js
    }
}

/// One end of a joint: the joint's index, whether it is the joint's start, its point.
#[derive(Clone, Copy)]
struct End {
    joint: usize,
    at_start: bool,
    at: Point3,
}

/// The corners: the joints' ends gathered where they lie within [`MEET`] of each other
/// (linked through others, so the groups do not depend on the order), each with two or
/// more joints. Refused, the least corner by its point first: ends linked but not all within
/// [`MEET`] of each other ([`CornerWhy::Spread`]), and a closed joint whose two ends both
/// meet others there ([`CornerWhy::BothEnds`]).
fn corners(parts: &[&Brep], units: &[Unit]) -> Result<Vec<Found>, BeadsError> {
    let mut ends: Vec<End> = Vec::with_capacity(2 * units.len());
    for (i, u) in units.iter().enumerate() {
        let Some(both) = u.joint.ends(parts, &u.edges) else {
            continue;
        };
        for ((at, _), at_start) in both.into_iter().zip([true, false]) {
            ends.push(End {
                joint: i,
                at_start,
                at,
            });
        }
    }
    // each end takes the smallest group number it is linked to
    let mut group: Vec<usize> = (0..ends.len()).collect();
    loop {
        let mut changed = false;
        for (a, ea) in ends.iter().enumerate() {
            for (b, eb) in ends.iter().enumerate().skip(a + 1) {
                let (Some(&ga), Some(&gb)) = (group.get(a), group.get(b)) else {
                    continue;
                };
                if ga != gb && ea.at.distance(eb.at) <= MEET {
                    let low = ga.min(gb);
                    for g in &mut group {
                        if *g == ga || *g == gb {
                            *g = low;
                        }
                    }
                    changed = true;
                }
            }
        }
        if !changed {
            break;
        }
    }
    let mut numbers = group.clone();
    numbers.sort_unstable();
    numbers.dedup();
    let mut found = Vec::new();
    let mut refused: Option<(Point3, Vec<usize>, CornerWhy)> = None;
    for n in numbers {
        let members: Vec<End> = ends
            .iter()
            .zip(&group)
            .filter(|&(_, &g)| g == n)
            .map(|(&e, _)| e)
            .collect();
        let c = Found {
            at: members
                .iter()
                .map(|e| e.at)
                .reduce(|p, q| if less(q, p) { q } else { p })
                .unwrap_or(Point3::new(0.0, 0.0, 0.0)),
            ends: members.iter().map(|e| (e.joint, e.at_start)).collect(),
        };
        let meeting = c.joints();
        let spread = members
            .iter()
            .any(|a| members.iter().any(|b| a.at.distance(b.at) > MEET));
        // a free end, or a ring's two ends meeting only each other: no corner
        let why = if spread {
            Some(CornerWhy::Spread)
        } else if meeting.len() < 2 {
            continue;
        } else if meeting.len() != members.len() {
            Some(CornerWhy::BothEnds)
        } else {
            None
        };
        match why {
            Some(why) => {
                if refused.as_ref().is_none_or(|(l, _, _)| less(c.at, *l)) {
                    refused = Some((c.at, meeting, why));
                }
            }
            None => found.push(c),
        }
    }
    match refused {
        Some((at, joints, why)) => Err(BeadsError::Corner { at, joints, why }),
        None => Ok(found),
    }
}

/// The joints a bead is built for: one joint, or edge joints that run on along one curve
/// (`members`, in order along it), built as one bead along their `edges` where the pin has
/// one edge (a Boolean cuts a joint line at the operands' seams), with no Boolean join.
struct Unit {
    /// The joint the bead is built from: the first member's, its first leg along the face
    /// every member's runs along.
    joint: BeadJoint,
    /// An edge joint's edges in order along the curve; empty for a joint between faces.
    edges: Vec<EdgeId>,
    /// The joints' indices in the call, in order along the curve.
    members: Vec<usize>,
}

/// The edge of an edge joint, its curve and interval, its uses' faces and senses, and its
/// faces in the order its legs run along (`along` first); `None` for a joint between faces,
/// or an edge that is missing, has no curve, or not two faces (its bead refuses it).
#[allow(clippy::type_complexity)]
fn edge_reading<'b>(
    parts: &[&'b Brep],
    joint: &BeadJoint,
) -> Option<(
    scx_brep::Edge<'b>,
    &'b Curve,
    Extent1d,
    Vec<(FaceId, bool)>,
    [FaceId; 2],
)> {
    let BeadJoint::Edge { part, joint } = joint else {
        return None;
    };
    let edge = parts.get(*part)?.edge(joint.edge)?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    let mut uses: Vec<(FaceId, bool)> = edge
        .uses()
        .map(|u| (u.face().id(), u.sense().sign() > 0.0))
        .collect();
    let [a, b] = <[(FaceId, bool); 2]>::try_from(uses.as_slice()).ok()?;
    let order = match joint.along {
        Some(f) if f == b.0 => [b.0, a.0],
        Some(f) if f != a.0 => return None,
        _ => [a.0, b.0],
    };
    uses.sort_unstable();
    Some((edge, curve, *interval, uses, order))
}

/// The units of `joints` ([`Unit`]): edge joint `a` runs on into `b` where both are of one
/// part, on the same curve, `a`'s interval ending where `b`'s starts and its end vertex
/// `b`'s start vertex, with the same faces at the same senses, the same legs along the same
/// face, and no other joint's end within the weld's fit of that vertex (else it is a corner,
/// [`corners`]). Units come in order of their first joint's index.
fn units(parts: &[&Brep], joints: &[BeadJoint]) -> Vec<Unit> {
    let readings: Vec<_> = joints.iter().map(|j| edge_reading(parts, j)).collect();
    let ends: Vec<Point3> = joints
        .iter()
        .filter_map(|j| j.ends(parts, &own_edge(j)))
        .flat_map(|e| e.map(|(p, _)| p))
        .collect();
    let runs_on = |a: usize, b: usize| -> bool {
        let (Some(Some(ra)), Some(Some(rb)), Some(ja), Some(jb)) = (
            readings.get(a),
            readings.get(b),
            joints.get(a),
            joints.get(b),
        ) else {
            return false;
        };
        let (BeadJoint::Edge { part: pa, joint: x }, BeadJoint::Edge { part: pb, joint: y }) =
            (ja, jb)
        else {
            return false;
        };
        let at = ra.0.end().point();
        pa == pb
            && x.legs == y.legs
            && ra.1 == rb.1
            && ra.2.max().to_bits() == rb.2.min().to_bits()
            && ra.0.end().id() == rb.0.start().id()
            && ra.3 == rb.3
            && ra.4 == rb.4
            && ends.iter().filter(|p| p.distance(at) <= MEET).count() == 2
    };
    let count = joints.len();
    let next: Vec<Option<usize>> = (0..count)
        .map(|a| (0..count).find(|&b| b != a && runs_on(a, b)))
        .collect();
    let has_prev: Vec<bool> = (0..count).map(|b| next.contains(&Some(b))).collect();
    let mut taken = vec![false; count];
    let mut units: Vec<Unit> = Vec::new();
    for head in 0..count {
        if has_prev.get(head).copied().unwrap_or(false) || taken.get(head).copied().unwrap_or(true)
        {
            continue;
        }
        let mut members = vec![head];
        let mut at = head;
        while let Some(Some(b)) = next.get(at) {
            if members.contains(b) {
                break;
            }
            members.push(*b);
            at = *b;
        }
        for &m in &members {
            if let Some(t) = taken.get_mut(m) {
                *t = true;
            }
        }
        units.extend(unit(joints, &readings, members));
    }
    // joints left are on a cycle of joints running on (each starts where another ends,
    // which the intervals rule out on one curve): each its own
    for (i, t) in taken.iter().enumerate() {
        if !t {
            units.extend(unit(joints, &readings, vec![i]));
        }
    }
    units.sort_by_key(|u| u.members.iter().copied().min());
    units
}

/// The unit of `members` (in order along their curve), built from the first one's joint;
/// `None` for no members.
#[allow(clippy::type_complexity)]
fn unit(
    joints: &[BeadJoint],
    readings: &[Option<(
        scx_brep::Edge<'_>,
        &Curve,
        Extent1d,
        Vec<(FaceId, bool)>,
        [FaceId; 2],
    )>],
    members: Vec<usize>,
) -> Option<Unit> {
    let first = *members.first()?;
    let mut joint = joints.get(first)?.clone();
    let edges: Vec<EdgeId> = members
        .iter()
        .filter_map(|&m| match joints.get(m) {
            Some(BeadJoint::Edge { joint, .. }) => Some(joint.edge),
            _ => None,
        })
        .collect();
    if members.len() > 1
        && let (BeadJoint::Edge { joint: j, .. }, Some(Some(r))) = (&mut joint, readings.get(first))
    {
        j.along = Some(r.4[0]);
    }
    Some(Unit {
        joint,
        edges,
        members,
    })
}

/// An edge joint's own edge, as its chain alone; none for a joint between faces.
fn own_edge(joint: &BeadJoint) -> Vec<EdgeId> {
    match joint {
        BeadJoint::Edge { joint, .. } => vec![joint.edge],
        BeadJoint::Faces { .. } => Vec::new(),
    }
}

/// `welds` in the units' indices read in the joints': a unit of several joints is one weld
/// of them all.
fn over_welds(welds: Vec<Weld>, units: &[Unit]) -> Vec<Weld> {
    welds
        .into_iter()
        .map(|w| match w {
            Weld::Alone { joint, bead } => match units.get(joint).map(|u| u.members.as_slice()) {
                Some(&[one]) => Weld::Alone { joint: one, bead },
                _ => Weld::Corners {
                    joints: over(&[joint], units),
                    done: bead.done,
                },
            },
            Weld::Corners { joints, done } => Weld::Corners {
                joints: over(&joints, units),
                done,
            },
        })
        .collect()
}

/// `error` in the units' indices read in the joints': a unit's failure is each member's.
fn over_error(error: BeadsError, units: &[Unit]) -> BeadsError {
    match error {
        BeadsError::Joints(failed) => {
            let mut all: Vec<JointFailure> = failed
                .into_iter()
                .flat_map(|f| {
                    let members = units.get(f.joint).map_or(&[][..], |u| u.members.as_slice());
                    members
                        .iter()
                        .map(|&joint| JointFailure {
                            joint,
                            error: f.error.clone(),
                        })
                        .collect::<Vec<_>>()
                })
                .collect();
            all.sort_by_key(|f| f.joint);
            BeadsError::Joints(all)
        }
        BeadsError::Corner { at, joints, why } => BeadsError::Corner {
            at,
            joints: over(&joints, units),
            why,
        },
        BeadsError::CornerBuild { at, joints, cause } => BeadsError::CornerBuild {
            at,
            joints: over(&joints, units),
            cause,
        },
        other => other,
    }
}

/// The joints of `units`' indices, in index order.
fn over(indices: &[usize], units: &[Unit]) -> Vec<usize> {
    let mut joints: Vec<usize> = indices
        .iter()
        .filter_map(|&i| units.get(i))
        .flat_map(|u| u.members.iter().copied())
        .collect();
    joints.sort_unstable();
    joints
}
