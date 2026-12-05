// Derived from solidcore `solidcore/crates/solidcore-ops/src/sweep.rs` (the loft's
// `skin_ends`) at commit 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (verbatim from that file): Sweeps: planar faces, extrusion (straight or
// drafted), revolution, sweep along a path, loft through sections or to a point, the sweep
// of a profile placed at stations, the screw sweep of a thread or coil, and curves
// projected onto or sectioning a face (named by its record index through the body's
// [`Order`]). Profiles, paths and sections are lists of [`Curve`]s; each sweep returns a
// new body.
// Changes: the skin is CN4's `skin` with the square ends held as derivative polygons on the
// rows' weights (the pin's skin took them homogeneous); the body is written with its walls'
// pcurves known, one wall per matched segment, instead of read back from a skin face.
// Errors are typed.

//! [`loft`]: the solid through planar sections (research 75 §4, task MK10).
//!
//! The sections are matched one to one ([`section`](super::section)), written as curves of
//! one form ([`nurbs`](super::nurbs)) and skinned by CN4's
//! [`skin`](scx_nurbs_surface::skin::skin) at parameters across them (their chord
//! lengths, or their planes' heights where [`slab`](super::slab) takes those), of degree
//! `min(3, sections - 1 + square ends)` across them. Each matched segment `j` bounds the wall
//! that is the skin over `u` in `[j, j + 1]`; the first and last sections are closed by plane
//! caps.
//!
//! **Ends.** A [`LoftEnd::Square`] end leaves its section square to the section's plane, the
//! pin's `skin_ends`: each control point's boundary derivative is `weight |Q - P| / dv` along
//! the plane's normal, `Q` the neighbouring section's control point, `dv` the parameter step
//! to it, turned toward the neighbour at the start and away from the one before at the end.
//! The skin holds them on the rows' weights ([`Edge::Held`]), so a rational row's boundary
//! derivative is that field exactly.
//!
//! **Which way round.** The loft is taken to run from its first section toward the second. Where
//! that step runs against the rest of it (a dish, its first section at the bottom of the hollow in
//! its end), the walls and caps come out inside out, which the body's orientation check finds.
//! [`loft`] then makes it once more the other way round ([`Way::Back`]). The sections and the skin
//! through them are the same, so only a loft that had no body costs more. The pin turns no loft
//! round: it returns the ones that are inside out.
//!
//! **To a point.** [`loft_to_point`] runs on from the last section to an apex, taken as one
//! more section collapsed onto it (the pin's `loft_to_point_through`, task `CO32b`): its row
//! is the last section's curve with every control point on the apex, its weights kept. Each
//! wall closes there on a collapsed edge, and there is no end cap. From one section the skin
//! is of degree 1 across, so every wall is the exact cone or pyramid face on its segment.

use scx_brep::op::Cx;
use scx_brep::op::Raise;
use scx_brep::{Brep, Document, EdgeId, FaceId, FinishCause, OrientationCause};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::CompatibleCurves;
use scx_nurbs::fit::End as Held;
use scx_nurbs_surface::NurbsSurface;
use scx_nurbs_surface::fit::Edge;
use scx_nurbs_surface::skin::{Skin, Skinned, skin};
use scx_surface::certificate::{Node, SpanBound};
use scx_surface::{Plane, Surface};

use super::connect::SectionPoint;
use super::error::{End, LoftDefect, LoftError, LoftRefusal};
use super::grid::{Cells, Grid, Points};
use super::leave::{self, Leave};
use super::nurbs;
use super::rails::Crossing;
use super::section::{Holds, Matched, Placed, Section, Way, matched};
use super::slab::{SectionPlane, skinned};
use crate::Made;
use crate::assembly::Assembly;
use crate::error::{Defect, MakeError};
use crate::sweep::rail::Rail;

/// The highest degree of a skin across its sections.
pub(super) const MAX_DEGREE: usize = 3;

/// How a loft leaves an end section.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub enum LoftEnd {
    /// As the skin through the sections takes it.
    #[default]
    Free,
    /// Square to the section's plane, with this weight on the boundary derivative (a finite
    /// number above 0; 1 is the pin's plain square end).
    Square {
        /// The weight.
        weight: f64,
    },
    /// The free loft's derivative across the section turned and scaled ([`Leave`]). With
    /// either end a leave that is not the default, both ends are conditioned (a free end as
    /// the default leave) and the skin is cubic across the sections; with every leave the
    /// default the loft is the free one. A plain loft ([`loft`]) takes it; the others refuse
    /// a leave that is not the default ([`LoftRefusal::LeaveNotPlain`]).
    Leave(Leave),
}

impl LoftEnd {
    /// Whether the end asks nothing of the skin: free, or a default [`Leave`].
    #[must_use]
    pub fn is_free(&self) -> bool {
        match self {
            Self::Free => true,
            Self::Leave(l) => l.is_default(),
            Self::Square { .. } => false,
        }
    }
}

/// How a loft is made.
#[derive(Debug, Clone, PartialEq, Default)]
#[non_exhaustive]
pub struct Loft {
    /// How it leaves the first section and the last.
    pub ends: [LoftEnd; 2],
    /// The points its walls must join ([`Loft::with_connectors`]).
    pub connectors: Vec<Vec<SectionPoint>>,
}

impl Loft {
    /// Free at both ends.
    #[must_use]
    pub const fn new() -> Self {
        Self {
            ends: [LoftEnd::Free, LoftEnd::Free],
            connectors: Vec::new(),
        }
    }

    /// Leaving the first section by `start` and the last by `end`.
    #[must_use]
    pub fn with_ends(self, start: LoftEnd, end: LoftEnd) -> Self {
        Self {
            ends: [start, end],
            ..self
        }
    }

    /// With an edge through the points of each of `connectors`, one on every section in loft order:
    /// those points pair, and between them the sections are matched as without them.
    /// [`loft_connectors`](super::loft_connectors) tells the edges a loft has.
    ///
    /// Two connectors that meet on every section (within 1e-5 mm along it) are one. A loft is
    /// refused where a point is not on its section ([`LoftRefusal::ConnectorOffSection`]), where
    /// connectors meet on some sections only ([`LoftRefusal::ConnectorsCoincide`]), or come round
    /// one in another order than round the first ([`LoftRefusal::ConnectorsCross`]).
    #[must_use]
    pub fn with_connectors(self, connectors: Vec<Vec<SectionPoint>>) -> Self {
        Self { connectors, ..self }
    }
}

/// The faces of a loft, and its certificate.
#[derive(Debug, Clone, PartialEq)]
pub struct LoftFaces {
    /// The cap on the first section.
    pub start: Option<FaceId>,
    /// The cap on the last section; none for a [`loft_to_point`].
    pub end: Option<FaceId>,
    /// The walls, wall `j` between segment `j` of every matched section, or its run `j`
    /// ([`Section::with_joins`]).
    pub walls: Vec<FaceId>,
    /// How far the skin is from what it was made through.
    pub certificate: LoftCertificate,
}

/// How far a loft's skin is from its wires and rails.
#[derive(Debug, Clone, PartialEq)]
pub struct LoftCertificate {
    /// A certified bound (mm) of the distance from each wire (section or station) to the
    /// skin's row at its parameter, over every point of the wire (CN4's
    /// [`Skinned::through`]).
    pub through: f64,
    /// The wires skinned: the sections and the stations added between them.
    pub wires: usize,
    /// Each rail's proved bound on each span between neighbouring wires (a guided loft's);
    /// none for a plain one.
    pub spans: Vec<RailSpan>,
    /// The walls whose rail span was not proved within the tolerance at the wire cap: the
    /// tolerance before, the bound reached after (research 75 §4.6, R6).
    pub raised: Vec<Raise>,
}

/// A rail's bound on one span of a guided loft's skin.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RailSpan {
    /// Which rail.
    pub rail: usize,
    /// The span's wires, in order across the skin.
    pub wires: [usize; 2],
    /// The rail's nodes on them: its parameter and the skin's.
    pub nodes: [Node; 2],
    /// What [`span_bound`](scx_surface::certificate::span_bound) proved.
    pub bound: SpanBound,
}

/// The loft through `sections`, made `how`.
///
/// The work is MK9's pairing of each section with the one before, a banded solve per control
/// column for the skin and its certificate, and one restriction of the skin per wall. Two
/// sections of lines whose every wall is flat within the zone are made as the polyhedron
/// they are instead, with plane walls (`CO33`).
///
/// # Errors
///
/// [`MakeError::Loft`] with a [`LoftError`]: refused for fewer than two sections, a section
/// open, degenerate or not finite, a square end's weight not finite and above 0, so large
/// its derivative overflows, or with no side to leave to, or the second section's centre in the first's plane; the pairing's own
/// refusals (a section that crosses itself); a body inside out both ways round
/// ([`LoftRefusal::InsideOut`]); [`LoftError::Exhausted`] or
/// [`LoftError::Stopped`] by `budget` or `stop`; and the constructor's defects.
pub fn loft(
    sections: &[Section],
    how: &Loft,
    cx: &mut Cx<'_>,
) -> Result<Made<LoftFaces>, MakeError> {
    let mut budget = cx.budget();
    let made = loft_within(sections, how, cx, &mut budget);
    cx.scratch.note_charged(budget.used());
    made
}

/// [`loft`] under the caller's `budget`.
#[allow(clippy::too_many_arguments)]
fn loft_within(
    sections: &[Section],
    how: &Loft,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<LoftFaces>, MakeError> {
    let doc = cx.doc;
    let stop = cx.stop;
    let mut plan = Plan::new(sections, how, &[], *doc, budget, stop)?;
    if let Some(leaves) = leave::leaves_of(plan.ends)? {
        stop.check()?;
        plan.plain = leave::left(&plan.curves, &plan.v, &plan.plain.surface, leaves)?;
    }
    if let Some(made) = super::flat::flat(&plan, cx)? {
        return Ok(made);
    }
    let inside_out = |e: &MakeError| {
        matches!(
            e,
            MakeError::Loft(LoftError::Refused(LoftRefusal::InsideOut))
        )
    };
    match made(&plan, *doc) {
        // The first step runs against the rest of the loft (the module's rule).
        Err(e) if inside_out(&e) => {
            let to = Holds {
                connectors: &how.connectors,
                way: Way::Back,
                ..Holds::default()
            };
            let plan = Plan::build(sections, how.ends, to, *doc, budget, stop)?;
            made(&plan, *doc)
        }
        other => other,
    }
}

/// The loft through `sections` and on to the point `apex`, leaving the first section by
/// `start` (task `CO32b`): the apex is a section collapsed onto it (the [module](self)'s
/// rule), so the loft ends there with no cap. One section gives the pyramid or cone on it.
///
/// The work is [`loft`]'s, with one more row in the skin.
///
/// # Errors
///
/// As [`loft`], counting the apex as a section (so one section at least), and refused for
/// an apex not finite ([`LoftRefusal::NotFinite`] naming section `sections.len()`), within
/// the resolution of the first section's plane when it is the only one
/// ([`LoftRefusal::StepInPlane`]), or not past the last section's plane along the loft
/// ([`LoftRefusal::ApexNotAhead`]). Sections of more than one piece are refused
/// ([`LoftRefusal::ApexUndecided`]): the walls meet at the apex where the face-crossing check
/// cannot yet decide them, so the body would not be certified.
pub fn loft_to_point(
    sections: &[Section],
    apex: Point3,
    start: LoftEnd,
    cx: &mut Cx<'_>,
) -> Result<Made<LoftFaces>, MakeError> {
    let mut budget = cx.budget();
    let made = loft_to_point_within(sections, apex, start, cx, &mut budget);
    cx.scratch.note_charged(budget.used());
    made
}

/// [`loft_to_point`] under the caller's `budget`.
#[allow(clippy::too_many_arguments)]
fn loft_to_point_within(
    sections: &[Section],
    apex: Point3,
    start: LoftEnd,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<LoftFaces>, MakeError> {
    let plan = Plan::to_apex(sections, apex, start, *cx.doc, budget, cx.stop)?;
    if plan.walls() > 1 {
        return Err(LoftError::Refused(LoftRefusal::ApexUndecided).into());
    }
    made(&plan, *cx.doc)
}

/// The plain loft's body of `plan`.
fn made(plan: &Plan, doc: Document) -> Result<Made<LoftFaces>, MakeError> {
    let (body, faces) = plan.body(doc, &plan.plain.surface)?;
    Ok(Made {
        body,
        faces: LoftFaces {
            start: faces.start,
            end: faces.end,
            walls: faces.walls,
            certificate: LoftCertificate {
                through: plan.plain.through,
                wires: plan.v.len(),
                spans: Vec::new(),
                raised: Vec::new(),
            },
        },
    })
}

/// A loft's sections matched and written as curves, with their parameters across the skin.
pub(super) struct Plan {
    pub(super) placed: Vec<Placed>,
    /// Whether the sections' pieces are in runs, so that piece `j` of one need not be wall `j`'s.
    pub(super) runs: bool,
    walls: usize,
    /// The sections as curves, wall `j`'s part of each over `[j, j + 1]`.
    pub(super) curves: CompatibleCurves<3>,
    /// The sections' parameters across the skin.
    pub(super) v: Vec<f64>,
    /// The skin through the sections at them.
    pub(super) plain: Skinned<3>,
    pub(super) ends: [LoftEnd; 2],
    /// The point the loft runs on to after the last section, its last row collapsed there.
    pub(super) apex: Option<Point3>,
    /// Where each rail the plan was given crosses each section's plane.
    pub(super) crossings: Vec<Vec<Crossing>>,
    res: f64,
}

/// The faces of a body as written.
pub(super) struct Written {
    pub(super) start: Option<FaceId>,
    pub(super) end: Option<FaceId>,
    pub(super) walls: Vec<FaceId>,
}

impl Plan {
    pub(super) fn new(
        sections: &[Section],
        how: &Loft,
        rails: &[Rail],
        doc: Document,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, LoftError> {
        let to = Holds {
            apex: None,
            connectors: &how.connectors,
            rails,
            way: Way::Step,
        };
        Self::build(sections, how.ends, to, doc, budget, stop)
    }

    /// The plan through `sections` and on to `apex`, leaving the first by `start`.
    pub(super) fn to_apex(
        sections: &[Section],
        apex: Point3,
        start: LoftEnd,
        doc: Document,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, LoftError> {
        leave::plain_only([start, LoftEnd::Free])?;
        Self::build(
            sections,
            [start, LoftEnd::Free],
            Holds {
                apex: Some(apex),
                ..Holds::default()
            },
            doc,
            budget,
            stop,
        )
    }

    /// The plan through `sections` left and reached by `ends` and held `to` what is given.
    pub(super) fn build(
        sections: &[Section],
        ends: [LoftEnd; 2],
        to: Holds<'_>,
        doc: Document,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, LoftError> {
        for (end, e) in [End::Start, End::End].into_iter().zip(ends) {
            if let LoftEnd::Square { weight } = e
                && !(weight.is_finite() && weight > 0.0)
            {
                return Err(LoftError::Refused(LoftRefusal::Weight {
                    end,
                    value: weight,
                }));
            }
        }
        leave::leaves_of(ends)?;
        let res = doc.resolution().zone().mm();
        let apex = to.apex;
        if apex.is_some_and(|a| !a.is_finite()) {
            return Err(LoftError::Refused(LoftRefusal::NotFinite {
                section: sections.len(),
            }));
        }
        let Matched {
            placed,
            joins,
            crossings,
            ..
        } = matched(sections, to, res, budget, stop)?;
        if let (Some(a), Some(last)) = (apex, placed.last()) {
            // Past the last plane along the loft, or the last wall folds back over it.
            let ahead = (a - last.origin).dot(last.n);
            if ahead.is_nan() || ahead <= res {
                return Err(LoftError::Refused(LoftRefusal::ApexNotAhead));
            }
        }
        let (curves, walls) = nurbs::walled(&placed, joins.as_deref(), apex, res)?;
        let planes: Vec<SectionPlane> = placed
            .iter()
            .map(|p| (p.origin, Some(p.n)))
            .chain(apex.map(|a| (a, None)))
            .collect();
        let (v, plain) = skinned(&curves, Some(&planes), true, res, |v| {
            skin_between(&placed, ends, &curves, v, res)
        })?;
        Ok(Self {
            placed,
            runs: joins.is_some(),
            walls,
            curves,
            v,
            plain,
            ends,
            apex,
            crossings,
            res,
        })
    }

    /// How many walls there are: one for each piece of a matched section, or for each of its runs.
    pub(super) const fn walls(&self) -> usize {
        self.walls
    }

    /// The skin through `wires` at the parameters `v`, with the plan's ends.
    pub(super) fn skin(
        &self,
        wires: &CompatibleCurves<3>,
        v: &[f64],
    ) -> Result<Skinned<3>, LoftError> {
        skin_between(&self.placed, self.ends, wires, v, self.res)
    }

    /// The body bounded by `skin`'s walls and the plane caps of its first and last rows; with
    /// an apex, the walls close on it, each by a collapsed edge, and there is no last cap.
    pub(super) fn body(
        &self,
        doc: Document,
        skin: &NurbsSurface<3>,
    ) -> Result<(Brep, Written), MakeError> {
        let (Some(first), Some(last)) = (self.placed.first(), self.placed.last()) else {
            return Err(LoftError::Defect(LoftDefect::Matching).into());
        };
        let dom = skin.domain();
        // Wall `j`'s part of every section is over `[j, j + 1]`.
        let us: Vec<f64> = (0..=self.walls()).map(|j| j as f64).collect();
        let mut asm = Assembly::new(&doc)?;
        let Cells { faces: walls, rows } = Grid {
            skin,
            us: &us,
            vs: &[dom.y_min(), dom.y_max()],
            round: true,
            across: false,
            points: Points {
                rows: [None, self.apex],
                columns: [None, None],
            },
            flat: None,
        }
        .write(&mut asm)?;
        let cap = |p: &Placed, z: Vec3| {
            Frame::new(p.origin, z, p.a)
                .map(|f| Surface::Plane(Plane::new(f)))
                .ok_or(MakeError::Defect(Defect::PlaneFrame))
        };
        let start_loop: Vec<(EdgeId, Sense)> = rows[0]
            .iter()
            .rev()
            .map(|&e| (e, Sense::Reversed))
            .collect();
        let end_loop: Vec<(EdgeId, Sense)> = rows[1].iter().map(|&e| (e, Sense::Forward)).collect();
        let start = asm.face(cap(first, -first.n)?, &[start_loop])?;
        let end = match self.apex {
            Some(_) => None,
            None => Some(asm.face(cap(last, last.n)?, &[end_loop])?),
        };
        let body = asm.finish().map_err(|e| match e {
            MakeError::Defect(Defect::Finish(FinishCause::Orientation(
                OrientationCause::Inward { .. },
            ))) => LoftError::Refused(LoftRefusal::InsideOut).into(),
            e => e,
        })?;
        Ok((
            body,
            Written {
                start: Some(start),
                end,
                walls,
            },
        ))
    }
}

impl Plan {
    /// The open sheet of `skin`'s walls alone, with no caps: each wall's first and last rows
    /// are the sheet's boundary (the pin's skin primitive without `cap`).
    pub(super) fn sheet(
        &self,
        doc: Document,
        skin: &NurbsSurface<3>,
    ) -> Result<(Brep, Vec<FaceId>), MakeError> {
        let dom = skin.domain();
        // Wall `j`'s part of every section is over `[j, j + 1]`.
        let us: Vec<f64> = (0..=self.walls()).map(|j| j as f64).collect();
        let mut asm = Assembly::one_sheet(&doc)?;
        let Cells { faces: walls, .. } = Grid {
            skin,
            us: &us,
            vs: &[dom.y_min(), dom.y_max()],
            round: true,
            across: false,
            points: Points {
                rows: [None, self.apex],
                columns: [None, None],
            },
            flat: None,
        }
        .write(&mut asm)?;
        Ok((asm.finish()?, walls))
    }
}

/// The skin through `wires` at the parameters `v` that leaves and reaches the `placed` sections
/// by `ends`.
fn skin_between(
    placed: &[Placed],
    ends: [LoftEnd; 2],
    wires: &CompatibleCurves<3>,
    v: &[f64],
    res: f64,
) -> Result<Skinned<3>, LoftError> {
    let count = wires.count();
    let squares = ends
        .iter()
        .filter(|e| matches!(e, LoftEnd::Square { .. }))
        .count();
    let degree = (count + squares).saturating_sub(1).min(MAX_DEGREE);
    let last = count.saturating_sub(1);
    let start = held(End::Start, placed, ends, wires, v, [0, 1], res)?;
    let end = held(
        End::End,
        placed,
        ends,
        wires,
        v,
        [last, last.saturating_sub(1)],
        res,
    )?;
    Ok(skin(wires, v, degree, &Skin::Open { start, end })?)
}

/// The condition at `end`, the wire `rows[0]` with its neighbour `rows[1]`.
fn held(
    end: End,
    placed: &[Placed],
    ends: [LoftEnd; 2],
    wires: &CompatibleCurves<3>,
    v: &[f64],
    rows: [usize; 2],
    res: f64,
) -> Result<Edge<3>, LoftError> {
    let (i, e) = match end {
        End::Start => (0, placed.first()),
        End::End => (1, placed.last()),
    };
    let weight = match ends.get(i) {
        Some(LoftEnd::Square { weight }) => *weight,
        _ => return Ok(Edge::Point),
    };
    let bad = || LoftError::Defect(LoftDefect::Matching);
    let normal = e.ok_or_else(bad)?.n;
    let cp = wires.knot_vector().point_count();
    let row = |k: usize| wires.points().get(k * cp..(k + 1) * cp).ok_or_else(bad);
    let (p, q) = (row(rows[0])?, row(rows[1])?);
    let dv = (v.get(rows[1]).ok_or_else(bad)? - v.get(rows[0]).ok_or_else(bad)?).abs();
    // The side the neighbour is on: toward it at the start, away from it at the end.
    let step: f64 = p
        .iter()
        .zip(q)
        .map(|(p, q)| Vec3::new(q[0] - p[0], q[1] - p[1], q[2] - p[2]).dot(normal))
        .sum::<f64>()
        / cp.max(1) as f64;
    if step.abs().partial_cmp(&res) != Some(core::cmp::Ordering::Greater) {
        return Err(LoftError::Refused(LoftRefusal::NoSide { end }));
    }
    let toward = if step > 0.0 { normal } else { -normal };
    let dir = if end == End::Start { toward } else { -toward };
    // A finite weight can still overflow the derivative it scales (`f64::MAX` times a
    // chord over the step), or pull the end so far (`weight` times the chord) that
    // rounding at that length is past the resolution, so no body made from it could
    // hold its own geometry: the caller's weight, refused by name (81 §39).
    let held = p
        .iter()
        .zip(q)
        .map(|(p, q)| {
            let d = Vec3::new(q[0] - p[0], q[1] - p[1], q[2] - p[2]).length();
            let s = weight * d / dv;
            if s.is_finite() && weight * d * f64::EPSILON <= res {
                Ok(Held::Tangent {
                    d1: [dir.x * s, dir.y * s, dir.z * s],
                })
            } else {
                Err(LoftError::Refused(LoftRefusal::Weight {
                    end,
                    value: weight,
                }))
            }
        })
        .collect::<Result<_, _>>()?;
    Ok(Edge::Held(held))
}
