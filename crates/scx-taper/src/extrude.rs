// Written for solidcorex. Apache-2.0.
//! The tapered extrusion of a region of lines and arcs (research 78 §5.6, task TA2).
//!
//! The region is in the frame's `x, y` plane at the span's start; a point `(x, y)` of it
//! at height `h` above the start is `origin + x X + y Y + (start + g h) Z`, `g` the span's
//! direction along `Z`. At height `h` every segment has moved to its left by
//! `d = h tan θ` (TA1): a line's wall is the plane through its moving line, its front
//! leaning out by `θ`; an arc's is the cone about the vertical through its centre whose
//! radius at `h` is the arc's moved radius, convex (`Forward`) for a counter-clockwise arc
//! and concave for a clockwise one. A corner rule's inserted pieces are walls too: a
//! tangent line's plane, a round corner's cone with its apex at the corner.
//!
//! Each joint of the moved loops runs up a seam from its corner. Where the joint moves on
//! a line (two lines, or two tangent pieces) the seam is that line; where a line meets a
//! circle, or two circles meet, the seam is the plane section of a cone, from the SSI's
//! analytic sections: the line's wall plane, or for two circles their radical plane
//! (`|x - c1|^2 - rho1^2 = |x - c2|^2 - rho2^2`, linear in `x` and `h` since both radii are
//! linear in `h` with slopes of one magnitude). Its pcurves on the cone are `OnChart`,
//! written by `exact_loops`.
//!
//! The top is the section at the span's end, or, where the first event (TA1) closes the
//! section to a point or a segment at or below the end, that closing: the joints merge at
//! the apex or along the ridge, a wall whose top shrank ends at a vertex (at a cone's apex
//! with a collapsed edge), and there is no end cap.
//!
//! Where walls meet below the end and the section goes on (a neck closing, a notch's tip
//! reaching the far side, a wall's length or an arc's radius reaching 0), the build goes
//! on in stages: the section just above the event ([`Offset::past`]) is the next stage's
//! profile, and each of its regions is drafted on from there. The whole route is planned
//! from the event heights before anything is written. A stage's top rims and the next
//! stage's bottom rims are the same edges, cut at every vertex of the event; the bands of
//! one wall across the stages (pieces the event joined included) are one face on the
//! wall's surface at the start, the rims between them gone, so coplanar walls join with
//! no edge. Two walls whose tops ran along each other share that edge, a ridge.

use core::f64::consts::TAU;
use scx_brep::op::Cx;
use std::collections::{BTreeMap, BTreeSet, VecDeque};

use scx_brep::{EdgeId, FaceId, VertexId};
use scx_curve::{Circle, Curve};
use scx_make::{Defect, Made, Span};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{
    Corner, Draft, EventKind, Joint, LoopId, Offset, PastError, PieceCarrier, PlanPiece, PlanRef,
    PlanRing, Region, RegionBooleanError, Segment, SegmentRef, offset_within,
};
use scx_ssi::analytic::{Intersection, section_by_plane};
use scx_surface::{Closed, Cone, Cylinder, Plane, Surface};

use crate::error::{TaperDefect, TaperError, TaperRefusal, TaperUnsupported};
use crate::writer::Writer;

mod general;

/// The taper: the walls' angle from the frame's z axis, radians, positive leaning inward
/// (the region narrows toward the span's end) and negative outward, as the pin signs it;
/// and the rule that fills a corner the moved segments open.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Taper {
    /// The angle, radians: `|angle| < π/2`.
    pub angle: f64,
    /// The corner rule.
    pub corner: Corner,
}

impl Taper {
    /// `angle` radians with `corner`.
    #[must_use]
    pub const fn new(angle: f64, corner: Corner) -> Self {
        Self { angle, corner }
    }
}

/// The faces of a tapered extrusion, by role.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TaperFaces {
    /// The cap at the span's start, the region itself.
    pub start: FaceId,
    /// The caps at the span's end: one per region of the section there (several where
    /// an event below split the section), none when the walls close to an apex or a ridge
    /// at or below it.
    pub ends: Vec<FaceId>,
    /// The wall of each segment, `[loop][segment]`: loop 0 is the outer loop and loop
    /// `1 + k` hole `k`, each segment at its index as given to [`Region::new`].
    pub walls: Vec<Vec<FaceId>>,
    /// Each wall a corner rule inserted, with the segment whose end it continues (or, for
    /// the tangent piece at an arc's start, the segment it starts); for a corner that
    /// opens above an event, the segment of the region below whose wall it continues.
    pub corners: Vec<(SegmentRef, FaceId)>,
}

/// Extrudes `region`, placed in `frame`'s `x, y` plane at `span.start`, along `frame`'s z
/// axis to `span.end`, every wall leaning by `taper.angle`.
///
/// # Errors
///
/// - Refused: [`TaperRefusal::AngleOutOfRange`] unless `|angle| < π/2`;
///   [`TaperRefusal::Resolution`] for a region built at another resolution than `doc`'s;
///   [`TaperRefusal::Span`] for heights not finite or not more than the resolution apart;
///   [`TaperRefusal::Folds`] where an ellipse arc's or a cubic's drafted wall folds below
///   the end.
/// - Unsupported: [`TaperUnsupported::CornerParts`] where a corner [`Corner::Extend`]
///   continues parts below the end; [`TaperUnsupported::Past`] where walls meet and the
///   section at the event makes no regions (a hole touching the outer loop at a point);
///   [`TaperUnsupported::GeneralCurve`] for a segment the build cannot place;
///   [`TaperUnsupported::Seam`] where the SSI has no closed form for a seam, or, in a region
///   with ellipse arcs or cubics, at a joint neither smooth nor two lines;
///   [`TaperUnsupported::Undecided`] where such a region's walls are not proved apart.
/// - A [`TaperDefect`] when the body does not finish, or [`TaperError::Full`].
pub fn extrude(
    region: &Region,
    frame: &Frame,
    span: Span,
    taper: Taper,
    cx: &mut Cx<'_>,
) -> Result<Made<TaperFaces>, TaperError> {
    let doc = cx.doc;
    cx.stop.check()?;
    if region.resolution() != doc.resolution() {
        return Err(TaperError::Refused(TaperRefusal::Resolution {
            region: region.resolution(),
            document: doc.resolution(),
        }));
    }
    let floor = doc.resolution().zone();
    let (start, end) = (span.start.mm(), span.end.mm());
    let apart = (end - start).abs();
    if !(start.is_finite() && end.is_finite() && apart.is_finite() && apart > floor.mm()) {
        return Err(TaperError::Refused(TaperRefusal::Span {
            start,
            end,
            floor,
        }));
    }
    let draft = Draft::new(taper.angle)
        .map_err(|_| TaperError::Refused(TaperRefusal::AngleOutOfRange { angle: taper.angle }))?;
    let place = Place::of(frame, start, if end > start { 1.0 } else { -1.0 });
    let tol = floor.mm();
    if core::iter::once(region.outer())
        .chain(region.holes())
        .any(|l| l.segments().iter().any(Segment::is_general))
    {
        let mut b = Build::new(doc, place, draft.slope(), apart, tol)?;
        let faces = general::solid(&mut b, region, taper.corner)?;
        return Ok(Made {
            body: b.w.finish()?,
            faces,
        });
    }
    let stages = plan(region, draft, taper.corner, apart, tol, &place, cx)?;
    let mut b = Build::new(doc, place, draft.slope(), apart, tol)?;
    let faces = b.staged(frame, start, &stages)?;
    Ok(Made {
        body: b.w.finish()?,
        faces,
    })
}

/// How a stage ends.
#[derive(Debug, Clone, Copy)]
enum Top {
    /// At the span's end, with a cap.
    Cap,
    /// At a closing at or below the end.
    Close(Closing),
    /// At an event where walls meet; the stages above go on from the section there.
    Event,
}

/// One stage of the route: a region drafted from `h0` (above the span's start) to
/// `h0 + h_top`.
struct Stage {
    region: Region,
    /// The offset and its plan; `None` for a stage at the span's end itself (an event
    /// within the resolution of the end), only a cap.
    off: Option<(Offset, Vec<PlanRing>)>,
    h0: f64,
    h_top: f64,
    top: Top,
    /// The stage below and, for each loop and segment of `region`, its moved pieces there.
    parent: Option<(usize, Vec<Vec<Vec<PlanRef>>>)>,
    children: Vec<usize>,
}

/// The route, decided from the event heights before anything is written: the region's
/// stage, and above each event where walls meet a stage for each region of the section
/// there, in the order they are reached.
fn plan(
    region: &Region,
    draft: Draft,
    corner: Corner,
    apart: f64,
    tol: f64,
    place: &Place,
    cx: &mut Cx<'_>,
) -> Result<Vec<Stage>, TaperError> {
    type Parent = Option<(usize, Vec<Vec<Vec<PlanRef>>>)>;
    let mut stages: Vec<Stage> = Vec::new();
    let mut queue: VecDeque<(Region, f64, Parent)> = VecDeque::new();
    queue.push_back((region.clone(), 0.0, None));
    let mut budget = cx.budget();
    while let Some((r, h0, parent)) = queue.pop_front() {
        cx.stop.check()?;
        let me = stages.len();
        if let Some((p, _)) = &parent
            && let Some(ps) = stages.get_mut(*p)
        {
            ps.children.push(me);
        }
        let rest = apart - h0;
        if rest <= tol {
            stages.push(Stage {
                region: r,
                off: None,
                h0,
                h_top: 0.0,
                top: Top::Cap,
                parent,
                children: Vec::new(),
            });
            continue;
        }
        // Only events up to the span (and its resolution) matter: the search stops there.
        let off = offset_within(&r, draft, corner, rest + tol);
        let (h_top, top) = match off.first_event() {
            Some(e) if rest >= e.height - tol => match e.kind {
                EventKind::Apex { point } => (e.height, Top::Close(Closing::Apex(point))),
                EventKind::Ridge { from, to } => (e.height, Top::Close(Closing::Ridge(from, to))),
                EventKind::WallsMeet { at, .. } => {
                    let h = h0 + e.height;
                    let above = off.past(&mut budget, cx.stop).map_err(|why| {
                        TaperError::Unsupported(TaperUnsupported::Past {
                            at: Length::from_mm(h),
                            point: place.at(at, h),
                            why,
                        })
                    });
                    if let Err(TaperError::Unsupported(TaperUnsupported::Past {
                        why: PastError::Arrangement(RegionBooleanError::Stopped),
                        ..
                    })) = above
                    {
                        cx.stop.check()?;
                    }
                    for a in above? {
                        queue.push_back((a.region, h, Some((me, a.sources))));
                    }
                    (e.height, Top::Event)
                }
                EventKind::Apart { at, between } => {
                    let between = between.map(|b| origin(&stages, parent.as_ref(), b));
                    return Err(TaperError::Unsupported(TaperUnsupported::CornerParts {
                        at: Length::from_mm(h0 + e.height),
                        point: place.at(at, h0 + e.height),
                        between,
                    }));
                }
                _ => return Err(TaperError::Defect(TaperDefect::Plan)),
            },
            _ => (rest, Top::Cap),
        };
        let pl = off.plan();
        stages.push(Stage {
            region: r,
            off: Some((off, pl)),
            h0,
            h_top,
            top,
            parent,
            children: Vec::new(),
        });
    }
    Ok(stages)
}

/// The loop's index among a region's loops: 0 the outer, `1 + k` hole `k`.
const fn loop_index(l: LoopId) -> usize {
    match l {
        LoopId::Outer => 0,
        LoopId::Hole(i) => i + 1,
    }
}

/// The segment of the original region whose wall a stage's segment `at` continues,
/// following each stage's sources down (the least piece where an event joined several).
fn origin<'a>(
    stages: &'a [Stage],
    mut parent: Option<&'a (usize, Vec<Vec<Vec<PlanRef>>>)>,
    mut at: SegmentRef,
) -> SegmentRef {
    while let Some((p, sources)) = parent {
        let below = sources
            .get(loop_index(at.in_loop))
            .and_then(|l| l.get(at.segment))
            .and_then(|r| r.first());
        let st = stages.get(*p);
        let piece = below.and_then(|r| {
            st.and_then(|s| s.off.as_ref())
                .and_then(|(_, pl)| pl.get(r.ring))
                .and_then(|ring| ring.pieces.get(r.piece))
        });
        let Some(piece) = piece else { return at };
        at = piece.source;
        parent = st.and_then(|s| s.parent.as_ref());
    }
    at
}

#[derive(Debug, Clone, Copy)]
enum Closing {
    Apex(Point2),
    Ridge(Point2, Point2),
}

struct RingIn<'a> {
    pieces: &'a [PlanPiece],
    tops: &'a [Point2],
}

/// Where a point of the region at a height lands in space.
struct Place {
    origin: Point3,
    x: Vec3,
    y: Vec3,
    z: Vec3,
    start: f64,
    g: f64,
}

impl Place {
    fn of(frame: &Frame, start: f64, g: f64) -> Self {
        Self {
            origin: frame.origin(),
            x: *frame.x(),
            y: *frame.y(),
            z: *frame.z(),
            start,
            g,
        }
    }

    /// `(p, h)`: `h` above the start along the span.
    fn at(&self, p: Point2, h: f64) -> Point3 {
        self.origin + (self.x * p.x + self.y * p.y + self.z * (self.start + self.g * h))
    }

    fn dir(&self, x: f64, y: f64) -> Vec3 {
        self.x * x + self.y * y
    }

    /// The span's direction.
    fn up(&self) -> Vec3 {
        self.z * self.g
    }
}

struct Build<'d> {
    w: Writer<'d>,
    place: Place,
    slope: f64,
    h_top: f64,
    tol: f64,
    res: Resolution,
    /// The vertices at each event (by the stage it tops): shared by every rim there.
    events: BTreeMap<usize, Vec<(Point2, VertexId)>>,
    /// The arc and circle rims made at events, by their ends counter-clockwise, with
    /// their centres: a stage's top rim is the next stage's bottom rim.
    arcs: BTreeMap<(VertexId, VertexId), Vec<(Point2, EdgeId)>>,
    /// Each face's surface and uses as written, for joining a wall's bands.
    made: BTreeMap<FaceId, (Surface, Vec<(EdgeId, Sense)>)>,
}

/// A wall band: its stage, ring and piece; its face; whether a corner rule inserted the
/// piece; and the piece's source, a segment of the stage's region.
type Band = ((usize, usize, usize), FaceId, bool, SegmentRef);

/// One piece's surface, with what the seams need of it.
#[derive(Clone)]
enum Wall {
    Plane(Plane),
    Cone(Cone),
    Cylinder(Cylinder),
}

impl Wall {
    fn surface(&self) -> Surface {
        match self {
            Self::Plane(p) => Surface::Plane(*p),
            Self::Cone(c) => Surface::Cone(*c),
            Self::Cylinder(c) => Surface::Cylinder(*c),
        }
    }
}

impl<'d> Build<'d> {
    fn new(
        doc: &'d scx_brep::Document,
        place: Place,
        slope: f64,
        h_top: f64,
        tol: f64,
    ) -> Result<Self, TaperError> {
        Ok(Self {
            w: Writer::new(doc)?,
            place,
            slope,
            h_top,
            tol,
            res: doc.resolution(),
            events: BTreeMap::new(),
            arcs: BTreeMap::new(),
            made: BTreeMap::new(),
        })
    }
}

impl Build<'_> {
    /// Every stage's walls and caps, then each wall's bands joined into one face.
    fn staged(
        &mut self,
        frame: &Frame,
        start: f64,
        stages: &[Stage],
    ) -> Result<TaperFaces, TaperError> {
        let g = self.place.g;
        let mut bands: Vec<Band> = Vec::new();
        let mut start_face = None;
        let mut ends = Vec::new();
        for (si, st) in stages.iter().enumerate() {
            self.place = Place::of(frame, start + g * st.h0, g);
            self.h_top = st.h_top;
            let below = st.parent.as_ref().map(|(p, _)| *p);
            let above = matches!(st.top, Top::Event).then_some(si);
            if above.is_some() {
                // The ends of the regions above are vertices of this event.
                for &c in &st.children {
                    let Some(child) = stages.get(c) else { continue };
                    for l in core::iter::once(child.region.outer()).chain(child.region.holes()) {
                        for seg in l.segments() {
                            self.shared_vertex(si, seg.start(), st.h_top)?;
                        }
                    }
                }
            }
            let Some((off, plan)) = &st.off else {
                // A stage at the span's end itself: only its cap.
                let loops = core::iter::once(st.region.outer())
                    .chain(st.region.holes())
                    .map(|l| self.loop_rims(l.segments(), below))
                    .collect::<Result<Vec<_>, _>>()?;
                let (_, end) = self.caps(None, loops, false)?;
                ends.extend(end);
                continue;
            };
            let closing = match st.top {
                Top::Close(c) => Some(c),
                Top::Cap | Top::Event => None,
            };
            let tops = off
                .joints_at(st.h_top)
                .map_err(|_| TaperError::Defect(TaperDefect::Plan))?;
            let rings: Vec<RingIn<'_>> = plan
                .iter()
                .zip(&tops)
                .map(|(r, t)| RingIn {
                    pieces: &r.pieces,
                    tops: t,
                })
                .collect();
            if rings.len() != plan.len()
                || rings
                    .iter()
                    .any(|r| r.tops.len() != r.pieces.iter().filter(|p| p.end.is_some()).count())
            {
                return Err(TaperError::Defect(TaperDefect::Plan));
            }
            let top_v = self.top_vertices(&rings, closing, above)?;
            let mut base_at: BTreeMap<(u64, u64), VertexId> = BTreeMap::new();
            let mut bottoms = Vec::with_capacity(rings.len());
            let mut top_loops = Vec::with_capacity(rings.len());
            for (ri, (ring, top)) in rings.iter().zip(&top_v).enumerate() {
                let mut record = |k: usize, f: FaceId, inserted: bool, src: SegmentRef| {
                    bands.push(((si, ri, k), f, inserted, src));
                };
                let (bottom, upper) =
                    self.ring(ring, top, &mut base_at, [below, above], &mut record)?;
                bottoms.push(bottom);
                top_loops.push(upper);
            }
            let (sf, end) = self.caps(
                (si == 0).then_some(bottoms),
                top_loops,
                !matches!(st.top, Top::Cap),
            )?;
            if si == 0 {
                start_face = sf;
            }
            ends.extend(end);
        }
        let start = start_face.ok_or(TaperError::Defect(TaperDefect::Plan))?;
        let joined = self.join_bands(stages, &bands)?;
        let face = |f: FaceId| joined.get(&f).copied().unwrap_or(f);
        let region = &stages
            .first()
            .ok_or(TaperError::Defect(TaperDefect::Plan))?
            .region;
        let mut walls: Vec<Vec<Option<FaceId>>> = core::iter::once(region.outer())
            .chain(region.holes())
            .map(|l| vec![None; l.segments().len()])
            .collect();
        let mut corners: Vec<(SegmentRef, FaceId)> = Vec::new();
        for &((si, _, _), f, inserted, src) in &bands {
            let f = face(f);
            if si == 0 && !inserted {
                if let Some(slot) = walls
                    .get_mut(loop_index(src.in_loop))
                    .and_then(|l| l.get_mut(src.segment))
                {
                    *slot = Some(f);
                }
            } else if !joined.contains_key(&f) && !walls.iter().flatten().any(|w| *w == Some(f)) {
                let parent = stages.get(si).and_then(|s| s.parent.as_ref());
                let at = origin(stages, parent, src);
                if !corners.contains(&(at, f)) && !corners.iter().any(|c| c.1 == f) {
                    corners.push((at, f));
                }
            }
        }
        // A later band's face joined to a root wall is that wall, not a corner.
        corners.retain(|c| !walls.iter().flatten().any(|w| *w == Some(c.1)));
        let walls = walls
            .into_iter()
            .map(|l| l.into_iter().collect::<Option<Vec<FaceId>>>())
            .collect::<Option<Vec<_>>>()
            .ok_or(TaperError::Defect(TaperDefect::Plan))?;
        Ok(TaperFaces {
            start,
            ends,
            walls,
            corners,
        })
    }

    /// The vertex at `p` of the event the stage `ev` tops, at height `h` of the current
    /// stage: one within the resolution of `p` already there, or a new one.
    fn shared_vertex(&mut self, ev: usize, p: Point2, h: f64) -> Result<VertexId, TaperError> {
        let tol = self.tol;
        if let Some(&(_, v)) = self.events.get(&ev).and_then(|l| {
            l.iter()
                .find(|(q, _)| fmath::hypot(q.x - p.x, q.y - p.y) <= tol)
        }) {
            return Ok(v);
        }
        let v = self.w.vertex(self.place.at(p, h))?;
        self.events.entry(ev).or_default().push((p, v));
        Ok(v)
    }

    /// A loop's rims at height 0 of a stage at the span's end, on the vertices of the event
    /// `below`, along the loop.
    fn loop_rims(
        &mut self,
        segs: &[Segment],
        below: Option<usize>,
    ) -> Result<Vec<(EdgeId, Sense)>, TaperError> {
        let ev = below.ok_or(TaperError::Defect(TaperDefect::Plan))?;
        let at = SegmentRef {
            in_loop: LoopId::Outer,
            segment: 0,
        };
        let mut out = Vec::new();
        for s in segs {
            let a = self.shared_vertex(ev, s.start(), 0.0)?;
            let b = self.shared_vertex(ev, s.end(), 0.0)?;
            out.extend(self.rims(s, 0.0, [a, b], at, Some(ev))?);
        }
        Ok(out)
    }

    /// `s`'s rims at height `h` from `ends[0]` to `ends[1]`, cut at every vertex of the
    /// event `ev` on it, as uses along it.
    fn rims(
        &mut self,
        s: &Segment,
        h: f64,
        ends: [VertexId; 2],
        at: SegmentRef,
        ev: Option<usize>,
    ) -> Result<Vec<(EdgeId, Sense)>, TaperError> {
        let Some(list) = ev.and_then(|e| self.events.get(&e)) else {
            return Ok(vec![self.rim(s, h, ends, at)?]);
        };
        let mut inner: Vec<(f64, Point2, VertexId)> = list
            .iter()
            .filter(|(_, v)| *v != ends[0] && *v != ends[1])
            .filter_map(|&(p, v)| along(s, p, self.tol).map(|t| (t, p, v)))
            .collect();
        if inner.is_empty() {
            return Ok(vec![self.rim(s, h, ends, at)?]);
        }
        inner.sort_by(|a, b| a.0.total_cmp(&b.0));
        inner.dedup_by_key(|e| e.2);
        let mut pts = vec![(s.start(), ends[0])];
        pts.extend(inner.iter().map(|e| (e.1, e.2)));
        pts.push((s.end(), ends[1]));
        let mut out = Vec::with_capacity(pts.len() - 1);
        for w in pts.windows(2) {
            let [(a, va), (b, vb)] = *w else { continue };
            let sub = match *s {
                Segment::Line { .. } => Segment::line(a, b),
                Segment::Arc { centre, sense, .. } => Segment::arc(centre, a, b, sense),
                _ => return Ok(vec![self.rim(s, h, ends, at)?]),
            };
            out.push(self.rim(&sub, h, [va, vb], at)?);
        }
        Ok(out)
    }

    /// Joins the bands of each wall across the stages into one face on the surface of its
    /// lowest band: the uses two bands make of one edge in opposite senses cancel, those
    /// edges go, and what is left is the face's loops. Returns each band face replaced.
    fn join_bands(
        &mut self,
        stages: &[Stage],
        bands: &[Band],
    ) -> Result<BTreeMap<FaceId, FaceId>, TaperError> {
        let mut out = BTreeMap::new();
        if stages.len() < 2 {
            return Ok(out);
        }
        let index: BTreeMap<(usize, usize, usize), usize> =
            bands.iter().enumerate().map(|(i, b)| (b.0, i)).collect();
        let mut up: Vec<usize> = (0..bands.len()).collect();
        let find = |up: &mut [usize], mut i: usize| -> usize {
            while let Some(&p) = up.get(i) {
                if p == i {
                    break;
                }
                let gp = up.get(p).copied().unwrap_or(p);
                if let Some(slot) = up.get_mut(i) {
                    *slot = gp;
                }
                i = p;
            }
            i
        };
        for (i, &((si, _, _), _, inserted, src)) in bands.iter().enumerate() {
            if inserted {
                continue;
            }
            let Some((p, sources)) = stages.get(si).and_then(|s| s.parent.as_ref()) else {
                continue;
            };
            let Some(refs) = sources
                .get(loop_index(src.in_loop))
                .and_then(|l| l.get(src.segment))
            else {
                continue;
            };
            for r in refs {
                if let Some(&j) = index.get(&(*p, r.ring, r.piece)) {
                    let (a, b) = (find(&mut up, i), find(&mut up, j));
                    // The lower band's root stays the root: its surface is the wall's.
                    let (lo, hi) = if a < b { (a, b) } else { (b, a) };
                    if let Some(slot) = up.get_mut(hi) {
                        *slot = lo;
                    }
                }
            }
        }
        let mut groups: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for i in 0..bands.len() {
            let r = find(&mut up, i);
            groups.entry(r).or_default().push(i);
        }
        for (root, members) in groups {
            if members.len() < 2 {
                continue;
            }
            let faces: Vec<FaceId> = members
                .iter()
                .filter_map(|&i| bands.get(i))
                .map(|b| b.1)
                .collect();
            let surface = bands
                .get(root)
                .and_then(|b| self.made.get(&b.1))
                .map(|m| m.0.clone())
                .ok_or(TaperError::Defect(TaperDefect::Plan))?;
            let mut uses: Vec<(EdgeId, Sense)> = Vec::new();
            for f in &faces {
                if let Some(m) = self.made.get(f) {
                    uses.extend(m.1.iter().copied());
                }
            }
            let mut count: BTreeMap<EdgeId, (usize, usize)> = BTreeMap::new();
            for &(e, s) in &uses {
                let c = count.entry(e).or_default();
                if s == Sense::Forward {
                    c.0 += 1;
                } else {
                    c.1 += 1;
                }
            }
            let inside: BTreeSet<EdgeId> = count
                .iter()
                .filter(|(_, c)| **c == (1, 1))
                .map(|(e, _)| *e)
                .collect();
            uses.retain(|u| !inside.contains(&u.0));
            for f in &faces {
                self.w.remove_face(*f);
                self.made.remove(f);
            }
            for e in &inside {
                self.w.remove_edge(*e);
            }
            let loops = self.w.chain(&uses)?;
            let joined = self.w.face(surface.clone(), &loops)?;
            self.made.insert(joined, (surface, uses));
            for f in faces {
                out.insert(f, joined);
            }
        }
        self.w.remove_loose_vertices();
        Ok(out)
    }

    /// The start cap on the rims at the start, and the end cap on the rims at the top
    /// unless the walls `closed` below it, each rim use running along its ring.
    fn caps(
        &mut self,
        bottoms: Option<Vec<Vec<(EdgeId, Sense)>>>,
        top_loops: Vec<Vec<(EdgeId, Sense)>>,
        closed: bool,
    ) -> Result<(Option<FaceId>, Option<FaceId>), TaperError> {
        let flip = |l: &Vec<(EdgeId, Sense)>| -> Vec<(EdgeId, Sense)> {
            l.iter().rev().map(|&(e, s)| (e, s.reversed())).collect()
        };
        let ascending = self.place.g > 0.0;
        // The start cap faces away from the end; the end cap toward beyond it.
        let start = match bottoms {
            Some(bottoms) => {
                let start_loops: Vec<Vec<(EdgeId, Sense)>> = if ascending {
                    bottoms.iter().map(flip).collect()
                } else {
                    bottoms
                };
                Some(self.w.face(self.cap(0.0, -1.0)?, &start_loops)?)
            }
            None => None,
        };
        let end = if closed {
            None
        } else {
            let loops: Vec<Vec<(EdgeId, Sense)>> = if ascending {
                top_loops
            } else {
                top_loops.iter().map(flip).collect()
            };
            Some(self.w.face(self.cap(self.h_top, 1.0)?, &loops)?)
        };
        Ok((start, end))
    }

    /// The plane of a cap at height `h`, its normal along the span (`side` 1) or against.
    fn cap(&self, h: f64, side: f64) -> Result<Surface, TaperError> {
        let frame = Frame::new(
            self.place.at(Point2::new(0.0, 0.0), h),
            self.place.up() * side,
            self.place.x,
        )
        .ok_or(Defect::PlaneFrame)?;
        Ok(Surface::Plane(Plane::new(frame)))
    }

    /// Each ring's top vertex per joint (one for a whole circle's ring): one per joint
    /// below a closing; at a closing, the apex, or the ridge's ends and any joint between
    /// them, the joints within the resolution of one another merged.
    fn top_vertices(
        &mut self,
        rings: &[RingIn<'_>],
        closing: Option<Closing>,
        event: Option<usize>,
    ) -> Result<Vec<Vec<VertexId>>, TaperError> {
        let h = self.h_top;
        let mut out = Vec::with_capacity(rings.len());
        match closing {
            None => {
                for r in rings {
                    let mut ids = Vec::with_capacity(r.tops.len().max(1));
                    if let [p] = r.pieces
                        && p.end.is_none()
                    {
                        let (c, rho) = moved_circle(p, self.slope * h)?;
                        ids.push(self.top_vertex(Point2::new(c.x + rho, c.y), h, event)?);
                    }
                    for &q in r.tops {
                        ids.push(self.top_vertex(q, h, event)?);
                    }
                    out.push(ids);
                }
            }
            Some(Closing::Apex(a)) => {
                let v = self.w.vertex(self.place.at(a, h))?;
                for r in rings {
                    out.push(vec![v; r.tops.len().max(1)]);
                }
            }
            Some(Closing::Ridge(from, to)) => {
                let (dx, dy) = (to.x - from.x, to.y - from.y);
                let len = fmath::hypot(dx, dy);
                let (ux, uy) = (dx / len, dy / len);
                let vf = self.w.vertex(self.place.at(from, h))?;
                let vt = self.w.vertex(self.place.at(to, h))?;
                // Joints strictly inside the ridge, merged where within the resolution.
                let mut inner: Vec<(f64, usize, usize)> = Vec::new();
                for (i, r) in rings.iter().enumerate() {
                    for (j, q) in r.tops.iter().enumerate() {
                        let s = (q.x - from.x) * ux + (q.y - from.y) * uy;
                        if s > self.tol && s < len - self.tol {
                            inner.push((s, i, j));
                        }
                    }
                }
                inner.sort_by(|a, b| a.0.total_cmp(&b.0));
                let mut at: BTreeMap<(usize, usize), VertexId> = BTreeMap::new();
                let mut k = 0;
                while let Some(&(s0, ..)) = inner.get(k) {
                    let group: Vec<(f64, usize, usize)> = inner
                        .iter()
                        .skip(k)
                        .take_while(|e| e.0 - s0 <= self.tol)
                        .copied()
                        .collect();
                    let mean = group.iter().map(|e| e.0).sum::<f64>() / group.len() as f64;
                    let v = self.w.vertex(
                        self.place
                            .at(Point2::new(from.x + ux * mean, from.y + uy * mean), h),
                    )?;
                    for e in &group {
                        at.insert((e.1, e.2), v);
                    }
                    k += group.len();
                }
                for (i, r) in rings.iter().enumerate() {
                    let ids = r
                        .tops
                        .iter()
                        .enumerate()
                        .map(|(j, q)| {
                            at.get(&(i, j)).copied().unwrap_or_else(|| {
                                let s = (q.x - from.x) * ux + (q.y - from.y) * uy;
                                if s <= 0.5 * len { vf } else { vt }
                            })
                        })
                        .collect();
                    out.push(ids);
                }
            }
        }
        Ok(out)
    }

    /// A top vertex at `q`: shared with the stages above at an event, else new.
    fn top_vertex(
        &mut self,
        q: Point2,
        h: f64,
        event: Option<usize>,
    ) -> Result<VertexId, TaperError> {
        match event {
            Some(ev) => self.shared_vertex(ev, q, h),
            None => self.w.vertex(self.place.at(q, h)),
        }
    }

    /// One ring's walls, each recorded with its piece's index; returns its rim uses at the
    /// start and at the top, along the ring. `[below, above]` are the events the stage
    /// starts and ends at, whose vertices its rims there are cut at.
    fn ring(
        &mut self,
        ring: &RingIn<'_>,
        top: &[VertexId],
        base_at: &mut BTreeMap<(u64, u64), VertexId>,
        [below, above]: [Option<usize>; 2],
        record: &mut dyn FnMut(usize, FaceId, bool, SegmentRef),
    ) -> Result<RimUses, TaperError> {
        if let [p] = ring.pieces
            && p.end.is_none()
        {
            let (f, uses) = self.whole_circle(p, top, below)?;
            record(0, f, false, p.source);
            return Ok(uses);
        }
        let m = ring.pieces.len();
        // The base vertex of each joint: its corner, shared by joints that start there.
        let mut base = Vec::with_capacity(m);
        for p in ring.pieces {
            let at = p.end.ok_or(TaperError::Defect(TaperDefect::Plan))?.at;
            let key = (at.x.to_bits(), at.y.to_bits());
            let v = if let Some(ev) = below {
                self.shared_vertex(ev, at, 0.0)?
            } else if let Some(&v) = base_at.get(&key) {
                v
            } else {
                let v = self.w.vertex(self.place.at(at, 0.0))?;
                base_at.insert(key, v);
                v
            };
            base.push(v);
        }
        let surfaces = ring
            .pieces
            .iter()
            .map(|p| self.wall(p))
            .collect::<Result<Vec<Wall>, TaperError>>()?;
        // The seam up each joint, as the use from its base to its top.
        let mut seams = Vec::with_capacity(m);
        for j in 0..m {
            let next = (j + 1) % m;
            let (Some(p), Some(q), Some(&b), Some(&t)) = (
                ring.pieces.get(j),
                ring.pieces.get(next),
                base.get(j),
                top.get(j),
            ) else {
                return Err(TaperError::Defect(TaperDefect::Plan));
            };
            let kind = p.end.map_or(Joint::Lines, |e| e.kind);
            let seam = if kind == Joint::Meet && self.slope != 0.0 {
                let (Some(sa), Some(sb)) = (surfaces.get(j), surfaces.get(next)) else {
                    return Err(TaperError::Defect(TaperDefect::Plan));
                };
                self.conic([p, q], [sa, sb], [b, t])?
            } else {
                self.w.line(b, t)?
            };
            seams.push(seam);
        }
        let mut bottom = Vec::new();
        let mut upper = Vec::new();
        for k in 0..m {
            let prev = (k + m - 1) % m;
            let (Some(p), Some(surface), Some(&b0), Some(&b1), Some(&t0), Some(&t1)) = (
                ring.pieces.get(k),
                surfaces.get(k),
                base.get(prev),
                base.get(k),
                top.get(prev),
                top.get(k),
            ) else {
                return Err(TaperError::Defect(TaperDefect::Plan));
            };
            let (Some(&(s0, u0)), Some(&(s1, u1))) = (seams.get(prev), seams.get(k)) else {
                return Err(TaperError::Defect(TaperDefect::Plan));
            };
            let mut uses = Vec::with_capacity(4);
            // Along the base.
            match p.base {
                Some(seg) => {
                    let es = self.rims(&seg, 0.0, [b0, b1], p.source, below)?;
                    bottom.extend(es.iter().copied());
                    uses.extend(es);
                }
                None => {
                    if matches!(p.carrier, PieceCarrier::Circle { .. }) {
                        uses.push((self.w.collapsed(b0)?, Sense::Forward));
                    }
                }
            }
            uses.push((s1, u1));
            // Back along the top.
            if t0 == t1 {
                if let PieceCarrier::Circle { .. } = p.carrier {
                    let (_, rho) = moved_circle(p, self.slope * self.h_top)?;
                    if rho.abs() <= self.tol {
                        uses.push((self.w.collapsed(t0)?, Sense::Forward));
                    }
                }
            } else {
                let (Some(&q0), Some(&q1)) = (ring.tops.get(prev), ring.tops.get(k)) else {
                    return Err(TaperError::Defect(TaperDefect::Plan));
                };
                let seg = match p.carrier {
                    PieceCarrier::Circle { centre, sense, .. } => {
                        Segment::arc(centre, q0, q1, sense)
                    }
                    _ => Segment::line(q0, q1),
                };
                let es = self.rims(&seg, self.h_top, [t0, t1], p.source, above)?;
                upper.extend(es.iter().copied());
                uses.extend(es.iter().rev().map(|e| (e.0, e.1.reversed())));
            }
            uses.push((s0, u0.reversed()));
            let f = self.face(surface.surface(), uses)?;
            record(k, f, p.base.is_none(), p.source);
        }
        Ok((bottom, upper))
    }

    /// A ring that is one whole circle: its cone (or cylinder) from the base circle to the
    /// top circle or to the apex, with one seam up a ruling from the circle's seam point.
    fn whole_circle(
        &mut self,
        p: &PlanPiece,
        top: &[VertexId],
        below: Option<usize>,
    ) -> Result<(FaceId, RimUses), TaperError> {
        let Some(seg) = p.base else {
            return Err(TaperError::Defect(TaperDefect::Plan));
        };
        let &[t] = top else {
            return Err(TaperError::Defect(TaperDefect::Plan));
        };
        let b = self.top_vertex(seg.start(), 0.0, below)?;
        let surface = self.wall(p)?;
        let base = self.rim(&seg, 0.0, [b, b], p.source)?;
        let (seam, up) = self.w.line(b, t)?;
        let (c, rho) = moved_circle(p, self.slope * self.h_top)?;
        let mut uses = vec![base, (seam, up)];
        let mut upper = Vec::new();
        if rho.abs() <= self.tol {
            uses.push((self.w.collapsed(t)?, Sense::Forward));
        } else {
            let sense = match p.carrier {
                PieceCarrier::Circle { sense, .. } => sense,
                _ => Sense::Forward,
            };
            let e = self.rim(
                &Segment::circle(c, rho, sense),
                self.h_top,
                [t, t],
                p.source,
            )?;
            upper.push(e);
            uses.push((e.0, e.1.reversed()));
        }
        uses.push((seam, up.reversed()));
        let f = self.face(surface.surface(), uses)?;
        Ok((f, (vec![base], upper)))
    }

    /// The wall face: `uses` run along the base, up the end's seam, back along the top and
    /// down the start's seam, seen from the front when the span ascends; reversed when it
    /// descends, which mirrors them.
    fn face(
        &mut self,
        surface: Surface,
        mut uses: Vec<(EdgeId, Sense)>,
    ) -> Result<FaceId, TaperError> {
        if self.place.g < 0.0 {
            uses.reverse();
            for u in &mut uses {
                u.1 = u.1.reversed();
            }
        }
        let f = self.w.face(surface.clone(), core::slice::from_ref(&uses))?;
        self.made.insert(f, (surface, uses));
        Ok(f)
    }

    /// The wall of a piece: the plane through its moving line, or the cone through its
    /// moving circle (a cylinder at a zero angle), front away from the solid.
    fn wall(&self, p: &PlanPiece) -> Result<Wall, TaperError> {
        let t = self.slope;
        let pl = &self.place;
        match p.carrier {
            PieceCarrier::Line {
                normal: n,
                offset: c,
            } => {
                let at = p
                    .end
                    .map_or_else(|| Point2::new(n.x * c, n.y * c), |e| e.at);
                let off = n.x * at.x + n.y * at.y - c;
                let foot = Point2::new(at.x - n.x * off, at.y - n.y * off);
                let normal = pl.dir(-n.x, -n.y) + pl.up() * t;
                let frame = Frame::new(pl.at(foot, 0.0), normal, pl.dir(n.y, -n.x))
                    .ok_or(Defect::PlaneFrame)?;
                Ok(Wall::Plane(Plane::new(frame)))
            }
            PieceCarrier::Circle {
                centre,
                radius,
                sense,
            } => {
                let sigma = sense.sign();
                if t == 0.0 {
                    let frame = Frame::new(pl.at(centre, 0.0), pl.up() * sigma, pl.x)
                        .ok_or(Defect::PlaneFrame)?;
                    return Ok(Wall::Cylinder(Cylinder::new(
                        frame,
                        Length::from_mm(radius),
                        sense,
                    )?));
                }
                // A round corner's cone has its apex at the corner: its frame is at the top.
                let h0 = if radius > self.tol { 0.0 } else { self.h_top };
                let r0 = (radius - sigma * t * h0).max(0.0);
                let frame = Frame::new(pl.at(centre, h0), pl.up() * sigma, pl.x)
                    .ok_or(Defect::PlaneFrame)?;
                let half = fmath::atan(-sigma * t);
                Ok(Wall::Cone(Cone::new(
                    frame,
                    Length::from_mm(r0),
                    half,
                    sense,
                )?))
            }
            _ => Err(TaperError::Unsupported(TaperUnsupported::GeneralCurve {
                segment: p.source,
            })),
        }
    }

    /// The seam of a joint where a line meets a circle or two circles meet: the section
    /// of a cone by the line's wall, or by the circles' radical plane, through the
    /// joint's base and top.
    fn conic(
        &mut self,
        pieces: [&PlanPiece; 2],
        walls: [&Wall; 2],
        ends: [VertexId; 2],
    ) -> Result<(EdgeId, Sense), TaperError> {
        let between = [pieces[0].source, pieces[1].source];
        let pts = [self.w.point(ends[0])?, self.w.point(ends[1])?];
        let (cone, plane) = match walls {
            [Wall::Cone(c), Wall::Plane(p)] | [Wall::Plane(p), Wall::Cone(c)] => (*c, *p),
            [Wall::Cone(c), Wall::Cone(_)] => (*c, self.radical(pieces, pts[0])?),
            _ => return Err(TaperError::Defect(TaperDefect::SeamMissing { between })),
        };
        let ce = cone_extent(&cone, pts)?;
        let pe = plane_extent(&plane, pts)?;
        let curves = match section_by_plane(&Surface::Cone(cone), &ce, &plane, &pe, self.res) {
            Closed::Solved(Intersection::Pieces { curves, .. }) => curves,
            Closed::Solved(_) => {
                return Err(TaperError::Defect(TaperDefect::SeamMissing { between }));
            }
            // `General`, and any partial answer a later SSI adds.
            _ => {
                return Err(TaperError::Unsupported(TaperUnsupported::Seam { between }));
            }
        };
        for c in curves {
            let fb = c.curve.invert(pts[0], Some(&c.span))?.into_foot();
            let ft = c.curve.invert(pts[1], Some(&c.span))?.into_foot();
            if fb.distance <= self.tol && ft.distance <= self.tol && fb.at != ft.at {
                let (lo, hi) = (fb.at.min(ft.at), fb.at.max(ft.at));
                let interval = Extent1d::new(lo, hi).ok_or(Defect::Interval)?;
                return if fb.at < ft.at {
                    Ok((self.w.edge(c.curve, interval, ends)?, Sense::Forward))
                } else {
                    Ok((
                        self.w.edge(c.curve, interval, [ends[1], ends[0]])?,
                        Sense::Reversed,
                    ))
                };
            }
        }
        Err(TaperError::Defect(TaperDefect::SeamMissing { between }))
    }

    /// The radical plane of two moving circles, through `at`: `2 (c2 - c1)·x + 2 t
    /// (s1 r1 - s2 r2) h + const = 0`.
    fn radical(&self, pieces: [&PlanPiece; 2], at: Point3) -> Result<Plane, TaperError> {
        let circ = |p: &PlanPiece| match p.carrier {
            PieceCarrier::Circle {
                centre,
                radius,
                sense,
            } => Some((centre, radius, sense.sign())),
            _ => None,
        };
        let (Some((c1, r1, s1)), Some((c2, r2, s2))) = (circ(pieces[0]), circ(pieces[1])) else {
            return Err(TaperError::Defect(TaperDefect::Plan));
        };
        let normal = self.place.dir(2.0 * (c2.x - c1.x), 2.0 * (c2.y - c1.y))
            + self.place.up() * (2.0 * self.slope * (s1 * r1 - s2 * r2));
        let hint = if normal.cross(self.place.z).length() > 1e-3 * normal.length() {
            normal.cross(self.place.z)
        } else {
            self.place.x
        };
        let frame = Frame::new(at, normal, hint).ok_or(Defect::PlaneFrame)?;
        Ok(Plane::new(frame))
    }

    /// The rim edge of `s` at height `h` between `ends` (its start's vertex and its
    /// end's), as the use that runs along the segment.
    fn rim(
        &mut self,
        s: &Segment,
        h: f64,
        [from, to]: [VertexId; 2],
        at: SegmentRef,
    ) -> Result<(EdgeId, Sense), TaperError> {
        match *s {
            Segment::Line { .. } => self.w.line(from, to),
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            } => {
                let (first, last) = match sense {
                    Sense::Forward => (start, end),
                    Sense::Reversed => (end, start),
                };
                let u = (first.x - centre.x, first.y - centre.y);
                let v = (last.x - centre.x, last.y - centre.y);
                let radius = 0.5 * (fmath::hypot(u.0, u.1) + fmath::hypot(v.0, v.1));
                let mut sweep = fmath::atan2(u.0 * v.1 - u.1 * v.0, u.0 * v.0 + u.1 * v.1);
                if sweep <= 0.0 {
                    sweep += TAU;
                }
                let frame = Frame::new(
                    self.place.at(centre, h),
                    self.place.z,
                    self.place.dir(u.0, u.1),
                )
                .ok_or(Defect::PlaneFrame)?;
                let ends = match sense {
                    Sense::Forward => [from, to],
                    Sense::Reversed => [to, from],
                };
                if let Some(e) = self.cached_arc(ends, centre) {
                    return Ok((e, sense));
                }
                let circle = Circle::new(frame, Length::from_mm(radius), Sense::Forward)?;
                let interval = Extent1d::new(0.0, sweep).ok_or(Defect::Interval)?;
                let e = self.w.edge(Curve::Circle(circle), interval, ends)?;
                self.arcs
                    .entry((ends[0], ends[1]))
                    .or_default()
                    .push((centre, e));
                Ok((e, sense))
            }
            Segment::Circle {
                centre,
                radius,
                sense,
            } => {
                let frame = Frame::new(self.place.at(centre, h), self.place.z, self.place.x)
                    .ok_or(Defect::PlaneFrame)?;
                if let Some(e) = self.cached_arc([from, from], centre) {
                    return Ok((e, sense));
                }
                let circle = Circle::new(frame, Length::from_mm(radius), Sense::Forward)?;
                let turn = Extent1d::new(0.0, TAU).ok_or(Defect::Interval)?;
                let e = self.w.edge(Curve::Circle(circle), turn, [from, from])?;
                self.arcs.entry((from, from)).or_default().push((centre, e));
                Ok((e, sense))
            }
            _ => Err(TaperError::Unsupported(TaperUnsupported::GeneralCurve {
                segment: at,
            })),
        }
    }
}

impl Build<'_> {
    /// The arc or circle rim already made between `ends` (counter-clockwise) about `centre`.
    fn cached_arc(&self, ends: [VertexId; 2], centre: Point2) -> Option<EdgeId> {
        let tol = self.tol;
        self.arcs.get(&(ends[0], ends[1])).and_then(|l| {
            l.iter()
                .find(|(c, _)| fmath::hypot(c.x - centre.x, c.y - centre.y) <= tol)
                .map(|(_, e)| *e)
        })
    }
}

/// Where `p` lies along `s`, strictly between its ends (more than `tol` from both) and
/// within `tol` of it: the fraction of a line, the angle turned along an arc. `None` off
/// it, at an end, or on a whole circle (which has no inner vertex).
fn along(s: &Segment, p: Point2, tol: f64) -> Option<f64> {
    let d = |a: Point2, b: Point2| fmath::hypot(a.x - b.x, a.y - b.y);
    if d(p, s.start()) <= tol || d(p, s.end()) <= tol {
        return None;
    }
    match *s {
        Segment::Line { start, end } => {
            let (dx, dy) = (end.x - start.x, end.y - start.y);
            let len2 = dx * dx + dy * dy;
            let t = ((p.x - start.x) * dx + (p.y - start.y) * dy) / len2;
            let foot = Point2::new(start.x + t * dx, start.y + t * dy);
            (t > 0.0 && t < 1.0 && d(foot, p) <= tol).then_some(t)
        }
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let r = 0.5 * (d(centre, start) + d(centre, end));
            if (d(centre, p) - r).abs() > tol {
                return None;
            }
            let ang = |q: Point2| fmath::atan2(q.y - centre.y, q.x - centre.x);
            let turn = |a: f64| (sense.sign() * (a - ang(start))).rem_euclid(TAU);
            let (t, sweep) = (turn(ang(p)), turn(ang(end)));
            (t > 0.0 && t < sweep).then_some(t)
        }
        _ => None,
    }
}

/// A ring's rim uses at the start and at the top.
type RimUses = (Vec<(EdgeId, Sense)>, Vec<(EdgeId, Sense)>);

/// A circle piece's centre and its radius moved by `d`.
fn moved_circle(p: &PlanPiece, d: f64) -> Result<(Point2, f64), TaperError> {
    match p.carrier {
        PieceCarrier::Circle {
            centre,
            radius,
            sense,
        } => Ok((centre, radius - sense.sign() * d)),
        _ => Err(TaperError::Defect(TaperDefect::Plan)),
    }
}

/// The cone's uv box round two points of a seam, with room for the conic between them:
/// a quarter of their `u` gap and a twentieth of a turn either side, a twentieth of their
/// `v` gap above and below, and never past the apex.
fn cone_extent(cone: &Cone, pts: [Point3; 2]) -> Result<Extent2d, TaperError> {
    let a = cone.invert(pts[0], None).into_foot().at;
    let b = cone.invert(pts[1], None).into_foot().at;
    let bu = b.x + (a.x - b.x).round();
    let (u0, u1) = (a.x.min(bu), a.x.max(bu));
    let (v0, v1) = (a.y.min(b.y), a.y.max(b.y));
    let pu = 0.05 + 0.25 * (u1 - u0);
    let pv = 0.05 * (v1 - v0);
    let apex = cone.pole().v;
    let (mut lo, mut hi) = (v0 - pv, v1 + pv);
    if cone.half_angle() > 0.0 {
        lo = lo.max(apex);
    } else {
        hi = hi.min(apex);
    }
    Extent2d::from_bounds(u0 - pu, lo, u1 + pu, hi).ok_or_else(|| Defect::Interval.into())
}

/// The plane's uv box round two points, grown by their distance apart.
fn plane_extent(plane: &Plane, pts: [Point3; 2]) -> Result<Extent2d, TaperError> {
    let a = plane.invert(pts[0], None).into_foot().at;
    let b = plane.invert(pts[1], None).into_foot().at;
    let grow = fmath::hypot(a.x - b.x, a.y - b.y).max(1.0);
    Extent2d::spanning(a, b)
        .and_then(|e| e.expanded(grow))
        .ok_or_else(|| Defect::Interval.into())
}
