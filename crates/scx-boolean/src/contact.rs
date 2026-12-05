// Written for solidcorex. Apache-2.0.
//! Stage 2: the interferences, every place an entity of one operand meets one of the other
//! within coincidence.
//!
//! The candidates come from the face pairs: for a pair `(fa, fb)`, each vertex of one face
//! against each vertex, edge and the face of the other, and each edge of one face against
//! the other face. They are deduplicated and sorted before any is tested, so a vertex or
//! edge shared by many pairs is tested once, and the order (and work) does not depend on
//! how the pairs named it.
//!
//! An edge against a face is a curve-surface intersection. A point hit within coincidence
//! of a boundary vertex of the face is left to the vertex-edge test; one within
//! coincidence of boundary edges is an edge-edge contact with each such edge; otherwise one
//! `Inside` the face is an edge-face contact. A hit `Near` the boundary with no boundary
//! entity within coincidence is a defect: `Near` is a few rounding errors wide. A stretch
//! where the edge lies on the surface is a [`Span`], left to BO2 and BO3.

use std::collections::BTreeMap;

use scx_brep::{Brep, EdgeId, EdgeShape, Entity, Face, FaceId, UvSide, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::deviation::distance_within;
use scx_surface::{
    Contact as HitContact, CurveSurfaceHit, KNOT_RANGE_SLACK, OnSurface, Surface, curve_on_surface,
    grown_by, intersect_curve_ranged, read_as,
};

use crate::error::{BooleanDefect, BooleanError, BooleanUnsupported};
use crate::geom::{EdgeFoot, Operands, Side, edge_foot, face_foot, recorded};
use crate::given::{Given, Lies, false_fact, of_edge_face};

/// `b` within `s`'s domain where an end of it is bounded; a periodic or unbounded direction
/// as it is (`grown_by` grows a repeating one to one period at most). `None` where nothing
/// is left.
fn within(s: &Surface, b: Extent2d) -> Option<Extent2d> {
    let d = s.domain();
    let side = |e: Extent1d, p: &ParamDomain| match *p {
        ParamDomain::Bounded(k) => Extent1d::new(e.min().max(k.min()), e.max().min(k.max())),
        ParamDomain::AtLeast { from, .. } => Extent1d::new(e.min().max(from), e.max()),
        ParamDomain::AtMost { to, .. } => Extent1d::new(e.min(), e.max().min(to)),
        ParamDomain::Periodic { .. } | ParamDomain::Unbounded => Some(e),
    };
    Some(Extent2d::from_intervals(
        side(b.x_interval(), &d.u)?,
        side(b.y_interval(), &d.v)?,
    ))
}

/// `hits` with the overlaps that one overlap of `wide` covers taken as one, from the first
/// one's start to the last one's end; other hits as they are.
fn bridged(hits: Vec<CurveSurfaceHit>, wide: &[CurveSurfaceHit]) -> Vec<CurveSurfaceHit> {
    let runs: Vec<Extent1d> = wide
        .iter()
        .filter_map(|h| match h {
            CurveSurfaceHit::Overlap { t } => Some(*t),
            CurveSurfaceHit::Point { .. } => None,
        })
        .collect();
    let mut out: Vec<CurveSurfaceHit> = Vec::with_capacity(hits.len());
    let mut joined: Vec<Option<(usize, Extent1d)>> = vec![None; runs.len()];
    for h in hits {
        let CurveSurfaceHit::Overlap { t } = h else {
            out.push(h);
            continue;
        };
        let Some(k) = runs
            .iter()
            .position(|r| r.min() <= t.min() && t.max() <= r.max())
        else {
            out.push(h);
            continue;
        };
        match joined.get_mut(k) {
            Some(Some((at, span))) => {
                *span = span.union(t);
                if let Some(CurveSurfaceHit::Overlap { t: o }) = out.get_mut(*at) {
                    *o = *span;
                }
            }
            Some(slot) => {
                *slot = Some((out.len(), t));
                out.push(h);
            }
            None => out.push(h),
        }
    }
    out
}

/// Where on its operand a member of a contact lies.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum On {
    /// At a vertex.
    Vertex(VertexId),
    /// On an edge, inside it, at curve parameter `t`.
    Edge {
        /// The edge.
        edge: EdgeId,
        /// The parameter.
        t: f64,
    },
    /// On a face, inside it, at `uv`.
    Face {
        /// The face.
        face: FaceId,
        /// The surface parameters.
        uv: Point2,
    },
}

impl On {
    /// The order key: lowest dimension first, then id.
    pub(crate) const fn key(&self) -> (u8, u32) {
        match *self {
            Self::Vertex(v) => (0, v.raw()),
            Self::Edge { edge, .. } => (1, edge.raw()),
            Self::Face { face, .. } => (2, face.raw()),
        }
    }
}

/// One side of a contact: the entity and its own point there.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Member {
    /// The entity.
    pub(crate) on: On,
    /// Its point: the vertex's, or the foot or hit on the edge or face.
    pub(crate) point: Point3,
}

/// An entity of `a` and one of `b` within coincidence of each other.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Contact {
    /// `a`'s member, then `b`'s.
    pub(crate) members: [Member; 2],
    /// The coincidence distance of the two entities, in mm.
    pub(crate) reach: f64,
    /// Whether an edge touches a surface here without crossing it.
    pub(crate) tangent: bool,
    /// `a`'s, then `b`'s curved NURBS edge a member was placed on through its foot, or
    /// that touches the other side's face here, where one was: what the contact builds
    /// owes [`Owed::NurbsEdgeFoot`] (80 `BO23k` and `BO41` as built).
    pub(crate) sampled: [Option<EdgeId>; 2],
}

impl Contact {
    /// The contact with `mine` on `side` and `theirs` on the other.
    const fn of(side: Side, mine: Member, theirs: Member, reach: f64, tangent: bool) -> Self {
        let members = match side {
            Side::A => [mine, theirs],
            Side::B => [theirs, mine],
        };
        Self {
            members,
            reach,
            tangent,
            sampled: [None, None],
        }
    }

    /// The contact, its member on `edge` of `side` placed there through a foot owing
    /// `owed` (none leaves it as it is).
    const fn owing(mut self, owed: Option<Owed>, side: Side, edge: EdgeId) -> Self {
        if owed.is_some() {
            let [a, b] = &mut self.sampled;
            *match side {
                Side::A => a,
                Side::B => b,
            } = Some(edge);
        }
        self
    }

    /// The curved NURBS edges the contact's members owe [`Owed::NurbsEdgeFoot`] on, by side.
    pub(crate) fn feet(&self) -> impl Iterator<Item = (Side, EdgeId)> + '_ {
        [Side::A, Side::B]
            .into_iter()
            .zip(self.sampled)
            .filter_map(|(side, e)| Some((side, e?)))
    }

    /// The midpoint of the two members' points.
    pub(crate) fn mid(&self) -> Point3 {
        let [p, q] = self.members;
        p.point + (q.point - p.point) * 0.5
    }
}

/// An edge of `side` lying on a face of the other side over a parameter range: the curve
/// stays within coincidence of the face's surface there. The range is of the surface's
/// uv box, not trimmed to the face.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Span {
    /// The edge's side.
    pub(crate) side: Side,
    /// The edge.
    pub(crate) edge: EdgeId,
    /// The face, of the other side.
    pub(crate) face: FaceId,
    /// The edge's parameters.
    pub(crate) t: Extent1d,
    /// Whether the span is a stretch the pin's coincident drop reads, sampled
    /// ([`Owed::CoincidentRange`], 80 `BO23m`).
    pub(crate) ranged: bool,
    /// The distance from the face it was read at: the coincidence distance, and the gap of
    /// the net a procedural face is read through ([`read_as`]). Only an open end of the span
    /// is judged by it (`faceface::left_at_rim`, `PF745`).
    pub(crate) read: f64,
}

/// What stage 2 found: contacts and spans, each in candidate order.
#[derive(Debug, Default)]
pub(crate) struct Found {
    /// The contacts.
    pub(crate) contacts: Vec<Contact>,
    /// The spans.
    pub(crate) spans: Vec<Span>,
    /// The faces the pairs name, with their parts.
    pub(crate) touched: Touched,
}

/// A test to run. `side` is the side of the first entity named; the second is of the other.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Candidate {
    /// A vertex of `a` and a vertex of `b`.
    Vv(VertexId, VertexId),
    /// A vertex and an edge.
    Ve(Side, VertexId, EdgeId),
    /// A vertex and a face.
    Vf(Side, VertexId, FaceId),
    /// An edge and a face.
    Ef(Side, EdgeId, FaceId),
}

/// What the tests read of a face, read once: its vertices and edges, each once in id
/// order, its accuracy and its box (each derived in time linear in the face's uses).
#[derive(Debug, Clone, Default, PartialEq)]
pub(crate) struct Parts {
    pub(crate) vertices: Vec<VertexId>,
    pub(crate) edges: Vec<EdgeId>,
    pub(crate) accuracy: Option<Accuracy>,
    pub(crate) at: Option<Extent3d>,
}

impl Parts {
    pub(crate) fn of(face: Face<'_>) -> Self {
        let mut vertices: Vec<VertexId> = face.uses().map(|u| u.start().id()).collect();
        let mut edges: Vec<EdgeId> = face.uses().map(|u| u.edge().id()).collect();
        vertices.sort_unstable();
        vertices.dedup();
        edges.sort_unstable();
        edges.dedup();
        Self {
            vertices,
            edges,
            accuracy: face.accuracy(),
            at: face.bounding_box(),
        }
    }
}

/// The faces the pairs name on each side, with their parts: built once, read by every
/// test and by the merge.
#[derive(Debug, Clone, Default, PartialEq)]
pub(crate) struct Touched([BTreeMap<FaceId, Parts>; 2]);

impl Touched {
    /// The faces of `pairs` and their parts.
    pub(crate) fn of(ops: Operands<'_>, pairs: &[(FaceId, FaceId)]) -> Self {
        let mut t = Self::default();
        let [pa, pb] = &mut t.0;
        for &(fa, fb) in pairs {
            if let Some(f) = ops.a.face(fa) {
                pa.entry(fa).or_insert_with(|| Parts::of(f));
            }
            if let Some(f) = ops.b.face(fb) {
                pb.entry(fb).or_insert_with(|| Parts::of(f));
            }
        }
        t
    }

    /// The faces `faces` of `side` and their parts, nothing on the other side: the faces a
    /// wire edge of the other side is tested against (PT60).
    pub(crate) fn of_side(ops: Operands<'_>, side: Side, faces: &[FaceId]) -> Self {
        let mut t = Self::default();
        let [pa, pb] = &mut t.0;
        let map = match side {
            Side::A => pa,
            Side::B => pb,
        };
        for &f in faces {
            if let Some(face) = ops.of(side).face(f) {
                map.entry(f).or_insert_with(|| Parts::of(face));
            }
        }
        t
    }

    /// The faces of `side`, in id order.
    pub(crate) const fn faces(&self, side: Side) -> &BTreeMap<FaceId, Parts> {
        let [pa, pb] = &self.0;
        match side {
            Side::A => pa,
            Side::B => pb,
        }
    }

    /// The parts of `face` of `side`; a face not touched has none.
    pub(crate) fn parts(&self, side: Side, face: FaceId) -> Option<&Parts> {
        self.faces(side).get(&face)
    }
}

/// An entity of one side, for the sweep.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Ent {
    Vertex(VertexId),
    Edge(EdgeId),
    Face(FaceId),
}

impl Ent {
    const fn dim(self) -> u8 {
        match self {
            Self::Vertex(_) => 0,
            Self::Edge(_) => 1,
            Self::Face(_) => 2,
        }
    }
}

/// An entity and its box: a vertex's is its point grown by its coincidence, an edge's
/// and a face's their own (grown by accuracy and resolution). Two entities within
/// coincidence of each other have boxes that meet.
#[derive(Debug, Clone, Copy)]
struct Boxed {
    side: Side,
    ent: Ent,
    at: Extent3d,
}

/// The touched faces of both sides and their edges and vertices, each once, with boxes.
fn boxed(ops: Operands<'_>, touched: &Touched) -> Vec<Boxed> {
    let mut out = Vec::new();
    for side in Side::BOTH {
        let body = ops.of(side);
        let faces = touched.faces(side);
        let mut vertices: Vec<VertexId> = faces.values().flat_map(|p| p.vertices.clone()).collect();
        let mut edges: Vec<EdgeId> = faces.values().flat_map(|p| p.edges.clone()).collect();
        vertices.sort_unstable();
        vertices.dedup();
        edges.sort_unstable();
        edges.dedup();
        let vb = vertices.into_iter().filter_map(|v| {
            let vx = body.vertex(v)?;
            let c = ops.coincidence(recorded(vx.accuracy()), None);
            let at = Extent3d::from_point(vx.point())?.expanded(c)?;
            Some(Boxed {
                side,
                ent: Ent::Vertex(v),
                at,
            })
        });
        out.extend(vb);
        out.extend(edges.into_iter().filter_map(|e| {
            Some(Boxed {
                side,
                ent: Ent::Edge(e),
                at: body.edge(e)?.bounding_box()?,
            })
        }));
        out.extend(faces.iter().filter_map(|(&f, p)| {
            Some(Boxed {
                side,
                ent: Ent::Face(f),
                at: p.at?,
            })
        }));
    }
    out
}

/// The test two entities of opposite sides whose boxes meet call for: a vertex against
/// anything, an edge against a face. Edge against edge is found by edge against face (at
/// a hit near the face's boundary); face against face is BO2's.
const fn candidate(p: Boxed, q: Boxed) -> Option<Candidate> {
    let (p, q) = if p.ent.dim() <= q.ent.dim() {
        (p, q)
    } else {
        (q, p)
    };
    match (p.ent, q.ent) {
        (Ent::Vertex(v), Ent::Vertex(w)) => Some(match p.side {
            Side::A => Candidate::Vv(v, w),
            Side::B => Candidate::Vv(w, v),
        }),
        (Ent::Vertex(v), Ent::Edge(e)) => Some(Candidate::Ve(p.side, v, e)),
        (Ent::Vertex(v), Ent::Face(f)) => Some(Candidate::Vf(p.side, v, f)),
        (Ent::Edge(e), Ent::Face(f)) => Some(Candidate::Ef(p.side, e, f)),
        _ => None,
    }
}

/// The candidates among the touched entities: every opposite-side pair whose boxes meet,
/// by a sweep along x, deduplicated and sorted.
fn candidates(ops: Operands<'_>, touched: &Touched) -> Vec<Candidate> {
    let mut items = boxed(ops, touched);
    items.sort_by(|p, q| {
        p.at.x_min()
            .total_cmp(&q.at.x_min())
            .then((p.side, p.ent).cmp(&(q.side, q.ent)))
    });
    let mut out = Vec::new();
    let mut active: [Vec<Boxed>; 2] = [Vec::new(), Vec::new()];
    for &it in &items {
        let [aa, ab] = &mut active;
        aa.retain(|j| j.at.x_max() >= it.at.x_min());
        ab.retain(|j| j.at.x_max() >= it.at.x_min());
        let (mine, theirs) = match it.side {
            Side::A => (aa, &*ab),
            Side::B => (ab, &*aa),
        };
        out.extend(
            theirs
                .iter()
                .filter(|j| !j.at.are_disjoint(&it.at, 0.0))
                .filter_map(|&j| candidate(it, j)),
        );
        mine.push(it);
    }
    out.sort_unstable();
    out.dedup();
    out
}

/// Stage 2 over `pairs` (from [`crate::pairs::face_pairs`]).
///
/// # Errors
///
/// [`BooleanError::Exhausted`] and [`BooleanError::Cancelled`]; a NURBS face or edge where
/// the operands meet is [`BooleanError::Unsupported`]; a surface's or boundary test's
/// failure on valid operands is [`BooleanError::Defect`].
pub(crate) fn interferences(
    ops: Operands<'_>,
    pairs: &[(FaceId, FaceId)],
    given: &Given,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Found, BooleanError> {
    let touched = Touched::of(ops, pairs);
    let mut found = Found::default();
    let mut run = |found: &mut Found| -> Result<(), BooleanError> {
        for c in candidates(ops, &touched) {
            stop.check()?;
            match c {
                Candidate::Vv(va, vb) => found.contacts.extend(vv(ops, va, vb)),
                Candidate::Ve(s, v, e) => found.contacts.extend(ve(ops, s, v, e, budget, stop)?),
                Candidate::Vf(s, v, f) => {
                    found
                        .contacts
                        .extend(vf(ops, &touched, s, v, f, budget, stop)?);
                }
                Candidate::Ef(s, e, f) => {
                    let (contacts, spans) = ef(ops, &touched, given, s, e, f, budget, stop)?;
                    found.contacts.extend(contacts);
                    found.spans.extend(spans);
                }
            }
        }
        Ok(())
    };
    if let Err(e) = run(&mut found) {
        // the work past a sampled range is not bounded by what the stages read of it: the
        // call is refused at that edge, as it was before the range answered (80 `BO23m`)
        return Err(match (e, found.spans.iter().find(|s| s.ranged)) {
            (BooleanError::Exhausted { .. }, Some(s)) => crate::geom::nurbs_at(s.edge, s.side),
            (e, _) => e,
        });
    }
    found.touched = touched;
    Ok(found)
}

/// The parameters where the wire edge `e` of `side`, which no face of its body uses, meets
/// the other operand: each place it meets a face, an edge or a vertex of a face of the other
/// within coincidence, and the ends of each stretch where it lies on a face (PT60; the pin's
/// `sm_IntersectWireLaminaEdges`, `topology_intersector/p1.rs`). Sorted, each once. The tests
/// are the stage 2 tests of an edge of a face pair, so a wire is cut where a face edge would be.
///
/// # Errors
///
/// As [`interferences`].
pub(crate) fn wire_cuts(
    ops: Operands<'_>,
    side: Side,
    e: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<f64>, BooleanError> {
    let Some(ed) = ops.of(side).edge(e) else {
        return Ok(Vec::new());
    };
    let Some(eb) = ed.bounding_box() else {
        return Ok(Vec::new());
    };
    let reach = ops.coincidence(recorded(ed.accuracy()), None);
    let other = side.other();
    let faces: Vec<FaceId> = ops
        .of(other)
        .faces_meeting(eb.expanded(reach).unwrap_or(eb))
        .map(Face::id)
        .collect();
    let touched = Touched::of_side(ops, other, &faces);
    let at = |c: &Contact| {
        let [ma, mb] = &c.members;
        match (match side {
            Side::A => ma,
            Side::B => mb,
        })
        .on
        {
            On::Edge { edge, t } if edge == e => Some(t),
            _ => None,
        }
    };
    let mut ts: Vec<f64> = Vec::new();
    for &f in &faces {
        stop.check()?;
        let (contacts, spans) = ef(ops, &touched, &Given::NONE, side, e, f, budget, stop)?;
        ts.extend(contacts.iter().filter_map(at));
        for s in spans {
            ts.extend([s.t.min(), s.t.max()]);
        }
    }
    let vertices: std::collections::BTreeSet<VertexId> = touched
        .faces(other)
        .values()
        .flat_map(|p| p.vertices.iter().copied())
        .collect();
    for v in vertices {
        stop.check()?;
        if let Some(c) = ve(ops, other, v, e, budget, stop)? {
            ts.extend(at(&c));
        }
    }
    ts.sort_by(f64::total_cmp);
    ts.dedup();
    Ok(ts)
}

/// A vertex of `a` against a vertex of `b`: a distance, no work charged.
fn vv(ops: Operands<'_>, va: VertexId, vb: VertexId) -> Option<Contact> {
    let (p, q) = (ops.a.vertex(va)?, ops.b.vertex(vb)?);
    let reach = ops.coincidence(recorded(p.accuracy()), recorded(q.accuracy()));
    (p.point().distance(q.point()) <= reach).then(|| {
        Contact::of(
            Side::A,
            Member {
                on: On::Vertex(va),
                point: p.point(),
            },
            Member {
                on: On::Vertex(vb),
                point: q.point(),
            },
            reach,
            false,
        )
    })
}

/// Whether the vertex `mine` of `side` and the vertex `theirs` of the other coincide ([`vv`]).
fn meet(ops: Operands<'_>, side: Side, mine: VertexId, theirs: VertexId) -> bool {
    let (va, vb) = match side {
        Side::A => (mine, theirs),
        Side::B => (theirs, mine),
    };
    vv(ops, va, vb).is_some()
}

/// A vertex of `side` against an edge of the other: the edge's foot, inside the edge.
fn ve(
    ops: Operands<'_>,
    side: Side,
    v: VertexId,
    e: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Contact>, BooleanError> {
    let (Some(vx), Some(ed)) = (ops.of(side).vertex(v), ops.of(side.other()).edge(e)) else {
        return Ok(None);
    };
    let p = vx.point();
    let reach = ops.coincidence(recorded(vx.accuracy()), recorded(ed.accuracy()));
    if !ed
        .bounding_box()
        .is_some_and(|b| b.contains_point(p, reach))
    {
        return Ok(None);
    }
    // On a curved NURBS edge the vertex is placed through the edge's foot, as the pin's
    // `drop_point` does, and the contact owes `NurbsEdgeFoot` for it.
    let Some(EdgeFoot {
        t,
        point: foot,
        distance: d,
        owed,
    }) = edge_foot(ed, side.other(), p, reach, budget, stop)?
    else {
        return Ok(None);
    };
    Ok((d <= reach).then(|| {
        Contact::of(
            side,
            Member {
                on: On::Vertex(v),
                point: p,
            },
            Member {
                on: On::Edge { edge: e, t },
                point: foot,
            },
            reach,
            false,
        )
        .owing(owed, side.other(), e)
    }))
}

/// A vertex of `side` against a face of the other: the face's foot, inside the face. A
/// foot `Near` the boundary is left to the vertex-vertex and vertex-edge tests, which
/// must then find a boundary entity within coincidence.
fn vf(
    ops: Operands<'_>,
    touched: &Touched,
    side: Side,
    v: VertexId,
    f: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Contact>, BooleanError> {
    let (Some(vx), Some(fc), Some(parts)) = (
        ops.of(side).vertex(v),
        ops.of(side.other()).face(f),
        touched.parts(side.other(), f),
    ) else {
        return Ok(None);
    };
    let p = vx.point();
    let acc = recorded(vx.accuracy());
    let reach = ops.coincidence(acc, parts.accuracy);
    if !parts.at.is_some_and(|b| b.contains_point(p, reach)) {
        return Ok(None);
    }
    let foot = face_foot(fc, side.other(), p, budget, stop)?;
    if foot.distance > reach {
        return Ok(None);
    }
    let fside = side.other();
    match foot.side {
        None => Err(undecided(fc, fside, f)),
        Some(UvSide::Outside) => Ok(None),
        Some(s) => {
            let near = boundary_near(ops, touched, fside, f, foot.point, acc, budget, stop)?;
            match near {
                Near::Clear if s == UvSide::Inside => Ok(Some(Contact::of(
                    side,
                    Member {
                        on: On::Vertex(v),
                        point: p,
                    },
                    Member {
                        on: On::Face {
                            face: f,
                            uv: foot.uv,
                        },
                        point: foot.point,
                    },
                    reach,
                    false,
                ))),
                Near::Clear => Err(near_without(fside, f)),
                Near::Vertex(..) | Near::Edges(_) => Ok(None),
            }
        }
    }
}

/// The contacts and spans of an edge of `side` against a face of the other: where a fact
/// covers the pair, read through [`curve_on_surface`] (the same hits; a stated fact the
/// edge leaves is refused).
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn ef(
    ops: Operands<'_>,
    touched: &Touched,
    given: &Given,
    side: Side,
    e: EdgeId,
    f: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<Contact>, Vec<Span>), BooleanError> {
    let mut contacts = Vec::new();
    let mut spans = Vec::new();
    let fside = side.other();
    let (Some(ed), Some(fc), Some(parts)) = (
        ops.of(side).edge(e),
        ops.of(fside).face(f),
        touched.parts(fside, f),
    ) else {
        return Ok((contacts, spans));
    };
    let EdgeShape::Curve { curve, interval } = ed.shape() else {
        return Ok((contacts, spans));
    };
    let acc = recorded(ed.accuracy());
    let reach = ops.coincidence(acc, parts.accuracy);
    let (Some(eb), Some(fb)) = (ed.bounding_box(), parts.at) else {
        return Ok((contacts, spans));
    };
    if eb.are_disjoint(&fb, reach) {
        return Ok((contacts, spans));
    }
    let operand = fside.operand();
    let uv_box = fc
        .uv_box()
        .ok_or(BooleanError::Defect(BooleanDefect::NoUvBox {
            operand,
            face: f,
        }))?;
    // A procedural face is read through its net, the reach widened by its bound (BO32).
    let (surface, gap) = read_as(fc.surface(), &uv_box, ops.a.resolution().zone().mm());
    let res = Resolution::new(Length::from_mm(reach + gap)).unwrap_or_else(|| ops.a.resolution());
    let on_surface = |x| of_edge_face(x, side, e, curve, f);
    let own = || own_edge(ops.of(fside), parts, curve, interval, reach);
    let read = |uv_box: &Extent2d,
                budget: &mut Budget|
     -> Result<(Vec<CurveSurfaceHit>, bool), BooleanError> {
        Ok(match given.edge(side, e, f) {
            None if let Some(t) = own() => (vec![CurveSurfaceHit::Overlap { t }], false),
            None => intersect_curve_ranged(curve, interval, &surface, uv_box, res, budget, stop)
                .map_err(on_surface)?,
            Some(lies) => {
                let hits =
                    match curve_on_surface(curve, interval, &surface, uv_box, res, budget, stop)
                        .map_err(on_surface)?
                    {
                        OnSurface::Proved(t) | OnSurface::Isolated(t) => t
                            .into_iter()
                            .map(|t| CurveSurfaceHit::Overlap { t })
                            .collect(),
                        OnSurface::Leaves(hits) => match lies {
                            Lies::Stated(fact) => return Err(false_fact(fact)),
                            Lies::Implied => hits,
                        },
                    };
                (hits, false)
            }
        })
    };
    let (mut hits, ranged) = read(&uv_box, budget)?;
    // Two copies of one curve, the edge's and the face's, may be apart by their recorded
    // accuracies. The face's box is where its own copy reaches, so the edge's copy may pass
    // that box's side by as much where the curve turns along it (a hole's edge at its
    // lowest point), and the overlap read in the exact box breaks there into pieces whose
    // inner ends meet no point. Where one run read over the box grown by those accuracies
    // covers several pieces, they are one overlap. Only the gaps are bridged: the ends stay
    // the exact box's, as at a corner where the edge leaves the face a grown run would go
    // on past the corner's point.
    let apart = acc
        .zip(parts.accuracy)
        .map(|(p, q)| p.sum(q))
        .or_else(|| acc.or(parts.accuracy).map(Accuracy::length))
        .map_or(0.0, Length::mm);
    let pieces = hits
        .iter()
        .filter(|h| matches!(h, CurveSurfaceHit::Overlap { .. }))
        .count();
    if apart > 0.0
        && pieces > 1
        && let Some(grown) = within(&surface, grown_by(&surface, uv_box, apart))
    {
        let (wide, _) = read(&grown, budget)?;
        hits = bridged(hits, &wide);
    }
    for h in hits {
        match h {
            CurveSurfaceHit::Point {
                t,
                uv,
                point,
                contact,
            } => {
                let s = fc.contains_uv(uv).ok_or_else(|| undecided(fc, fside, f))?;
                // The boundary first, as stage 4 places a sample (`faceface::place`): a
                // point within coincidence of a boundary edge or vertex is on it, whatever
                // the rounding of the uv test says. A crossing at a face's rim in a tilted
                // frame reads a hair outside the region and was dropped (BO-tilt, 81 §34).
                let near = boundary_near(ops, touched, fside, f, point, acc, budget, stop)?;
                if s == UvSide::Outside && matches!(near, Near::Clear) {
                    continue;
                }
                let tangent = contact == HitContact::Tangent;
                // A curved NURBS edge touching the face (a lofted or swept rim grazing it) is
                // built as the pin builds any curve's tangent hit: a touching contact, which
                // owes the proof that imprint's topology there is right (80 `BO41` as built).
                let touch = (tangent && matches!(curve, Curve::Nurbs(n) if n.degree() > 1))
                    .then_some(Owed::NurbsEdgeFoot);
                let mine = Member {
                    on: On::Edge { edge: e, t },
                    point,
                };
                match near {
                    // The vertex tests answer there, and say nothing of a touch: a tangent
                    // hit at the vertex is a touching contact with it, so the merged point
                    // there is a touch (PF46: two parallel cylinders' rims touching at
                    // their seam vertices). Where the edge ends at that vertex, the two
                    // vertices place the point and nothing is read on the edge, so a curved
                    // NURBS edge owes no `NurbsEdgeFoot` there (PF660).
                    Near::Vertex(v, at, r) => {
                        if tangent {
                            let placed = touch.is_some()
                                && ed.ends().into_iter().any(|w| meet(ops, side, w, v));
                            contacts.push(
                                Contact::of(
                                    side,
                                    mine,
                                    Member {
                                        on: On::Vertex(v),
                                        point: at,
                                    },
                                    r,
                                    true,
                                )
                                .owing(
                                    touch.filter(|_| !placed),
                                    side,
                                    e,
                                ),
                            );
                        }
                    }
                    Near::Edges(near) => {
                        contacts.extend(near.into_iter().map(|(edge, t2, foot, r, owed)| {
                            Contact::of(
                                side,
                                mine,
                                Member {
                                    on: On::Edge { edge, t: t2 },
                                    point: foot,
                                },
                                r,
                                tangent,
                            )
                            .owing(owed, fside, edge)
                            .owing(touch, side, e)
                        }));
                    }
                    Near::Clear if s == UvSide::Inside => contacts.push(
                        Contact::of(
                            side,
                            mine,
                            Member {
                                on: On::Face { face: f, uv },
                                point: fc.surface().point(uv),
                            },
                            reach,
                            tangent,
                        )
                        .owing(touch, side, e),
                    ),
                    // A hit past the face's uv box by up to the reach has its uv clamped
                    // onto the box's side (`intersect_curve`), which reads `Near` the rim
                    // there. Where `surface(uv)` then lies farther from the hit than the
                    // reach, the hit is past the face, not on its boundary, and no boundary
                    // entity is near for that reason (research 74 §78, PF941: a box edge
                    // 1.00025e-5 past a near-coincident face's corner, just beyond reach).
                    Near::Clear if point.distance(fc.surface().point(uv)) > reach + gap => {}
                    // A hit on the rim (its foot within rounding of a rim vertex or edge) that
                    // is farther than the coincidence from every rim entity is not on the
                    // boundary, as the vertex and edge tests decide there: no contact. The hit
                    // is within the reach of the face's point and a hair past that of the rim
                    // entity at the same place, by the rounding between the two (#18301: a
                    // hole's rim 1e-5 inside a cone's top rim, the two seams lined up).
                    Near::Clear => {
                        let foot = fc.surface().point(uv);
                        let rim = boundary_near(ops, touched, fside, f, foot, acc, budget, stop)?;
                        if matches!(rim, Near::Clear) {
                            return Err(near_without(fside, f));
                        }
                    }
                }
            }
            CurveSurfaceHit::Overlap { t } => spans.push(Span {
                side,
                edge: e,
                face: f,
                t,
                ranged,
                read: reach + gap,
            }),
        }
    }
    Ok((contacts, spans))
}

/// The part of the NURBS edge `curve` over `interval` along which it is a boundary edge of a
/// face with `parts` in `body`: the whole edge but for rounding at its ends. `None` where no
/// boundary edge is the same curve, and the caller searches.
///
/// Two halves of one cut each carry the cut's traced curve, so joining them meets a traced
/// edge of one half with a face of the other that the same trace bounds. The
/// pin drops the edge to the surface by tracing it (`surface_drop_curve`).
///
/// Certificate: the two curves are within `reach` of each other at every shared parameter
/// ([`distance_within`]), and a face's boundary edge lies on its closed face, so the edge lies
/// on the face there as far as any point of it near the boundary does ([`boundary_near`]).
/// Nothing is sampled. The nets are compared first, so another curve costs a few flops.
pub(crate) fn own_edge(
    body: &Brep,
    parts: &Parts,
    curve: &Curve,
    interval: &Extent1d,
    reach: f64,
) -> Option<Extent1d> {
    let Curve::Nurbs(k) = curve else {
        return None;
    };
    parts.edges.iter().find_map(|&o| {
        let EdgeShape::Curve {
            curve: Curve::Nurbs(m),
            interval: oi,
        } = body.edge(o)?.shape()
        else {
            return None;
        };
        let alike = k.degree() == m.degree()
            && k.points().len() == m.points().len()
            && k.points()
                .iter()
                .zip(m.points())
                .all(|(p, q)| Point3::from(*p).distance(Point3::from(*q)) <= reach);
        if !alike {
            return None;
        }
        let t = interval.intersect(*oi)?;
        // Each end may fall short of the interval's by the rounding of a parameter there: the
        // knot rounding, KNOT_RANGE_SLACK (64 ulps) times max(|end|, 1). Two cuts' parameters
        // for one point differ by no more.
        let ends = |x: f64| KNOT_RANGE_SLACK * x.abs().max(1.0);
        let whole = t.min() - interval.min() <= ends(interval.min())
            && interval.max() - t.max() <= ends(interval.max());
        (whole && distance_within(k, m, [t.min(), t.max()]).is_ok_and(|d| d <= reach)).then_some(t)
    })
}

/// What of a face's boundary lies within coincidence of a point.
enum Near {
    /// A boundary vertex, its point and the coincidence distance: the vertex tests answer
    /// there.
    Vertex(VertexId, Point3, f64),
    /// Boundary edges, inside them, and no vertex: each edge, its parameter, foot, the
    /// coincidence distance, and the proof the foot owes.
    Edges(Vec<(EdgeId, f64, Point3, f64, Option<Owed>)>),
    /// Nothing.
    Clear,
}

/// The boundary of `face` of `side` near `p`, a point on an entity of the other side with
/// accuracy `acc`.
fn boundary_near(
    ops: Operands<'_>,
    touched: &Touched,
    side: Side,
    face: FaceId,
    p: Point3,
    acc: Option<Accuracy>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Near, BooleanError> {
    let Some(parts) = touched.parts(side, face) else {
        return Ok(Near::Clear);
    };
    let body = ops.of(side);
    for v in parts.vertices.iter().filter_map(|&v| body.vertex(v)) {
        let reach = ops.coincidence(recorded(v.accuracy()), acc);
        if v.point().distance(p) <= reach {
            return Ok(Near::Vertex(v.id(), v.point(), reach));
        }
    }
    let mut near = Vec::new();
    for ed in parts.edges.iter().filter_map(|&e| body.edge(e)) {
        let reach = ops.coincidence(recorded(ed.accuracy()), acc);
        if !ed
            .bounding_box()
            .is_some_and(|b| b.contains_point(p, reach))
        {
            continue;
        }
        if let Some(f) = edge_foot(ed, side, p, reach, budget, stop)?
            && f.distance <= reach
        {
            near.push((ed.id(), f.t, f.point, reach, f.owed));
        }
    }
    Ok(if near.is_empty() {
        Near::Clear
    } else {
        Near::Edges(near)
    })
}

/// The boundary test of face `face` of `side` could not place a point. A face bounded by a
/// NURBS edge (a traced intersection, 73 §25) is the step 5 work [`BooleanUnsupported::Nurbs`]
/// names, refused at that edge; otherwise the method failed.
fn undecided(fc: Face<'_>, side: Side, face: FaceId) -> BooleanError {
    let nurbs = fc.uses().map(scx_brep::Use::edge).find(|e| {
        matches!(
            e.shape(),
            EdgeShape::Curve {
                curve: Curve::Nurbs(_),
                ..
            }
        )
    });
    match nurbs {
        Some(e) => BooleanError::Unsupported(BooleanUnsupported::Nurbs {
            operand: side.operand(),
            at: Entity::Edge(e.id()),
        }),
        None => BooleanError::Defect(BooleanDefect::UvUndecided {
            operand: side.operand(),
            face,
        }),
    }
}

const fn near_without(side: Side, face: FaceId) -> BooleanError {
    BooleanError::Defect(BooleanDefect::NearWithoutBoundary {
        operand: side.operand(),
        face,
    })
}
