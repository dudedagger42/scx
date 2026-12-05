// Written for solidcorex. Apache-2.0.
//! [`boolean`]: the operation's signature, and the stages built so far.

use scx_brep::op::{Cx, Done, Report};
use std::collections::BTreeSet;

use scx_brep::{
    Brep, Document, Edge, EdgeId, Entity, Face, FaceId, Operand, Region, Shell, Vertex,
};
use scx_num::budget::{Budget, Stop};

use crate::build::build;
use crate::cells::{Labels, Rule};
use crate::classify::{Classes, classify};
use crate::contact::{Contact, Span, Touched, interferences};
use crate::error::{BooleanDefect, BooleanError, BooleanRefusal, BooleanUnsupported};
use crate::faceface::{FaceFace, face_face_sampled};
use crate::geom::{Operands, Side};
use crate::given::{Given, Incidences};
use crate::imprint::{Imprint, imprint};
use crate::pairs::face_pairs;
use crate::points::{Point, merge};
use crate::witness::refute_empty;

/// Which Boolean.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum BooleanOp {
    /// What is in either.
    Union,
    /// What is in `a` and not in `b`.
    Subtract,
    /// What is in both.
    Intersect,
}

/// A Boolean has no items to skip: it finishes whole or fails.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NoItems {}

/// The Boolean `op` of `a` and `b`, built in `a.edit()`: `a` is operand 0 and `b` operand 1
/// in the result's lineage (72 §5.4).
///
/// Both operands are finished bodies of `cx.doc`: one operation, one document, one
/// resolution (72 §12.4 row 4). Where they meet is judged within coincidence of that
/// resolution and the entities' accuracies; neither operand's tolerances are rewritten.
///
/// # Errors
///
/// - [`BooleanRefusal::OtherDocument`] for an operand finished under another resolution
///   than `cx.doc`'s.
/// - [`BooleanRefusal::VerticesWithinCoincidence`] where two vertices of one operand meet
///   the other operand at one place and lie within coincidence of each other.
/// - [`BooleanRefusal::ThinnerThanResolution`] where the result would lose a solid thinner
///   than the resolution between two faces meeting tangentially within coincidence, or
///   close such a wall along a tangent line into an edge of four fins (`PF506`).
/// - [`BooleanUnsupported::Chain`] where two vertices of one operand farther apart than
///   coincidence are one place only through a chain of contacts.
/// - [`BooleanUnsupported::Nurbs`] for NURBS geometry where the operands meet.
/// - [`BooleanUnsupported::SsiPair`] for a pair of analytic faces whose intersection has
///   no closed form here.
/// - [`BooleanUnsupported::Pcurve`] where a face's new loops need a pcurve with no exact
///   form (a fitted one).
/// - [`BooleanUnsupported::NonManifold`] where two kept faces leave an edge in one
///   direction with tied bends, where a tangent line or circle ends inside a kept face,
///   where a touch inside a face falls on a piece's boundary, or where an operand is
///   non-manifold at a place a query reads.
/// - [`BooleanUnsupported::Nesting`] where the result's connected sets of faces nest in a
///   way other than cavities of one set.
/// - [`BooleanUnsupported::Mass`] where the shell placement needs a volume sign scx-mass
///   cannot settle yet.
/// - [`BooleanError::Exhausted`] when `cx`'s budget runs out, [`BooleanError::Cancelled`]
///   when `cx.stop` is set, and [`BooleanError::Defect`] for the method's own failure.
pub fn boolean(
    a: &Brep,
    b: &Brep,
    op: BooleanOp,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, BooleanError> {
    if core::ptr::eq(a, b) {
        return same_body(a, op, cx);
    }
    let done = combine(a, b, &Rule::of(op), cx)?;
    if done.body.faces().next().is_none() {
        refute_empty(a, b, op, &mut cx.budget(), cx.stop)?;
    }
    Ok(done)
}

/// `body` as a manifold result, for a caller that cannot take an edge contact (`BO31c`): an
/// edge of more than two fins, which [`boolean`] builds where the operands touch along a
/// line (D5, BO31), is refused by name as [`BooleanUnsupported::NonManifold`] at the first
/// such edge. One pass over the edges.
///
/// # Errors
///
/// [`BooleanUnsupported::NonManifold`] at an edge of more than two fins.
pub fn manifold(body: &Brep) -> Result<(), BooleanError> {
    match body.edges().find(|e| e.fins().len() > 2) {
        Some(e) => Err(BooleanError::Unsupported(BooleanUnsupported::NonManifold {
            at: Entity::Edge(e.id()),
        })),
        None => Ok(()),
    }
}

/// `a` combined with itself: the closed form, with no stage run (75 §7, BO20). A union or an
/// intersection of a body with itself is the body (ids kept, `changes` empty), and the
/// difference is the empty body, every entity of `a` removed. Only the same `&Brep` counts:
/// a copy is another operand and goes through the pipeline.
fn same_body(a: &Brep, op: BooleanOp, cx: &Cx<'_>) -> Result<Done<NoItems>, BooleanError> {
    if a.resolution() != cx.doc.resolution() {
        return Err(BooleanError::Refused(BooleanRefusal::OtherDocument {
            operand: Side::A.operand(),
        }));
    }
    let mut draft = a.edit();
    if op == BooleanOp::Subtract {
        let faces: Vec<_> = a.faces().map(Face::id).collect();
        let edges: Vec<_> = a.edges().map(Edge::id).collect();
        let vertices: Vec<_> = a.vertices().map(Vertex::id).collect();
        let shells: Vec<_> = a.shells().map(Shell::id).collect();
        let regions: Vec<_> = a.regions().map(Region::id).collect();
        for f in faces {
            draft.remove_face(f);
        }
        for e in edges {
            draft.remove_edge(e);
        }
        for v in vertices {
            draft.remove_vertex(v);
        }
        for s in shells {
            draft.remove_shell(s);
        }
        for r in regions {
            draft.remove_region(r);
        }
    }
    let (body, changes) = draft
        .finish(cx.doc)
        .map_err(|_| BooleanError::Defect(BooleanDefect::Build))?;
    Ok(Done::new(body, changes, Report::empty(0)))
}

/// The selection `rule` over the cells of `a` and `b`, built in `a.edit()` as [`boolean`]
/// builds: the cells `rule` makes solid, bounded by the faces between solid and void cells,
/// and the walls, laminas and sheets its [`Faces`](crate::Faces) keep (BO25). A result may
/// so hold faces with solid on both sides (each cell its own region) or void on both (a
/// lamina, or a sheet with free edges). [`Rule::of`] is the regularised Boolean.
///
/// It is the selection of `rule` over the [`merge`] of `[a, b]` (BO12), and does the same
/// work.
///
/// # Errors
///
/// As [`boolean`].
pub fn combine(
    a: &Brep,
    b: &Brep,
    rule: &Rule<'_>,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, BooleanError> {
    crate::merge::merge(&[a, b], cx)?.into_select(rule, cx)
}

/// [`combine`] with `facts` stated ([`crate::boolean_given`]): no facts is [`combine`].
pub(crate) fn run(
    a: &Brep,
    b: &Brep,
    rule: &Rule<'_>,
    facts: &Incidences,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, BooleanError> {
    staged(a, b, rule, facts, cx).map(|(done, _)| done)
}

/// [`run`] with what stages 1 to 4 found, for a caller that reads the meet as well as the
/// built body ([`section`](crate::section)).
pub(crate) fn staged(
    a: &Brep,
    b: &Brep,
    rule: &Rule<'_>,
    facts: &Incidences,
    cx: &mut Cx<'_>,
) -> Result<(Done<NoItems>, (Interference, FaceFace)), BooleanError> {
    for (side, body) in Side::BOTH.into_iter().zip([a, b]) {
        same_document(body, side.operand(), cx)?;
    }
    let mut budget = cx.budget();
    let ops = Operands { a, b };
    let (met, found) = meet(ops, facts, *cx.doc, &mut budget, cx.stop)?;
    let Meet {
        imprinted,
        classes,
        ff,
    } = met;
    let built = build(
        ops,
        imprinted,
        &ff,
        &classes,
        rule,
        Labels::PLAIN,
        false,
        *cx.doc,
        &mut budget,
        cx.stop,
    )?;
    Ok((
        Done::new(built.body, built.changes, Report::empty(budget.used())),
        (found, ff),
    ))
}

/// Refuses an operand finished under another resolution than `cx.doc`'s.
pub(crate) fn same_document(
    body: &Brep,
    operand: Operand,
    cx: &Cx<'_>,
) -> Result<(), BooleanError> {
    if body.resolution() == cx.doc.resolution() {
        Ok(())
    } else {
        Err(BooleanError::Refused(BooleanRefusal::OtherDocument {
            operand,
        }))
    }
}

/// What a selection is built from: stages 1 to 6 over two operands, the left one imprinted
/// with the right's faces and every piece classified.
#[derive(Debug, Clone)]
pub(crate) struct Meet {
    pub(crate) imprinted: Imprint,
    pub(crate) classes: Classes,
    /// What stage 4 found, which the build reads again (touches, tangent contacts).
    pub(crate) ff: FaceFace,
}

/// Stages 1 to 6 over `ops`, with what stages 1 to 4 found.
pub(crate) fn meet(
    ops: Operands<'_>,
    facts: &Incidences,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Meet, Interference), BooleanError> {
    let given = Given::of(ops, facts)?;
    let mut found = interfere_given(ops, &given, budget, stop)?;
    given.judge_edges(ops, &found, budget, stop)?;
    let ff = match face_face_sampled(ops, &mut found, budget, stop) {
        Ok(ff) => ff,
        Err(e) => return Err(found.after_feet(e)),
    };
    given.judge_faces(&ff)?;
    let imprinted = imprint(ops, &found, &ff, doc, budget, stop).map_err(|e| ff.after_feet(e))?;
    let classes = classify(ops, &ff, &imprinted, budget, stop).map_err(|e| ff.after_feet(e))?;
    let met = Meet {
        imprinted,
        classes,
        ff,
    };
    Ok((met, found))
}

/// Where the operands meet: stages 1 to 3, with what they read of the faces.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Interference {
    /// The face pairs whose boxes meet, by `a`'s id then `b`'s.
    pub(crate) pairs: Vec<(FaceId, FaceId)>,
    /// The merged points, in order.
    pub(crate) points: Vec<Point>,
    /// Where an edge lies on a face of the other operand, by side, edge, face, start.
    pub(crate) spans: Vec<Span>,
    /// The faces the pairs name, with their parts, read once.
    pub(crate) touched: Touched,
    /// The curved NURBS edges a contact was placed on through its foot, by side: what
    /// builds from them owes [`Owed::NurbsEdgeFoot`](scx_num::cert::Owed::NurbsEdgeFoot)
    /// (80 `BO23k` as built).
    pub(crate) feet: BTreeSet<(Side, EdgeId)>,
    /// The curved NURBS edges a stretch of which lies on a face of the other side by the
    /// pin's coincident drop, sampled, by side (80 `BO23m`).
    pub(crate) ranged: BTreeSet<(Side, EdgeId)>,
}

impl Interference {
    /// `e` from stage 4, refused as [`BooleanUnsupported::Nurbs`](crate::BooleanUnsupported::Nurbs)
    /// at the first curved NURBS edge a contact was placed on through its foot or a stretch of
    /// which lies on a face by a sampled range, where it is a defect: stage 4 does not yet
    /// read every such point, so a failure after one is that edge's (80 `BO23m`, as `BO23k`
    /// does for the later stages).
    pub(crate) fn after_feet(&self, e: BooleanError) -> BooleanError {
        match (e, self.feet.first().or_else(|| self.ranged.first())) {
            (BooleanError::Defect(_), Some(&(side, edge))) => crate::geom::nurbs_at(edge, side),
            // the work past a sampled range is not bounded by what the stages read of it:
            // the call is refused at that edge, as it was before the range answered
            (BooleanError::Exhausted { .. }, _) if !self.ranged.is_empty() => self
                .ranged
                .first()
                .map_or(e, |&(side, edge)| crate::geom::nurbs_at(edge, side)),
            (e, _) => e,
        }
    }
}

/// Stages 1 to 3 over `ops`, no facts given.
pub(crate) fn interfere(
    ops: Operands<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Interference, BooleanError> {
    interfere_given(ops, &Given::NONE, budget, stop)
}

/// Stages 1 to 3 over `ops`, no facts given, over only the pairs of `a`'s face `only` when
/// one is named (a section scoped to one face).
pub(crate) fn interfere_only(
    ops: Operands<'_>,
    only: Option<FaceId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Interference, BooleanError> {
    let mut pairs = face_pairs(ops, stop)?;
    if let Some(face) = only {
        pairs.retain(|&(fa, _)| fa == face);
    }
    interfere_pairs(ops, pairs, &Given::NONE, budget, stop)
}

/// Stages 1 to 3 over `ops`, the edge-face tests `given` covers read through it.
pub(crate) fn interfere_given(
    ops: Operands<'_>,
    given: &Given,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Interference, BooleanError> {
    let pairs = face_pairs(ops, stop)?;
    interfere_pairs(ops, pairs, given, budget, stop)
}

/// Stages 2 and 3 over `pairs` of `ops`.
pub(crate) fn interfere_pairs(
    ops: Operands<'_>,
    pairs: Vec<(FaceId, FaceId)>,
    given: &Given,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Interference, BooleanError> {
    let found = interferences(ops, &pairs, given, budget, stop)?;
    let feet = found.contacts.iter().flat_map(Contact::feet).collect();
    let ranged = found
        .spans
        .iter()
        .filter(|s| s.ranged)
        .map(|s| (s.side, s.edge))
        .collect();
    let points = merge(ops, &found.touched, &found.contacts)?;
    let mut spans = found.spans;
    spans.sort_by(|p, q| {
        (p.side, p.edge, p.face)
            .cmp(&(q.side, q.edge, q.face))
            .then(p.t.min().total_cmp(&q.t.min()))
    });
    spans.dedup();
    Ok(Interference {
        pairs,
        points,
        spans,
        touched: found.touched,
        feet,
        ranged,
    })
}
