// Written for solidcorex. Apache-2.0.
//! Reads of a body a blend is asked on (row `BL18`): `&Brep` in, no copy, nothing kept.
//!
//! [`edge_faces_along`] tells which of an edge's two faces a direction points out of, the
//! face a one-sided chamfer measures along when the caller gives a direction instead of a
//! face.
//!
//! [`sides_kept_along_chains`] keeps that choice on one side along a tangent chain of edges
//! (the pin's `chamfer_side::sides_kept_along_chains`, #24995), so a chamfer's sizes never
//! change sides where one of its edges runs on into the next.

use scx_bodyq::{Turn, turn_at};
use scx_brep::{Brep, EdgeId, FaceId, FaceSide, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::Vec3;

use crate::TraceError;
use crate::chain::{curve_of, read};

/// The two faces of `edge`, each with its outward unit normal at the edge's middle dotted
/// with `dir`: the larger number is the face `dir` points out of more. The faces are in the
/// edge's fin order. The work is two foot inversions.
///
/// # Errors
///
/// [`TraceError::NoEdge`], [`TraceError::Collapsed`] and [`TraceError::NotTwoFaces`] for an
/// edge with no curve or not between two faces, [`TraceError::NoFoot`] where a face's
/// normal is not found, [`TraceError::Exhausted`] and [`TraceError::Stopped`].
pub fn edge_faces_along(
    body: &Brep,
    edge: EdgeId,
    dir: Vec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<[(FaceId, f64); 2], TraceError> {
    Ok(outward(body, edge, budget, stop)?.map(|(face, n)| (face, n.dot(dir))))
}

/// The two faces of `edge` in its fin order, each with its outward unit normal at the edge's
/// middle (the pin's `chamfer_side::outward`). The work is two foot inversions.
///
/// # Errors
///
/// As [`edge_faces_along`].
pub(crate) fn outward(
    body: &Brep,
    edge: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<[(FaceId, Vec3); 2], TraceError> {
    let (_, [a, b]) = curve_of(body, edge)?;
    let r = read(body, edge, 0.5 * (a + b), budget, stop)?;
    let mut out = [(r.faces[0], r.n[0]), (r.faces[1], r.n[1])];
    for slot in &mut out {
        let face = body.face(slot.0).ok_or(TraceError::NotTwoFaces { edge })?;
        // the natural normal points out of the material where the material is behind it
        if face.shell(FaceSide::Front).region().is_solid() {
            slot.1 = -slot.1;
        }
    }
    Ok(out)
}

/// The turn (radians) below which [`sides_kept_along_chains`] takes one edge to run on into
/// another at a vertex they share: the pin's `SIDES_CHAIN_TURN`, two degrees.
pub const SIDES_CHAIN_TURN: f64 = core::f64::consts::PI / 90.0;

/// How far apart an edge's two leans must be for [`sides_kept_along_chains`] to let that edge
/// set its chain's side: the pin's `SIDES_LEAN_APART`, far above the rounding of a unit
/// normal, so that the face that leans more is not a rounding's choice.
pub const SIDES_LEAN_APART: f64 = 1e-9;

/// The face each edge's two-sided chamfer takes its first size along, for `leans`: each edge
/// with its two faces and how far each leans along the chooser's direction
/// ([`edge_faces_along`]), kept on one side along every tangent chain the edges make.
///
/// Each edge on its own takes the face that leans more (the first where both lean alike). But
/// where an edge runs on into another (they share a vertex, one turns less than
/// [`SIDES_CHAIN_TURN`] from running straight on into the other there) and they share a face,
/// their chamfers are one chamfer, and its sizes cannot change sides at that vertex: the two
/// bevels would not meet there at any size. So along such a chain the side is set once, by its
/// first edge in `leans` whose leans differ by more than [`SIDES_LEAN_APART`] (its first edge
/// where none does), and carried on from edge to edge: an edge whose faces include the face
/// the previous one takes its first size on takes it on that face too, and one whose faces
/// include the face the previous one takes its second size on takes its first on its other
/// face. A notch cut through a rounded rim: its edge in the top face, on the round and down
/// the side all share the notch's wall, which keeps the second size all along, though on the
/// side both faces are vertical and lean alike (the pin's #24995).
///
/// The answer is in the order of `leans`. The work is one turn per pair of edges that share a
/// vertex and a face, each two edge tangents.
///
/// # Errors
///
/// [`TraceError::NoEdge`] for an edge the body does not have.
pub fn sides_kept_along_chains(
    body: &Brep,
    leans: &[(EdgeId, [(FaceId, f64); 2])],
) -> Result<Vec<FaceId>, TraceError> {
    let mut first: Vec<FaceId> = leans
        .iter()
        .map(|&(_, [(f0, l0), (f1, l1)])| if l1 > l0 { f1 } else { f0 })
        .collect();
    let mut ends: Vec<[VertexId; 2]> = Vec::with_capacity(leans.len());
    for &(e, _) in leans {
        let edge = body.edge(e).ok_or(TraceError::NoEdge { edge: e })?;
        ends.push([edge.start().id(), edge.end().id()]);
    }
    let apart = |i: &usize| {
        leans
            .get(*i)
            .is_some_and(|&(_, [(_, l0), (_, l1)])| (l1 - l0).abs() > SIDES_LEAN_APART)
    };
    let roots = (0..leans.len())
        .filter(apart)
        .chain((0..leans.len()).filter(|i| !apart(i)));
    let mut set = vec![false; leans.len()];
    for root in roots {
        match set.get_mut(root) {
            Some(s) if !*s => *s = true,
            _ => continue,
        }
        let mut queue = vec![root];
        let mut next = 0;
        while let Some(&i) = queue.get(next) {
            next += 1;
            let (Some(&(e, [(f0, _), (f1, _)])), Some(&fi), Some(&at)) =
                (leans.get(i), first.get(i), ends.get(i))
            else {
                continue;
            };
            let second = if fi == f0 { f1 } else { f0 };
            for (j, (&(g, [(g0, _), (g1, _)]), other)) in leans.iter().zip(&ends).enumerate() {
                if j == i || set.get(j) != Some(&false) {
                    continue;
                }
                let side = if g0 == fi || g1 == fi {
                    fi
                } else if g0 == second {
                    g1
                } else if g1 == second {
                    g0
                } else {
                    continue;
                };
                if !runs_on(body, e, g, at, *other)? {
                    continue;
                }
                if let (Some(f), Some(s)) = (first.get_mut(j), set.get_mut(j)) {
                    *f = side;
                    *s = true;
                }
                queue.push(j);
            }
        }
    }
    Ok(first)
}

/// Whether edge `g` (ends `other`) runs on from edge `e` (ends `at`) at a vertex they share,
/// turning less than [`SIDES_CHAIN_TURN`] from straight on there.
fn runs_on(
    body: &Brep,
    e: EdgeId,
    g: EdgeId,
    at: [VertexId; 2],
    other: [VertexId; 2],
) -> Result<bool, TraceError> {
    for v in at {
        if !other.contains(&v) {
            continue;
        }
        match turn_at(body, e, g, v) {
            Ok(Turn::Angle(t)) if t < SIDES_CHAIN_TURN => return Ok(true),
            Ok(_) => {}
            Err(_) => return Err(TraceError::NoEdge { edge: g }),
        }
    }
    Ok(false)
}
