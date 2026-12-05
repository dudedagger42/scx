// Written for solidcorex. Apache-2.0.
//! A wrapping face whose seam its own loops split: the seam's pieces lie on one curve,
//! and between them the face's other edges touch the seam line at the pieces' inner
//! vertices (a hole that crosses the seam). The turn carries the whole seam as one edge
//! from the first piece's start to the last piece's end, drops the other pieces, takes
//! the edges between the pieces out of the seam loop as loops of their own, and then
//! joins the edges at each inner vertex where they run on (`Draft::join_edges_at`): the
//! hole the seam split is whole again (#24554, research 80 `SE1a`'s Open split-or-join
//! case for this shape).

use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;

use super::{FaceEdge, FaceRead, Layout, about_axis};
use crate::document::Document;
use crate::draft::{Draft, EdgeJoin};
use crate::id::{EdgeId, FaceId, VertexId};
use crate::record::{EdgeShape, EdgeUse, FaceRecord, LoopRecord};
use scx_num::frame::Frame;

fn curve_of(e: &FaceEdge) -> Option<(&Curve, Extent1d)> {
    match &e.shape {
        EdgeShape::Curve { curve, interval } => Some((curve, *interval)),
        EdgeShape::Collapsed => None,
    }
}

/// A split seam the turn carries as one edge.
pub(super) struct Chain {
    /// The layout with the one carried seam edge (the first piece) as its seam.
    pub(super) lay: Layout,
    /// The face read with the first piece's interval grown over every piece.
    pub(super) read: FaceRead,
    /// The carried edge.
    pub(super) keep: EdgeId,
    /// The other pieces, dropped.
    pub(super) dropped: Vec<EdgeId>,
    /// The carried edge's ends: the first piece's start and the last piece's end.
    pub(super) ends: [VertexId; 2],
    /// The pieces' inner vertices: they stay where they are, on the edges between.
    pub(super) inner: Vec<VertexId>,
}

/// The split seam of `lay`, where the face's seam pieces are one curve's pieces in order,
/// used by `face` alone, and the carried seam's off-axis ends meet only it and closed
/// circles about the axis (`edges`: each edge's id, ends, and whether a face other than
/// `face` uses it). `None` for any other shape.
pub(super) fn split_seam(
    read: &FaceRead,
    frame: &Frame,
    lay: &Layout,
    edges: impl Iterator<Item = (EdgeId, [VertexId; 2], bool)>,
) -> Option<Chain> {
    if lay.seams.len() < 2 {
        return None;
    }
    let mut pieces: Vec<(&FaceEdge, Extent1d)> = Vec::with_capacity(lay.seams.len());
    for e in lay.seams.iter().filter_map(|&i| read.edges.get(i)) {
        let (_, iv) = curve_of(e)?;
        pieces.push((e, iv));
    }
    let (curve, _) = curve_of(pieces.first()?.0)?;
    for (e, _) in &pieces {
        if curve_of(e)?.0 != curve || e.uses != 2 || e.ends[0] == e.ends[1] {
            return None;
        }
    }
    pieces.sort_by(|a, b| a.1.min().total_cmp(&b.1.min()));
    let reach = pieces.iter().map(|(e, _)| e.reach).fold(0.0, f64::max);
    // The pieces follow each other along the curve without overlap.
    if pieces.windows(2).any(|w| match w {
        [a, b] => a.1.max() > b.1.min() + reach,
        _ => false,
    }) {
        return None;
    }
    let (&(first, lo), &(last, hi)) = (pieces.first()?, pieces.last()?);
    let interval = Extent1d::new(lo.min(), hi.max())?;
    let ends = [first.ends[0], last.ends[1]];
    if ends[0] == ends[1] {
        return None;
    }
    let inner: Vec<VertexId> = {
        let mut v: Vec<VertexId> = pieces
            .iter()
            .flat_map(|(e, _)| e.ends)
            .filter(|v| !ends.contains(v))
            .collect();
        v.sort_unstable();
        v.dedup();
        v
    };
    // The carried seam's ends move where they are off the axis.
    let z = frame.z().as_vec();
    let off = |t: f64| {
        let w = curve.point(t) - frame.origin();
        (w - z * w.dot(z)).length() > reach
    };
    let moved: Vec<VertexId> = [(ends[0], interval.min()), (ends[1], interval.max())]
        .into_iter()
        .filter(|&(_, t)| off(t))
        .map(|(v, _)| v)
        .collect();
    let piece_ids: Vec<EdgeId> = pieces.iter().map(|(e, _)| e.id).collect();
    let (mut rims, mut rest) = (Vec::new(), Vec::new());
    for (i, e) in read.edges.iter().enumerate() {
        if lay.seams.contains(&i) {
            continue;
        }
        if e.ends.iter().any(|v| moved.contains(v)) {
            let EdgeShape::Curve { curve: c, .. } = &e.shape else {
                return None;
            };
            if e.ends[0] != e.ends[1] || !about_axis(c, frame, e.reach) {
                return None;
            }
            rims.push(i);
        } else {
            rest.push(i);
        }
    }
    let rim_ids: Vec<EdgeId> = rims
        .iter()
        .filter_map(|&i| read.edges.get(i))
        .map(|e| e.id)
        .collect();
    for (id, e_ends, shared) in edges {
        let piece = piece_ids.contains(&id);
        if piece && shared {
            return None;
        }
        let at_moved = e_ends.iter().any(|v| moved.contains(v));
        // Only the end pieces and the rims meet a moved vertex.
        let end_piece = id == first.id || id == last.id;
        if at_moved && !(end_piece || rim_ids.contains(&id)) {
            return None;
        }
    }
    let keep_index = *lay
        .seams
        .iter()
        .find(|&&i| read.edges.get(i).is_some_and(|e| e.id == first.id))?;
    let mut grown = FaceRead {
        surface: read.surface.clone(),
        edges: read.edges.clone(),
    };
    let curve = curve.clone();
    if let Some(e) = grown.edges.get_mut(keep_index) {
        e.shape = EdgeShape::Curve { curve, interval };
        e.ends = ends;
    }
    Some(Chain {
        lay: Layout {
            seams: vec![keep_index],
            rims,
            rest,
            moved,
        },
        read: grown,
        keep: first.id,
        dropped: piece_ids.into_iter().filter(|&id| id != first.id).collect(),
        ends,
        inner,
    })
}

/// `rec`'s loops with the split seam carried as `chain.keep`: the seam loop's frame (its
/// seam and rim uses, and collapsed edges) with each run of seam pieces made one use of
/// the carried edge, and the other uses of that loop chained by their vertices into loops
/// of their own. `None` where the pieces are in more than one loop, a run mixes senses,
/// or the other uses do not chain into closed loops one way.
pub(super) fn rebuilt_loops(
    rec: &FaceRecord,
    chain: &Chain,
    ends_of: impl Fn(EdgeId) -> Option<[VertexId; 2]>,
    frame_edge: impl Fn(EdgeId) -> bool,
) -> Option<Vec<LoopRecord>> {
    let piece = |id: EdgeId| id == chain.keep || chain.dropped.contains(&id);
    let holding: Vec<usize> = rec
        .loops
        .iter()
        .enumerate()
        .filter(|(_, l)| l.uses.iter().any(|u| piece(u.edge)))
        .map(|(i, _)| i)
        .collect();
    let &[at] = holding.as_slice() else {
        return None;
    };
    let uses = &rec.loops.get(at)?.uses;
    let (frame_uses, other): (Vec<&EdgeUse>, Vec<&EdgeUse>) = uses
        .iter()
        .partition(|u| piece(u.edge) || frame_edge(u.edge));
    // Start the frame at a use that is not a piece, so no run wraps around its end.
    let start = frame_uses.iter().position(|u| !piece(u.edge))?;
    let mut seam_loop: Vec<EdgeUse> = Vec::new();
    let mut run: Option<Sense> = None;
    let (head, tail) = frame_uses.split_at(start);
    for u in tail.iter().chain(head) {
        if piece(u.edge) {
            match run {
                Some(s) if s != u.sense => return None,
                Some(_) => {}
                None => {
                    run = Some(u.sense);
                    let mut kept = (*u).clone();
                    kept.edge = chain.keep;
                    seam_loop.push(kept);
                }
            }
        } else {
            run = None;
            seam_loop.push((*u).clone());
        }
    }
    // The other uses, chained head to tail by their vertices.
    let span = |u: &EdgeUse| {
        let e = ends_of(u.edge)?;
        Some(if u.sense == Sense::Forward {
            e
        } else {
            [e[1], e[0]]
        })
    };
    let mut left: Vec<(&EdgeUse, [VertexId; 2])> = other
        .into_iter()
        .map(|u| span(u).map(|s| (u, s)))
        .collect::<Option<_>>()?;
    let mut new_loops = Vec::new();
    while !left.is_empty() {
        let (u, [from, mut to]) = left.remove(0);
        let mut lp = vec![u.clone()];
        while to != from {
            let mut next = left.iter().enumerate().filter(|(_, (_, s))| s[0] == to);
            let (j, _) = next.next()?;
            if next.next().is_some() {
                return None;
            }
            let (u, s) = left.remove(j);
            lp.push(u.clone());
            to = s[1];
        }
        new_loops.push(LoopRecord::new(lp));
    }
    let mut loops: Vec<LoopRecord> = rec.loops.clone();
    *loops.get_mut(at)? = LoopRecord::new(seam_loop);
    loops.extend(new_loops);
    Some(loops)
}

/// Writes the split seam's records: the face's loops rebuilt, the other pieces dropped,
/// the carried edge given its ends; the caller writes the shapes, points and pcurves.
pub(super) fn carry(draft: &mut Draft, face: FaceId, chain: &Chain, loops: Vec<LoopRecord>) {
    draft.edit_face(face, |r| r.loops = loops);
    for &id in &chain.dropped {
        draft.remove_edge(id);
    }
    if let Some(g) = draft.edge_mut(chain.keep) {
        g.ends = chain.ends;
    }
}

/// Joins the edges at each of the vertices `inner` where they run on, writing the
/// pcurves of their faces again exactly (the turn wrote them apart), and drops an inner
/// vertex no edge ends on any more. A join the draft leaves, or whose pcurves the exact
/// writer refuses, is skipped and the draft put back as it was before it.
pub(super) fn join_inner(draft: &mut Draft, inner: &[VertexId], doc: Document) -> Vec<EdgeJoin> {
    let mut joins = Vec::new();
    for &v in inner {
        if !draft.edges().any(|e| e.ends().contains(&v)) {
            draft.remove_vertex(v);
            continue;
        }
        if let Ok(join) = draft.join_edges_at_anew(v, &doc) {
            joins.push(join);
        }
    }
    joins
}
