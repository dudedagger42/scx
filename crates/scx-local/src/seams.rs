// Written for solidcorex. Apache-2.0.
//! The seam step of the face replacement (research 80 `SE1d`, the seam proposal researched
//! by N3MI): [`replace_faces`](crate::replace_faces), and through it
//! [`move_faces`](crate::move_faces) and the offset of faces.
//!
//! Before the faces are replaced, each face that keeps its surface, meets a replaced face
//! along an edge and wraps about its axis has its seam turned clear of its own loops
//! ([`Region::Loops`]): a loop the replacement moves across that seam then stays inside one
//! period of the face. After the replacement the faces it kept turn back ([`turn_back`]).
//!
//! Only those neighbours are asked: a face no replaced face meets keeps its loops, so its
//! seam needs no room. A neighbour whose seam already sits clear pays the hull test alone.
//! A face the step cannot place or turn (no gap, a pole or apex the bound does not clear, a
//! rim of several edges) is left on its input seam, and the replacement runs on it as it did
//! before the step: any refusal is the replacement's own.
//!
//! A replaced face is not turned: its new surface, the caller's, carries its own seam.

use std::collections::BTreeSet;

use scx_brep::op::{Cx, Done};
use scx_brep::seam::{Region, SeamRoom, Turned, seam_room, turn_back, turn_seam};
use scx_brep::{Brep, Changes, Face, FaceId};
use scx_surface::Surface;

/// A body with its asked faces' seams turned clear of their loops.
pub(crate) struct Cleared {
    /// The turned body.
    pub(crate) body: Brep,
    changes: Changes,
    turned: Vec<Turned>,
}

/// Whether `face` lies on a surface a rotation turns and wraps about its axis: one of its
/// edges bounds it twice (its seam).
fn wraps(face: Face<'_>) -> bool {
    if !matches!(
        face.surface(),
        Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_)
    ) {
        return false;
    }
    let mut seen = Vec::new();
    for u in face.record().loops.iter().flat_map(|l| l.uses.iter()) {
        if seen.contains(&u.edge) {
            return true;
        }
        seen.push(u.edge);
    }
    false
}

/// The faces outside `replaced` that share an edge with one in it and wrap.
fn neighbours(body: &Brep, replaced: &BTreeSet<FaceId>) -> BTreeSet<FaceId> {
    let mut out = BTreeSet::new();
    for &f in replaced {
        let Some(face) = body.face(f) else { continue };
        for u in face.uses() {
            let Some(edge) = body.edge(u.record().edge) else {
                continue;
            };
            for fin in edge.fins() {
                if !replaced.contains(&fin.face) && !out.contains(&fin.face) {
                    out.insert(fin.face);
                }
            }
        }
    }
    out.retain(|&g| body.face(g).is_some_and(wraps));
    out
}

/// `body` with the seam of every wrapping neighbour of `replaced` turned clear of the face's
/// loops, where one is to turn; `None` where none is (the replacement runs on `body`).
pub(crate) fn clear(body: &Brep, replaced: &BTreeSet<FaceId>, cx: &Cx<'_>) -> Option<Cleared> {
    let mut draft = None;
    let mut turned = Vec::new();
    for g in neighbours(body, replaced) {
        let Ok(room @ SeamRoom::Turn { .. }) = seam_room(body, g, &Region::Loops) else {
            continue;
        };
        // A refused turn leaves the draft as it was: the face keeps its input seam.
        if let Ok(t) = turn_seam(draft.get_or_insert_with(|| body.edit()), g, &room, cx.doc) {
            turned.push(t);
        }
    }
    if turned.is_empty() {
        return None;
    }
    let (body, changes) = draft?.finish(cx.doc).ok()?;
    Some(Cleared {
        body,
        changes,
        turned,
    })
}

/// `done`, the replacement on `cleared`'s body, with the faces it kept turned back to their
/// input seams, and its changes composed with the turn's and the turn back's.
pub(crate) fn back<C>(cleared: Cleared, done: Done<C>, cx: &Cx<'_>) -> Done<C> {
    let Done {
        body,
        changes,
        report,
    } = done;
    let changes = cleared.changes.then(changes, &body, |o| o);
    let mut draft = body.edit();
    // A face the writer refuses on its input surface keeps the turned seam, as does one
    // whose moved loop now crosses its input seam.
    if !turn_back(&mut draft, &cleared.turned, cx.doc).is_ok_and(|b| !b.back.is_empty()) {
        return Done::new(body, changes, report);
    }
    match draft.finish(cx.doc) {
        Ok((made, more)) => {
            let changes = changes.then(more, &made, |o| o);
            Done::new(made, changes, report)
        }
        Err(_) => Done::new(body, changes, report),
    }
}
