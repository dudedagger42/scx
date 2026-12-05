// Written for solidcorex. Apache-2.0.
//! A draft whose blends follow (the pin's #23040, issue #22803): [`draft_faces`] is
//! [`scx_local::draft_faces`] with the blends on the drafted faces carried as an offset carries
//! them ([`crate::blends`]): taken off, the faces drafted, each made again on its supports'
//! new edge at its recorded size and section.
//!
//! **Why not extend them.** A blend rolled on a face's old surface lies off the drafted one: a
//! round of a cylinder's rim beside the cone the side drafts to, leaning in, has the cone pass
//! inside its torus, so no extension of the round meets the cone. The body is the one drafted
//! first and blended after. With no blend beside a drafted face, the draft is
//! [`scx_local::draft_faces`] alone, to the bit.
//!
//! **Which blends.** The faces [`crate::blends`] reads as blends (a stored blend definition, or
//! an analytic round proved by `LO6`) beside a drafted face, every one made again (a drafted
//! face moves onto a new surface, not by a distance, so no blend is offset in place). A
//! drafted face is never carried as a blend. Rounds that meet in a mitre (a block's four top
//! edges) come off and are made again together.
//!
//! **What stands on the top** beside a round (a boss, over the round or clear of it) comes off
//! first and goes back last ([`crate::standing`]), the pin's #25136 and #25360.

use std::collections::BTreeSet;

use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, FaceId};
use scx_local::{DeleteRefusal, DraftRefusal, Drafted, LocalError, LocalRefusal};
use scx_num::units::Length;
use scx_num::vector3d::UnitVec3;
use scx_surface::Plane;

use crate::blends::turned_with_blends;
use crate::error::OffsetError;
use crate::standing::{holding, over_round, refused, without};

/// `body` with `faces` drafted by `angle` about their trace on `neutral` so that they pull free
/// along `pull` ([`scx_local::draft_faces`]), the blends on them following (module docs).
///
/// The work in the report is the draft's, plus the blends' removal and making again.
///
/// # Errors
///
/// [`OffsetError::Local`] for every error of [`scx_local::draft_faces`] and of taking the
/// blends off; [`OffsetError::Unsupported`] ([`crate::OffsetUnsupported::Blend`]) for a blend
/// that cannot follow (unread supports, a size not constant, a boss over it that does not
/// come off and go back); [`OffsetError::Reblend`]
/// when a blend is not made again; the gate's refusals.
pub fn draft_faces(
    body: &Brep,
    faces: &[FaceId],
    neutral: &Plane,
    pull: UnitVec3,
    angle: f64,
    cx: &mut Cx<'_>,
) -> Result<Done<Drafted>, OffsetError> {
    let draft = |b: &Brep, cx: &mut Cx<'_>| {
        scx_local::draft_faces(b, faces, neutral, pull, angle, cx).map_err(OffsetError::Local)
    };
    // A zero angle moves nothing, and input the draft refuses is refused before any blend
    // comes off.
    if angle == 0.0 || faces.is_empty() || faces.iter().any(|&f| body.face(f).is_none()) {
        return draft(body, cx);
    }
    let follow = |b: &Brep, cx: &mut Cx<'_>| match turned_with_blends(b, faces, cx, draft)? {
        Some(done) => Ok(done),
        None => draft(b, cx),
    };
    let asked: BTreeSet<FaceId> = faces.iter().copied().collect();
    if let Some((round, on)) = over_round(body, &asked, cx)? {
        let refuse = || refused(round);
        return without(body, &on.ok_or_else(refuse)?, Length::ZERO, cx, follow)?
            .ok_or_else(refuse);
    }
    let e = match follow(body, cx) {
        Err(e) => e,
        done => return done,
    };
    // The refusals a foot on a round's flat causes: the round's deletion extends the flat past
    // it, the side drafted sharp passes it, the round made again runs into it.
    let face = match &e {
        OffsetError::Local(LocalError::Refused(LocalRefusal::Delete(
            DeleteRefusal::PatchIntersectsFace { face },
        ))) => Some(*face),
        OffsetError::Local(LocalError::Refused(LocalRefusal::Draft(
            DraftRefusal::BreaksThrough { hole, .. },
        ))) => Some(*hole),
        OffsetError::Reblend(_) => None,
        _ => return Err(e),
    };
    match holding(body, &asked, face) {
        Some(on) if on.closed_below(body, &asked, (neutral, pull.as_vec(), angle)) => Err(e),
        Some(on) => match without(body, &on, Length::ZERO, cx, follow) {
            Ok(Some(done)) => Ok(done),
            Err(OffsetError::Stopped) => Err(OffsetError::Stopped),
            // Without it the draft fails too, or it does not come off: the body's own refusal.
            Ok(None) | Err(_) => Err(e),
        },
        None => Err(e),
    }
}
