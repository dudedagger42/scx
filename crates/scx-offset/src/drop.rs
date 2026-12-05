// Written for solidcorex. Apache-2.0.
//! The faces an inward shell drops: the pin's executive collapsed-face drop (WR-346, WR-464,
//! WR-567: `offset_collapses` of a cylinder, sphere, torus, round or surface of revolution,
//! the face put in `collapsed_faces` and its neighbours mated across it), decided up front
//! from the faces' closed forms, never by catching a failed join.
//!
//! A face is dropped when its offset collapses whole: a cylinder's or sphere's radius, a
//! torus's tube, a constant circular round's radius reaching zero or less
//! ([`Part::Radius`](crate::Part::Radius), [`Part::Tube`](crate::Part::Tube),
//! [`Part::Round`](crate::Part::Round)), or a surface of revolution whose offset passes the
//! radius of curvature of every piece of its meridian
//! ([`Part::Everywhere`](crate::Part::Everywhere), [`scx_surface::collapses_everywhere`]).
//! A cone past its apex and a fold over part of a face are not whole collapses and are not
//! dropped. Every edge of a dropped face must be proved tangent all along (two fins, within
//! [`TANGENT_ANGLE`]): the face is then a rolling-ball round of radius at most the wall, so
//! the body is the opening of the body without it, `delete(body, C)`, and both erode alike.
//! The cavity is the offset of that body, and the shell the body less it (the Boolean).
//! A set with an edge not proved tangent drops nothing, and a face with no neighbour (a
//! whole ball) is no round and is not dropped.

use std::collections::BTreeSet;

use scx_bodyq::{BodyqError, Tangency, tangent_all_along};
use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, EdgeShape, FaceId};
use scx_local::TANGENT_ANGLE;
use scx_num::units::Length;
use scx_surface::blend::Section;
use scx_surface::{Definition, Surface, collapses_everywhere};

use crate::blends::round_radius;
use crate::error::{OffsetError, OffsetSurfaceError, Part};
use crate::faces::offsets_by;
use crate::join::{Join, offset_faces_by};
use crate::shell::{Shelled, by_boolean, wall};
use crate::surface::offset_over;

/// The faces of `asks` whose offsets collapse whole, each edge of each proved tangent (module
/// docs): empty where none does or an edge is not proved.
///
/// # Errors
///
/// [`OffsetError::Faces`] for an ask the body refuses (no face, repeated, interior);
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`].
pub(crate) fn collapsing(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<BTreeSet<FaceId>, OffsetError> {
    let tol = body.resolution().xsect().mm();
    let mut budget = cx.budget();
    let stop = cx.stop;
    let made = offsets_by(body, asks, stop, |face, along| {
        whole(face.surface(), along, tol, &mut budget, stop)
    })
    .map_err(|e| match e {
        crate::error::OffsetFacesError::Stopped => OffsetError::Stopped,
        e => OffsetError::Faces(e),
    })?;
    // A face with no neighbour (a whole ball) bridges nothing: it is no round to drop.
    let bridges = |f: FaceId| {
        body.face(f)
            .is_some_and(|face| face.uses().any(|u| u.edge().fins().any(|n| n.face != f)))
    };
    let dropped: BTreeSet<FaceId> = made
        .into_iter()
        .filter_map(|(f, _, _, whole)| (whole && bridges(f)).then_some(f))
        .collect();
    for &f in &dropped {
        let Some(face) = body.face(f) else {
            continue;
        };
        let edges: BTreeSet<_> = face
            .uses()
            .map(scx_brep::Use::edge)
            .filter(|e| !matches!(e.shape(), EdgeShape::Collapsed))
            .map(|e| (e.id(), e.fins().len()))
            .collect();
        for (e, fins) in edges {
            if fins != 2 {
                return Ok(BTreeSet::new());
            }
            match tangent_all_along(body, e, TANGENT_ANGLE, &mut budget, stop) {
                Ok(Tangency::Tangent { .. }) => {}
                Err(BodyqError::Cancelled) => return Err(OffsetError::Stopped),
                Err(BodyqError::Exhausted { .. }) => return Err(OffsetError::Exhausted),
                Ok(_) | Err(_) => return Ok(BTreeSet::new()),
            }
        }
    }
    Ok(dropped)
}

/// Whether `surface` offset by `along` (along its natural normal) collapses whole.
fn whole(
    surface: &Surface,
    along: Length,
    tol: f64,
    budget: &mut scx_num::budget::Budget,
    stop: &scx_num::budget::Stop,
) -> Result<bool, OffsetSurfaceError> {
    match surface {
        Surface::Cylinder(_) | Surface::Sphere(_) | Surface::Torus(_) => {
            // O(1): the box is never read for these kinds.
            match offset_over(surface, along, || None, tol, budget, stop) {
                Err(OffsetSurfaceError::Collapses {
                    part: Part::Radius | Part::Tube,
                    ..
                }) => Ok(true),
                Err(OffsetSurfaceError::Stopped) => Err(OffsetSurfaceError::Stopped),
                Ok(_) | Err(_) => Ok(false),
            }
        }
        Surface::Procedural(p) => match p.definition() {
            Definition::Blend(b) => {
                let blend = b.base().blend();
                Ok(matches!(blend.section(), Section::Circle)
                    && round_radius(blend, along.mm()).is_some_and(|r| r <= 0.0))
            }
            Definition::Revolution(_) => everywhere(surface, along, tol, budget, stop),
            _ => Ok(false),
        },
        Surface::Nurbs(_) => everywhere(surface, along, tol, budget, stop),
        _ => Ok(false),
    }
}

fn everywhere(
    surface: &Surface,
    along: Length,
    tol: f64,
    budget: &mut scx_num::budget::Budget,
    stop: &scx_num::budget::Stop,
) -> Result<bool, OffsetSurfaceError> {
    match collapses_everywhere(surface, along.mm(), tol, budget, stop) {
        Ok(found) => Ok(found.is_some()),
        Err(scx_surface::RevolvedError::Stopped) => Err(OffsetSurfaceError::Stopped),
        Err(_) => Ok(false),
    }
}

/// The inward shell of `body` by `thickness` with `dropped` deleted from the cavity's source
/// (module docs): the body less the offset of `delete(body, dropped)`. A refusal of the
/// deletion or of that offset is the shell's; there is no other route for this geometry.
///
/// # Errors
///
/// [`OffsetError::Local`] where the gap does not close; the offset's and the Boolean's.
pub(crate) fn hollow_dropped(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    dropped: &BTreeSet<FaceId>,
    thickness: Length,
    cx: &mut Cx<'_>,
) -> Result<Done<Shelled>, OffsetError> {
    let faces: Vec<FaceId> = dropped.iter().copied().collect();
    let source = scx_local::delete_faces(body, &faces, cx).map_err(OffsetError::Local)?;
    let deleted = source.report.work;
    let source = source.body;
    let asks: Vec<(FaceId, Length)> = source
        .faces()
        .map(scx_brep::Face::id)
        .filter(|f| !opened.contains(f))
        .map(|f| (f, thickness))
        .collect();
    let other =
        offset_faces_by(&source, &asks, Join::Extend, cx).map_err(|e| wall(e, thickness))?;
    let work = other.report.work.saturating_add(deleted);
    by_boolean(body, &other, opened, thickness.mm(), work, cx)
}
