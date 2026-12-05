// Written for solidcorex. Apache-2.0.
//! [`edge_end`]: what a point picked for the end of an extrusion stands for when it lies on or
//! near an edge (the pin's ops `pick::edge_end`, which the application's extrusion To a point
//! reads): the one face there that ends the extrusion, faces that each could but meet at a
//! crease (so the pick's own level stands), or no edge.
//!
//! The edges come from [`pick_at`] (their distance to the curve over its interval or to an
//! end), a periodic face's own seam passed over. The rules are the pin's: the nearest edge
//! within the tolerance; any edge between other faces less than four times as far makes the
//! pick none of them; edges as near as the nearest, to the body's zone and a
//! ten-millionth of its box diagonal, are the same pick (a vertex: all its edges), their faces
//! together. A face the extrusion runs along ([`runs_along`]) cannot end it. Faces that meet
//! smoothly at the picked edges ([`tangent_all_along`] proved at [`SMOOTH_ANGLE`]) are one
//! surface.

use std::collections::BTreeSet;

use scx_brep::{Brep, EdgeId, Entity, EntityKind, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_surface::sweep_along::{SMOOTH_ANGLE, runs_along};

use crate::error::{BodyqError, BodyqRefusal};
use crate::pick_at::pick_at;
use crate::reach::finite_point;
use crate::tangent::{Tangency, tangent_all_along};

/// The largest tolerance [`edge_end`] takes (the pin's ops `pick::MAX_TOLERANCE`).
pub const MAX_PICK_TOLERANCE: f64 = 1e6;

/// What [`edge_end`] found.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EdgeEnd {
    /// No edge: the point picks a face, or is near no edge, or near several between different
    /// faces, or at one where every face is run along or all meet smoothly.
    NotEdge,
    /// The one face at the edge that can end the extrusion.
    Face(FaceId),
    /// An edge between faces that can all end it but do not meet smoothly there (a ridge, a
    /// valley or two cones of different slope): no face to choose, so the pick's own level
    /// stands.
    Both,
}

/// The faces an edge lies between, and whether it is a periodic face's own seam (two or more
/// uses, all of one face).
fn faces_of(body: &Brep, edge: EdgeId) -> (BTreeSet<FaceId>, bool) {
    let Some(e) = body.edge(edge) else {
        return (BTreeSet::new(), false);
    };
    let faces: BTreeSet<FaceId> = e.fins().map(|f| f.face).collect();
    (faces.clone(), e.fins().len() >= 2 && faces.len() == 1)
}

/// What `point`, picked for the end of an extrusion along `direction`, stands for when it lies
/// on or near an edge of `body` within `tolerance` (module notes).
///
/// Work is charged to `budget` and `stop` is checked as [`pick_at`] and
/// [`tangent_all_along`] do.
///
/// # Errors
///
/// - [`BodyqError::Refused`]: a point or direction with a coordinate that is not finite, or a
///   body box that is not finite ([`NotFinite`](BodyqRefusal::NotFinite)); a direction of no
///   length ([`NoDirection`](BodyqRefusal::NoDirection)); a tolerance not finite, positive
///   and below [`MAX_PICK_TOLERANCE`] ([`Tolerance`](BodyqRefusal::Tolerance)).
/// - Those of [`pick_at`] and [`tangent_all_along`].
pub fn edge_end(
    body: &Brep,
    point: Point3,
    direction: Vec3,
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<EdgeEnd, BodyqError> {
    finite_point(point)?;
    if !direction.is_finite() {
        return Err(BodyqError::Refused(BodyqRefusal::NotFinite));
    }
    let direction: UnitVec3 = direction
        .normalized()
        .ok_or(BodyqError::Refused(BodyqRefusal::NoDirection))?;
    let tol = tolerance.mm();
    if !(tol.is_finite() && tol > 0.0 && tol < MAX_PICK_TOLERANCE) {
        return Err(BodyqError::Refused(BodyqRefusal::Tolerance));
    }
    if body.edges().len() == 0 {
        return Ok(EdgeEnd::NotEdge);
    }
    let boxed = body
        .bounding_box()
        .ok_or(BodyqError::Refused(BodyqRefusal::NotFinite))?;
    let diagonal = boxed.max_distance_to_point(boxed.min());
    // The pin's: the body's tolerance (its zone here, at least 1e-9) and a ten-millionth of
    // its diagonal.
    let slack = body.resolution().zone().mm().max(1e-9) + 1e-7 * diagonal;
    if !slack.is_finite() {
        return Err(BodyqError::Refused(BodyqRefusal::NotFinite));
    }
    // Every edge that can matter: within four times the tolerance, or the slack past it.
    let reach = Length::from_mm((4.0 * tol).max(tol + slack));
    let found = pick_at(body, &[point], EntityKind::Edge, reach, budget, stop)?;
    let distances: Vec<(EdgeId, f64)> = found
        .iter()
        .flatten()
        .filter_map(|p| match p.entity {
            Entity::Edge(e) if p.distance.is_finite() && !faces_of(body, e).1 => {
                Some((e, p.distance))
            }
            _ => None,
        })
        .collect();
    let Some(&(nearest, d)) = distances.iter().min_by(|a, b| a.1.total_cmp(&b.1)) else {
        return Ok(EdgeEnd::NotEdge);
    };
    if d > tol {
        return Ok(EdgeEnd::NotEdge);
    }
    let mut at = faces_of(body, nearest).0;
    let mut picked = vec![nearest];
    for &(other, dist) in &distances {
        if other == nearest {
            continue;
        }
        if dist <= d + slack {
            at.extend(faces_of(body, other).0);
            picked.push(other);
        } else if dist < 4.0 * d && !faces_of(body, other).0.is_subset(&at) {
            return Ok(EdgeEnd::NotEdge);
        }
    }
    let ends: BTreeSet<FaceId> = at
        .into_iter()
        .filter(|&f| {
            body.face(f)
                .is_some_and(|face| !runs_along(face.surface(), direction))
        })
        .collect();
    let mut only = ends.iter();
    match (only.next(), only.next()) {
        (None, _) => return Ok(EdgeEnd::NotEdge),
        (Some(&f), None) => return Ok(EdgeEnd::Face(f)),
        _ => {}
    }
    // Faces that meet smoothly at the picked edges are one surface; any two that do not (a
    // ridge, a valley, two cones of different slope), or that meet at no picked edge, leave no
    // face to choose.
    let between: Vec<EdgeId> = picked
        .into_iter()
        .filter(|&e| faces_of(body, e).0.is_subset(&ends))
        .collect();
    let joined: BTreeSet<FaceId> = between.iter().flat_map(|&e| faces_of(body, e).0).collect();
    let mut smooth = joined == ends;
    for &e in &between {
        if !smooth {
            break;
        }
        smooth = matches!(
            tangent_all_along(body, e, SMOOTH_ANGLE, budget, stop)?,
            Tangency::Tangent { .. }
        );
    }
    Ok(if smooth {
        EdgeEnd::NotEdge
    } else {
        EdgeEnd::Both
    })
}
