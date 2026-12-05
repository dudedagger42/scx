// Written for solidcorex. Apache-2.0.
//! Edge meets on NURBS faces (research 80 row `OF3n`): what the executive hands
//! `scx_local::replace_faces` for an asked face whose offset has no closed form.
//!
//! The offset of a NURBS face is the procedural [`Definition::Offset`] (77 `PK2`), and the
//! general surface intersection reads no procedural surface (research 75 §13.27). Its
//! certified net reads like any NURBS surface, so the face is put on the net and its edges
//! are met by the general method as 78 `LO3n` meets a NURBS face's: every traced branch held
//! to the boolean's bar, else refused by name.
//!
//! - **The net is the face.** It is fitted within the resolution's approximation tolerance
//!   (the bar a fitted entity is held to, half the zone) and must be certified there, folds
//!   included; otherwise [`NetWhy::Uncertified`].
//! - **Room to grow.** An outward offset moves a face's edges past its old box. The base is
//!   continued past its domain where it must be ([`scx_surface::extend`], the same surface
//!   on the old domain), and the net is fitted over the face's box grown on every side by the
//!   face's extension margin (row `PT80`, [`crate::margin`]): the farthest its neighbours'
//!   offsets meet its own, read along each edge and at each corner, plus the offset; a
//!   continuation that falls short of the margin at a station of a side is asked again
//!   farther. The net is certified however far it reaches, folds included.
//! - **Within the net.** The replacement takes a new surface over the domain it is given
//!   (it continues only the kept neighbours, `LO3n`), so every face ends inside its net: an
//!   edge that would run past it does not close, and is refused as a gap.

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_brep::{Face, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_surface::{Definition, Surface};

use crate::error::{NetWhy, OffsetSurfaceError};
use crate::margin::extension_margin;
use crate::moved_round::{MovedRound, moved_round};
use crate::surface::{Apex, Route, clamped, offset_with};

/// An asked face's surface for the replacement, or why it has none.
pub(crate) enum Meet {
    /// A closed form (or the face's own surface): the replacement meets it as it is.
    Exact(Surface),
    /// The certified net that stands in for the face's offset: the face must end inside it.
    Net(Surface),
    /// The fitted net of a round moved along its normals, and its rails on it.
    Round(MovedRound),
    /// No stand-in.
    No(NetWhy),
}

/// The surface `face` goes on when offset by `along` (along its natural normal): the closed
/// form where its kind has one, else the certified net of its offset (module docs) within
/// `aim`, fitted over the face's box grown by its extension margin, `distances` being every
/// moved face's offset along its outward normal.
///
/// # Errors
///
/// The surface step's refusals ([`offset_with`]): a collapse, a fold, a missing box, the
/// budget, the stop.
pub(crate) fn meet_surface(
    face: Face<'_>,
    along: Length,
    distances: &BTreeMap<FaceId, f64>,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Meet, OffsetSurfaceError> {
    let s = face.surface();
    // The executive lets in no other procedural face (`join::kinds`).
    if matches!(s, Surface::Procedural(_)) {
        let made = moved_round(face, along, distances, aim, budget, stop)?;
        return Ok(made.map_or_else(Meet::No, Meet::Round));
    }
    let (base, over) = match s {
        Surface::Nurbs(_) if along.mm() != 0.0 => {
            let fb = face.uv_box().ok_or(OffsetSurfaceError::NoBox)?;
            let margin = extension_margin(face, distances).unwrap_or(0.0);
            // A continuation refused (a rational end whose weight would not stay positive)
            // leaves the base as it is: the net then ends at its domain.
            let (base, to) = scx_surface::extend_by_margin(s, fb, margin);
            let over = clamped(to, &base.domain()).ok_or(OffsetSurfaceError::NoBox)?;
            (base, Some(over))
        }
        _ => (s.clone(), None),
    };
    let reach = || match (&over, s) {
        (Some(o), _) => Some(*o),
        (None, Surface::Cone(_)) => face.uv_extent(),
        (None, _) => face.uv_box(),
    };
    // The replacement makes the face's edges again: a cone is not held to its old radii.
    let made = offset_with(&base, along, reach, Apex::Remade, aim, budget, stop)?;
    if made.route != Route::Defined {
        return Ok(Meet::Exact(made.surface));
    }
    let Surface::Procedural(p) = &made.surface else {
        return Ok(Meet::No(NetWhy::Uncertified));
    };
    let Definition::Offset(o) = p.definition() else {
        return Ok(Meet::No(NetWhy::Uncertified));
    };
    if !(o.proof().is_certified() && o.bound() <= aim) {
        return Ok(Meet::No(NetWhy::Uncertified));
    }
    Ok(Meet::Net(Surface::Nurbs(Arc::new(o.net().clone()))))
}
