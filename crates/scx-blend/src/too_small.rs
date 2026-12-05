// Written for solidcorex. Apache-2.0.
//! A round too small to change the part or to build (the pin's `round_too_small` and
//! `refuse_rounds_too_small`, `blend_refusal.rs` and `edge_refusals.rs`), refused before
//! the blend is planned, with the least radius that is neither.
//!
//! Across an edge whose faces' normals turn by `turn`, a round of radius `r` lies
//! `r (sec(turn / 2) - 1)` inside the sharp edge at its middle, the farthest it moves the
//! part; below the edge's accuracy (at least the body's zone) the round is the edge itself
//! to the model's accuracy. Its width across the faces, the chord `2 r sin(turn / 2)`
//! between its rails, must be at least [`SUPPORTED_ZONES`] zones, raised by one part in a
//! million. `turn` is the least at the pin's stations along the edge (those of its tangency
//! test). An edge whose faces turn by no more than [`TANGENT`] there is left to the blend,
//! as is one the edge reading does not read.

use scx_brep::{Brep, EdgeId};
use scx_num::budget::{Budget, Stop};
use scx_num::math::EFF_ZERO_SQRT;
use scx_surface::blend::Section;

use crate::insert::InsertError;
use crate::{BlendAsk, Size, TraceError};

/// The fractions of an edge's interval where the turn is read: the pin's `STATIONS`, its
/// kernel's tangency test of an edge.
const STATIONS: [f64; 5] = [0.34, 0.78, 0.55, 0.12, 0.93];

/// The narrowest chord a round builds, in zones: the pin's `SUPPORTED_TOLERANCES`.
const SUPPORTED_ZONES: f64 = 8.0;

/// Faces that turn by no more than this (radians) are tangent: the pin's
/// `90 - CREASE_ANGLE` degrees, its blend's tangency angle.
const TANGENT: f64 = (90.0 - 89.5) * core::f64::consts::PI / 180.0;

/// The first constant circular round of `asks` too small to change the part or to build,
/// refused as [`InsertError::TooSmall`] with the least radius that is neither; `None` where
/// every one changes the part and builds.
///
/// # Errors
///
/// [`InsertError::Exhausted`] or [`InsertError::Stopped`] from the readings.
pub(crate) fn rounds_too_small(
    body: &Brep,
    asks: &[BlendAsk],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<InsertError>, InsertError> {
    for ask in asks {
        let Size::Radius(r) = ask.size else {
            continue;
        };
        let radius = r.mm();
        if ask.section != Section::Circle || !(radius.is_finite() && radius > 0.0) {
            continue;
        }
        for &e in &ask.edges {
            if let Some(fits) = smallest_radius(body, e, radius, budget, stop)? {
                return Ok(Some(InsertError::TooSmall { edge: e, fits }));
            }
        }
    }
    Ok(None)
}

/// The least radius a round of `radius` on `e` changes the part and builds at, where
/// `radius` is below it; `None` where it is not, or the edge is left to the blend.
fn smallest_radius(
    body: &Brep,
    e: EdgeId,
    radius: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, InsertError> {
    let quiet = |r: TraceError| match r {
        TraceError::Exhausted(x) => Err(InsertError::Exhausted(x)),
        TraceError::Stopped => Err(InsertError::Stopped),
        _ => Ok(None),
    };
    let Some(edge) = body.edge(e) else {
        return Ok(None);
    };
    let [a, b] = match crate::chain::curve_of(body, e) {
        Ok((_, ends)) => ends,
        Err(r) => return quiet(r),
    };
    let mut turn = core::f64::consts::PI;
    for s in STATIONS {
        let reading = match crate::chain::read(body, e, a + s * (b - a), budget, stop) {
            Ok(r) => r,
            Err(r) => return quiet(r),
        };
        let [n0, n1] = reading.n;
        let here =
            scx_num::fmath::acos((n0.dot(n1) / (n0.length() * n1.length())).clamp(-1.0, 1.0));
        if here < turn {
            turn = here;
        }
    }
    let reach = 1.0 / scx_num::fmath::cos(0.5 * turn) - 1.0;
    if turn <= TANGENT || !(reach.is_finite() && reach > 0.0) {
        return Ok(None);
    }
    let zone = body.resolution().zone().mm();
    let tolerance = crate::chain::accuracy(body, edge);
    let chord = 2.0 * scx_num::fmath::sin(0.5 * turn);
    let narrowest = SUPPORTED_ZONES * zone / chord * (1.0 + EFF_ZERO_SQRT);
    if radius * reach >= tolerance && radius >= narrowest {
        return Ok(None);
    }
    Ok(Some((tolerance / reach).max(narrowest)))
}
