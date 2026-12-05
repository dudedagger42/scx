// Written for solidcorex. Apache-2.0.
//! The path a profile is swept along by [`super::sweep`]'s exact walls, read for that
//! profile ([`sweep_path`]): where rounding leaves near-tangent joints and short tilted lines
//! between tangent curves, the path the pin sweeps smooth.
//!
//! **Near-tangent joints.** Two pieces meeting at tangents `t0`, `t1` with
//! `reach |t1 - t0| <= zone` place the same section either side within the resolution's
//! zone, so the joint is smooth ([`Path::reaching`]). Frames' own rule ([`Path::new`],
//! `G1_TANGENTS = 1e-8`) would make it a corner, and a corner next to an arc is
//! `Unsupported::CornerOnArc`.
//!
//! **Short bridges** (the pin's `short_linear_bridges`, solidcore-kernel `srf_adv::p6`,
//! #23576). Two tangent curves that nearly meet leave a short line between them whose chord
//! rounding tilts by `eps / L`; the profile placed square to that chord swings by
//! `reach eps / L`. A bridge is an interior line piece that is a strict local minimum of
//! length, its tangent and both neighbours' within `acos 0.999` of each other, tilted by
//! `kink = max(sin_prev, sin_next)` enough to matter (`reach kink >= 0.05 L`) but no more
//! than the zone across its length (`L kink <= zone`), and with the neighbours' own turn
//! smaller than the tilt (`sin_span < kink`, `reach sin_span < 0.8 L`): the pin's
//! conditions, with the zone in place of its sweep tolerance. The pin blends the frame's
//! tangent from `t_prev` to `t_next` across the bridge, which turns the frame along a line
//! and has no exact wall. Here the bridge is swept along `t_prev`, the arriving tangent, for
//! its length, where its end then misses the given end by at most the zone: the walls are
//! the exact ones of a line, the joint before is smooth, and the joint after is a
//! near-tangent one (`|t_next - t_prev| <= sin_span` up to rounding).

use scx_num::units::Resolution;
use scx_num::vector3d::UnitVec3;
use scx_planar::Region;

use crate::frames::{FrameError, Path, Piece};

/// The pin's `MIN_BRIDGE_DOT`: a bridge's tangent and its neighbours' agree to this cosine.
const MIN_BRIDGE_DOT: f64 = 0.999;
/// The pin's: a tilt that swings the profile by less than this fraction of the bridge's
/// length does not fold it.
const FOLD_FROM: f64 = 0.05;
/// The pin's: neighbours whose own turn swings the profile by this fraction of the bridge's
/// length are a genuine bend, not rounding.
const GENUINE_BEND: f64 = 0.8;

/// The path of `pieces` for the exact sweep of `profile` (module docs): short bridges swept
/// along the arriving tangent, and a joint smooth where the profile's farthest point moves
/// by at most the zone across it.
///
/// # Errors
///
/// Those of [`Path::new`].
pub fn sweep_path(pieces: &[Piece], profile: &Region, res: Resolution) -> Result<Path, FrameError> {
    let reach = super::profile_reach(profile);
    let zone = res.zone().mm();
    let mut out = pieces.to_vec();
    for (i, t_prev) in bridges(pieces, reach, zone) {
        if let Some(Piece::Line { from, to }) = out.get_mut(i) {
            let along = *from + t_prev.as_vec() * from.distance(*to);
            if along.distance(*to) <= zone {
                *to = along;
            }
        }
    }
    Path::reaching(&out, res, reach)
}

/// The short bridges of `pieces` for a profile reaching `reach` (module docs): each by its
/// index, with the arriving tangent.
fn bridges(pieces: &[Piece], reach: f64, zone: f64) -> Vec<(usize, UnitVec3)> {
    let mut out = Vec::new();
    if !(reach > 0.0 && reach.is_finite()) {
        return out;
    }
    for (i, w) in pieces.windows(3).enumerate() {
        let [prev, here, next] = w else { continue };
        if !matches!(here, Piece::Line { .. }) {
            continue;
        }
        let len = here.length();
        if !(len > 0.0 && len.is_finite()) || prev.length() <= len || next.length() <= len {
            continue;
        }
        let (Some((_, t_prev)), Some((t_l, _)), Some((t_next, _))) =
            (prev.tangents(), here.tangents(), next.tangents())
        else {
            continue;
        };
        let (a, b, c) = (t_prev.as_vec(), t_l.as_vec(), t_next.as_vec());
        if a.dot(b) <= MIN_BRIDGE_DOT || b.dot(c) <= MIN_BRIDGE_DOT || a.dot(c) <= MIN_BRIDGE_DOT {
            continue;
        }
        let sin_prev = a.cross(b).length();
        let sin_next = b.cross(c).length();
        let sin_span = a.cross(c).length();
        let kink = sin_prev.max(sin_next);
        if reach * kink < FOLD_FROM * len
            || len * kink > zone
            || sin_span >= kink
            || reach * sin_span >= GENUINE_BEND * len
        {
            continue;
        }
        out.push((i + 1, t_prev));
    }
    out
}
