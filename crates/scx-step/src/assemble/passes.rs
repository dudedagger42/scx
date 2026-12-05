// Written for solidcorex. Apache-2.0.
//! Where a curve passes a point: the stretches of its domain proved to hold every point of it
//! within a distance of the point, each with its nearest point (the pin's
//! `topology::loop_on_open_curve`, which finds the passes by projections from a sampled start
//! and an eight-sample "leaves" test, #17808).
//!
//! Each piece between the curve's hull breaks (a NURBS curve's knots) is halved until the ball
//! that holds it ([`Curve::piece_ball`]) either lies farther than `near` from the point, which
//! proves the piece apart, or is no wider than a [`LEAF`]th of `near`. The pieces not proved
//! apart, run together where one ends where the next starts, are the stretches; between two
//! stretches the curve is proved farther than `near` from the point. A stretch is a pass where
//! its nearest point (the certified search of [`Curve::invert_within`] over it) is within
//! `near`. A stretch only comes out wider than a pass by its leaves, each within
//! `near + near / LEAF` of the point at most twice its radius from it.

use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::Point3;

/// How many times smaller than `near` a piece's ball is when it is no longer halved.
const LEAF: f64 = 4.0;

/// The most pieces looked at: a pass takes a few dozen halvings to its leaves, and a curve
/// that runs along the point's neighbourhood, one for each leaf of it.
const MAX_PIECES: usize = 4096;

/// The passes of `curve` over `whole` through `p` within `near`: the parameter of each pass's
/// nearest point, in order (module docs). `None` where the search does not settle them: a
/// piece with no ball, or more than [`MAX_PIECES`] pieces.
///
/// # Errors
///
/// The nearest-point search's: [`CurveError::Exhausted`] when `budget` runs out,
/// [`CurveError::Stopped`] when `stop` is set.
pub(super) fn passes(
    curve: &Curve,
    whole: Extent1d,
    p: Point3,
    near: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<f64>>, CurveError> {
    if !(near > 0.0 && near.is_finite()) {
        return Ok(None);
    }
    let Some(breaks) = curve.hull_breaks(whole.min(), whole.max()) else {
        return Ok(None);
    };
    // The pieces still to look at, the next one last; and the stretches found, in order.
    let mut work: Vec<(f64, f64)> = breaks
        .iter()
        .zip(breaks.iter().skip(1))
        .rev()
        .map(|(&a, &b)| (a, b))
        .filter(|(a, b)| a < b)
        .collect();
    let mut stretches: Vec<(f64, f64)> = Vec::new();
    let mut seen = 0;
    while let Some((a, b)) = work.pop() {
        stop.check()?;
        budget.charge(1)?;
        seen += 1;
        if seen > MAX_PIECES {
            return Ok(None);
        }
        let Some((centre, radius)) = curve.piece_ball(a, b) else {
            return Ok(None);
        };
        if centre.distance(p) - radius > near {
            continue;
        }
        let m = 0.5 * (a + b);
        if radius > near / LEAF && a < m && m < b {
            work.push((m, b));
            work.push((a, m));
            continue;
        }
        if radius > near / LEAF {
            // A piece a rounding long that its ball does not settle.
            return Ok(None);
        }
        match stretches.last_mut() {
            Some(last) if last.1 == a => last.1 = b,
            _ => stretches.push((a, b)),
        }
    }
    let mut out = Vec::with_capacity(stretches.len());
    for (a, b) in stretches {
        let Some(over) = Extent1d::new(a, b) else {
            return Ok(None);
        };
        let foot = *curve.invert_within(p, Some(&over), budget, stop)?.foot();
        if foot.distance <= near {
            out.push(foot.at);
        }
    }
    Ok(Some(out))
}

#[cfg(test)]
mod tests;
