// Written for solidcorex. Apache-2.0.
//! A small gap between the nearest ends of two NURBS curves closed by moving their end
//! control points to where the curves, continued past those ends, meet (nurbs slice 21).
//!
//! | solidcore at the pin (`nurbs::b_spline_curve::p3`) | here |
//! |---|---|
//! | `BSplineCurve::trim_gap` (`TrimGap`), `GapFix` | [`close_gap`], [`GapFix`], [`GapClosed`] |
//! | `BSplineCurve::trim_gap_intersection`, `GapIntersection`, `GapCurves` | the first step of [`close_gap`] ([`GapClosed::TooLarge`], [`GapClosed::NoGap`]) |
//! | `create_extended_curve` with `G1` | [`NurbsCurve::extended_linearly`] |
//! | `global_curve_intersect` at five times the squared gap, its first single-value solution | [`Curve::meetings`] at that reach, its first [`Meeting::Point`] |
//! | the trims of the extensions to the meeting (`TrimMode::Notify`) | the range [`NurbsCurve::<3>::zone_range`] gives at [`ZONE_DEFAULT`] |
//! | `set_control_point` with `NonRational` | the end control point replaced, weight `1` |
//!
//! In order:
//!
//! 1. The squared distances between the curves' ends; the least, `d`, picks the ends to
//!    move (in the pin's order: start-start, start-end, end-start, end-end). Above
//!    `d_min^2` the gap is [`GapClosed::TooLarge`]; below [`EFF_ZERO`] it is
//!    [`GapClosed::NoGap`].
//! 2. Each curve is continued past the end that moves, along its tangent, by `3%` of its
//!    domain ([`NurbsCurve::extended_linearly`]), and the two continuations are met
//!    ([`Curve::meetings`]) within `5 d` (the pin's tolerance, five times the squared gap).
//!    No meeting is [`GapClosed::Apart`].
//! 3. At the first point meeting, each continuation is cut there (its zone range); with no
//!    point meeting (an overlap only) they stay as continued. The new end is, by `fix`,
//!    this curve's end ([`GapFix::ToThis`]), the other's ([`GapFix::ToOther`]), or the
//!    midpoint of the two cut ends ([`GapFix::Both`]). Closed on an overlap the meetings
//!    found by samples and did not prove, the result carries their owed proof
//!    ([`Owed::MeetingOverlapSampled`], row PF1082): the pin's solver claims nothing more.
//! 4. The end control point of each curve that moves becomes the new end, weight `1`.
//!
//! Deviations from the pin:
//! - The pin's evaluations and edits that fail leave the gap unfixed (its `false`); here the
//!   curves are valid values, so they do not fail, and the continuations' and meetings'
//!   errors are returned.
//! - The meeting is [`Curve::meetings`], which finds every point and stretch within the
//!   reach under a budget, in place of the pin's global solver.

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::consts::ZONE_DEFAULT;
use scx_num::extent1d::Extent1d;
use scx_num::math::EFF_ZERO;
use scx_nurbs::{Approach, NurbsCurve, NurbsError};

use crate::{Curve, CurveError, Meeting};

/// Where [`close_gap`] puts the curves' common end (the pin's `GapFix`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GapFix {
    /// At this curve's end: only the other moves.
    ToThis,
    /// At the other curve's end: only this one moves.
    ToOther,
    /// At the midpoint of the two continuations cut where they meet.
    Both,
}

/// What [`close_gap`] did.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum GapClosed {
    /// The nearest ends are within [`EFF_ZERO`] squared: nothing to close (the pin's `true`
    /// with the curves as they were).
    NoGap,
    /// The nearest ends are further apart than `d_min` (the pin's `false`).
    TooLarge,
    /// The continuations do not meet within the reach (the pin's `false`).
    Apart,
    /// The gap is closed (the pin's `true`).
    Closed {
        /// This curve and the other with their end control points moved.
        curves: Box<[NurbsCurve<3>; 2]>,
        /// The common end.
        end: [f64; 3],
        /// The missing proof when the gap was closed on an overlap that [`Curve::meetings`]
        /// found by samples and did not prove (its [`Meetings::owed`](crate::Meetings)):
        /// `None` at a point meeting or a proved overlap. A caller that records the curves
        /// records them Sampled with it.
        owed: Option<Owed>,
    },
}

/// `a` and `b` with the gap between their nearest ends closed per `fix` where it is below
/// `d_min` (module docs; the pin's `trim_gap`).
///
/// Leaf query: the meeting charges `budget` and polls `stop`.
///
/// # Errors
///
/// [`CurveError::Nurbs`] for a continuation or a cut the curve refuses; those of
/// [`Curve::meetings`] ([`CurveError::Exhausted`], [`CurveError::Stopped`]).
pub fn close_gap(
    a: &NurbsCurve<3>,
    b: &NurbsCurve<3>,
    fix: GapFix,
    d_min: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<GapClosed, CurveError> {
    let [s0, e0] = ends(a)?;
    let [s1, e1] = ends(b)?;
    let (d_s0s1, d_s0e1, d_e0s1, d_e0e1) = (sq(s0, s1), sq(s0, e1), sq(e0, s1), sq(e0, e1));
    let d = d_s0s1.min(d_s0e1).min(d_e0s1.min(d_e0e1));
    if d > d_min * d_min {
        return Ok(GapClosed::TooLarge);
    }
    if d < EFF_ZERO {
        return Ok(GapClosed::NoGap);
    }
    // whether the start (`true`) or the end of each curve moves
    let (start0, start1) = if d >= d_s0s1 {
        (true, true)
    } else if d >= d_s0e1 {
        (true, false)
    } else if d >= d_e0s1 {
        (false, true)
    } else {
        // `d` is the least of the four and every point is finite, so this is `d_e0e1`
        (false, false)
    };
    let a_ext = continued(a, start0)?;
    let b_ext = continued(b, start1)?;
    let (over0, over1) = (a_ext.domain(), b_ext.domain());
    let (c0, c1) = (
        Curve::Nurbs(Arc::new(a_ext.clone())),
        Curve::Nurbs(Arc::new(b_ext.clone())),
    );
    let meetings = c0.meetings(over0, &c1, over1, 5.0 * d, budget, stop)?;
    if meetings.meets.is_empty() {
        return Ok(GapClosed::Apart);
    }
    let (mut r0, mut r1) = (over0, over1);
    // an overlap only: the curves stay as continued, which is as sure as the overlap is
    let mut owed = meetings.owed;
    if let Some(&Meeting::Point { t: [t0, t1], .. }) = meetings
        .meets
        .iter()
        .find(|m| matches!(m, Meeting::Point { .. }))
    {
        r0 = a_ext.zone_range(kept(over0, t0, start0)?, ZONE_DEFAULT)?;
        r1 = b_ext.zone_range(kept(over1, t1, start1)?, ZONE_DEFAULT)?;
        owed = None;
    }
    let p0 = a_ext.point(end_of(r0, start0), Approach::Above)?;
    let p1 = b_ext.point(end_of(r1, start1), Approach::Above)?;
    let end = match fix {
        GapFix::ToThis => {
            if start0 {
                s0
            } else {
                e0
            }
        }
        GapFix::ToOther => {
            if start1 {
                s1
            } else {
                e1
            }
        }
        GapFix::Both => {
            let [x0, y0, z0] = p0;
            let [x1, y1, z1] = p1;
            [0.5 * (x0 + x1), 0.5 * (y0 + y1), 0.5 * (z0 + z1)]
        }
    };
    Ok(GapClosed::Closed {
        curves: Box::new([with_end(a, start0, end)?, with_end(b, start1, end)?]),
        end,
        owed,
    })
}

/// The curve's points at its domain's ends.
fn ends(c: &NurbsCurve<3>) -> Result<[[f64; 3]; 2], CurveError> {
    let d = c.domain();
    Ok([
        c.point(d.min(), Approach::Above)?,
        c.point(d.max(), Approach::Below)?,
    ])
}

fn sq(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.iter().zip(b).map(|(x, y)| (x - y) * (x - y)).sum()
}

/// The curve continued along its tangent past its start (`start`) or end by `3%` of its
/// domain (the pin's `create_extended_curve` with `G1`).
fn continued(c: &NurbsCurve<3>, start: bool) -> Result<NurbsCurve<3>, CurveError> {
    let d = c.domain();
    let by = 0.03 * d.length();
    let to = if start {
        Extent1d::new(d.min() - by, d.max())
    } else {
        Extent1d::new(d.min(), d.max() + by)
    }
    .ok_or_else(|| CurveError::Nurbs(NurbsError::EmptyDomain { at: d.min() }))?;
    Ok(c.extended_linearly(to)?)
}

/// The part of `over` kept when the end that moves (`start`, or the end) is cut at `t`.
fn kept(over: Extent1d, t: f64, start: bool) -> Result<Extent1d, CurveError> {
    if start {
        Extent1d::new(t, over.max())
    } else {
        Extent1d::new(over.min(), t)
    }
    .ok_or(CurveError::Nurbs(NurbsError::EmptyDomain { at: t }))
}

/// The end of `r` that moves.
fn end_of(r: Extent1d, start: bool) -> f64 {
    if start { r.min() } else { r.max() }
}

/// `c` with its first (`start`) or last control point at `end`, weight `1`.
fn with_end(c: &NurbsCurve<3>, start: bool, end: [f64; 3]) -> Result<NurbsCurve<3>, CurveError> {
    let mut points = c.points().to_vec();
    let mut weights = c.weights().map(<[f64]>::to_vec);
    let i = if start {
        0
    } else {
        points.len().saturating_sub(1)
    };
    if let Some(p) = points.get_mut(i) {
        *p = end;
    }
    if let Some(w) = weights.as_mut().and_then(|w| w.get_mut(i)) {
        *w = 1.0;
    }
    Ok(NurbsCurve::new(c.knot_vector().clone(), points, weights)?)
}
