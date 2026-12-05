// Written for solidcorex. Apache-2.0.
//! A curve made longer while keeping its control points' proportions: the same knots and
//! count, with the control polygon stretched along itself from the far end (research 88
//! PT45). It is ported from the pin's `nurbs/crv_proportion.rs`, which has no upstream.
//!
//! **The stretch.** To lengthen a curve at one end by `dist`, the control polygon is read
//! from the other end, which stays pinned. Each control point `i` has its cumulative chord
//! `s_i` (`s_0 = 0`, `S` the polygon's length). The polygon is continued past the moving
//! end along that end's last leg, then stretched to `S + d`: point `i` goes to the point
//! at `s_i (S + d) / S` along the continued polygon. Each point keeps its share of the
//! polygon, the pinned end stays, and the moving end goes out along its leg by `d`. The
//! weights stay.
//!
//! **The search.** `d` is found so that the curve's arc length grows by `dist`. The length
//! is continuous in `d`, equals the curve's own length at `d = 0`, and grows without bound.
//! It is not monotone: where the polygon turns back, points slide round the turn. So a
//! root lies inside any bracket that is short at its low end and not short at its high
//! end. The high end is found by doubling from `dist` (at most [`MAX_DOUBLINGS`] times),
//! then the root by regula falsi with the Illinois step (at most [`MAX_STEPS`]).
//!
//! **The lengths** are certified brackets ([`NurbsCurve::length_bracket`], the pin's
//! `length_bound`), taken to a quarter of the acceptance margin, and the search steers on
//! their middles. The result is accepted only when the brackets of the curve and the
//! result differ by `dist` to within [`ACCEPT_TOL`]` dist`. Otherwise it is refused
//! ([`ProportionError::LengthNotMet`]), so it never returns a curve short of the length or
//! past it.
//!
//! Deviations from the pin: the pin enclosed the lengths with its own Bezier pieces, a
//! second implementation of the length bracket; here they are the one bracket, and so an
//! unclamped curve is no longer refused.

use core::fmt;

use scx_num::certified::gamma;
use scx_num::error::ErrorKind;
use scx_num::vector3d::Vec3;

use crate::length::LengthError;
use crate::{NurbsCurve, NurbsError};

/// The most regula falsi steps.
pub const MAX_STEPS: usize = 60;

/// The most doublings of the bracket's high end.
pub const MAX_DOUBLINGS: usize = 64;

/// The relative acceptance margin on the growth: within `ACCEPT_TOL dist` of `dist`.
pub const ACCEPT_TOL: f64 = 1e-7;

/// Which end of a curve moves.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum CurveEnd {
    /// The start: the end at the domain's low end.
    Start,
    /// The end: the end at the domain's high end.
    End,
}

/// Why a curve is not extended keeping its proportions.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum ProportionError {
    /// The length asked for is not finite and above zero.
    Distance {
        /// The length.
        dist: f64,
    },
    /// The curve has fewer than two control points.
    TooFewPoints,
    /// The control polygon has no length, or is past the floating range.
    NoLength,
    /// Every leg of the polygon behind the moving end has no length.
    NoEndLeg,
    /// The growth is not proved within the margin of the length asked for.
    LengthNotMet,
    /// A NURBS cause from building a curve.
    Nurbs(NurbsError),
    /// A cause from bracketing a length.
    Length(LengthError),
}

impl ProportionError {
    /// The error's kind: [`ErrorKind::Refused`], or a NURBS cause's own.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Nurbs(e) => e.kind(),
            Self::Length(e) => e.kind(),
            _ => ErrorKind::Refused,
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Distance { .. } => "proportion_distance",
            Self::TooFewPoints => "proportion_too_few_points",
            Self::NoLength => "proportion_no_length",
            Self::NoEndLeg => "proportion_no_end_leg",
            Self::LengthNotMet => "proportion_length_not_met",
            Self::Nurbs(e) => e.name(),
            Self::Length(e) => e.name(),
        }
    }
}

impl fmt::Display for ProportionError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Distance { dist } => write!(f, "a length of {dist} is not finite and positive"),
            Self::TooFewPoints => f.write_str("a curve of fewer than two control points"),
            Self::NoLength => f.write_str("a control polygon of no length"),
            Self::NoEndLeg => f.write_str("no leg of some length behind the moving end"),
            Self::LengthNotMet => f.write_str("the length asked for is not met"),
            Self::Nurbs(e) => e.fmt(f),
            Self::Length(e) => e.fmt(f),
        }
    }
}

impl std::error::Error for ProportionError {}

impl From<LengthError> for ProportionError {
    fn from(e: LengthError) -> Self {
        Self::Length(e)
    }
}

impl From<NurbsError> for ProportionError {
    fn from(e: NurbsError) -> Self {
        Self::Nurbs(e)
    }
}

/// Each pair of neighbours `(v[i], v[i + 1])`.
fn legs<T: Copy>(v: &[T]) -> impl Iterator<Item = (T, T)> + '_ {
    v.iter().copied().zip(v.iter().copied().skip(1))
}

fn vec3(p: [f64; 3]) -> Vec3 {
    Vec3::new(p[0], p[1], p[2])
}

/// A control polygon read from its pinned end: the points, their cumulative chord, and
/// the unit direction of the last leg of some length.
struct Polygon {
    points: Vec<Vec3>,
    chord: Vec<f64>,
    out: Vec3,
}

impl Polygon {
    fn of(points: Vec<Vec3>) -> Result<Self, ProportionError> {
        let mut chord = Vec::with_capacity(points.len());
        let mut s = 0.0;
        chord.push(0.0);
        for (a, b) in legs(&points) {
            s += (b - a).length();
            chord.push(s);
        }
        if !(s > 0.0 && s.is_finite()) {
            return Err(ProportionError::NoLength);
        }
        // the last leg of some length, from the moving end back
        let out = points
            .iter()
            .zip(points.iter().skip(1))
            .rev()
            .find_map(|(&a, &b)| (b - a).normalized())
            .ok_or(ProportionError::NoEndLeg)?
            .as_vec();
        Ok(Self { points, chord, out })
    }

    fn length(&self) -> f64 {
        self.chord.last().copied().unwrap_or(0.0)
    }

    /// The point `t` along the polygon, continued past its end along the last leg.
    fn at(&self, t: f64) -> Vec3 {
        let (Some(&last), Some(&end)) = (self.points.last(), self.chord.last()) else {
            return Vec3::ZERO;
        };
        if t >= end {
            return last + self.out * (t - end);
        }
        for ((s0, s1), (a, b)) in legs(&self.chord).zip(legs(&self.points)) {
            if t <= s1 {
                let span = s1 - s0;
                return if span > 0.0 {
                    a + (b - a) * ((t - s0) / span)
                } else {
                    a
                };
            }
        }
        last
    }

    /// The points stretched to the length `S + d`.
    fn stretched(&self, d: f64) -> Vec<Vec3> {
        let scale = (self.length() + d) / self.length();
        self.chord.iter().map(|s| self.at(s * scale)).collect()
    }
}

impl NurbsCurve<3> {
    /// This curve lengthened at `end` by the arc length `dist`, keeping its knots, weights
    /// and each control point's share of the polygon (module docs). Returns the curve and
    /// the middle of its length enclosure.
    ///
    /// # Errors
    ///
    /// [`ProportionError::Distance`] for a length not finite and above zero;
    /// [`ProportionError::TooFewPoints`], [`ProportionError::NoLength`] and
    /// [`ProportionError::NoEndLeg`] for a polygon that cannot stretch;
    /// [`ProportionError::Length`] for a length with no bracket; and
    /// [`ProportionError::LengthNotMet`] when the growth is not proved within the margin.
    pub fn extend_keeping_proportion(
        &self,
        dist: f64,
        end: CurveEnd,
    ) -> Result<(Self, f64), ProportionError> {
        if !(dist.is_finite() && dist > 0.0) {
            return Err(ProportionError::Distance { dist });
        }
        if self.points().len() < 2 {
            return Err(ProportionError::TooFewPoints);
        }
        let weights = self.weights().map(<[f64]>::to_vec);
        let mut points: Vec<Vec3> = self.points().iter().map(|&p| vec3(p)).collect();
        if end == CurveEnd::Start {
            points.reverse();
        }
        let polygon = Polygon::of(points)?;
        // Accepted on the certified growth only, within `ACCEPT_TOL dist` of `dist`. The
        // lengths are enclosed to a quarter of that margin, and the search stops within a
        // tenth of it, so the certified growth is within `0.1 + 0.25` of the margin.
        let margin = ACCEPT_TOL * dist;
        let width = 0.25 * margin;
        let enclose = |c: &Self| -> Result<(f64, f64), ProportionError> {
            let b = c.length_bracket(c.domain(), width)?;
            if b.short.is_some() {
                return Err(ProportionError::LengthNotMet);
            }
            Ok((b.lower, b.upper))
        };
        let make = |d: f64| -> Result<Self, ProportionError> {
            let mut moved = polygon.stretched(d);
            if end == CurveEnd::Start {
                moved.reverse();
            }
            let pts = moved.into_iter().map(|v| [v.x, v.y, v.z]).collect();
            Ok(Self::new(self.knot_vector().clone(), pts, weights.clone())?)
        };
        let old = enclose(self)?;
        let target = 0.5 * (old.0 + old.1) + dist;
        if !target.is_finite() {
            return Err(ProportionError::LengthNotMet);
        }
        // the shortfall from the length asked, at the enclosure's middle, with the
        // enclosure it was measured on
        let shortfall = |d: f64| -> Result<(f64, (f64, f64)), ProportionError> {
            let e = enclose(&make(d)?)?;
            Ok((0.5 * (e.0 + e.1) - target, e))
        };
        // the bracket: short at d_lo (the curve itself), not short at d_hi
        let (mut d_lo, mut g_lo) = (0.0_f64, -dist);
        let mut d_hi = dist;
        let (mut g_hi, mut e_hi) = shortfall(d_hi)?;
        let mut doublings = 0;
        loop {
            if !g_hi.is_finite() {
                return Err(ProportionError::LengthNotMet);
            }
            if g_hi >= 0.0 {
                break;
            }
            if doublings >= MAX_DOUBLINGS {
                return Err(ProportionError::LengthNotMet);
            }
            (d_lo, g_lo) = (d_hi, g_hi);
            d_hi *= 2.0;
            if !d_hi.is_finite() {
                return Err(ProportionError::LengthNotMet);
            }
            (g_hi, e_hi) = shortfall(d_hi)?;
            doublings += 1;
        }
        // regula falsi with the Illinois step, keeping the bracket, to a tenth of the margin
        let stop = 0.1 * margin;
        let (mut best_d, mut best_g, mut best_e) = if g_hi.abs() < g_lo.abs() {
            (d_hi, g_hi, Some(e_hi))
        } else {
            (d_lo, g_lo, None)
        };
        let mut side = 0_i8;
        for _ in 0..MAX_STEPS {
            if best_g.abs() <= stop {
                break;
            }
            let d = (d_lo * g_hi - d_hi * g_lo) / (g_hi - g_lo);
            let d = if d.is_finite() && d > d_lo && d < d_hi {
                d
            } else {
                0.5 * (d_lo + d_hi)
            };
            if !(d > d_lo && d < d_hi) {
                break;
            }
            let (g, e) = shortfall(d)?;
            if !g.is_finite() {
                return Err(ProportionError::LengthNotMet);
            }
            if g.abs() < best_g.abs() {
                (best_d, best_g, best_e) = (d, g, Some(e));
            }
            if g < 0.0 {
                (d_lo, g_lo) = (d, g);
                if side == -1 {
                    g_hi *= 0.5;
                }
                side = -1;
            } else {
                (d_hi, g_hi) = (d, g);
                if side == 1 {
                    g_lo *= 0.5;
                }
                side = 1;
            }
        }
        // the curve itself (no growth) is never accepted
        let Some(new) = best_e else {
            return Err(ProportionError::LengthNotMet);
        };
        let grew = (new.0 - old.1, new.1 - old.0);
        // the differences' rounding, outward
        let pad = gamma(2) * (new.1 + old.1);
        if grew.0 - pad >= dist - margin && grew.1 + pad <= dist + margin {
            Ok((make(best_d)?, target + best_g))
        } else {
            Err(ProportionError::LengthNotMet)
        }
    }
}
