// Written for solidcorex. Apache-2.0.
//! A curve cut to a parameter range the way the pin cuts an edge's curves: ends snapped to
//! the domain's ends and to knots within a scaled zero, and end spans shorter than the zone
//! tolerance cleaned (nurbs slice 21).
//!
//! | solidcore at the pin (`nurbs::b_spline_curve_n_lib`) | here |
//! |---|---|
//! | `BSplineCurve::trim` (`Trim`), `trim_with_zone_tol`, `trim_with_zone_tol_impl` on a model curve (`dim` 3) | [`NurbsCurve::<3>::zone_trimmed`] |
//! | the same on a UV curve (`dim` 2) | [`NurbsCurve::<2>::zone_trimmed`] |
//! | `TrimMode::IntervalOnly` | [`NurbsCurve::<3>::zone_range`], [`NurbsCurve::<2>::zone_range`] |
//! | `TrimMode::Notify`, `TrimMode::Silent` (the same trim) | the trims |
//! | `trim_with_zone_tol_observed`, `TrimSourceOutcome` | [`ZoneTrimmed::exact`] |
//! | `knot_within_pole`, `short_end_span_is_pole`, `without_pole_end_spans`, `end_span_is_pole` | private, as named |
//! | `is_ncrv_degenerate` (`sm_IsNCrvDegenerate`) at the zone tolerance | private `point_sized` |
//! | `ZONE_TOL_3D / 10`, check test #15's pole tolerance | [`POLE_TOL`] |
//!
//! [`NurbsCurve::trimmed`] stays the exact cut: these trims add the pin's edge policy to it.
//! In order:
//!
//! 1. A range holding the domain within [`EFF_ZERO`] leaves the curve as it is.
//! 2. An end outside the domain within `100` scaled zeros of the domain's start (the low
//!    end) or end (the high end) is clamped to it; further out it is refused.
//! 3. Each end within `100` of its scaled zeros of a knot moves to the knot. If that leaves
//!    the ends within their summed scaled zeros of each other, the range is kept as given
//!    (and refused when shorter than [`EFF_ZERO`]).
//! 4. A rational model curve's end inside a knot span, within the zone tolerance mapped to
//!    the parameter of an interior knot bounding the span, where the piece between them is a
//!    pole (its control points within [`POLE_TOL`]), moves to that knot (the nearer such
//!    knot first), unless the whole curve is within the zone tolerance of a point. So the
//!    pieces of a split meet at one parameter and none keeps a pole span (#2090, #2424).
//! 5. Ends within their scaled zeros of the first and last knots leave the curve as it is.
//! 6. The curve is cut ([`NurbsCurve::trimmed`]). Where the curve has an interior knot and
//!    its first or last span after the cut is shorter in the parameter than the zone
//!    tolerance mapped there: a model curve loses its degenerate runs
//!    ([`NurbsCurve::degenerate_runs`], [`NurbsCurve::without_runs`]; the pin's
//!    `remove_degen_segs`), unless it is rational and neither end span is a pole (WR-575: a
//!    conic keeps its short span); a UV curve loses only end spans that are poles, run by
//!    run, never its last span (#2129, #21524).
//!
//! The zone tolerance mapped to the parameter at `t` is `zone / |C'(t)|`, or a hundredth of
//! the domain where the speed is below [`EFF_ZERO`] (the pin's `map_to_1d`).
//!
//! Deviations from the pin:
//! - The mapped tolerance is read at an end after it is clamped into the domain; the pin
//!   reads it first, and outside the domain its failed evaluation gives an unset derivative.
//! - Rational means weighted here; the pin reads a curve as rational by its first control
//!   point's weight, so a curve whose ends carry no weight and whose middle does is
//!   polynomial there (its `short_span_arc` test fixture).
//! - Degenerate runs are found with a certified length ([`NurbsCurve::degenerate_runs`],
//!   nurbs slice 10), and removed by mapping the pieces onto the parameters left, as slice
//!   10 removes them.
//! - A NaN in a pole test is no pole (the pin's `closer_than` passes a NaN coordinate).

use core::fmt;

use scx_num::consts::ZONE_DEFAULT;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::math::EFF_ZERO;
use scx_num::tol::ScaledZero;

use crate::length::LengthError;
use crate::{Approach, NurbsCurve, NurbsError, Result};

/// Check test #15's pole tolerance, a tenth of the default zone (the pin's
/// `ZONE_TOL_3D / 10`): an end span whose control points all lie within it of its first is
/// a pole.
pub const POLE_TOL: f64 = ZONE_DEFAULT / 10.0;

/// A curve cut by [`NurbsCurve::<3>::zone_trimmed`] or [`NurbsCurve::<2>::zone_trimmed`].
#[derive(Debug, Clone, PartialEq)]
pub struct ZoneTrimmed<const D: usize> {
    /// The curve.
    pub curve: NurbsCurve<D>,
    /// The range as the pin leaves its interval: the snapped ends, or the range given where
    /// the curve is left as it is.
    pub range: Extent1d,
    /// Whether the curve is the given curve over its domain, unchanged or exactly cut
    /// ([`NurbsCurve::trimmed`]); false where spans were removed (the pin's
    /// `TrimSourceOutcome` other than `Retained`).
    pub exact: bool,
}

/// Why a model curve is not zone trimmed.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum ZoneTrimError {
    /// A degenerate run's length has no bracket.
    Length(LengthError),
    /// The range or the cut is refused.
    Curve(NurbsError),
}

impl ZoneTrimError {
    /// The error's kind: the cause's own.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Length(e) => e.kind(),
            Self::Curve(e) => e.kind(),
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Length(e) => e.name(),
            Self::Curve(e) => e.name(),
        }
    }
}

impl fmt::Display for ZoneTrimError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Length(e) => write!(f, "a degenerate run's length has no bracket: {e}"),
            Self::Curve(e) => write!(f, "the trim is refused: {e}"),
        }
    }
}

impl std::error::Error for ZoneTrimError {}

impl From<NurbsError> for ZoneTrimError {
    fn from(e: NurbsError) -> Self {
        Self::Curve(e)
    }
}

impl From<LengthError> for ZoneTrimError {
    fn from(e: LengthError) -> Self {
        Self::Length(e)
    }
}

/// What the ends came to.
enum Plan {
    /// The curve is left as it is.
    Whole,
    /// The curve is cut to `[lo, hi]`.
    Cut(f64, f64),
}

/// What space a curve's points are in: the pin's `dim`.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Space {
    /// A model curve.
    Model,
    /// A curve in a surface's parameters.
    Uv,
}

impl NurbsCurve<3> {
    /// The model curve over `range` as the pin trims an edge's curve with the zone tolerance
    /// `zone` (module docs).
    ///
    /// # Errors
    ///
    /// [`ZoneTrimError::Curve`] with [`NurbsError::ParameterOutside`] for an end outside the
    /// domain past its snap, [`NurbsError::EmptyDomain`] for ends closer than [`EFF_ZERO`],
    /// [`NurbsError::ParameterNotFinite`], or those of the cut and of
    /// [`NurbsCurve::without_runs`]; [`ZoneTrimError::Length`] with those of
    /// [`NurbsCurve::degenerate_runs`].
    pub fn zone_trimmed(
        &self,
        range: Extent1d,
        zone: f64,
    ) -> core::result::Result<ZoneTrimmed<3>, ZoneTrimError> {
        let (lo, hi) = match self.plan(range, zone, Space::Model)? {
            Plan::Whole => return Ok(self.whole(range)),
            Plan::Cut(lo, hi) => (lo, hi),
        };
        let (cut, clean) = self.cut(lo, hi, zone, Space::Model)?;
        let range = interval(lo, hi)?;
        if !clean {
            return Ok(ZoneTrimmed {
                curve: cut,
                range,
                exact: true,
            });
        }
        let runs = cut.degenerate_runs(zone)?;
        Ok(match cut.without_runs(&runs, zone)? {
            Some(curve) => ZoneTrimmed {
                curve,
                range,
                exact: false,
            },
            None => ZoneTrimmed {
                curve: cut,
                range,
                exact: true,
            },
        })
    }

    /// The range [`NurbsCurve::<3>::zone_trimmed`] cuts to, without cutting (the pin's
    /// `TrimMode::IntervalOnly`).
    ///
    /// # Errors
    ///
    /// [`NurbsError::ParameterOutside`] for an end outside the domain past its snap;
    /// [`NurbsError::EmptyDomain`] for ends closer than [`EFF_ZERO`];
    /// [`NurbsError::ParameterNotFinite`]; those of a pole test's cut.
    pub fn zone_range(&self, range: Extent1d, zone: f64) -> Result<Extent1d> {
        match self.plan(range, zone, Space::Model)? {
            Plan::Whole => Ok(range),
            Plan::Cut(lo, hi) => interval(lo, hi),
        }
    }
}

impl NurbsCurve<2> {
    /// The curve in a surface's parameters over `range` as the pin trims an edge's UV curve
    /// with the zone tolerance `zone` (module docs): its short end spans are kept, but for
    /// those that are poles.
    ///
    /// # Errors
    ///
    /// As [`NurbsCurve::<3>::zone_range`]; those of the cut and of
    /// [`NurbsCurve::without_runs`].
    pub fn zone_trimmed(&self, range: Extent1d, zone: f64) -> Result<ZoneTrimmed<2>> {
        let (lo, hi) = match self.plan(range, zone, Space::Uv)? {
            Plan::Whole => return Ok(self.whole(range)),
            Plan::Cut(lo, hi) => (lo, hi),
        };
        let (cut, clean) = self.cut(lo, hi, zone, Space::Uv)?;
        let range = interval(lo, hi)?;
        if !clean {
            return Ok(ZoneTrimmed {
                curve: cut,
                range,
                exact: true,
            });
        }
        let (curve, exact) = cut.without_pole_end_spans(zone)?;
        Ok(ZoneTrimmed {
            curve,
            range,
            exact,
        })
    }

    /// The range [`NurbsCurve::<2>::zone_trimmed`] cuts to, without cutting.
    ///
    /// # Errors
    ///
    /// As [`NurbsCurve::<3>::zone_range`].
    pub fn zone_range(&self, range: Extent1d, zone: f64) -> Result<Extent1d> {
        match self.plan(range, zone, Space::Uv)? {
            Plan::Whole => Ok(range),
            Plan::Cut(lo, hi) => interval(lo, hi),
        }
    }
}

impl<const D: usize> NurbsCurve<D> {
    /// The curve left as it is.
    fn whole(&self, range: Extent1d) -> ZoneTrimmed<D> {
        ZoneTrimmed {
            curve: self.clone(),
            range,
            exact: true,
        }
    }

    /// Steps 1 to 5 of the module docs.
    fn plan(&self, range: Extent1d, zone: f64, space: Space) -> Result<Plan> {
        let domain = self.domain();
        if domain.is_contained_by(&range, EFF_ZERO) {
            return Ok(Plan::Whole);
        }
        let (mut lo, mut hi) = (range.min(), range.max());
        for end in [lo, hi] {
            if !end.is_finite() {
                return Err(NurbsError::ParameterNotFinite { parameter: end });
            }
        }
        let (zero_lo, zero_hi) = (100.0 * lo.scaled_zero(), 100.0 * hi.scaled_zero());
        let outside = |parameter: f64| NurbsError::ParameterOutside {
            parameter,
            domain: [domain.min(), domain.max()],
        };
        if !domain.contains_value(lo, 0.0) {
            if (domain.min() - lo).abs() < zero_lo {
                lo = lo.clamp(domain.min(), domain.max());
            } else {
                return Err(outside(lo));
            }
        }
        if !domain.contains_value(hi, 0.0) {
            if (domain.max() - hi).abs() < zero_hi {
                hi = hi.clamp(domain.min(), domain.max());
            } else {
                return Err(outside(hi));
            }
        }
        let knots: Vec<f64> = self.knot_vector().breakpoints().map(|(k, _)| k).collect();
        for &k in &knots {
            if (k - lo).abs() < zero_lo {
                lo = k;
            }
            if (k - hi).abs() < zero_hi {
                hi = k;
                break;
            }
            if k > hi + zero_hi {
                break;
            }
        }
        if (lo - hi).abs() < zero_lo + zero_hi {
            (lo, hi) = (range.min(), range.max());
            if hi - lo < EFF_ZERO {
                return Err(NurbsError::EmptyDomain { at: lo });
            }
        }
        if space == Space::Model && self.weights().is_some() {
            let at_lo = self.knot_within_pole(&knots, lo, self.zone_1d(zone, lo), zone)?;
            let at_hi = self.knot_within_pole(&knots, hi, self.zone_1d(zone, hi), zone)?;
            if at_hi - at_lo > zero_lo + zero_hi {
                (lo, hi) = (at_lo, at_hi);
            }
        }
        let (Some(&first), Some(&last)) = (knots.first(), knots.last()) else {
            return Ok(Plan::Whole);
        };
        if (lo - first).abs() < zero_lo && (hi - last).abs() < zero_hi {
            return Ok(Plan::Whole);
        }
        if hi <= lo {
            return Err(NurbsError::EmptyDomain { at: lo });
        }
        Ok(Plan::Cut(lo, hi))
    }

    /// Step 6's cut: the curve over `[lo, hi]`, and whether its end spans are to be cleaned.
    fn cut(&self, lo: f64, hi: f64, zone: f64, space: Space) -> Result<(Self, bool)> {
        let cut = self.trimmed(interval(lo, hi)?)?;
        let p = cut.degree();
        let knots = cut.knots();
        let at = |i: usize| knots.get(i).copied().unwrap_or(f64::NAN);
        let last = knots.len().saturating_sub(1);
        let head = at(p + 1) - at(0);
        let tail = at(last) - at(last.saturating_sub(p + 1));
        let interior = self.knot_vector().breakpoints().nth(2).is_some();
        let short_head = interior && head < self.zone_1d(zone, lo);
        let short_tail = interior && tail < self.zone_1d(zone, hi);
        let pole_end = cut.short_end_span_is_pole(short_head, short_tail);
        let keeps_rational = space == Space::Model
            && self.weights().is_some()
            && cut.weights().is_some()
            && !pole_end;
        let cleans = space == Space::Model || pole_end;
        Ok((cut, cleans && !keeps_rational && (short_head || short_tail)))
    }

    /// `zone` mapped to the parameter at `t` (module docs).
    fn zone_1d(&self, zone: f64, t: f64) -> f64 {
        let speed = self
            .derivs::<2>(t, Approach::Above)
            .map_or(f64::NAN, |[_, d]| {
                d.iter().map(|x| x * x).sum::<f64>().sqrt()
            });
        if speed < EFF_ZERO {
            (self.domain().length() / 100.0).abs()
        } else {
            (zone / speed).abs()
        }
    }

    /// Where a trim at `t` ends (step 4, the pin's `knot_within_pole`): at an interior knot
    /// bounding the span of `knots` (distinct) that holds `t`, within `zone_1d` of `t`, whose
    /// piece to `t` is a pole, the nearer first (the lower on a tie); else at `t`, and at `t`
    /// on a curve within `zone` of a point.
    fn knot_within_pole(&self, knots: &[f64], t: f64, zone_1d: f64, zone: f64) -> Result<f64> {
        let Some(hi_at) = knots.iter().position(|&k| k > t) else {
            return Ok(t);
        };
        let Some(lo_at) = hi_at.checked_sub(1) else {
            return Ok(t);
        };
        let (Some(&lo), Some(&hi)) = (knots.get(lo_at), knots.get(hi_at)) else {
            return Ok(t);
        };
        if lo >= t {
            return Ok(t);
        }
        let last_at = knots.len().saturating_sub(1);
        let lo_end = (lo_at > 0).then_some(lo);
        let hi_end = (hi_at < last_at).then_some(hi);
        let candidates = if hi - t < t - lo {
            [hi_end, lo_end]
        } else {
            [lo_end, hi_end]
        };
        for knot in candidates.into_iter().flatten() {
            if (knot - t).abs() < zone_1d {
                let piece = self.trimmed(interval(knot.min(t), knot.max(t))?)?;
                if piece.span_is_pole(0) {
                    return Ok(if self.point_sized(zone) { t } else { knot });
                }
            }
        }
        Ok(t)
    }

    /// Whether the first span (`head`) or the last (`tail`) is a pole (the pin's
    /// `short_end_span_is_pole`).
    fn short_end_span_is_pole(&self, head: bool, tail: bool) -> bool {
        let (n, p) = (self.points().len(), self.degree());
        (head && self.span_is_pole(0)) || (tail && n > p && self.span_is_pole(n - 1 - p))
    }

    /// Whether the `p + 1` control points from `first` all lie within [`POLE_TOL`] of the
    /// first (the pin's `end_span_is_pole`); false past the control points.
    fn span_is_pole(&self, first: usize) -> bool {
        let pts = self.points();
        let Some(a) = pts.get(first) else {
            return false;
        };
        (1..=self.degree()).all(|j| {
            pts.get(first + j).is_some_and(|b| {
                a.iter()
                    .zip(b)
                    .map(|(x, y)| (x - y) * (x - y))
                    .sum::<f64>()
                    .sqrt()
                    <= POLE_TOL
            })
        })
    }

    /// Whether the control points' box has no side longer than `zone` (or the box's scaled
    /// zero, if larger): the pin's `is_ncrv_degenerate`.
    fn point_sized(&self, zone: f64) -> bool {
        let pts = self.points();
        let mut sides = [0.0_f64; D];
        let mut size = 0.0_f64;
        for (i, side) in sides.iter_mut().enumerate() {
            let (mut min, mut max) = (f64::INFINITY, f64::NEG_INFINITY);
            for q in pts {
                let x = q.get(i).copied().unwrap_or(f64::NAN);
                min = min.min(x);
                max = max.max(x);
            }
            *side = max - min;
            size = size.max(min.abs()).max(max.abs());
        }
        let tol = zone.max(EFF_ZERO * (1.0 + size));
        sides.iter().all(|&s| s <= tol)
    }

    /// The curve without its end spans that are poles, run by run, never its last span (the
    /// pin's `without_pole_end_spans`), and whether nothing was removed.
    fn without_pole_end_spans(&self, zone: f64) -> Result<(Self, bool)> {
        let bounds: Vec<f64> = self.knot_vector().breakpoints().map(|(k, _)| k).collect();
        let (Some(&start), Some(&end)) = (bounds.first(), bounds.last()) else {
            return Ok((self.clone(), true));
        };
        let (mut lo, mut hi) = (0, bounds.len().saturating_sub(1));
        let mut kept = self.clone();
        let mut exact = true;
        loop {
            let head = hi.saturating_sub(lo) > 1 && kept.short_end_span_is_pole(true, false);
            let tail = hi.saturating_sub(lo) > 1 + usize::from(head)
                && kept.short_end_span_is_pole(false, true);
            if !head && !tail {
                break;
            }
            lo += usize::from(head);
            hi = hi.saturating_sub(usize::from(tail));
            let mut runs = Vec::new();
            if let Some(&a) = bounds.get(lo).filter(|_| lo > 0) {
                runs.push([start, a]);
            }
            if let Some(&b) = bounds.get(hi).filter(|_| hi + 1 < bounds.len()) {
                runs.push([b, end]);
            }
            match self.without_runs(&runs, zone)? {
                Some(c) => {
                    kept = c;
                    exact = false;
                }
                None => break,
            }
        }
        Ok((kept, exact))
    }
}

/// `[lo, hi]`, refused where it is empty or not ordered.
fn interval(lo: f64, hi: f64) -> Result<Extent1d> {
    Extent1d::new(lo, hi).ok_or(NurbsError::EmptyDomain { at: lo })
}
