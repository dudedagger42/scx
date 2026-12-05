// Written for solidcorex. Apache-2.0.
//! Degenerate runs of a curve: the parameter ranges whose image is no longer than a
//! tolerance, found with a certified length, and the curve without them (nurbs slice 10).
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `Curve::degen_segs` (`N_CrvGetDegenSegs`) | [`NurbsCurve::degenerate_runs`] |
//! | `Curve::remove_segs` (the removal step of `N_CrvRemoveDegenSegs`, #21524) | [`NurbsCurve::without_runs`] |
//! | `Curve::remove_degen_segs` (`N_CrvRemoveDegenSegs`) | [`NurbsCurve::degenerate_runs`] then [`NurbsCurve::without_runs`] |
//!
//! A run collapses to one parameter: an interior run `[a, b]` to its middle `s`, a run at
//! the start to the start, one at the end to the end. The pieces kept between runs are
//! trimmed ([`NurbsCurve::trimmed`]), each mapped linearly onto the parameters between the
//! collapsed runs either side, and joined end to end ([`NurbsCurve::joined`]): the ends that
//! meet at a run are replaced by their midpoint, so the curve moves by at most half the run's
//! chord there, and only near it. The domain is kept.
//!
//! Deviations from the pin:
//! - A span's length is a certified upper bound ([`NurbsCurve::length_bracket`], as wide as
//!   the tolerance, the accuracy the pin asks of its arc length): a run reported is no longer
//!   than the tolerance. The pin's estimate within the tolerance can report a span up to
//!   twice as long, or miss one at the limit. Its extra check of a single-span curve (the
//!   polyline through the span's middle within the tolerance) is implied by the bound and not
//!   repeated. Consecutive degenerate spans form one run while their bounds sum within the
//!   tolerance, as the pin's; a span of length zero continues a run too (the pin starts a new
//!   entry after one, which its removal then merges with the last).
//! - The removal works on pieces, not in place. The pin first squeezes each run to
//!   `5e-5` of the domain around its middle (or at the end), shifting every other knot
//!   linearly, then cuts the squeezed stretch out and makes the point at its middle the
//!   joint; here the run is one parameter and the pieces either side are mapped onto the
//!   parameters that are left, with no stretch of a fixed size. The joint is the midpoint of
//!   the pieces' ends rather than the curve's point at the run's middle; both are within the
//!   run's length of the curve. A run at an end keeps the curve's end control point there, as
//!   the pin's does, so the curve still starts and ends where it did.
//! - Runs need not start and end at knots (a trim splits anywhere), and the ends a run joins
//!   must be within `gap` of each other ([`NurbsError::EndsApart`]); the pin takes runs from
//!   knot to knot and does not check them.
//! - Runs that cover the whole domain, as one run or several, leave the curve with its interior
//!   knots removed within `gap`, each removal certified ([`NurbsCurve::remove_knot`], the
//!   bounds summed); the pin does that for several runs and leaves the curve as it is for
//!   one.

use scx_num::extent1d::Extent1d;

use crate::length::LengthError;
use crate::{NurbsCurve, NurbsError, Result};

impl<const D: usize> NurbsCurve<D> {
    /// The curve without the parameter ranges `runs` (module docs), on the same domain;
    /// `None` where there is nothing to remove: no runs, or a curve of one span.
    ///
    /// `runs` are `[a, b]` with `a < b` inside the domain, in order and not overlapping;
    /// runs that touch are one run. The ends of the pieces a run joins must lie within `gap`
    /// of each other. Runs covering the whole domain give the curve with as many interior
    /// knots removed as stay within `gap` of it, certified.
    ///
    /// # Errors
    ///
    /// [`NurbsError::Tolerance`] for a `gap` that is negative or not finite;
    /// [`NurbsError::ParameterNotFinite`]; [`NurbsError::ParameterOutside`] for a run outside
    /// the domain, one with `b <= a` (`b` outside `(a, high]`), or one that starts before the
    /// last ended; [`NurbsError::EndsApart`]; those of the trims and joins.
    pub fn without_runs(&self, runs: &[[f64; 2]], gap: f64) -> Result<Option<Self>> {
        if !(gap.is_finite() && gap >= 0.0) {
            return Err(NurbsError::Tolerance { value: gap });
        }
        let (lo, hi) = self.knot_vector().ends();
        let runs = merged(runs, lo, hi)?;
        if runs.is_empty() || self.knot_vector().span_count() <= 1 {
            return Ok(None);
        }
        if runs == [[lo, hi]] {
            return self.without_interior_knots(gap).map(Some);
        }
        // Where each run collapses to.
        let collapse = |[a, b]: [f64; 2]| {
            if a == lo {
                lo
            } else if b == hi {
                hi
            } else {
                0.5 * a + 0.5 * b
            }
        };
        let mut joined: Option<Self> = None;
        let mut from = (lo, lo);
        for i in 0..=runs.len() {
            let to = match runs.get(i) {
                Some(&run) => (run[0], collapse(run)),
                None => (hi, hi),
            };
            if from.0 < to.0 {
                let range =
                    Extent1d::new(from.0, to.0).ok_or(NurbsError::EmptyDomain { at: to.0 })?;
                let piece = self.trimmed(range)?;
                let piece = crate::compatible::map_domain(&piece, from.1, to.1)?.into_owned();
                joined = Some(match joined {
                    None => piece,
                    Some(left) => left.joined(&piece, gap)?,
                });
            }
            if let Some(&run) = runs.get(i) {
                from = (run[1], collapse(run));
            }
        }
        let at_start = runs.first().is_some_and(|r| r[0] == lo);
        let at_end = runs.last().is_some_and(|r| r[1] == hi);
        match joined {
            Some(c) if at_start || at_end => self.with_ends_of(&c, at_start, at_end).map(Some),
            other => Ok(other),
        }
    }

    /// `c` with its first control point (`start`) and its last (`end`) those of this curve,
    /// weights included: the pin's removal of a run at an end keeps the curve's end control
    /// point, so the curve still ends where it did.
    fn with_ends_of(&self, c: &Self, start: bool, end: bool) -> Result<Self> {
        let mut points = c.points().to_vec();
        let mut weights = c.weights().map(<[f64]>::to_vec);
        let last = |n: usize| n.saturating_sub(1);
        let ends = [
            (start, 0, 0),
            (end, last(points.len()), last(self.points().len())),
        ];
        for (i, j) in ends.into_iter().filter(|e| e.0).map(|(_, i, j)| (i, j)) {
            if let (Some(q), Some(&p)) = (points.get_mut(i), self.points().get(j)) {
                *q = p;
            }
            if let (Some(w), Some(&v)) = (
                weights.as_mut().and_then(|w| w.get_mut(i)),
                self.weights().and_then(|w| w.get(j)),
            ) {
                *w = v;
            }
        }
        Self::new(c.knot_vector().clone(), points, weights)
    }

    /// The curve with each interior knot removed as far as the removals stay within `gap`
    /// of it, the certified bounds summed.
    fn without_interior_knots(&self, gap: f64) -> Result<Self> {
        let (lo, hi) = self.knot_vector().ends();
        let interior: Vec<(f64, usize)> = self
            .knot_vector()
            .breakpoints()
            .filter(|&(k, _)| lo < k && k < hi)
            .collect();
        let mut curve = self.clone();
        let mut spent = 0.0;
        for (k, m) in interior {
            let removal = curve.remove_knot(k, m, (gap - spent).max(0.0))?;
            spent += removal.bound;
            curve = removal.curve;
        }
        Ok(curve)
    }
}

impl NurbsCurve<3> {
    /// The runs of knot spans whose length is at most `tolerance`, certified (module docs):
    /// each `[a, b]` from knot to knot, consecutive degenerate spans one run while their
    /// length bounds sum within `tolerance`, in order. Empty when there are none.
    ///
    /// # Errors
    ///
    /// [`LengthError::Width`] for a `tolerance` that is negative or not finite; those of
    /// [`NurbsCurve::length_bracket`].
    pub fn degenerate_runs(
        &self,
        tolerance: f64,
    ) -> core::result::Result<Vec<[f64; 2]>, LengthError> {
        if !(tolerance.is_finite() && tolerance >= 0.0) {
            return Err(LengthError::Width { width: tolerance });
        }
        let (lo, hi) = self.knot_vector().ends();
        let breaks: Vec<f64> = self.knot_vector().breakpoints().map(|(k, _)| k).collect();
        let mut runs: Vec<[f64; 2]> = Vec::new();
        // The summed bounds of the run that ends at the last span, if it was degenerate.
        let mut length: Option<f64> = None;
        for pair in breaks.windows(2) {
            let &[u0, u1] = pair else { continue };
            if !(lo <= u0 && u1 <= hi) {
                continue;
            }
            let Some(span) = Extent1d::new(u0, u1) else {
                continue;
            };
            let upper = self.span_length_at_most(span, tolerance)?;
            let Some(d) = upper else {
                length = None;
                continue;
            };
            let continues = match (length, runs.last()) {
                (Some(sum), Some(last)) => last[1] == u0 && sum + d <= tolerance,
                _ => false,
            };
            match runs.last_mut() {
                Some(last) if continues => {
                    last[1] = u1;
                    length = length.map(|sum| sum + d);
                }
                _ => {
                    runs.push([u0, u1]);
                    length = Some(d);
                }
            }
        }
        Ok(runs)
    }

    /// A certified upper bound on the span's length when it is at most `tolerance`, else
    /// `None`. The chord, a lower bound, rules a span out first.
    fn span_length_at_most(
        &self,
        span: Extent1d,
        tolerance: f64,
    ) -> core::result::Result<Option<f64>, LengthError> {
        let (a, b) = (span.min(), span.max());
        let point = |u| {
            self.point(u, crate::Approach::Below)
                .map_err(|_| LengthError::Span { at: u })
        };
        let (pa, pb) = (point(a)?, point(b)?);
        let chord = pa
            .iter()
            .zip(&pb)
            .map(|(x, y)| (x - y) * (x - y))
            .sum::<f64>()
            .sqrt();
        if chord > tolerance {
            return Ok(None);
        }
        let upper = self.length_bracket(span, tolerance)?.upper;
        Ok((upper <= tolerance).then_some(upper))
    }
}

/// `runs` checked and with touching runs merged.
fn merged(runs: &[[f64; 2]], lo: f64, hi: f64) -> Result<Vec<[f64; 2]>> {
    let mut out: Vec<[f64; 2]> = Vec::with_capacity(runs.len());
    let mut last = lo;
    for &[a, b] in runs {
        for u in [a, b] {
            if !u.is_finite() {
                return Err(NurbsError::ParameterNotFinite { parameter: u });
            }
        }
        if !(last <= a && a < hi) {
            return Err(NurbsError::ParameterOutside {
                parameter: a,
                domain: [last, hi],
            });
        }
        if !(a < b && b <= hi) {
            return Err(NurbsError::ParameterOutside {
                parameter: b,
                domain: [a, hi],
            });
        }
        match out.last_mut() {
            Some(prev) if prev[1] == a => prev[1] = b,
            _ => out.push([a, b]),
        }
        last = b;
    }
    Ok(out)
}
