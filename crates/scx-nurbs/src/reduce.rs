// Written for solidcorex. Apache-2.0.
//! Degree reduction of a curve within a certified bound (nurbs slice 9).
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `bezier::reduce_degree` (`N_BezReduceDegree`), `degree_reduce_coefs`, `reduce_mid` | [`bezier::reduce`](crate::bezier::reduce) |
//! | `Curve::reduce_degree_once` (`N_CrvReduceDegreeOnce`, A5.11) | [`NurbsCurve::reduce_degree_once`] |
//! | `Curve::reduce_degree` (`N_CrvReduceDegree`) | [`NurbsCurve::reduce_degree`] |
//! | `DegreeReduction` | [`DegreeReduction`] (`None` for the pin's `curve: None`) |
//!
//! The candidate is A5.11's: each Bezier piece of the curve is reduced by one degree
//! ([`bezier::reduce`](crate::bezier::reduce)), and between neighbouring pieces the knot is
//! removed down to one copy less than the curve had there, so the reduced curve is as smooth
//! at every knot as the curve was (`C^(p - m)` at a knot of multiplicity `m`, the same order at
//! degree `p - 1` and multiplicity `m - 1`); a knot of multiplicity 1 goes. A rational curve is
//! reduced on its homogeneous points.
//!
//! Deviations from the pin:
//! - The tolerance test is a certificate. A5.11 accumulates, per knot span, the Bezier
//!   reduction's error estimate and the knot removals' estimates (basis maxima found
//!   numerically; for a rational curve the tolerance scaled by `w_min / (1 + |P|_max)`); here
//!   the candidate is compared with the curve by
//!   [`deviation::distance`](crate::deviation::distance), a bound on `|C(t) - C'(t)|` over
//!   the whole domain with every rounding counted, rational curves included, and kept only
//!   when that bound is within the tolerance. A reduction the estimate let past a tolerance
//!   is refused, and one it overestimated is kept.
//! - The knots are removed as [`NurbsCurve::remove_knot`] removes them (A5.8's forward and backward
//!   solves with the middle equation dropped); A5.11 averages the two solutions of the middle
//!   point instead. Both give the same curve when the removal is exact.
//! - [`NurbsCurve::reduce_degree`] certifies each further reduction against the curve it
//!   started from with the whole tolerance; the pin passes what is left of the tolerance
//!   after the estimates so far (`tol - ctol`), a sum that only bounds the error when each
//!   estimate does.
//! - A candidate whose weights are not positive, or whose distance cannot be bounded, is not
//!   kept (`None`), as a candidate past the tolerance; the pin refuses weights outside
//!   `[WEIGHT_MIN, WEIGHT_MAX]` during the removal the same way.
//! - An unclamped curve is [`NurbsError::Unclamped`] (the pin reads its Bezier pieces from the
//!   first `p + 1` points as if it were clamped).

use crate::bezier::reduce_points;
use crate::curve::{MISSING_POINT, split_weights};
use crate::deviation;
use crate::point::{Control, Weighted};
use crate::removal::Removal;
use crate::{KnotVector, NurbsCurve, NurbsError, Result};

/// A curve of lower degree and a certified `bound` on how far it is from the curve it came
/// from at any parameter ([`NurbsCurve::reduce_degree_once`], [`NurbsCurve::reduce_degree`]).
#[derive(Debug, Clone, PartialEq)]
pub struct DegreeReduction<const D: usize> {
    /// The reduced curve, on the same domain.
    pub curve: NurbsCurve<D>,
    /// A bound `d >= |C(t) - curve(t)|` at every parameter `t` of the domain, every rounding
    /// counted ([`deviation::distance`]); `0` when the degree was not lowered.
    pub bound: f64,
}

impl<const D: usize> NurbsCurve<D> {
    /// The curve with its degree lowered by one, when the reduced curve (module docs) is
    /// within `tolerance` of this one at every parameter, certified; `None` when it is not,
    /// when it cannot be built or bounded, or when the degree is 1.
    ///
    /// A curve of degree `p - 1` raised to degree `p` ([`NurbsCurve::elevate`]) comes back
    /// within rounding.
    ///
    /// # Errors
    ///
    /// [`NurbsError::Tolerance`] for a `tolerance` that is negative or not finite;
    /// [`NurbsError::Unclamped`].
    pub fn reduce_degree_once(&self, tolerance: f64) -> Result<Option<DegreeReduction<D>>> {
        self.reduce_degree_once_against(self, tolerance)
    }

    /// The curve with its degree lowered as far as it goes within `tolerance` of this one,
    /// each step by [`NurbsCurve::reduce_degree_once`] and each certified against this curve:
    /// the last reduction within `tolerance`, or this curve (bound `0`) when even the first
    /// is not.
    ///
    /// # Errors
    ///
    /// As [`NurbsCurve::reduce_degree_once`].
    pub fn reduce_degree(&self, tolerance: f64) -> Result<DegreeReduction<D>> {
        let mut best = DegreeReduction {
            curve: self.clone(),
            bound: 0.0,
        };
        while let Some(next) = best.curve.reduce_degree_once_against(self, tolerance)? {
            best = next;
        }
        Ok(best)
    }

    /// [`NurbsCurve::reduce_degree_once`] of this curve, certified against `original`.
    fn reduce_degree_once_against(
        &self,
        original: &Self,
        tolerance: f64,
    ) -> Result<Option<DegreeReduction<D>>> {
        check_tolerance(tolerance)?;
        if !self.knot_vector().is_clamped() {
            return Err(NurbsError::Unclamped);
        }
        Ok(self.reduced_within(original, tolerance))
    }

    /// The reduced curve of this clamped curve when it is within `tolerance` of `original`.
    fn reduced_within(&self, original: &Self, tolerance: f64) -> Option<DegreeReduction<D>> {
        let curve = self.reduced().ok()?;
        match deviation::distance(original, &curve) {
            Ok(bound) if bound <= tolerance => Some(DegreeReduction { curve, bound }),
            _ => None,
        }
    }

    /// The reduced curve of this clamped curve (module docs), uncertified. Errs for degree 1,
    /// and where the reduced curve cannot be built.
    fn reduced(&self) -> Result<Self> {
        let p = self.degree();
        if p < 2 {
            // A degree 1 curve has no lower degree.
            return Err(NurbsError::Degree {
                degree: 0,
                max: crate::MAX_DEGREE,
            });
        }
        let (lo, hi) = self.knot_vector().ends();
        let interior: Vec<(f64, usize)> = self
            .knot_vector()
            .breakpoints()
            .filter(|&(k, _)| lo < k && k < hi)
            .collect();
        // Every piece a Bezier piece: each interior knot to multiplicity p.
        let mut pieces = self.clone();
        for &(k, m) in &interior {
            pieces = pieces.insert_knot(k, p - m)?;
        }
        match pieces.weights().zip(pieces.weighted_points()) {
            None => {
                let (knots, points) = reduce_pieces(pieces.points(), p, &interior, lo, hi)?;
                Self::new(knots, points, None)
            }
            Some((w, wp)) => {
                let h: Vec<Weighted<D>> = wp
                    .iter()
                    .zip(w)
                    .map(|(&point, &weight)| Weighted { point, weight })
                    .collect();
                let (knots, points) = reduce_pieces(&h, p, &interior, lo, hi)?;
                let (weighted, weights) = split_weights(points);
                Self::from_homogeneous(knots, weighted, weights)
            }
        }
    }
}

/// Checks a tolerance argument.
fn check_tolerance(tolerance: f64) -> Result<()> {
    if tolerance.is_finite() && tolerance >= 0.0 {
        Ok(())
    } else {
        Err(NurbsError::Tolerance { value: tolerance })
    }
}

/// The points `pw` of a curve of degree `p` in Bezier form on `[lo, hi]` (each knot of
/// `interior` of multiplicity `p`), each piece reduced to degree `p - 1` and each knot then
/// removed down to one copy less than its multiplicity in `interior`: the knots and points of
/// the reduced curve.
fn reduce_pieces<P: Control>(
    pw: &[P],
    p: usize,
    interior: &[(f64, usize)],
    lo: f64,
    hi: f64,
) -> Result<(KnotVector, Vec<P>)> {
    let q = p - 1;
    let mut points: Vec<P> = Vec::with_capacity(q * (interior.len() + 1) + 1);
    points.push(*pw.first().ok_or(MISSING_POINT)?);
    for j in 0..=interior.len() {
        let piece = pw.get(j * p..=j * p + p).ok_or(MISSING_POINT)?;
        let reduced = reduce_points(piece).ok_or(MISSING_POINT)?;
        points.extend_from_slice(reduced.get(1..).ok_or(MISSING_POINT)?);
    }
    let mut knots = Vec::with_capacity(points.len() + q + 1);
    knots.extend(core::iter::repeat_n(lo, q + 1));
    for &(k, _) in interior {
        knots.extend(core::iter::repeat_n(k, q));
    }
    knots.extend(core::iter::repeat_n(hi, q + 1));
    let mut knots = KnotVector::new(q, knots)?;
    for &(k, m) in interior {
        // From q copies down to m - 1.
        for _ in 0..p - m {
            let (fewer, plan) = Removal::of(&knots, k)?;
            points = plan.points(&points)?;
            knots = fewer;
        }
    }
    Ok((knots, points))
}
