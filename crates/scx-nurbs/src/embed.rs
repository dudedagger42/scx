// Written for solidcorex. Apache-2.0.
//! A curve written in a space that contains its own (the pin's `geom::spline_space::embed`,
//! which has no upstream).
//!
//! **Construction.** The target space must have the curve's domain, a degree at least the
//! curve's, and every knot of the curve once its degree is raised (each distinct inner knot
//! gains the rise in multiplicity, as [`NurbsCurve::elevate`] keeps the continuity there).
//! The degree is raised ([`NurbsCurve::elevate`], A5.9) and each knot the target adds is
//! inserted ([`NurbsCurve::insert_knot`], Boehm's A5.1): exact operators, so the curve is the
//! same up to their rounding. A rational curve is written in the target with its weights.
//!
//! **Against the pin.** The pin raised the degree of one Bezier span only (a curve of more
//! spans was refused as `Degree`); [`NurbsCurve::elevate`] raises any clamped curve, so the
//! target then needs the raised curve's inner knots at their new multiplicity.

use crate::{KnotVector, NurbsCurve, NurbsError};

impl<const D: usize> NurbsCurve<D> {
    /// The same curve on the knot vector `to`, which contains the curve's space (module docs of
    /// `embed`): the same domain, a degree at least the curve's, and every knot of the curve
    /// with its degree raised to `to`'s.
    ///
    /// # Errors
    ///
    /// [`NurbsError::NotContained`] where `to` does not contain the curve's space;
    /// [`NurbsError::Unclamped`] for a degree to raise on a curve whose end knots are not of
    /// multiplicity `degree + 1`; those of [`NurbsCurve::elevate`] and
    /// [`NurbsCurve::insert_knot`].
    pub fn embed(&self, to: &KnotVector) -> Result<Self, NurbsError> {
        let (from, onto) = (self.domain(), to.domain());
        if from.min() != onto.min() || from.max() != onto.max() || self.degree() > to.degree() {
            return Err(NurbsError::NotContained);
        }
        let rise = to.degree() - self.degree();
        let mut curve = if rise == 0 {
            self.clone()
        } else {
            self.elevate(rise)?
        };
        // The knots `to` adds: a merge of the two sorted vectors.
        let mut missing: Vec<f64> = Vec::new();
        let mut have = curve.knots().iter().peekable();
        for &x in to.knots() {
            match have.peek() {
                Some(&&k) if k == x => {
                    have.next();
                }
                Some(&&k) if k < x => return Err(NurbsError::NotContained),
                _ => missing.push(x),
            }
        }
        if have.next().is_some() {
            return Err(NurbsError::NotContained);
        }
        let mut i = 0;
        while let Some(&x) = missing.get(i) {
            let times = missing.iter().skip(i).take_while(|&&y| y == x).count();
            if !(onto.min() < x && x < onto.max()) {
                return Err(NurbsError::NotContained);
            }
            curve = curve.insert_knot(x, times)?;
            i += times;
        }
        if curve.knots() != to.knots() {
            return Err(NurbsError::NotContained);
        }
        Ok(curve)
    }
}
