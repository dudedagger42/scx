// Written for solidcorex. Apache-2.0.
//! Interpolation on knots chosen near a given knot vector, closed data with matching end
//! derivatives, and tangents scaled by the data polygon (the pin's `crv_fit::p3`
//! `interp_knots_and_tangents`, `approx_closed_conditions` and the tangent magnitudes of
//! `interp_first_derivs`; nurbs slice 14, row PT901).
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `interp_knots_and_tangents` with a knot vector given | [`interpolate_near_knots`] ([`NearKnots`]) |
//! | `interp_knots_and_tangents` without one | [`interpolate`](super::interpolate) |
//! | its chord-length parameters mapped onto the given knots' domain | [`parameters_on`] |
//! | `VectorKind::Tangent`: `N_DistPolygon`, normalise, scale (`rescale`) | [`polygon_length`], [`scaled_tangent`] |
//! | `approx_closed_conditions` | [`interpolate_closed`] |
//!
//! The pin rewrites the caller's tangents and knot vector in place; here the scaled tangent and
//! the merged knot vector are returned.

use super::interp::interpolate_on;
use super::knots::averaging;
use super::param::{check_finite, distance, parameters};
use super::{End, FitError, MAX_END_ORDER, Param, Spline, interpolate};
use crate::{Approach, KnotVector};

/// The length of the polygon through `data`, its legs summed in order (`N_DistPolygon`).
#[must_use]
pub fn polygon_length<const N: usize>(data: &[[f64; N]]) -> f64 {
    data.windows(2)
        .map(|w| match w {
            [a, b] => distance(a, b),
            _ => 0.0,
        })
        .sum()
}

/// `direction` normalised and scaled by `length` (the pin's tangent magnitudes: `length` is
/// the data polygon's for a derivative at every point, times the parameter range for end
/// tangents). The unit vector is `direction` times the reciprocal of its length, as the pin
/// normalises.
///
/// # Errors
///
/// [`FitError::Direction`] for a direction that is not finite or has no length.
pub fn scaled_tangent<const N: usize>(
    direction: [f64; N],
    length: f64,
) -> Result<[f64; N], FitError> {
    let norm = distance(&direction, &[0.0; N]);
    let inv = 1.0 / norm;
    if !(norm > 0.0 && inv.is_finite() && inv > 0.0) {
        return Err(FitError::Direction);
    }
    Ok(direction.map(|x| length * (inv * x)))
}

/// Parameters of `data` by `method`, mapped onto `[lo, hi]` (the pin's parameters of a fit to
/// a given knot vector): unchanged where they already end there, else
/// `lo + (hi - lo) / (t[k] - t[0]) * (t[i] - t[0])` inside and the ends exactly `lo` and `hi`.
///
/// # Errors
///
/// Those of [`parameters`].
pub fn parameters_on<const N: usize>(
    data: &[[f64; N]],
    method: Param,
    lo: f64,
    hi: f64,
) -> Result<Vec<f64>, FitError> {
    let mut t = parameters(data, method)?;
    let (Some(&t0), Some(&tk)) = (t.first(), t.last()) else {
        return Ok(t);
    };
    if t0 != lo || tk != hi {
        let fac = (hi - lo) / (tk - t0);
        let last = t.len() - 1;
        for (i, ti) in t.iter_mut().enumerate() {
            *ti = if i == 0 {
                lo
            } else if i == last {
                hi
            } else {
                lo + fac * (*ti - t0)
            };
        }
    }
    Ok(t)
}

/// An interpolation on knots chosen near a given knot vector, and that knot vector with the
/// knots it lacked merged in.
#[derive(Debug, Clone, PartialEq)]
pub struct NearKnots<const N: usize> {
    /// The fit.
    pub spline: Spline<N>,
    /// The given knot vector with every knot the fit took that it did not have, in order.
    pub knots: Vec<f64>,
}

/// The curve of `degree` through `data` at `t` with the conditions `start` and `end`, on
/// knots taken from `given` where it has one near the ideal knot (the pin's
/// `interp_knots_and_tangents` with a knot vector).
///
/// The ideal knots are [`averaging`]'s for `degree` and for `degree - 1`. Each interior knot
/// `i` has the window `((1 - window) a[i] + window b[i - 1], (1 - window) a[i] + window b[i])`
/// for the ideal knots `a` of `degree` and `b` of `degree - 1`: the knot of `given` strictly
/// inside it closest to `a[i]` (the first of equals) is taken, else `a[i]`, which is merged
/// into the knot vector returned. `window` 0 takes no knot of `given`, 1 the most. The search
/// moves forward through `given` from the knot after its first run, as the pin's does.
///
/// # Errors
///
/// [`FitError::Domain`] for a `given` whose knots are all equal; [`FitError::Nurbs`] for a
/// `given` that is not a knot vector of the degree its first run gives, and
/// [`FitError::Unclamped`] for one whose last run is not as long as its first;
/// [`FitError::NearDegree`] for a degree below 2; [`FitError::Window`] for a window outside
/// `[0, 1]`; [`FitError::EndsNotOnDomain`] where `t` does not end on `given`'s ends; those of
/// [`averaging`] and [`interpolate_on`].
pub fn interpolate_near_knots<const N: usize>(
    data: &[[f64; N]],
    t: &[f64],
    degree: usize,
    start: &End<N>,
    end: &End<N>,
    given: &[f64],
    window: f64,
) -> Result<NearKnots<N>, FitError> {
    let (Some(&g0), Some(&gm)) = (given.first(), given.last()) else {
        return Err(FitError::Domain { lo: 0.0, hi: 0.0 });
    };
    // The given vector's degree is its first run's length less one.
    let run = given
        .windows(2)
        .position(|w| matches!(w, [a, b] if a != b))
        .ok_or(FitError::Domain { lo: g0, hi: gm })?;
    if !KnotVector::new(run, given.to_vec())?.is_clamped() {
        return Err(FitError::Unclamped);
    }
    if degree < 2 {
        return Err(FitError::NearDegree { degree });
    }
    if !(0.0..=1.0).contains(&window) {
        return Err(FitError::Window { window });
    }
    if t.first() != Some(&g0) || t.last() != Some(&gm) {
        return Err(FitError::EndsNotOnDomain);
    }
    let (so, eo) = (start.order(), end.order());
    let ideal = averaging(t, degree, so, eo)?;
    let lower = averaging(t, degree - 1, so, eo)?;
    let (ua, up) = (ideal.knots(), lower.knots());
    let mut knots = ua.to_vec();
    let mut added: Vec<f64> = Vec::new();
    let last = ideal.point_count() - 1;
    let at = |v: &[f64], i: usize| -> Result<f64, FitError> {
        v.get(i).copied().ok_or(FitError::Defect {
            why: "an ideal knot is missing",
        })
    };
    let given_at = |j: usize| -> Result<f64, FitError> {
        given.get(j).copied().ok_or(FitError::EndsNotOnDomain)
    };
    let mut j = run + 1;
    for i in degree + 1..=last {
        let a = at(ua, i)?;
        let lo = (1.0 - window) * a + window * at(up, i - 1)?;
        let hi = (1.0 - window) * a + window * at(up, i)?;
        while given_at(j)? <= lo {
            j += 1;
        }
        let mut best = hi - lo;
        let mut chosen = None;
        loop {
            let g = given_at(j)?;
            if !(g > lo && g < hi) {
                break;
            }
            let d = (a - g).abs();
            if d < best {
                best = d;
                chosen = Some(g);
            }
            j += 1;
        }
        let slot = knots.get_mut(i).ok_or(FitError::Defect {
            why: "an interior knot is missing",
        })?;
        if chosen.is_none() {
            added.push(a);
        }
        *slot = chosen.unwrap_or(a);
    }
    let kv = KnotVector::new(degree, knots)?;
    let spline = interpolate_on(&kv, data, t, start, end)?;
    let mut merged = Vec::with_capacity(given.len() + added.len());
    let (mut gi, mut ai) = (given.iter().peekable(), added.iter().peekable());
    loop {
        match (gi.peek(), ai.peek()) {
            (Some(&&g), Some(&&a)) => {
                if g < a {
                    merged.push(g);
                    gi.next();
                } else {
                    merged.push(a);
                    ai.next();
                }
            }
            (Some(&&g), None) => {
                merged.push(g);
                gi.next();
            }
            (None, Some(&&a)) => {
                merged.push(a);
                ai.next();
            }
            (None, None) => break,
        }
    }
    Ok(NearKnots {
        spline,
        knots: merged,
    })
}

/// The curve of `degree` through the closed data `data` (its last point its first) at `t`,
/// with its first `order` derivatives equal at both ends (the pin's
/// `approx_closed_conditions`): `derivatives[0..order]` where given, else those of the
/// interpolant of `degree` through the points around the start (from the middle or `degree + 1`
/// points back, whichever is later, to the middle or `degree + 1` points on, whichever is
/// sooner), at the start, parameterised by the steps of `t`.
///
/// # Errors
///
/// [`FitError::DegreeTooLow`] for an order above [`MAX_END_ORDER`] or not below the
/// degree; [`FitError::ParameterCount`] for fewer derivatives than `order` or parameters
/// that do not match the points; those of [`interpolate`] for the local and the closed fit.
pub fn interpolate_closed<const N: usize>(
    data: &[[f64; N]],
    t: &[f64],
    degree: usize,
    derivatives: Option<&[[f64; N]]>,
    order: usize,
) -> Result<Spline<N>, FitError> {
    if order > MAX_END_ORDER || order >= degree {
        return Err(FitError::DegreeTooLow { degree, order });
    }
    if t.len() != data.len() {
        return Err(FitError::ParameterCount {
            count: t.len(),
            points: data.len(),
        });
    }
    check_finite(data)?;
    let d: Vec<[f64; N]> = match derivatives {
        Some(d) => {
            if d.len() < order {
                return Err(FitError::ParameterCount {
                    count: d.len(),
                    points: order,
                });
            }
            d.iter().take(order).copied().collect()
        }
        None => local_derivatives(data, t, degree, order)?,
    };
    let cond = end_of(&d);
    interpolate(data, t, degree, &cond, &cond)
}

/// The derivatives of orders `1..=order` at the start of the closed data, off the interpolant
/// through the points around it (the pin's local fit).
fn local_derivatives<const N: usize>(
    data: &[[f64; N]],
    t: &[f64],
    degree: usize,
    order: usize,
) -> Result<Vec<[f64; N]>, FitError> {
    let n = data.len().checked_sub(1).ok_or(FitError::TooFewPoints {
        count: 0,
        needed: 2,
    })?;
    let mid = n / 2;
    let first = mid.max(n.saturating_sub(degree + 1));
    let past = mid.min(degree + 1);
    let count = n - first + past;
    let get = |v: &[[f64; N]], i: usize| -> Result<[f64; N], FitError> {
        v.get(i).copied().ok_or(FitError::TooFewPoints {
            count: data.len(),
            needed: degree + 2,
        })
    };
    let param = |i: usize| -> Result<f64, FitError> {
        t.get(i).copied().ok_or(FitError::ParameterCount {
            count: t.len(),
            points: data.len(),
        })
    };
    let mut q = Vec::with_capacity(count + 1);
    let mut u: Vec<f64> = Vec::with_capacity(count + 1);
    q.push(get(data, first)?);
    u.push(0.0);
    let mut i = first + 1;
    let mut at_start = 0usize;
    for j in 1..=count {
        q.push(get(data, i)?);
        let prev = u.get(j - 1).copied().unwrap_or(0.0);
        u.push(prev + (param(i)? - param(i - 1)?));
        if i == n {
            i = 0;
            at_start = j;
        }
        i += 1;
    }
    let local = interpolate(&q, &u, degree, &End::Point, &End::Point)?;
    let curve = local.into_curve()?;
    let s = u.get(at_start).copied().unwrap_or(0.0);
    let rows = curve.derivs::<{ MAX_END_ORDER + 1 }>(s, Approach::Above)?;
    Ok(rows.iter().skip(1).take(order).copied().collect())
}

/// The end condition holding `d` as its first derivatives (at most [`MAX_END_ORDER`]).
fn end_of<const N: usize>(d: &[[f64; N]]) -> End<N> {
    match *d {
        [d1] => End::Tangent { d1 },
        [d1, d2] => End::Curvature { d1, d2 },
        [d1, d2, d3, ..] => End::Hermite { d1, d2, d3 },
        [] => End::Point,
    }
}
