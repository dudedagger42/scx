// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-kernel/src/geom/parameter_line.rs` (pin
// 08ddd4cd09), which has no upstream.
// Changes: takes and gives `NurbsSurface<3>` and `NurbsCurve<3>`; the pin's own surface view
// (`Surface::domain`, `Surface::point`) is the scx surface's knot vectors and `point`, and its
// `restrict_row` is `NurbsCurve::trimmed`; its `&mut usize` work is a `Budget` charged the
// same amounts; refusals are `ParameterLineError`; no indexing at run time.
//! The exact restriction of a NURBS surface to a straight line of its parameters,
//! `S(a + t (b - a))` for `t` in `[0, 1]`, as one rational curve of packed Bézier pieces.
//!
//! The line is cut where it crosses a knot of either direction. On each piece the surface is
//! one polynomial patch, and each basis function of a direction the line moves along is one
//! polynomial of `t` of the direction's degree: its Bernstein coefficients over the piece come
//! from inserting the piece's ends into its local knots ([`basis_bezier`]). The tensor product
//! of two Bernstein forms of degrees `m` and `n` in the same `t` is a Bernstein form of degree
//! `m + n` with the product coefficients scaled by `C(m, i) C(n, j) / C(m + n, i + j)` (Farin,
//! *Curves and Surfaces for CAGD*, §5). The controls are formed about the surface's point at
//! the line's start, which keeps them small where the surface is far from the origin, and the
//! pieces' weights are scaled to meet where they join, so the curve is one continuous rational
//! curve.
//!
//! | solidcore at the pin (`geom::parameter_line`) | here |
//! |---|---|
//! | `extract(degree, knots, count, controls, a, b, &mut usize, components)` over a borrowed tensor | [`extract`] of a [`NurbsSurface<3>`] with a [`Budget`] |
//! | `(knots, homogeneous controls)` | a [`NurbsCurve<3>`] on `[0, 1]`, rational where a weight is not 1 |
//! | `restrict_row` (`pcurve::segment_guide`) | [`NurbsCurve::trimmed`](scx_nurbs::NurbsCurve::trimmed) |
//! | `Error::{Invalid, Unsupported, TooLarge}(String)` | [`ParameterLineError`] |

use core::fmt;

use scx_num::budget::{Budget, Exhausted};
use scx_num::error::ErrorKind;
use scx_nurbs::bezier::binomial;
use scx_nurbs::{Approach, KnotVector, MAX_DEGREE, NurbsCurve, NurbsError};

use crate::{NurbsSurface, NurbsSurfaceError, ParamAxis};

/// The most knots a direction may have (the pin's `MAX_KNOTS`).
pub const MAX_KNOTS: usize = 1 << 14;
/// The most pieces a line may be cut into, less one (the pin's 257 cuts).
pub const MAX_CUTS: usize = 257;
/// The most basis products a line may form (the pin's budget of 2,000,000).
pub const MAX_PRODUCTS: usize = 2_000_000;
/// The most splits [`basis_bezier`] may make (the pin's `1 << 12`).
const MAX_BASIS_STEPS: usize = 1 << 12;
/// How far apart, relative to the pieces' size, two pieces' ends may be before the line is
/// said to cross a discontinuity (the pin's `1e-9`).
const JOIN_RELATIVE: f64 = 1e-9;

/// Why a parameter line cannot be extracted.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum ParameterLineError {
    /// Malformed input: the reason.
    Invalid(&'static str),
    /// The line crosses a knot where the surface is not continuous.
    Discontinuous,
    /// The curve's degree, the sum of the degrees the line moves along, is above
    /// [`MAX_DEGREE`].
    Degree {
        /// The degree the curve would have.
        degree: usize,
    },
    /// The line would be cut into more than [`MAX_CUTS`] pieces or form more than
    /// [`MAX_PRODUCTS`] products, or [`basis_bezier`] did not finish.
    TooLarge,
    /// The work budget ran out.
    Exhausted(Exhausted),
    /// The surface cannot be evaluated at the line's start.
    Surface(NurbsSurfaceError),
    /// The curve of the controls cannot be built.
    Curve(NurbsError),
}

impl ParameterLineError {
    /// What the caller can do about it (research 62 §1.1).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Invalid(_) => ErrorKind::Refused,
            Self::Discontinuous | Self::Degree { .. } | Self::TooLarge => ErrorKind::Unsupported,
            Self::Exhausted(_) => ErrorKind::Exhausted,
            Self::Surface(e) => e.kind(),
            Self::Curve(e) => e.kind(),
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Invalid(_) => "parameter_line_invalid",
            Self::Discontinuous => "parameter_line_discontinuous",
            Self::Degree { .. } => "parameter_line_degree",
            Self::TooLarge => "parameter_line_too_large",
            Self::Exhausted(_) => "parameter_line_exhausted",
            Self::Surface(_) => "parameter_line_surface",
            Self::Curve(_) => "parameter_line_curve",
        }
    }
}

impl fmt::Display for ParameterLineError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Invalid(why) => write!(f, "parameter line: {why}"),
            Self::Discontinuous => {
                f.write_str("the parameter line crosses a discontinuous surface")
            }
            Self::Degree { degree } => {
                write!(
                    f,
                    "a parameter line of degree {degree}, at most {MAX_DEGREE}"
                )
            }
            Self::TooLarge => f.write_str("the parameter line's extraction budget is exceeded"),
            Self::Exhausted(e) => write!(f, "{e}"),
            Self::Surface(_) => f.write_str("the surface cannot be evaluated at the line's start"),
            Self::Curve(_) => f.write_str("the parameter line's controls are not a curve"),
        }
    }
}

impl std::error::Error for ParameterLineError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Surface(e) => Some(e),
            Self::Curve(e) => Some(e),
            _ => None,
        }
    }
}

type Result<T> = core::result::Result<T, ParameterLineError>;

const fn invalid(why: &'static str) -> ParameterLineError {
    ParameterLineError::Invalid(why)
}

fn charge(budget: &mut Budget, work: usize) -> Result<()> {
    budget
        .charge(u64::try_from(work).unwrap_or(u64::MAX))
        .map_err(ParameterLineError::Exhausted)
}

/// The two coefficients of one local basis function split by the new knot `knot`: its
/// `p + 2` local knots give two functions, the first on the first `p + 2` of the merged
/// knots and the second on the last, with these factors (Boehm's insertion on one function).
/// `None` where `knot` is outside the support or there are fewer than two knots.
#[must_use]
pub fn split_basis(knots: &[f64], knot: f64) -> Option<(f64, f64)> {
    let degree = knots.len().checked_sub(2)?;
    let (first, second, before_last, last) = (
        *knots.first()?,
        *knots.get(1)?,
        *knots.get(degree)?,
        *knots.get(degree + 1)?,
    );
    if !(knot >= first && knot <= last) {
        return None;
    }
    Some((
        if knot >= before_last {
            1.0
        } else {
            (knot - first) / (before_last - first)
        },
        if knot <= second {
            1.0
        } else {
            (last - knot) / (last - second)
        },
    ))
}

/// One local knot inserted: the first and the last `knots.len()` of the merged knots.
fn split_knots(knots: &[f64], knot: f64) -> [Vec<f64>; 2] {
    let at = knots.partition_point(|&value| value <= knot);
    let mut merged = knots.to_vec();
    merged.insert(at, knot);
    [
        merged.get(..knots.len()).map_or_default(<[f64]>::to_vec),
        merged.get(1..).map_or_default(<[f64]>::to_vec),
    ]
}

fn check_knots(knots: &[f64]) -> Result<()> {
    if knots.len() > MAX_KNOTS {
        return Err(ParameterLineError::TooLarge);
    }
    if knots.iter().any(|value| !value.is_finite()) {
        return Err(invalid("a knot is not a finite number"));
    }
    if knots.windows(2).any(|w| matches!(w, [a, b] if b < a)) {
        return Err(invalid("knots must not decrease"));
    }
    Ok(())
}

/// The Bernstein coefficients over `[a, b]` of the one B-spline basis function on the local
/// knots `knots` (`p + 2` of them), where no knot lies inside `[a, b]`: the function is split
/// at `a` and `b` ([`split_basis`]) until every piece's knots are outside, and each piece
/// whose knots end at `b` with multiplicity `k` adds its factor to coefficient `k - 1`.
///
/// # Errors
///
/// [`ParameterLineError::Invalid`] for fewer than two knots, knots not finite or decreasing,
/// an interval not finite and non-empty, or a knot inside it;
/// [`ParameterLineError::Degree`] above [`MAX_DEGREE`]; [`ParameterLineError::TooLarge`]
/// where it does not finish.
pub fn basis_bezier(knots: &[f64], a: f64, b: f64) -> Result<Vec<f64>> {
    let Some(degree) = knots.len().checked_sub(2) else {
        return Err(invalid("a basis function needs at least two knots"));
    };
    if degree > MAX_DEGREE {
        return Err(ParameterLineError::Degree { degree });
    }
    check_knots(knots)?;
    if !(a.is_finite() && b.is_finite() && a < b) {
        return Err(invalid("a Bézier interval must be finite and non-empty"));
    }
    if knots.iter().any(|&value| value > a && value < b) {
        return Err(invalid("a knot lies inside the Bézier interval"));
    }
    let mut output = vec![0.0; degree + 1];
    let mut work = vec![(knots.to_vec(), 1.0)];
    let mut steps = 0usize;
    while let Some((knots, coefficient)) = work.pop() {
        steps += 1;
        if steps > MAX_BASIS_STEPS {
            return Err(ParameterLineError::TooLarge);
        }
        let (Some(&lo), Some(&hi)) = (knots.first(), knots.last()) else {
            continue;
        };
        if hi <= a || lo >= b || coefficient == 0.0 {
            continue;
        }
        let insert = if knots.iter().any(|&value| value < a) {
            Some(a)
        } else if knots.iter().any(|&value| value > b) {
            Some(b)
        } else {
            None
        };
        if let Some(knot) = insert {
            let (first, second) =
                split_basis(&knots, knot).ok_or(invalid("knot insertion outside the support"))?;
            let [left, right] = split_knots(&knots, knot);
            work.push((left, coefficient * first));
            work.push((right, coefficient * second));
        } else {
            let count = knots.iter().filter(|&&value| value == b).count();
            if let Some(slot) = count.checked_sub(1).and_then(|index| output.get_mut(index)) {
                *slot += coefficient;
            }
        }
    }
    Ok(output)
}

/// The surface's homogeneous control `(u, v)`: `(w P, w)`.
fn homogeneous(surface: &NurbsSurface<3>, u: usize, v: usize) -> Result<[f64; 4]> {
    let missing = || invalid("missing parameter-line control");
    if let (Some(wp), Some(w)) = (surface.weighted_points(), surface.weights()) {
        let (p, w) = (
            wp.get(u, v).ok_or_else(missing)?,
            w.get(u, v).ok_or_else(missing)?,
        );
        return Ok([p[0], p[1], p[2], *w]);
    }
    let p = surface.points().get(u, v).ok_or_else(missing)?;
    Ok([p[0], p[1], p[2], 1.0])
}

/// The Bernstein coefficients over `[a, b]` (in this order, so reversed where `b < a`) of
/// the `p + 1` basis functions of direction `kv` non-zero on `span`, each of degree
/// `polynomial_degree`; a constant coordinate `a == b` gives each function's value there
/// repeated.
fn coefficients(
    kv: &KnotVector,
    span: usize,
    a: f64,
    b: f64,
    polynomial_degree: usize,
) -> Result<Vec<Vec<f64>>> {
    let degree = kv.degree();
    let knots = kv.knots();
    let first = span
        .checked_sub(degree)
        .ok_or(invalid("invalid parameter-line span"))?;
    if a == b {
        let side = if a >= kv.domain().max() {
            Approach::Below
        } else {
            Approach::Above
        };
        let basis = kv
            .basis(a, side)
            .map_err(|_| invalid("missing parameter-line basis"))?;
        if basis.first() != first {
            return Err(invalid("missing parameter-line basis"));
        }
        return Ok(basis
            .values()
            .iter()
            .map(|&value| vec![value; polynomial_degree + 1])
            .collect());
    }
    (first..=span)
        .map(|i| {
            let local = knots
                .get(i..i + degree + 2)
                .ok_or(invalid("missing parameter-line basis"))?;
            let mut values = basis_bezier(local, a.min(b), a.max(b))?;
            if b < a {
                values.reverse();
            }
            Ok(values)
        })
        .collect()
}

/// The point of a homogeneous point, where its weight is not vanishing and it is finite.
fn project([x, y, z, w]: [f64; 4]) -> Option<[f64; 3]> {
    let point = [x / w, y / w, z / w];
    (w.abs() > f64::MIN_POSITIVE && point.iter().all(|c| c.is_finite())).then_some(point)
}

fn dist(p: [f64; 3], q: [f64; 3]) -> f64 {
    let d = [p[0] - q[0], p[1] - q[1], p[2] - q[2]];
    (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
}

/// The surface restricted exactly to the straight parameter line from `a` to `b`, as a curve
/// on `[0, 1]` of packed Bézier pieces, one per stretch of the line between knots (module
/// docs). The budget is charged the work the pin counts: the knots, the cuts and their sort,
/// each discontinuity check and every basis product.
///
/// # Errors
///
/// [`ParameterLineError::Invalid`] for ends equal, not finite or outside the domain, or knot
/// crossings that round together; [`ParameterLineError::Discontinuous`] across a knot where
/// the surface is not continuous; [`ParameterLineError::Degree`],
/// [`ParameterLineError::TooLarge`] and [`ParameterLineError::Exhausted`] for the limits.
pub fn extract(
    surface: &NurbsSurface<3>,
    a: [f64; 2],
    b: [f64; 2],
    budget: &mut Budget,
) -> Result<NurbsCurve<3>> {
    let kvs = [
        surface.knot_vector(ParamAxis::U),
        surface.knot_vector(ParamAxis::V),
    ];
    let degree = kvs.map(KnotVector::degree);
    let count = kvs.map(KnotVector::point_count);
    let domain = kvs.map(|kv| [kv.domain().min(), kv.domain().max()]);
    if a == b
        || a.iter().zip(b).zip(domain).any(|((&a, b), [lo, hi])| {
            !a.is_finite() || !b.is_finite() || a < lo || a > hi || b < lo || b > hi
        })
    {
        return Err(invalid(
            "a parameter line needs distinct finite endpoints inside the surface domain",
        ));
    }
    let delta = [b[0] - a[0], b[1] - a[1]];
    let [du, dv] = delta;
    let degrees = [
        if du == 0.0 { 0 } else { degree[0] },
        if dv == 0.0 { 0 } else { degree[1] },
    ];
    let output_degree = degrees[0] + degrees[1];
    if output_degree > MAX_DEGREE {
        return Err(ParameterLineError::Degree {
            degree: output_degree,
        });
    }
    charge(budget, kvs[0].knots().len() + kvs[1].knots().len())?;
    for kv in kvs {
        check_knots(kv.knots())?;
    }
    let mut crossings = Vec::new();
    for (d, (((kv, &dd), (&ad, &bd)), &p)) in kvs
        .iter()
        .zip(&delta)
        .zip(a.iter().zip(&b))
        .zip(&degree)
        .enumerate()
    {
        if dd == 0.0 {
            continue;
        }
        let other_count = if d == 0 { count[1] } else { count[0] };
        let axis = kv.knots();
        for group in axis.chunk_by(|a, b| a == b) {
            let Some(&knot) = group.first() else { continue };
            if knot > ad.min(bd) && knot < ad.max(bd) {
                if group.len() > p {
                    charge(budget, other_count)?;
                    let next = axis
                        .partition_point(|&value| value <= knot)
                        .checked_sub(p + 1)
                        .ok_or(invalid("missing discontinuous boundary row"))?;
                    let previous = next
                        .checked_sub(1)
                        .ok_or(invalid("missing discontinuous boundary row"))?;
                    for i in 0..other_count {
                        let (s, t) = if d == 0 {
                            ((previous, i), (next, i))
                        } else {
                            ((i, previous), (i, next))
                        };
                        if homogeneous(surface, s.0, s.1)? != homogeneous(surface, t.0, t.1)? {
                            return Err(ParameterLineError::Discontinuous);
                        }
                    }
                }
                let t = (knot - ad) / dd;
                if !(0.0 < t && t < 1.0) {
                    return Err(invalid(
                        "a knot crossing rounds to a parameter-line endpoint",
                    ));
                }
                crossings.push((t, d, knot));
            }
        }
    }
    let n = crossings.len().saturating_add(2);
    let log = n.ilog2() as usize;
    charge(budget, n.saturating_mul(2 * (1 + log)))?;
    crossings.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut cuts = vec![(0.0, a)];
    let mut axes = [false; 2];
    for (t, d, knot) in crossings {
        let last = cuts.last().map_or(0.0, |c| c.0);
        if last != t {
            cuts.push((t, [a[0] + du * t, a[1] + dv * t]));
            axes = [false; 2];
        }
        let Some((_, uv)) = cuts.last_mut() else {
            return Err(invalid("missing parameter-line knot"));
        };
        let (Some(axis), Some(coordinate)) = (axes.get_mut(d), uv.get_mut(d)) else {
            return Err(invalid("invalid parameter-line axis"));
        };
        if *axis && *coordinate != knot {
            return Err(invalid(
                "distinct knot crossings round to the same parameter",
            ));
        }
        *coordinate = knot;
        *axis = true;
    }
    cuts.push((1.0, b));
    let work = cuts
        .len()
        .saturating_mul(degree[0] + 1)
        .saturating_mul(degree[1] + 1)
        .saturating_mul(degrees[0] + 1)
        .saturating_mul(degrees[1] + 1);
    if cuts.len() > MAX_CUTS || work > MAX_PRODUCTS {
        return Err(ParameterLineError::TooLarge);
    }
    charge(budget, work)?;
    let origin = surface
        .point(a, [Approach::Above; 2])
        .map_err(ParameterLineError::Surface)?;
    let mut output_knots = vec![0.0; output_degree + 1];
    let mut output = Vec::<[f64; 4]>::new();
    let mut previous_scale: f64 = 0.0;
    for (piece, interval) in cuts.windows(2).enumerate() {
        let [(_, from), (hi, to)] = interval else {
            return Err(invalid("missing parameter-line interval"));
        };
        let mut spans = [0; 2];
        let mut ends = [[0.0; 2]; 2];
        for (((span, end), kv), (&f, &t)) in spans
            .iter_mut()
            .zip(ends.iter_mut())
            .zip(kvs)
            .zip(from.iter().zip(to))
        {
            *end = [f, t];
            // The pin's `find_span`: the span `[U[i], U[i+1])` holding the lower end, the
            // last non-empty one at the domain's end.
            *span = kv
                .span(f.min(t), Approach::Above)
                .map_err(|_| invalid("parameter-line span is outside the surface"))?;
            if kv
                .knots()
                .get(*span + 1)
                .is_none_or(|&last| last < f.max(t))
            {
                return Err(invalid(
                    "a knot crossing could not be resolved within the parameter line",
                ));
            }
        }
        let u = coefficients(kvs[0], spans[0], ends[0][0], ends[0][1], degrees[0])?;
        let v = coefficients(kvs[1], spans[1], ends[1][0], ends[1][1], degrees[1])?;
        let mut points = vec![[0.0; 4]; output_degree + 1];
        for (j, vc) in v.iter().enumerate() {
            for (i, uc) in u.iter().enumerate() {
                let [x, y, z, w] =
                    homogeneous(surface, spans[0] - degree[0] + i, spans[1] - degree[1] + j)?;
                let point = [x - origin[0] * w, y - origin[1] * w, z - origin[2] * w, w];
                for (vj, &cv) in vc.iter().enumerate() {
                    for (ui, &cu) in uc.iter().enumerate() {
                        let factor = binomial(degrees[0], ui).unwrap_or(0.0)
                            * binomial(degrees[1], vj).unwrap_or(0.0)
                            / binomial(output_degree, ui + vj).unwrap_or(1.0);
                        let slot = points
                            .get_mut(ui + vj)
                            .ok_or(invalid("invalid parameter-line coefficient"))?;
                        for (slot, point) in slot.iter_mut().zip(point) {
                            *slot += point * (cu * cv * factor);
                        }
                    }
                }
            }
        }
        let start = points
            .first()
            .and_then(|p| project(*p))
            .ok_or(invalid("parameter-line endpoint weights vanish"))?;
        let scale = points
            .iter()
            .filter_map(|p| project(*p))
            .map(|p| dist(p, start))
            .fold(0.0, f64::max);
        if let (Some(previous), Some(first)) = (output.last(), points.first()) {
            let (Some(p), Some(q)) = (project(*previous), project(*first)) else {
                return Err(invalid("parameter-line endpoint weights vanish"));
            };
            if dist(p, q) > JOIN_RELATIVE * previous_scale.max(scale) {
                return Err(ParameterLineError::Discontinuous);
            }
            let scale = previous[3] / first[3];
            for point in &mut points {
                *point = point.map(|x| x * scale);
            }
        }
        previous_scale = scale;
        if points
            .iter()
            .any(|p| p.iter().any(|v| !v.is_finite()) || p[3] <= 0.0)
        {
            return Err(invalid(
                "parameter-line weights must remain positive and finite",
            ));
        }
        output.extend(points.into_iter().skip(usize::from(piece > 0)));
        if piece + 2 == cuts.len() {
            output_knots.extend(core::iter::repeat_n(1.0, output_degree + 1));
        } else {
            output_knots.extend(core::iter::repeat_n(*hi, output_degree));
        }
    }
    for point in &mut output {
        let [x, y, z, w] = *point;
        *point = [
            x + origin[0] * w,
            y + origin[1] * w,
            z + origin[2] * w,
            w + 0.0,
        ];
        if point.iter().any(|v| !v.is_finite()) {
            return Err(invalid("parameter-line controls must be finite"));
        }
    }
    let knots = KnotVector::new(output_degree, output_knots).map_err(ParameterLineError::Curve)?;
    let curve = if output.iter().all(|p| p[3] == 1.0) {
        NurbsCurve::new(
            knots,
            output.iter().map(|p| [p[0], p[1], p[2]]).collect(),
            None,
        )
    } else {
        NurbsCurve::from_homogeneous(
            knots,
            output.iter().map(|p| [p[0], p[1], p[2]]).collect(),
            output.iter().map(|p| p[3]).collect(),
        )
    };
    curve.map_err(ParameterLineError::Curve)
}

/// A surface's homogeneous controls `(w P, w)` in the net order (u index outer), weight 1
/// where it is polynomial.
#[must_use]
pub fn homogeneous_net(surface: &NurbsSurface<3>) -> Vec<[f64; 4]> {
    match (surface.weighted_points(), surface.weights()) {
        (Some(wp), Some(w)) => wp
            .points()
            .iter()
            .zip(w.points())
            .map(|(p, &w)| [p[0], p[1], p[2], w])
            .collect(),
        _ => surface
            .points()
            .points()
            .iter()
            .map(|p| [p[0], p[1], p[2], 1.0])
            .collect(),
    }
}

/// A curve's homogeneous controls `(w P, w)`, weight 1 where it is polynomial.
#[must_use]
pub fn homogeneous_points(curve: &NurbsCurve<3>) -> Vec<[f64; 4]> {
    match (curve.weighted_points(), curve.weights()) {
        (Some(wp), Some(w)) => wp
            .iter()
            .zip(w)
            .map(|(p, &w)| [p[0], p[1], p[2], w])
            .collect(),
        _ => curve
            .points()
            .iter()
            .map(|p| [p[0], p[1], p[2], 1.0])
            .collect(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Net;

    fn bilinear() -> NurbsSurface<3> {
        let kv = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
        // Row i is u index i: the pin's u-fastest controls (0,0,0) (1,0,1) (0,1,1) (1,1,2).
        let net = Net::new(
            2,
            2,
            vec![[0., 0., 0.], [0., 1., 1.], [1., 0., 1.], [1., 1., 2.]],
        )
        .unwrap();
        NurbsSurface::new(kv.clone(), kv, net, None).unwrap()
    }

    #[test]
    fn diagonal_and_isoparametric_lines_have_the_analytic_controls_and_exact_work_debits() {
        let s = bilinear();
        let mut budget = Budget::new(48);
        let diagonal = extract(&s, [0., 0.], [1., 1.], &mut budget).unwrap();
        assert_eq!(budget.remaining(), 0);
        assert_eq!(diagonal.knots(), [0., 0., 0., 1., 1., 1.]);
        assert_eq!(
            diagonal.points(),
            [[0., 0., 0.], [0.5, 0.5, 1.], [1., 1., 2.]]
        );
        assert!(diagonal.weights().is_none());
        let reverse = extract(&s, [1., 1.], [0., 0.], &mut Budget::new(48)).unwrap();
        let mut back = diagonal.points().to_vec();
        back.reverse();
        assert_eq!(reverse.points(), back);
        let mut budget = Budget::new(32);
        let iso = extract(&s, [0., 0.25], [1., 0.25], &mut budget).unwrap();
        assert_eq!(budget.remaining(), 0);
        assert_eq!(iso.knots(), [0., 0., 1., 1.]);
        assert_eq!(iso.points(), [[0., 0.25, 0.25], [1., 0.25, 1.25]]);
    }

    #[test]
    fn rejects_hostile_ends_and_exhausted_work_before_extracting_controls() {
        let s = bilinear();
        assert!(matches!(
            extract(&s, [0., 0.], [1., 1.], &mut Budget::new(1)),
            Err(ParameterLineError::Exhausted(_))
        ));
        assert!(matches!(
            extract(&s, [0., 0.], [0., 0.], &mut Budget::unlimited()),
            Err(ParameterLineError::Invalid(_))
        ));
        assert!(matches!(
            extract(&s, [0., 0.], [2., 1.], &mut Budget::unlimited()),
            Err(ParameterLineError::Invalid(_))
        ));
    }

    #[test]
    fn a_line_across_knots_is_cut_there_and_stays_on_the_surface() {
        let ku = KnotVector::new(2, vec![0., 0., 0., 0.5, 1., 1., 1.]).unwrap();
        let kv = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
        let points: Vec<[f64; 3]> = (0..4)
            .flat_map(|i| (0..2).map(move |j| [f64::from(i), f64::from(j), f64::from(i * i + j)]))
            .collect();
        let weights: Vec<f64> = (0..8).map(|k| 1.0 + 0.25 * f64::from(k % 3)).collect();
        let s = NurbsSurface::new(
            ku,
            kv,
            Net::new(4, 2, points).unwrap(),
            Some(Net::new(4, 2, weights).unwrap()),
        )
        .unwrap();
        let (a, b) = ([0.1, 0.2], [0.9, 0.7]);
        let line = extract(&s, a, b, &mut Budget::unlimited()).unwrap();
        assert_eq!(line.degree(), 3);
        assert!(line.knots().contains(&0.5));
        for k in 0..=16 {
            let t = f64::from(k) / 16.0;
            let uv = [a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])];
            let on = s.point(uv, [Approach::Above; 2]).unwrap();
            let got = line.point(t, Approach::Above).unwrap();
            assert!(dist(on, got) < 1e-13, "{t}: {on:?} {got:?}");
        }
    }

    #[test]
    fn basis_bezier_of_a_hat_over_its_halves() {
        // The linear hat on 0, 1, 2 over [0, 1] rises 0 to 1, over [1, 2] falls 1 to 0.
        assert_eq!(basis_bezier(&[0., 1., 2.], 0., 1.).unwrap(), [0., 1.]);
        assert_eq!(basis_bezier(&[0., 1., 2.], 1., 2.).unwrap(), [1., 0.]);
        assert_eq!(basis_bezier(&[0., 1., 2.], 0., 0.5).unwrap(), [0., 0.5]);
        assert!(basis_bezier(&[0., 1., 2.], 0.5, 1.5).is_err());
        assert_eq!(split_basis(&[0., 1., 2.], 0.5), Some((0.5, 1.0)));
        assert_eq!(split_basis(&[0., 1., 2.], 3.0), None);
    }
}
