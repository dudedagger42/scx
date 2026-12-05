// Written for solidcorex. Apache-2.0.
//! The bounds of a cubic spline fitted elsewhere through points (a sketch's fit point spline):
//! the pin's ops `curve_fit::fit_spline_bounds`, which the application's sketch import reads.
//!
//! | pin | here |
//! |---|---|
//! | the spline from Bezier pieces, every interior break three times, and the degree 1 polygon on the same breaks (`clamped_uniform`) | [`fit_spline_bounds`] |
//! | `certified_distance` of the two | [`distance`](crate::deviation::distance): the bulge |
//! | `interpolation_bound` at the merged points' fit point parameters | [`interpolation_bound`](crate::deviation::interpolation_bound): the deviation |
//! | `Error::Argument` | [`FitSplineError`], one cause each |
//! | `CURVE_MAX_POINTS` and the record's coordinate bound | none: no record holds the spline |

use core::fmt;

use scx_num::error::ErrorKind;

use crate::deviation::{DeviationError, distance, interpolation_bound};
use crate::{KnotVector, NurbsCurve, NurbsError};

/// What a fit spline's bounds certify, in the points' units.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FitSplineBounds {
    /// How far, at most, a point given with a fit point is from the curve there; 0 without
    /// such points.
    pub deviation: f64,
    /// How far, at most, the curve is from the polygon through its fit points, each span
    /// against its chord at the same share of the span.
    pub bulge: f64,
}

/// Why [`fit_spline_bounds`] gave no bounds.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum FitSplineError {
    /// No pieces.
    NoPieces,
    /// Piece `piece` does not start where the one before it ends.
    Apart {
        /// The piece.
        piece: usize,
    },
    /// A control point or a merged point has a coordinate that is infinite or NaN.
    NotFinite,
    /// A merged point names a fit point past the last.
    NearIndex {
        /// The index given.
        index: usize,
        /// How many fit points there are.
        fit_points: usize,
    },
    /// The spline or the polygon is not a curve.
    Curve(NurbsError),
    /// A bound did not answer.
    Deviation(DeviationError),
}

impl FitSplineError {
    /// What the caller can do about the error (research 62 §1.1).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::NoPieces | Self::Apart { .. } | Self::NotFinite | Self::NearIndex { .. } => {
                ErrorKind::Refused
            }
            Self::Curve(e) => e.kind(),
            Self::Deviation(e) => e.kind(),
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NoPieces => "no_pieces",
            Self::Apart { .. } => "apart",
            Self::NotFinite => "not_finite",
            Self::NearIndex { .. } => "near_index",
            Self::Curve(e) => e.name(),
            Self::Deviation(e) => e.name(),
        }
    }
}

impl fmt::Display for FitSplineError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NoPieces => f.write_str("a fit spline needs at least one piece"),
            Self::Apart { piece } => {
                write!(
                    f,
                    "piece {piece} does not start where the one before it ends"
                )
            }
            Self::NotFinite => f.write_str("a coordinate is infinite or NaN"),
            Self::NearIndex { index, fit_points } => write!(
                f,
                "a merged point names fit point {index}, past the {fit_points} there are"
            ),
            Self::Curve(e) => write!(f, "the fit spline: {e}"),
            Self::Deviation(e) => write!(f, "the fit spline's bound: {e}"),
        }
    }
}

impl core::error::Error for FitSplineError {}

/// The bounds of the clamped cubic spline whose spans are `pieces`, in order, each as four
/// Bezier control points, the last point of one the first of the next, so its fit points are
/// the pieces' ends. `near` lists points that stand for a fit point without being it (points
/// merged into it), each with the fit point's index (0 to the number of pieces).
///
/// The spline has those control points and every interior break three times; the polygon is
/// the degree 1 spline through the fit points on the same breaks, even steps on `[0, 1]` (the
/// bounds compare span with span, so they do not depend on where the breaks are). The bulge
/// is the certified distance of the two at the same parameter, the deviation the certified
/// distance of each merged point from the spline at its fit point.
///
/// # Errors
///
/// [`FitSplineError`] for no pieces, pieces apart, a coordinate not finite or an index past
/// the fit points; its `Curve` and `Deviation` causes where a curve or a bound does not answer.
pub fn fit_spline_bounds(
    pieces: &[[[f64; 3]; 4]],
    near: &[(usize, [f64; 3])],
) -> Result<FitSplineBounds, FitSplineError> {
    let Some(first) = pieces.first() else {
        return Err(FitSplineError::NoPieces);
    };
    let fit_points = pieces.len() + 1;
    let finite = |p: &[f64; 3]| p.iter().all(|x| x.is_finite());
    if !pieces.iter().flatten().all(finite) || !near.iter().all(|(_, p)| finite(p)) {
        return Err(FitSplineError::NotFinite);
    }
    if let Some(piece) = (1..pieces.len()).find(|&i| {
        let (a, b) = (pieces.get(i - 1), pieces.get(i));
        a.zip(b).is_none_or(|(a, b)| a[3] != b[0])
    }) {
        return Err(FitSplineError::Apart { piece });
    }
    if let Some(&(index, _)) = near.iter().find(|(i, _)| *i >= fit_points) {
        return Err(FitSplineError::NearIndex { index, fit_points });
    }
    // The fit points' parameters: the pin's `clamped_uniform(fit_points, 1)` without its
    // doubled ends, i / n for n spans.
    let spans = pieces.len();
    #[allow(clippy::cast_precision_loss)] // a span count far below 2^52
    let breaks: Vec<f64> = (0..=spans).map(|i| i as f64 / spans as f64).collect();
    let interior = breaks.get(1..spans).unwrap_or_default();
    let mut spline_knots = vec![0.0; 4];
    spline_knots.extend(interior.iter().flat_map(|t| [*t; 3]));
    spline_knots.extend([1.0; 4]);
    let mut polygon_knots = vec![0.0; 2];
    polygon_knots.extend_from_slice(interior);
    polygon_knots.extend([1.0; 2]);
    let mut spline_points = vec![first[0]];
    let mut polygon_points = vec![first[0]];
    for [_, b, c, d] in pieces {
        spline_points.extend([*b, *c, *d]);
        polygon_points.push(*d);
    }
    let curve = |degree: usize, knots: Vec<f64>, points: Vec<[f64; 3]>| {
        KnotVector::new(degree, knots)
            .and_then(|k| NurbsCurve::new(k, points, None))
            .map_err(FitSplineError::Curve)
    };
    let spline = curve(3, spline_knots, spline_points)?;
    let polygon = curve(1, polygon_knots, polygon_points)?;
    let bulge = distance(&spline, &polygon).map_err(FitSplineError::Deviation)?;
    let deviation = if near.is_empty() {
        0.0
    } else {
        let params: Vec<f64> = near
            .iter()
            .map(|(i, _)| breaks.get(*i).copied().unwrap_or(1.0))
            .collect();
        let data: Vec<[f64; 3]> = near.iter().map(|(_, p)| *p).collect();
        interpolation_bound(&spline, &params, &data).map_err(FitSplineError::Deviation)?
    };
    Ok(FitSplineBounds { deviation, bulge })
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::{FitSplineError, fit_spline_bounds};

    /// The pin's `a_fit_spline_is_bounded_against_its_polygon_and_its_merged_points`: one arch
    /// over the x axis, y = 3 s (1 - s) at x = 3 s: against its chord the control points differ
    /// by (0, 1), which bounds the bulge (the arch itself rises 0.75). A point standing for a
    /// fit point is bounded by its distance from it; without one the deviation is 0.
    #[test]
    fn a_fit_spline_is_bounded_against_its_polygon_and_its_merged_points() {
        let arch = [[[0., 0., 0.], [1., 1., 0.], [2., 1., 0.], [3., 0., 0.]]];
        let b = fit_spline_bounds(&arch, &[]).unwrap();
        assert!(b.deviation.abs() <= 0.0, "{b:?}");
        assert!(b.bulge >= 1.0 && b.bulge < 1.0 + 1e-9, "{b:?}");
        let b = fit_spline_bounds(&arch, &[(1, [3., 0.5, 0.]), (0, [0.25, 0., 0.])]).unwrap();
        assert!(b.deviation >= 0.5 && b.deviation < 0.5 + 1e-9, "{b:?}");
        // Two spans: a straight one adds nothing, and the second fit point is the join.
        let two = [
            [[0., 0., 0.], [1., 1., 0.], [2., 1., 0.], [3., 0., 0.]],
            [[3., 0., 0.], [4., 0., 0.], [5., 0., 0.], [6., 0., 0.]],
        ];
        let b = fit_spline_bounds(&two, &[(1, [3., 0., 0.125])]).unwrap();
        assert!(b.bulge >= 1.0 && b.bulge < 1.0 + 1e-9, "{b:?}");
        assert!(b.deviation >= 0.125 && b.deviation < 0.125 + 1e-9, "{b:?}");
        let straight = [two[1]];
        let b = fit_spline_bounds(&straight, &[]).unwrap();
        assert!(b.bulge < 1e-9, "{b:?}");
    }

    /// The pin's `bad_fit_spline_pieces_are_refused`, each with its own cause.
    #[test]
    fn bad_fit_spline_pieces_are_refused() {
        let arch = [[0., 0., 0.], [1., 1., 0.], [2., 1., 0.], [3., 0., 0.]];
        assert_eq!(fit_spline_bounds(&[], &[]), Err(FitSplineError::NoPieces));
        let apart = [
            arch,
            [[3., 1., 0.], [4., 0., 0.], [5., 0., 0.], [6., 0., 0.]],
        ];
        assert_eq!(
            fit_spline_bounds(&apart, &[]),
            Err(FitSplineError::Apart { piece: 1 })
        );
        let mut nan = arch;
        nan[1][1] = f64::NAN;
        assert_eq!(
            fit_spline_bounds(&[nan], &[]),
            Err(FitSplineError::NotFinite)
        );
        assert_eq!(
            fit_spline_bounds(&[arch], &[(2, [0., 0., 0.])]),
            Err(FitSplineError::NearIndex {
                index: 2,
                fit_points: 2
            })
        );
        assert_eq!(
            fit_spline_bounds(&[arch], &[(0, [f64::INFINITY, 0., 0.])]),
            Err(FitSplineError::NotFinite)
        );
    }
}
