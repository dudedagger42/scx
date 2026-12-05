// Written for solidcorex. Apache-2.0.
//! Lines and segments in space, as the curve and surface constructions read them (the pin's
//! `nurbs::geom`: `isect_line_line`, `dist_pt_line_seg_tol`, `cpts_are_colinear_tol`; SMLib's
//! `N_IsectLineLine`, `N_DistPtLineSeg`, `N_CPtsAreColinear`).
//!
//! | solidcore at the pin (`nurbs::geom`) | here |
//! |---|---|
//! | `isect_line_line` (unbounded lines, the only form the pin calls) | [`lines_meet`] |
//! | `dist_pt_line_seg`, `dist_pt_line_seg_tol` (always with `NL_MTOL`) | [`distance_to_segment`] |
//! | `cpts_are_colinear`, `cpts_are_colinear_tol` with `NL_THREED` | [`on_segment`] |
//! | `cpts_are_colinear`, `cpts_are_colinear_tol` with `NL_FOURD` | [`parallel_steps`] |
//! | `NL_ZCTL`, `NL_MTOL` | [`PARALLEL_TOL`], [`MODEL_TOL`] |
//!
//! The pin's bounded lines (a parameter outside `[0, 1]` meets nothing) and its tolerance
//! argument have no caller there but these functions' own tests, so they are not kept.

use core::fmt;

/// The pin's zero coefficient tolerance `NL_ZCTL`: lines whose unit directions' squared sine
/// is below it are parallel.
pub const PARALLEL_TOL: f64 = 1.0e-12;

/// The pin's model tolerance `NL_MTOL`: a segment shorter than it is its midpoint.
pub const MODEL_TOL: f64 = 1.0e-7;

/// Why two lines have no meeting point to compute.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum LinesError {
    /// A direction has no unit vector (zero or not finite).
    ZeroDirection,
    /// The meeting point's parameters are not finite.
    Numerical,
}

impl fmt::Display for LinesError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::ZeroDirection => f.write_str("a line's direction has no length"),
            Self::Numerical => f.write_str("the lines' closest points are not finite"),
        }
    }
}

impl std::error::Error for LinesError {}

/// The middle of the closest points of the lines `p1 + s v1` and `p2 + t v2`; `None` for
/// lines parallel within [`PARALLEL_TOL`] (the pin's `isect_line_line`, unbounded).
///
/// # Errors
///
/// [`LinesError::ZeroDirection`] for a direction with no unit vector;
/// [`LinesError::Numerical`] for closest points that are not finite.
pub fn lines_meet(
    p1: [f64; 3],
    v1: [f64; 3],
    p2: [f64; 3],
    v2: [f64; 3],
) -> Result<Option<[f64; 3]>, LinesError> {
    let v1 = unit(v1).ok_or(LinesError::ZeroDirection)?;
    let v2 = unit(v2).ok_or(LinesError::ZeroDirection)?;
    let p21 = sub(p2, p1);
    let (a00, a01, a11) = (dot(v1, v1), dot(v1, v2), dot(v2, v2));
    let (b0, b1) = (dot(v1, p21), dot(v2, p21));
    let den = a00 * a11 - a01 * a01;
    if den.abs() < PARALLEL_TOL {
        return Ok(None);
    }
    let alpha = (b0 * a11 - b1 * a01) / den;
    let beta = (b0 * a01 - b1 * a00) / den;
    if !(alpha.is_finite() && beta.is_finite()) {
        return Err(LinesError::Numerical);
    }
    let q1 = combine(1.0, p1, alpha, v1);
    let q2 = combine(1.0, p2, beta, v2);
    let out = combine(0.5, q1, 0.5, q2);
    if out.iter().all(|x| x.is_finite()) {
        Ok(Some(out))
    } else {
        Err(LinesError::Numerical)
    }
}

/// The distance of `p` from the segment `ab`, from its midpoint when `a` and `b` are within
/// [`MODEL_TOL`] (the pin's `dist_pt_line_seg`). NaN for points that are not finite.
#[must_use]
pub fn distance_to_segment(p: [f64; 3], a: [f64; 3], b: [f64; 3]) -> f64 {
    let ab = norm(sub(b, a));
    if ab < MODEL_TOL {
        return norm(sub(p, combine(0.5, a, 0.5, b)));
    }
    let (ba, pa, bp) = (sub(b, a), sub(p, a), sub(b, p));
    let (dap, dbp) = (dot(pa, ba), dot(bp, ba));
    if dap >= 0.0 && dbp >= 0.0 {
        norm(cross(pa, ba)) / ab
    } else if dap < 0.0 {
        norm(pa)
    } else if dbp < 0.0 {
        norm(sub(p, b))
    } else {
        f64::NAN
    }
}

/// Whether `q` lies on the segment `pr` within twice [`MODEL_TOL`] (the pin's
/// `cpts_are_colinear` in three dimensions, on Euclidean points).
#[must_use]
pub fn on_segment(p: [f64; 3], q: [f64; 3], r: [f64; 3]) -> bool {
    distance_to_segment(q, p, r) <= 2.0 * MODEL_TOL
}

/// Whether the steps `q - p` and `r - q` are parallel: their unit vectors' squared sine below
/// [`PARALLEL_TOL`], false for a step with no unit vector (the pin's `cpts_are_colinear` in
/// four dimensions, on the weighted coordinates without the weight).
#[must_use]
pub fn parallel_steps(p: [f64; 3], q: [f64; 3], r: [f64; 3]) -> bool {
    let (Some(a), Some(b)) = (unit(sub(q, p)), unit(sub(r, q))) else {
        return false;
    };
    let d = dot(a, a) * dot(b, b) - dot(a, b) * dot(a, b);
    d.abs() < PARALLEL_TOL
}

fn unit(a: [f64; 3]) -> Option<[f64; 3]> {
    let d = norm(a);
    let inv = 1.0 / d;
    (d > 0.0 && inv.is_finite()).then(|| a.map(|x| x * inv))
}

fn combine(s: f64, a: [f64; 3], t: f64, b: [f64; 3]) -> [f64; 3] {
    [
        s * a[0] + t * b[0],
        s * a[1] + t * b[1],
        s * a[2] + t * b[2],
    ]
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::float_cmp)]

    use super::*;

    /// The pin's `line_line` test without its bounded miss (no bounded lines here).
    #[test]
    fn crossing_lines_meet_and_parallel_ones_do_not() {
        let hit = lines_meet([0.0; 3], [2.0, 0.0, 0.0], [1.0, -1.0, 0.0], [0.0, 2.0, 0.0])
            .unwrap()
            .unwrap();
        assert_eq!(hit, [1.0, 0.0, 0.0]);
        assert_eq!(
            lines_meet([0.0; 3], [2.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
            Ok(None)
        );
        let skew = lines_meet([0.0; 3], [1.0, 0.0, 0.0], [0.0, 0.0, 2.0], [0.0, 1.0, 0.0])
            .unwrap()
            .unwrap();
        assert_eq!(skew, [0.0, 0.0, 1.0]);
        assert_eq!(
            lines_meet([0.0; 3], [0.0; 3], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
            Err(LinesError::ZeroDirection)
        );
    }

    /// The pin's `segment_distances`, its `dist_pt_line_seg` cases.
    #[test]
    fn a_segments_distance_is_to_its_nearest_point() {
        let (a, b) = ([0.0; 3], [4.0, 0.0, 0.0]);
        assert_eq!(distance_to_segment([2.0, 3.0, 0.0], a, b), 3.0);
        assert_eq!(distance_to_segment([-3.0, 4.0, 0.0], a, b), 5.0);
        assert_eq!(distance_to_segment([7.0, 4.0, 0.0], a, b), 5.0);
        assert_eq!(distance_to_segment([0.0, 2.0, 0.0], a, a), 2.0);
        assert!(distance_to_segment([f64::NAN, 0.0, 0.0], a, b).is_nan());
    }

    /// The pin's `reflect_and_colinear`, its collinearity cases, and a step with no length.
    #[test]
    fn collinear_points_and_parallel_steps() {
        let (a, b, c) = ([0.0; 3], [1.0; 3], [2.0; 3]);
        assert!(on_segment(a, b, c));
        assert!(parallel_steps(a, b, c));
        let d = [2.0, 2.0, 2.5];
        assert!(!on_segment(a, b, d));
        assert!(!parallel_steps(a, a, d));
        assert!(on_segment([0.0; 3], [1.0, 1e-7, 0.0], [2.0, 0.0, 0.0]));
        assert!(!on_segment([0.0; 3], [3.0, 0.0, 0.0], [2.0, 0.0, 0.0]));
        assert!(parallel_steps([0.0; 3], [1.0, 1.0, 0.0], [0.0, 0.0, 0.0]));
    }
}
