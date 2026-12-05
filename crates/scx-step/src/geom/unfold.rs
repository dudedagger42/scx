// Written for solidcorex. Apache-2.0.
//! Control lines that turn back on themselves by no more than the allowance, taken out (the
//! pin's `topology::unfold_line`, `unfolded_curve` and `unfolded_surface`, #19471).
//!
//! An exporter's refinement can leave a spline's control polygon, or a row or column of its
//! net, stepping back on itself by a fraction of the file's uncertainty. The body check reads
//! such a net as folding (test 5, [`scx_surface::nurbs_health`]'s `Flaw::Folds`), and a curve
//! whose polygon runs out of its first point the wrong way stops and turns there. The reader
//! takes the wiggle out before anything is measured on the curve or surface:
//!
//! - a step that turns back by more than the check's 170 degrees on the last step that had a
//!   direction ([`step_turns_back`], [`step_has_direction`]), no longer than the allowance and
//!   shorter than that step, is a wiggle. Inside the line its inner end is moved onto its
//!   start; where it reaches the line's last point, every point from the end of the last
//!   forward step to the one before the last is moved onto the last;
//! - a run out of the first point, no longer than the allowance, that the next step turns back
//!   on and carries past the first point by more than the run, is turned the way the line goes:
//!   each of its points mirrored through the first point. The steps keep their lengths, so the
//!   curve keeps its speed at its start and leaves it the way it goes on.
//!
//! The ends never move. Each point keeps its weight, and a move is made only when it leaves the
//! point within the allowance of where the file has it, so (weights being positive, every point
//! of the curve or surface a convex combination of its control points) the shape moves by at
//! most the farthest any control point moved, the bound [`surface`] returns.

use std::ops::RangeInclusive;

use scx_curve::CurveError;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{NurbsCurve, NurbsError};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{SurfaceError, step_has_direction, step_turns_back};

use super::{NotMade, curve_err, surface_err};

/// The line `line` (its points as `original` has them, before any move) with its steps that
/// turn back by no more than `tol` (mm) taken out (see the module docs). A line not the length
/// of `original` is left as it is.
fn unfold_line(line: &mut [Point3], original: &[Point3], tol: f64) {
    if line.len() != original.len() {
        return;
    }
    let within = |i: usize, p: Point3| original.get(i).is_some_and(|o| o.distance(p) <= tol);
    let last = line.len().saturating_sub(1);
    // The last step that had a direction, and the index of the point it ended at.
    let mut before: Option<(Vec3, usize)> = None;
    // No step with a direction has turned back yet: the line is on its run out of its first
    // point.
    let mut running_out = true;
    for k in 0..last {
        let (Some(&a), Some(&b)) = (line.get(k), line.get(k + 1)) else {
            break;
        };
        // A step within the rounding of its two points carries no direction, as the check
        // takes it.
        if !step_has_direction(a, b) {
            continue;
        }
        let step = b - a;
        let back = before.filter(|&(d, _)| step_turns_back(d, step));
        // Back on the step before it, and shorter than that step: a wiggle on the way, not the
        // polygon running back (a curve that turns round, or one written back and forth).
        let turn = back.filter(|&(d, _)| step.length() <= tol && step.length() < d.length());
        if let Some((_, from)) = turn {
            // The points that move, and where to.
            let (run, onto): (RangeInclusive<usize>, Point3) = if k + 1 < last {
                (k + 1..=k + 1, a)
            } else {
                (from..=k, b)
            };
            if run.clone().all(|i| within(i, onto)) {
                for i in run {
                    if let Some(p) = line.get_mut(i) {
                        *p = onto;
                    }
                }
                continue;
            }
        }
        // Back past the first point, farther than the run out of it went: the run is the
        // wiggle, and is turned the way the line goes.
        if running_out
            && back.is_some()
            && let Some(&first) = line.first()
        {
            let run = first.distance(a);
            let mirror = |p: Point3| first + (first - p);
            let run_points = line.get(1..=k).map_or_default(<[Point3]>::to_vec);
            if run <= tol
                && first.distance(b) > run
                && run_points.len() == k
                && run_points
                    .iter()
                    .zip(1..)
                    .all(|(&p, i)| within(i, mirror(p)))
            {
                for (p, i) in run_points.into_iter().zip(1..) {
                    if let Some(q) = line.get_mut(i) {
                        *q = mirror(p);
                    }
                }
                before = Some((b - mirror(a), k + 1));
                running_out = false;
                continue;
            }
        }
        running_out &= back.is_none();
        before = Some((step, k + 1));
    }
}

/// The farthest any point of `line` lies from its place in `original`, and whether any moved.
fn moved(line: &[Point3], original: &[Point3]) -> Option<f64> {
    line.iter()
        .zip(original)
        .filter(|(a, b)| a != b)
        .map(|(a, b)| a.distance(*b))
        .reduce(f64::max)
}

/// The spline curve `n` with its control polygon's steps that turn back by no more than
/// `tol` taken out ([`unfold_line`]), or `None` where none does. Its ends stay where they
/// are, its knots and weights are its own.
///
/// # Errors
///
/// The curve's own refusal of its moved points (none is expected: every point is one of the
/// file's or a mirror of one through another).
pub(crate) fn curve(n: &NurbsCurve<3>, tol: Length) -> Result<Option<NurbsCurve<3>>, NotMade> {
    let original: Vec<Point3> = n.points().iter().map(|&p| Point3::from(p)).collect();
    let mut line = original.clone();
    unfold_line(&mut line, &original, tol.mm());
    if moved(&line, &original).is_none() {
        return Ok(None);
    }
    let points = line.iter().map(|p| [p.x, p.y, p.z]).collect();
    NurbsCurve::new(
        n.knot_vector().clone(),
        points,
        n.weights().map(<[f64]>::to_vec),
    )
    .map(Some)
    .map_err(|e: NurbsError| curve_err(CurveError::Nurbs(e)))
}

/// The spline surface `n` with each control row, then each column, unfolded as a curve's
/// polygon is ([`unfold_line`]), every move bounded against the net as the file wrote it (so a
/// point its row and its column both move stays within `tol` of its place), with the
/// farthest any control point moved: the most the surface moves. `None` where nothing moved.
///
/// # Errors
///
/// The surface's own refusal of its moved net (none is expected, as for [`curve`]).
pub(crate) fn surface(
    n: &NurbsSurface<3>,
    tol: Length,
) -> Result<Option<(NurbsSurface<3>, Length)>, NotMade> {
    let tol = tol.mm();
    let net = n.points();
    let (rows, cols) = (net.nrows(), net.ncols());
    let original: Vec<Point3> = net.points().iter().map(|&p| Point3::from(p)).collect();
    let mut grid = original.clone();
    for i in 0..rows {
        let span = i * cols..(i + 1) * cols;
        if let (Some(row), Some(was)) = (grid.get_mut(span.clone()), original.get(span)) {
            unfold_line(row, was, tol);
        }
    }
    let column = |g: &[Point3], j: usize| -> Vec<Point3> {
        (0..rows)
            .filter_map(|i| g.get(i * cols + j).copied())
            .collect()
    };
    for j in 0..cols {
        let (mut line, was) = (column(&grid, j), column(&original, j));
        unfold_line(&mut line, &was, tol);
        for (i, p) in line.into_iter().enumerate() {
            if let Some(q) = grid.get_mut(i * cols + j) {
                *q = p;
            }
        }
    }
    let Some(far) = moved(&grid, &original) else {
        return Ok(None);
    };
    let bad = |e| surface_err(SurfaceError::Nurbs(e));
    let points =
        Net::new(rows, cols, grid.iter().map(|p| [p.x, p.y, p.z]).collect()).map_err(bad)?;
    let unfolded = n.with_points(points).map_err(bad)?.with_periods();
    Ok(Some((unfolded, Length::from_mm(far))))
}

#[cfg(test)]
mod tests;
