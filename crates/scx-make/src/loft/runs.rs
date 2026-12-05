// Written for solidcorex. Apache-2.0.
// After solidcore at 08ddd4cd09: `solidcore-sweep/src/sweep/loft_sections/runs.rs` (`loft_runs`,
// `joined_pieces`, `unify_curves` and what they call).
// Upstream record (verbatim from that file): Upstream: none (not in SMLib). Replaces the forced
// first-section knots of SolidCraft's `loft_section_curves` (`crates/kernel/src/smlib_sweeps.rs`)
// and the knot union of `unified` (`crates/kernel/src/loft_rails.rs`), and holds the arithmetic of
// its `joined`, a sweep profile's pieces of one curve as one B-spline ([`joined_pieces`]).
// Changes: a run is a [`NurbsCurve`], joined, halved, raised and refined by scx-nurbs, where the
// pin has its own chain of Bézier spans and its own knot insertion and elevation. A section is one
// loop: a hole's runs are a call of their own. A section whose pieces do not meet is refused (the
// pin joins them as if they did, or takes the gap for the start of a hole). Curves that are not
// clamped are clamped (the pin refuses them). Errors are typed.

//! The runs of one drawn curve in a loft's sections (task `PF123`): each joined into one curve,
//! and the runs that pair across the sections brought to one parameter.
//!
//! A loft should depend on the curves as they were drawn, not on how they are stored. The spans of
//! a fitted spline, or the quarters of an ellipse, are one curve, so they are one wall and as
//! smooth as the curve is. The caller says which neighbouring pieces come from one drawn curve
//! ([`RunSection::joins`]).
//!
//! - **Runs.** A section is cut into runs where a piece is not joined to the one before it, and in
//!   an open section where the curve turns a corner. Runs pair in order across the sections. An
//!   open section with fewer runs has its longest run cut in half until it has as many.
//! - **One curve a run.** Each piece is given the length of parameter that keeps the speed through
//!   its joint with the one before. For the spans of a fitted spline that is chord length, and for
//!   those of a drawn B-spline its own knots. A joint's knot is then removed as often as that is
//!   proved to move the curve by rounding only ([`REMOVAL`]).
//! - **Tangent joints.** Where two runs meet without a corner in two sections or more, they are
//!   given one speed ratio there ([`tangent`](super::tangent)), so that the skin is not creased
//!   between the sections.
//! - **One knot vector a column.** The runs that pair are over `[0, 1]` with one degree and one
//!   knot vector. Where knots of different sections nearly agree they share their mean: two knots
//!   a breath apart would put control points a breath apart. Each section's knot is moved while its
//!   spans are still Bézier curves between knots of full multiplicity, so no curve changes.

use scx_num::math::{EFF_ZERO_RAD, EFF_ZERO_SQRT};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, CompatibleCurves, KnotVector, NurbsCurve};

use super::error::{End, LoftDefect, LoftError, LoftRefusal};
use super::free::GAUSS_8;
use super::tangent::smooth_joints;
use super::two_rails::unit;

/// How far, in roundings of the curve's largest coordinate, removing a joint's knot may move the
/// curve. The pin takes 128 by an estimate; here it is a proved bound, whose own count of its
/// roundings reaches 30,000 for a rational curve of degree 6.
const REMOVAL: f64 = 131_072.0;
/// How far two numbers of size 1 may differ and be one: parameters, speed ratios and weights'
/// slopes (the pin's `ONE_DERIVATIVE`).
pub(super) const SAME: f64 = EFF_ZERO_SQRT;
/// The least distance (mm) of two control points a column's knots are kept apart for (the pin's).
pub(super) const MIN_CONTROL_GAP: f64 = 1e-6;
/// The most passes of a column's shared knots (the pin's).
const SHARE_PASSES: usize = 16;

/// A loft section as its pieces, end to end, and which of them come from one drawn curve.
#[derive(Debug, Clone, PartialEq)]
pub struct RunSection {
    /// The pieces in the order the loft takes them.
    pub pieces: Vec<NurbsCurve<3>>,
    /// `joins[i]`: piece `i` goes on the curve of piece `i - 1`. A missing entry is `false`, and
    /// the first is not read: every section starts with a run of its own.
    pub joins: Vec<bool>,
}

/// A run of a section as the skin takes it.
#[derive(Debug, Clone, PartialEq)]
pub struct SectionRun {
    /// The run as one curve over `[0, 1]`. Where any run of its column was joined, halved or made
    /// tangent, every section's is on one degree and one knot vector.
    pub curve: NurbsCurve<3>,
    /// The section's pieces it covers, in order.
    pub pieces: Vec<usize>,
    /// The piece it is, unchanged but for its parameter.
    pub given: Option<usize>,
}

/// A run as it is worked on: its curve over `[0, 1]`, with a knot of full multiplicity between
/// its spans.
#[derive(Debug, Clone)]
pub(super) struct Run {
    pub(super) curve: NurbsCurve<3>,
    pub(super) pieces: Vec<usize>,
    pub(super) given: Option<usize>,
    /// Whether its column goes onto one knot vector: it is joined from several pieces, half of a
    /// run that was, or made tangent to its neighbour.
    pub(super) joined: bool,
}

/// The runs of `sections`, all `closed` or all open, in order: every section has as many, and run
/// `k` of each bounds column `k` of the skin ([module](self)). Two curves of one section meet when
/// they are within `gap` (mm).
///
/// Closed sections are given started alike, with as many runs as each other. The result is what
/// [`loft_sheet`](super::loft_sheet) takes as its sections.
///
/// # Errors
///
/// [`LoftError::Refused`] for a section with no piece, or closed sections with different counts
/// of runs ([`LoftRefusal::Count`]), and for pieces that do not meet ([`LoftRefusal::Gap`]); a
/// [`LoftError::Defect`] for a curve too high in degree to be raised to its neighbours'.
pub fn section_runs(
    sections: &[RunSection],
    closed: bool,
    gap: f64,
) -> Result<Vec<Vec<SectionRun>>, LoftError> {
    strip_runs(sections, &[], closed, gap)
}

/// [`section_runs`] where the open sections are held together at `strips`: for each section the
/// pieces that start a run there, in order, as many as the others have. Between two of them the
/// sections are brought to one count of runs as they are between their ends.
pub(super) fn strip_runs(
    sections: &[RunSection],
    strips: &[Vec<usize>],
    closed: bool,
    gap: f64,
) -> Result<Vec<Vec<SectionRun>>, LoftError> {
    let count = |section, count| LoftError::Refused(LoftRefusal::Count { section, count });
    let mut all = sections
        .iter()
        .enumerate()
        .map(|(k, s)| runs_of(k, s, closed, gap))
        .collect::<Result<Vec<_>, _>>()?;
    let most = all.iter().map(Vec::len).max().unwrap_or(0);
    for (section, runs) in all.iter().enumerate() {
        if runs.is_empty() || (closed && runs.len() != most) {
            return Err(count(section, runs.len()));
        }
    }
    let held = strips.iter().map(Vec::len).max().unwrap_or(0);
    let mut most = 0;
    for strip in 0..=held {
        // The runs of the strip after the `most` ones of those before it.
        let mut own = Vec::with_capacity(all.len());
        for (k, runs) in all.iter().enumerate() {
            let next = strips.get(k).and_then(|s| s.get(strip));
            let before = |r: &&Run| next.is_none_or(|n| r.pieces.first() < Some(n));
            own.push(runs.iter().skip(most).take_while(before).count());
        }
        let want = own.iter().copied().max().unwrap_or(0);
        for (runs, own) in all.iter_mut().zip(own) {
            if own < want {
                let after = runs.split_off(most + own);
                let mut strip = runs.split_off(most);
                while strip.len() < want {
                    halve_longest(&mut strip)?;
                }
                runs.extend(strip);
                runs.extend(after);
            }
        }
        most += want;
    }
    smooth_joints(&mut all, closed)?;
    let mut out: Vec<Vec<SectionRun>> = all.iter().map(|_| Vec::with_capacity(most)).collect();
    for k in 0..most {
        let column: Vec<&Run> = all.iter().filter_map(|s| s.get(k)).collect();
        let shared = column.iter().any(|r| r.joined);
        let curves: Vec<NurbsCurve<3>> = if shared {
            unify(column.iter().map(|r| r.curve.clone()).collect())?
        } else {
            column
                .iter()
                .zip(sections)
                .map(|(r, s)| match r.given.and_then(|i| s.pieces.get(i)) {
                    Some(piece) => unit(piece),
                    None => simplified(r.curve.clone()),
                })
                .collect::<Result<_, _>>()?
        };
        for ((runs, r), curve) in out.iter_mut().zip(&column).zip(curves) {
            runs.push(SectionRun {
                curve,
                pieces: r.pieces.clone(),
                given: r.given.filter(|_| !shared),
            });
        }
    }
    Ok(out)
}

/// The pieces of one drawn curve as that curve: the first over a length 1 of parameter, each next
/// one over the length that keeps the speed through their joint. Pieces meet when they are within
/// `gap` (mm).
///
/// A piece's control points stay as given. A rational piece's weights are scaled to meet those of
/// the one before it, and after a joint with no speed on a side (a cusp) a piece's first span is
/// as long as the last one before it.
///
/// # Errors
///
/// [`LoftError::Refused`] for no pieces ([`LoftRefusal::Count`]) or pieces that do not meet
/// ([`LoftRefusal::Gap`]).
pub fn joined_pieces(pieces: &[NurbsCurve<3>], gap: f64) -> Result<NurbsCurve<3>, LoftError> {
    let Some((first, rest)) = pieces.split_first() else {
        return Err(LoftError::Refused(LoftRefusal::Count {
            section: 0,
            count: 0,
        }));
    };
    let mut whole = unit(&spans_apart(first)?)?;
    for (curve, piece) in rest.iter().enumerate() {
        let piece = spans_apart(piece)?;
        if end(&whole, End::End).distance(end(&piece, End::Start)) > gap {
            return Err(LoftError::Refused(LoftRefusal::Gap { section: 0, curve }));
        }
        let (arrives, leaves) = (speed(&whole, End::End), speed(&piece, End::Start));
        let mut scale = leaves / arrives;
        if !(scale.is_finite() && scale > 0.0) {
            scale = last_span(&whole) / first_span(&piece);
        }
        whole = whole.joined(&stretched(&piece, scale)?, gap)?;
    }
    Ok(whole)
}

/// The columns of curves, `columns[k][s]` section `s`'s curve in column `k`, each on one degree and
/// one knot vector over `[0, 1]`, with knots that nearly agree shared. No curve changes but for its
/// parameter. The curves of a column that already share their degree and knots come back as they
/// are.
///
/// # Errors
///
/// A [`LoftError::Defect`] for a curve too high in degree to be raised to its neighbours'.
pub fn unify_columns(columns: &[Vec<NurbsCurve<3>>]) -> Result<Vec<Vec<NurbsCurve<3>>>, LoftError> {
    let one = |c: &[NurbsCurve<3>]| {
        c.windows(2)
            .all(|w| matches!(w, [a, b] if a.knot_vector() == b.knot_vector()))
    };
    columns
        .iter()
        .map(|column| {
            let given: Vec<_> = column.iter().map(unit).collect::<Result<_, _>>()?;
            if one(&given) {
                return Ok(given);
            }
            unify(given.iter().map(spans_apart).collect::<Result<_, _>>()?)
        })
        .collect()
}

/// The runs of section `k`.
fn runs_of(k: usize, s: &RunSection, closed: bool, gap: f64) -> Result<Vec<Run>, LoftError> {
    let mut runs: Vec<Vec<usize>> = Vec::new();
    for (i, piece) in s.pieces.iter().enumerate() {
        let before = i.checked_sub(1).and_then(|b| s.pieces.get(b));
        if before.is_some_and(|b| end(b, End::End).distance(end(piece, End::Start)) > gap) {
            return Err(LoftError::Refused(LoftRefusal::Gap {
                section: k,
                curve: i - 1,
            }));
        }
        let joins = s.joins.get(i).copied().unwrap_or(false)
            && before.is_some_and(|b| {
                closed || runs_on(derivative(b, End::End), derivative(piece, End::Start))
            });
        match runs.last_mut() {
            Some(run) if joins => run.push(i),
            _ => runs.push(vec![i]),
        }
    }
    if let (true, Some(a), Some(b)) = (closed, s.pieces.last(), s.pieces.first())
        && end(a, End::End).distance(end(b, End::Start)) > gap
    {
        return Err(LoftError::Refused(LoftRefusal::Gap {
            section: k,
            curve: s.pieces.len() - 1,
        }));
    }
    runs.into_iter()
        .map(|run| {
            let of: Vec<NurbsCurve<3>> = run
                .iter()
                .filter_map(|&i| s.pieces.get(i).cloned())
                .collect();
            Ok(Run {
                curve: unit(&joined_pieces(&of, gap)?)?,
                given: match run.as_slice() {
                    [one] => Some(*one),
                    _ => None,
                },
                joined: run.len() > 1,
                pieces: run,
            })
        })
        .collect()
}

/// Cuts the longest run (the last of equal ones) in half at the middle of its parameter.
fn halve_longest(runs: &mut Vec<Run>) -> Result<(), LoftError> {
    let lengths = runs
        .iter()
        .map(|r| length(&r.curve))
        .collect::<Result<Vec<_>, _>>()?;
    let longest = (0..runs.len()).max_by(|&a, &b| {
        let at = |k: usize| lengths.get(k).copied().unwrap_or(0.0);
        at(a).total_cmp(&at(b))
    });
    let Some((i, run)) = longest.and_then(|i| Some((i, runs.get(i)?))) else {
        return Err(LoftError::Defect(LoftDefect::Matching));
    };
    let (a, b) = run.curve.split(0.5)?;
    let half = |c: &NurbsCurve<3>| -> Result<Run, LoftError> {
        Ok(Run {
            curve: unit(c)?,
            given: None,
            ..run.clone()
        })
    };
    let halves = [half(&a)?, half(&b)?];
    runs.splice(i..=i, halves);
    Ok(())
}

/// The curves of a column, each over `[0, 1]` with knots of full multiplicity between its spans, on
/// one degree and one knot vector, those that nearly agree shared ([module](self)).
fn unify(curves: Vec<NurbsCurve<3>>) -> Result<Vec<NurbsCurve<3>>, LoftError> {
    let degree = curves.iter().map(NurbsCurve::degree).max().unwrap_or(1);
    let curves = curves
        .into_iter()
        .map(|c| Ok(c.elevate(degree - c.degree())?))
        .collect::<Result<Vec<_>, LoftError>>()?;
    let mut shortest = f64::INFINITY;
    for c in &curves {
        shortest = shortest.min(length(c)?);
    }
    let gap = MIN_CONTROL_GAP * degree as f64 / shortest;
    let near = if gap.is_finite() { gap.max(SAME) } else { SAME };
    let mut breaks: Vec<Vec<f64>> = curves.iter().map(inner).collect();
    share(&mut breaks, near);
    let curves = curves
        .iter()
        .zip(&breaks)
        .map(|(c, b)| simplified(with_breaks(c, b)?))
        .collect::<Result<Vec<_>, LoftError>>()?;
    let one = CompatibleCurves::from_curves(&curves)?;
    (0..curves.len())
        .map(|k| one.curve(k).ok_or(LoftError::Defect(LoftDefect::Matching)))
        .collect()
}

/// Gives the breaks of different curves that lie within `near` of the first of them their mean.
/// Means can come near the next breaks, so the passes are repeated until none moves.
fn share(breaks: &mut [Vec<f64>], near: f64) {
    for _ in 0..SHARE_PASSES {
        let mut all: Vec<(f64, usize, usize)> = breaks
            .iter()
            .enumerate()
            .flat_map(|(s, b)| b.iter().enumerate().map(move |(i, &u)| (u, s, i)))
            .collect();
        all.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        let mut changed = false;
        let mut rest = all.as_slice();
        while let Some(&(first, ..)) = rest.first() {
            let mut seen = Vec::new();
            let count = rest
                .iter()
                .take_while(|&&(u, s, _)| {
                    let new = u - first <= near && !seen.contains(&s);
                    seen.push(s);
                    new
                })
                .count();
            let (together, after) = rest.split_at(count.max(1));
            let mean = together.iter().map(|m| m.0).sum::<f64>() / together.len() as f64;
            for &(u, s, i) in together.iter().filter(|_| together.len() > 1) {
                if let Some(x) = breaks.get_mut(s).and_then(|b| b.get_mut(i)) {
                    changed |= u != mean;
                    *x = mean;
                }
            }
            rest = after;
        }
        if !changed {
            return;
        }
    }
}

/// `c` with its inner knots, each of full multiplicity, moved to `breaks`.
fn with_breaks(c: &NurbsCurve<3>, breaks: &[f64]) -> Result<NurbsCurve<3>, LoftError> {
    let p = c.degree();
    let knots = core::iter::repeat_n(0.0, p + 1)
        .chain(breaks.iter().flat_map(|&u| core::iter::repeat_n(u, p)))
        .chain(core::iter::repeat_n(1.0, p + 1))
        .collect();
    on_knots(c, knots)
}

/// `c` with each inner knot removed as often as [`REMOVAL`] allows.
fn simplified(mut c: NurbsCurve<3>) -> Result<NurbsCurve<3>, LoftError> {
    let size = c
        .points()
        .iter()
        .flatten()
        .fold(1.0_f64, |m, x| m.max(x.abs()));
    let tolerance = REMOVAL * f64::EPSILON * size;
    for u in inner(&c) {
        let times = c.knot_vector().multiplicity(u);
        c = c.remove_knot(u, times, tolerance)?.curve;
    }
    Ok(c)
}

/// `c`, clamped, with every inner knot of full multiplicity, and polynomial where its weights are
/// all 1.
fn spans_apart(c: &NurbsCurve<3>) -> Result<NurbsCurve<3>, LoftError> {
    let mut c = c.clamped()?;
    if c.weights().is_some_and(|w| w.iter().all(|&w| w == 1.0)) {
        c = NurbsCurve::new(c.knot_vector().clone(), c.points().to_vec(), None)?;
    }
    let p = c.degree();
    for u in inner(&c) {
        let have = c.knot_vector().multiplicity(u);
        if have < p {
            c = c.insert_knot(u, p - have)?;
        }
    }
    Ok(c)
}

/// The knots strictly inside the domain of `c`, each once.
pub(super) fn inner(c: &NurbsCurve<3>) -> Vec<f64> {
    let (a, b) = c.knot_vector().ends();
    c.knot_vector()
        .breakpoints()
        .map(|(u, _)| u)
        .filter(|&u| a < u && u < b)
        .collect()
}

/// `c` with its parameter `scale` times as long.
fn stretched(c: &NurbsCurve<3>, scale: f64) -> Result<NurbsCurve<3>, LoftError> {
    let (a, _) = c.knot_vector().ends();
    on_knots(c, c.knots().iter().map(|&u| (u - a) * scale).collect())
}

fn on_knots(c: &NurbsCurve<3>, knots: Vec<f64>) -> Result<NurbsCurve<3>, LoftError> {
    let knots = KnotVector::new(c.degree(), knots)?;
    Ok(match (c.weighted_points(), c.weights()) {
        (Some(h), Some(w)) => NurbsCurve::from_homogeneous(knots, h.to_vec(), w.to_vec())?,
        _ => NurbsCurve::new(knots, c.points().to_vec(), None)?,
    })
}

/// `curves`, each over `[0, 1]`, end to end: curve `k` over `[k, k + 1]`. A `closed` whole ends at
/// its start bit for bit. They meet within `gap`.
pub(super) fn whole(
    curves: impl IntoIterator<Item = NurbsCurve<3>>,
    closed: bool,
    gap: f64,
) -> Result<NurbsCurve<3>, LoftError> {
    let mut curves = curves.into_iter();
    let first = curves
        .next()
        .ok_or(LoftError::Defect(LoftDefect::Matching))?;
    let whole = curves.try_fold(first, |whole, c| whole.joined(&c, gap))?;
    if !closed {
        return Ok(whole);
    }
    let (last, start) = (whole.points().len() - 1, end(&whole, End::Start));
    moved(&whole, |k| (k == last).then_some(start))
}

/// The curve with the control points `to` gives moved there.
pub(super) fn moved(
    c: &NurbsCurve<3>,
    to: impl Fn(usize) -> Option<Point3>,
) -> Result<NurbsCurve<3>, LoftError> {
    let points = c.points().iter().enumerate();
    Ok(NurbsCurve::new(
        c.knot_vector().clone(),
        points
            .map(|(k, &p)| to(k).map_or(p, Point3::to_array))
            .collect(),
        c.weights().map(<[f64]>::to_vec),
    )?)
}

/// The first ([`End::Start`]) or the last control point: a clamped curve's end.
pub(super) fn end(c: &NurbsCurve<3>, which: End) -> Point3 {
    let p = match which {
        End::Start => c.points().first(),
        End::End => c.points().last(),
    };
    p.map_or(Point3::ORIGIN, |&p| Point3::from_array(p))
}

/// The derivative at the start ([`End::Start`]) or the end of a curve; zero where it has none.
pub(super) fn derivative(c: &NurbsCurve<3>, which: End) -> Vec3 {
    let (a, b) = c.knot_vector().ends();
    let (u, side) = match which {
        End::Start => (a, Approach::Above),
        End::End => (b, Approach::Below),
    };
    c.derivs::<2>(u, side)
        .map_or(Vec3::ZERO, |[_, d]| Vec3::from_array(d))
}

fn speed(c: &NurbsCurve<3>, which: End) -> f64 {
    derivative(c, which).length()
}

/// How long the first span of `c` is in its parameter.
fn first_span(c: &NurbsCurve<3>) -> f64 {
    let (a, b) = c.knot_vector().ends();
    inner(c).first().copied().unwrap_or(b) - a
}

fn last_span(c: &NurbsCurve<3>) -> f64 {
    let (a, b) = c.knot_vector().ends();
    b - inner(c).last().copied().unwrap_or(a)
}

/// Whether a curve that arrives with the derivative `a` goes on with `b` without a corner: both
/// have a length, and they turn by no more than the angular zero (the pin's `smooth`).
pub(super) fn runs_on(a: Vec3, b: Vec3) -> bool {
    let lengths = a.length() * b.length();
    lengths > 0.0 && a.dot(b) > 0.0 && a.cross(b).length() <= EFF_ZERO_RAD * lengths
}

/// The length of `c`, each knot span by eight-point Gauss-Legendre.
fn length(c: &NurbsCurve<3>) -> Result<f64, LoftError> {
    let mut total = 0.0;
    for w in c.knots().windows(2) {
        let &[a, b] = w else { continue };
        if b <= a {
            continue;
        }
        let (middle, half) = (0.5 * (a + b), 0.5 * (b - a));
        for (x, weight) in GAUSS_8 {
            let [_, d] = c.derivs::<2>(middle + half * x, Approach::Above)?;
            total += weight * half * Vec3::from_array(d).length();
        }
    }
    Ok(total)
}

#[cfg(test)]
mod tests {
    use core::f64::consts::{FRAC_1_SQRT_2, TAU};

    use scx_num::fmath;
    use scx_num::vector2d::Point2;
    use scx_planar::spline::{Closure, fit_beziers};

    use super::*;

    const GAP: f64 = 1e-9;

    fn curve(knots: &[f64], points: &[[f64; 3]], weights: Option<&[f64]>) -> NurbsCurve<3> {
        let p = knots.len() - points.len() - 1;
        let knots = KnotVector::new(p, knots.to_vec()).unwrap();
        NurbsCurve::new(knots, points.to_vec(), weights.map(<[f64]>::to_vec)).unwrap()
    }

    fn bezier(points: &[[f64; 3]], weights: Option<&[f64]>) -> NurbsCurve<3> {
        let n = points.len();
        curve(&[vec![0.0; n], vec![1.0; n]].concat(), points, weights)
    }

    fn line(a: [f64; 3], b: [f64; 3]) -> NurbsCurve<3> {
        bezier(&[a, b], None)
    }

    /// The arc about `c` from `a` to `b`, under a half turn.
    fn arc(c: [f64; 3], a: [f64; 3], b: [f64; 3]) -> NurbsCurve<3> {
        let [c, a, b] = [c, a, b].map(Point3::from_array);
        let (u, v) = (a - c, b - c);
        let w = (0.5 + 0.5 * u.dot(v) / u.dot(u)).sqrt();
        let middle = c + (u + v) * (0.5 / (w * w));
        let points = [a, middle, b].map(Point3::to_array);
        bezier(&points, Some(&[1.0, w, 1.0]))
    }

    fn at(c: &NurbsCurve<3>, u: f64) -> Point3 {
        let [p] = c.derivs::<1>(u, Approach::Above).unwrap();
        Point3::from_array(p)
    }

    /// The spans of the natural chord-length cubic through `points` (a sketch's fitted spline).
    fn fit(points: &[[f64; 3]]) -> Vec<NurbsCurve<3>> {
        let flat: Vec<Point2> = points.iter().map(|&[x, y, _]| Point2::new(x, y)).collect();
        let z = points[0][2];
        fit_beziers(&flat, Closure::Open)
            .unwrap()
            .iter()
            .map(|s| bezier(&s.map(|p| [p.x, p.y, z]), None))
            .collect()
    }

    fn each_its_own(pieces: Vec<NurbsCurve<3>>) -> RunSection {
        RunSection {
            joins: vec![false; pieces.len()],
            pieces,
        }
    }

    /// The farthest a run's curve strays from the pieces it covers: samples, each to its nearest
    /// point by golden sections.
    fn strays(given: &RunSection, run: &SectionRun) -> f64 {
        let near = |q: Point3, piece: &NurbsCurve<3>| {
            let d = |t: f64| at(piece, t).distance(q);
            let j = (0..=256)
                .min_by(|&a, &b| d(f64::from(a) / 256.0).total_cmp(&d(f64::from(b) / 256.0)))
                .unwrap();
            let (mut lo, mut hi) = (
                (f64::from(j) - 1.0).max(0.0) / 256.0,
                (f64::from(j) + 1.0).min(256.0) / 256.0,
            );
            for _ in 0..100 {
                let (x, y) = (hi - 0.618 * (hi - lo), lo + 0.618 * (hi - lo));
                if d(x) < d(y) {
                    hi = y;
                } else {
                    lo = x;
                }
            }
            d(0.5 * (lo + hi))
        };
        (0..=64)
            .map(|i| {
                let q = at(&run.curve, f64::from(i) / 64.0);
                run.pieces
                    .iter()
                    .map(|&k| near(q, &given.pieces[k]))
                    .fold(f64::INFINITY, f64::min)
            })
            .fold(0.0, f64::max)
    }

    /// The derivative in space and `w' / w` at an end.
    fn leaving(c: &NurbsCurve<3>, which: End) -> (Vec3, f64) {
        let w = c
            .weights()
            .map_or_else(|| vec![1.0; c.points().len()], <[f64]>::to_vec);
        let p = c.degree() as f64;
        let n = w.len();
        let rate = match which {
            End::Start => p * (w[1] - w[0]) / w[0] / first_span(c),
            End::End => p * (w[n - 1] - w[n - 2]) / w[n - 1] / last_span(c),
        };
        (derivative(c, which), rate)
    }

    /// The worst difference between the sections, over the joints `(left, right)`, of the speeds'
    /// ratio and of the jump of the weights' rates: the skin is tangent where both agree.
    fn disagreement(runs: &[Vec<SectionRun>], joints: &[(usize, usize)]) -> f64 {
        let mut worst = 0.0_f64;
        for &(l, r) in joints {
            let per: Vec<(f64, f64)> = runs
                .iter()
                .map(|s| {
                    let ((dl, wl), (dr, wr)) = (
                        leaving(&s[l].curve, End::End),
                        leaving(&s[r].curve, End::Start),
                    );
                    let ratio = dr.length() / dl.length();
                    (ratio, wr - ratio * wl)
                })
                .collect();
            for x in &per {
                worst = worst
                    .max((x.0 / per[0].0 - 1.0).abs())
                    .max((x.1 - per[0].1).abs());
            }
        }
        worst
    }

    /// The joints of a closed section of `n` runs.
    fn around(n: usize) -> Vec<(usize, usize)> {
        (0..n).map(|k| (k, (k + 1) % n)).collect()
    }

    /// Every piece as a run of its own, unchanged.
    fn as_given(sections: &[RunSection]) -> Vec<Vec<SectionRun>> {
        let run = |(i, c): (usize, &NurbsCurve<3>)| SectionRun {
            curve: unit(c).unwrap(),
            pieces: vec![i],
            given: Some(i),
        };
        sections
            .iter()
            .map(|s| s.pieces.iter().enumerate().map(run).collect())
            .collect()
    }

    /// The spans of a fitted spline join into one C2 curve through the same points, its knots the
    /// chords' lengths.
    #[test]
    fn a_fit_splines_spans_join_into_one_c2_curve_on_chord_knots() {
        let points = [
            [0.0, -598.27, 0.0],
            [677.78, -566.21, 0.0],
            [1217.13, -396.47, 0.0],
            [1650.0, 1200.0, 0.0],
        ];
        let pieces = fit(&points);
        let section = RunSection {
            pieces: pieces.clone(),
            joins: vec![true; 3],
        };
        let runs = section_runs(&[section], false, GAP).unwrap();
        let [run] = runs[0].as_slice() else {
            panic!("one run: {runs:?}")
        };
        assert_eq!(run.pieces, [0, 1, 2]);
        let c = &run.curve;
        let knots = inner(c);
        assert_eq!(c.points().len(), 6, "two simple knots: {:?}", c.knots());
        let chords: Vec<f64> = points
            .windows(2)
            .map(|w| Point3::from_array(w[0]).distance(Point3::from_array(w[1])))
            .collect();
        let total: f64 = chords.iter().sum();
        assert!((knots[0] - chords[0] / total).abs() < 1e-9, "{knots:?}");
        assert!((knots[1] - (chords[0] + chords[1]) / total).abs() < 1e-9);
        for (k, piece) in pieces.iter().enumerate() {
            for j in 0..=10 {
                let t = f64::from(j) / 10.0;
                let u = (chords[..k].iter().sum::<f64>() + t * chords[k]) / total;
                assert!(at(c, u.min(1.0)).distance(at(piece, t)) < 1e-9);
            }
        }
    }

    /// Pieces join on their own control points, a rational one's weights scaled to meet the one
    /// before, each over the parameter that keeps the speed, and over the last one's after a joint
    /// without speed. Pieces that do not meet are refused, where the pin refuses other degrees:
    /// here those are raised.
    #[test]
    fn a_profiles_pieces_join_on_their_own_points_at_the_speed_they_meet() {
        // Two quarters of a circle, the second with its weights doubled.
        let s = FRAC_1_SQRT_2;
        let a = [[2.0, 0.0, 0.0], [2.0, 2.0, 0.0], [0.0, 2.0, 0.0]];
        let b = [a[2], [-2.0, 2.0, 0.0], [-2.0, 0.0, 0.0]];
        let pieces = [
            bezier(&a, Some(&[1.0, s, 1.0])),
            bezier(&b, Some(&[2.0, 2.0 * s, 2.0])),
        ];
        let c = joined_pieces(&pieces, GAP).unwrap();
        assert_eq!(c.knots(), [0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]);
        assert_eq!(c.points(), [a[0], a[1], a[2], b[1], b[2]]);
        assert_eq!(c.weights().unwrap(), [1.0, s, 1.0, s, 1.0]);
        // Two cubics along x: the first arrives at speed 3, the second leaves at 6.
        let along = |x: [f64; 4]| bezier(&x.map(|x| [x, 0.0, 0.0]), None);
        let pieces = [along([0.0, 1.0, 2.0, 3.0]), along([3.0, 5.0, 7.0, 9.0])];
        let c = joined_pieces(&pieces, GAP).unwrap();
        assert_eq!(
            c.knots(),
            [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 3.0, 3.0, 3.0, 3.0]
        );
        let xs: Vec<f64> = c.points().iter().map(|p| p[0]).collect();
        assert_eq!(xs, [0.0, 1.0, 2.0, 3.0, 5.0, 7.0, 9.0]);
        // A cubic with a cusp at its middle, halved there.
        let cusp = bezier(
            &[
                [0.0, 0.0, 0.0],
                [3.0, 1.0, 0.0],
                [0.0, 1.0, 0.0],
                [3.0, 0.0, 0.0],
            ],
            None,
        );
        let (l, r) = cusp.split(0.5).unwrap();
        let c = joined_pieces(&[unit(&l).unwrap(), unit(&r).unwrap()], GAP).unwrap();
        assert_eq!(inner(&c), [1.0]);
        assert_eq!(c.knot_vector().ends(), (0.0, 2.0));
        let on = line([3.0, 0.0, 0.0], [9.0, 0.0, 0.0]);
        let raised = joined_pieces(&[along([0.0, 1.0, 2.0, 3.0]), on.clone()], GAP).unwrap();
        assert_eq!(raised.degree(), 3);
        assert_eq!(
            joined_pieces(&[on.clone(), on], GAP),
            Err(LoftError::Refused(LoftRefusal::Gap {
                section: 0,
                curve: 0
            }))
        );
        assert!(matches!(
            joined_pieces(&[], GAP),
            Err(LoftError::Refused(LoftRefusal::Count { .. }))
        ));
    }

    /// An open section's corner ends a run even within one drawn curve, and a section with fewer
    /// runs has its longest cut in half.
    #[test]
    fn corners_cut_runs_and_fewer_runs_are_halved() {
        let corner = RunSection {
            pieces: vec![
                bezier(&[0.0, 1.0, 2.0, 3.0].map(|x| [x, 0.0, 0.0]), None),
                bezier(&[0.0, 1.0, 2.0, 3.0].map(|y| [3.0, y, 0.0]), None),
            ],
            joins: vec![false, true],
        };
        let smooth = RunSection {
            pieces: fit(&[[0.0, 0.0, 4.0], [2.0, 1.0, 4.0], [3.0, 3.0, 4.0]]),
            joins: vec![false, true],
        };
        let runs = section_runs(&[corner, smooth.clone()], false, GAP).unwrap();
        assert_eq!((runs[0].len(), runs[1].len()), (2, 2));
        assert_eq!(
            (runs[0][0].pieces.as_slice(), runs[0][0].given),
            (&[0][..], None)
        );
        assert_eq!(runs[0][0].curve.knots(), runs[1][0].curve.knots());
        for run in &runs[1] {
            assert_eq!(run.pieces, [0, 1]);
            assert!(strays(&smooth, run) < 1e-9);
        }
    }

    /// A rounded rectangle on the plane `x`, turned by `turn` in it: lines and quarter arcs, each
    /// drawn on its own.
    fn rounded(x: f64, w: f64, h: f64, r: f64, turn: f64) -> RunSection {
        let (c, s) = (fmath::cos(turn), fmath::sin(turn));
        let p = |y: f64, z: f64| [x, c * y - s * z, s * y + c * z];
        let (a, b) = (w / 2.0, h / 2.0);
        each_its_own(vec![
            line(p(-a + r, -b), p(a - r, -b)),
            arc(p(a - r, -b + r), p(a - r, -b), p(a, -b + r)),
            line(p(a, -b + r), p(a, b - r)),
            arc(p(a - r, b - r), p(a, b - r), p(a - r, b)),
            line(p(a - r, b), p(-a + r, b)),
            arc(p(-a + r, b - r), p(-a + r, b), p(-a, b - r)),
            line(p(-a, b - r), p(-a, -b + r)),
            arc(p(-a + r, -b + r), p(-a, -b + r), p(-a + r, -b)),
        ])
    }

    /// Every joint of a line and an arc is tangent in each section, with a ratio of speeds of its
    /// own. The arcs take the lines' ratio at twice their degree, the lines stay as given, and no
    /// section moves.
    #[test]
    fn rounded_rectangles_of_other_radii_are_made_tangent_across_every_joint() {
        let sections = [
            rounded(0.0, 60.0, 40.0, 5.0, 0.0),
            rounded(60.0, 50.0, 50.0, 20.0, 0.35),
            rounded(120.0, 80.0, 30.0, 2.0, -0.2),
        ];
        assert!(disagreement(&as_given(&sections), &around(8)) > 0.1);
        let runs = section_runs(&sections, true, GAP).unwrap();
        let left = disagreement(&runs, &around(8));
        assert!(left < 1e-9, "{left}");
        for (given, runs) in sections.iter().zip(&runs) {
            assert_eq!(runs.len(), 8);
            for run in runs {
                let piece = &given.pieces[run.pieces[0]];
                if piece.degree() == 1 {
                    assert_eq!(run.given, run.pieces.first().copied());
                    assert_eq!(run.curve, unit(piece).unwrap());
                } else {
                    assert_eq!(run.curve.degree(), 4);
                }
                let off = strays(given, run);
                assert!(off < 1e-9, "a section moves by {off}");
            }
        }
    }

    /// A closed curve of six cubics through points of an ellipse, tangent at each, the derivative
    /// after joint `j` `ratio(j)` times the one before; each cubic drawn on its own.
    fn creased(a: f64, b: f64, z: f64, ratio: impl Fn(usize) -> f64) -> RunSection {
        let n = 6;
        let angle = |j: usize| TAU * (j % n) as f64 / n as f64;
        let point = |j| Point3::new(a * fmath::cos(angle(j)), b * fmath::sin(angle(j)), z);
        let tangent = |j| {
            let t = Vec3::new(-a * fmath::sin(angle(j)), b * fmath::cos(angle(j)), 0.0);
            t * (1.0 / t.length())
        };
        let before = |j: usize| point(j).distance(point(j + n - 1));
        let after = |j: usize| ratio(j % n) * before(j);
        let piece = |j: usize| {
            let points = [
                point(j),
                point(j) + tangent(j) * (after(j) / 3.0),
                point(j + 1) - tangent(j + 1) * (before(j + 1) / 3.0),
                point(j + 1),
            ];
            bezier(&points.map(Point3::to_array), None)
        };
        each_its_own((0..n).map(piece).collect())
    }

    /// Ratios 1e-7 apart agree already, and nothing is rebuilt. At 1e-5 the joints are matched, on
    /// breaks the column shares: no two control points come close.
    #[test]
    fn nearly_equal_ratios_are_left_or_matched_on_shared_breaks() {
        let pattern =
            |d: f64| move |j: usize| 1.0 + d * if j.is_multiple_of(2) { 1.0 } else { -0.5 };
        for (d, matched) in [(1e-7, false), (1e-5, true)] {
            let sections = [
                creased(15.0, 10.0, 0.0, pattern(0.0)),
                creased(20.0, 12.0, 10.0, pattern(d)),
            ];
            let runs = section_runs(&sections, true, GAP).unwrap();
            if !matched {
                assert_eq!(runs, as_given(&sections), "{d}");
                continue;
            }
            assert!(runs.iter().flatten().all(|r| r.curve.degree() == 6));
            assert!(disagreement(&runs, &around(6)) < 1e-9);
            let least = runs
                .iter()
                .flatten()
                .flat_map(|r| r.curve.points().windows(2))
                .map(|w| Point3::from_array(w[0]).distance(Point3::from_array(w[1])))
                .fold(f64::INFINITY, f64::min);
            assert!(least > 0.1, "control points {least} mm apart");
        }
    }

    /// A conic of middle weight 10 between lines cannot be given a still weight (its `D` would pass
    /// zero): it stays as given. The arc further on is matched all the same.
    #[test]
    fn a_joint_that_cannot_be_matched_is_left_and_the_others_are_not() {
        let section = |z: f64, a: f64, r: f64, b: f64, big: f64| {
            let p = |x: f64, y: f64| [x, y, z];
            let conic = [p(0.0, 0.0), p(r, 0.0), p(r, r)];
            each_its_own(vec![
                line(p(-a, 0.0), p(0.0, 0.0)),
                bezier(&conic, Some(&[1.0, 10.0, 1.0])),
                line(p(r, r), p(r, r + b)),
                arc(p(r - big, r + b), p(r, r + b), p(r - big, r + b + big)),
                line(p(r - big, r + b + big), p(r - big - a, r + b + big)),
            ])
        };
        let sections = [
            section(0.0, 10.0, 4.0, 8.0, 5.0),
            section(20.0, 15.0, 6.0, 5.0, 12.0),
            section(40.0, 8.0, 3.0, 12.0, 7.0),
        ];
        let runs = section_runs(&sections, false, GAP).unwrap();
        for (given, runs) in sections.iter().zip(&runs) {
            assert_eq!(runs[1].given, Some(1), "the conic is left as given");
            assert_eq!(runs[1].curve, unit(&given.pieces[1]).unwrap());
            assert_eq!(runs[3].curve.degree(), 4, "the arc is matched");
        }
        let left = disagreement(&runs, &[(2, 3), (3, 4)]);
        assert!(left < 1e-9, "{left}");
    }

    /// An ellipse's quarters, drawn as one curve, beside a cubic circle's: the skin's rows would
    /// crease at the quarters, where the ellipse's weight turns, so the spans beside them are given
    /// a still weight there. Scaled copies of one ellipse turn alike and are left.
    #[test]
    fn a_rational_runs_own_joints_are_smoothed_unless_the_sections_turn_alike() {
        let w = FRAC_1_SQRT_2;
        let ellipse = |a: f64, b: f64, z: f64| {
            let corner = [
                [a, 0.0],
                [a, b],
                [0.0, b],
                [-a, b],
                [-a, 0.0],
                [-a, -b],
                [0.0, -b],
                [a, -b],
            ];
            let p = |k: usize| [corner[k % 8][0], corner[k % 8][1], z];
            let quarter = |k: usize| {
                bezier(
                    &[p(2 * k), p(2 * k + 1), p(2 * k + 2)],
                    Some(&[1.0, w, 1.0]),
                )
            };
            RunSection {
                pieces: (0..4).map(quarter).collect(),
                joins: vec![true; 4],
            }
        };
        let alike = [ellipse(3.0, 2.0, 0.0), ellipse(6.0, 4.0, 5.0)];
        let runs = section_runs(&alike, true, GAP).unwrap();
        assert!(
            runs.iter()
                .all(|r| r.len() == 1 && r[0].curve.degree() == 2)
        );
        let mut other = creased(5.0, 5.0, 5.0, |_| 1.0);
        other.joins = vec![true; 6];
        let mixed = [ellipse(3.0, 2.0, 0.0), other];
        let runs = section_runs(&mixed, true, GAP).unwrap();
        let c = &runs[0][0].curve;
        assert!(strays(&mixed[0], &runs[0][0]) < 1e-9);
        // The weight's rate either side of each quarter.
        let (p, weights) = (c.degree(), c.weights().unwrap());
        let quarters: Vec<f64> = (1..4).map(|k| f64::from(k) / 4.0).collect();
        for &u in &quarters {
            let (a, b) = c.split(u).unwrap();
            let (before, after) = (leaving(&a, End::End).1, leaving(&b, End::Start).1);
            assert!(
                (after - before).abs() < 1e-6,
                "{before} {after} at {u}: {p} {weights:?}"
            );
        }
    }
}
