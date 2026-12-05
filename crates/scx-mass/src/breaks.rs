// Written for solidcorex. Apache-2.0.
//! Where an integrand stops being smooth: a surface's break lines (an analytic kind's arc
//! joins, a NURBS surface's knots) and a trim's own knots, and where a trim crosses a break
//! line. The integrals are split there, as the pin splits them, so no Kronrod piece spans a
//! kink; a missed split costs only bisections, never accuracy.

use scx_curve::arcs::Arcs;
use scx_curve::{Curve, Curve2, ParamShift};
use scx_num::vector2d::Point2;
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;

/// A surface's parameter direction.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Dir {
    U,
    V,
}

/// The break lines of `s` across `dir` strictly inside `(lo, hi)`, in order.
pub(crate) fn surface_breaks(s: &Surface, dir: Dir, lo: f64, hi: f64) -> Vec<f64> {
    let domain = s.domain();
    let arcs = match (s, dir) {
        (
            Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_),
            Dir::U,
        ) => domain.u.period().map(Arcs::turn),
        (Surface::Sphere(_), Dir::V) => Some(Arcs::half()),
        (Surface::Torus(_), Dir::V) => domain.v.period().map(Arcs::turn),
        (Surface::Nurbs(_) | Surface::Procedural(_), _) => {
            let Some(n) = crate::patch::net_of(s) else {
                return Vec::new();
            };
            let axis = match dir {
                Dir::U => ParamAxis::U,
                Dir::V => ParamAxis::V,
            };
            return inside(n.knots(axis), lo, hi);
        }
        _ => None,
    };
    arcs.and_then(|a| a.breaks(lo, hi)).unwrap_or_default()
}

/// A span of `v` this small a part of its face's `v` range is short: far below any feature,
/// far above the rounding of a trim that runs along a line.
pub(crate) const SHORT: f64 = 1e-9;

/// The sampled extent of one trim piece in the parameter plane.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Extent {
    pub(crate) u: (f64, f64),
    pub(crate) v: (f64, f64),
}

impl Extent {
    pub(crate) fn of(points: impl IntoIterator<Item = Point2>) -> Self {
        let none = (f64::INFINITY, f64::NEG_INFINITY);
        let grow = |(lo, hi): (f64, f64), x: f64| (lo.min(x), hi.max(x));
        points
            .into_iter()
            .fold(Self { u: none, v: none }, |e, q| Self {
                u: grow(e.u, q.x),
                v: grow(e.v, q.y),
            })
    }
}

/// The `v` a face's inner integrals run from, for its trims' `extents`: the lowest `v`, or
/// the highest break line a [`SHORT`] way above it; zero where no sample is finite.
///
/// Both the integral and the enclosure take their base here. Green's theorem holds from any
/// base where the loops' net `u` winding is zero, which both check, so the choice moves no
/// parameter and adds no error. A trim along a line rounds to either side of it, and from a
/// base an ulp below the line every integral has a span of its own up to the line.
///
/// The line is taken only where each piece that counts (its `u` moves) runs along it or
/// stays on or above it: one that rises through it would leave the enclosure a cell across
/// the line at that end, split down to the last bit.
pub(crate) fn base_v(s: &Surface, extents: &[Extent]) -> f64 {
    let lo = extents.iter().fold(f64::INFINITY, |a, e| a.min(e.v.0));
    let hi = extents.iter().fold(f64::NEG_INFINITY, |a, e| a.max(e.v.1));
    if !lo.is_finite() {
        return 0.0;
    }
    let near = lo + SHORT * (hi - lo);
    if !(lo < near && near.is_finite()) {
        return lo;
    }
    let Some(line) = surface_breaks(s, Dir::V, lo, near).last().copied() else {
        return lo;
    };
    let clear = |e: &Extent| e.u.0 >= e.u.1 || line <= e.v.0 || e.v.1 <= near;
    if extents.iter().all(clear) { line } else { lo }
}

/// A trim's own breaks strictly inside `(lo, hi)`: a NURBS curve's distinct knots. An angle
/// curve's arc joins lie on its surface's break lines and are found as crossings.
pub(crate) fn curve_breaks(c: &Curve2, lo: f64, hi: f64) -> Vec<f64> {
    curve_joins(c, lo, hi).into_iter().map(|(t, _)| t).collect()
}

/// [`curve_breaks`], each with how smooth the trim is across it: a NURBS curve of degree
/// `p` is `C^(p - m)` across a knot of multiplicity `m` (`0` when `m >= p`), a rational
/// one too, its numerator and weight each being so.
pub(crate) fn curve_joins(c: &Curve2, lo: f64, hi: f64) -> Vec<(f64, usize)> {
    match c {
        Curve2::Nurbs(n) => joins(n.knots(), n.degree(), lo, hi),
        // Its smoothness is its 3D curve's, at the parameter moved by its shift (which
        // keeps the knots' order).
        Curve2::OnChart(o) => match o.curve() {
            Curve::Nurbs(n) if o.shift() == ParamShift::NONE => {
                joins(n.knots(), n.degree(), lo, hi)
            }
            Curve::Nurbs(n) => {
                let moved: Vec<f64> = n.knots().iter().map(|&k| o.shift().apply(k)).collect();
                joins(&moved, n.degree(), lo, hi)
            }
            _ => Vec::new(),
        },
        _ => Vec::new(),
    }
}

/// The distinct values of the sorted `knots` of a degree-`p` curve strictly inside
/// `(lo, hi)`, each with `p` less its multiplicity (at least `0`).
fn joins(knots: &[f64], p: usize, lo: f64, hi: f64) -> Vec<(f64, usize)> {
    let mut out: Vec<(f64, usize)> = Vec::new();
    for &k in knots {
        if !(lo < k && k < hi) {
            continue;
        }
        match out.last_mut() {
            Some((l, c)) if *l == k => *c = c.saturating_sub(1),
            _ => out.push((k, p.saturating_sub(1))),
        }
    }
    out
}

/// The distinct values of the sorted `knots` strictly inside `(lo, hi)`.
fn inside(knots: &[f64], lo: f64, hi: f64) -> Vec<f64> {
    let mut out: Vec<f64> = Vec::new();
    for &k in knots {
        if lo < k && k < hi && out.last().is_none_or(|&l| l < k) {
            out.push(k);
        }
    }
    out
}

/// The parameters in `(lo, hi)` where `coord(t)` crosses one of `lines` (ascending), from a sign change
/// between `samples` (sorted, spanning `[lo, hi]`, each `(t, coord)`), bisected to the
/// last bit. A sample that lies on a line, with its neighbours on either side of it, is
/// the crossing itself (no pair of samples changes sign there). A tangent touch shows no
/// sign change and is not split.
pub(crate) fn crossings(
    samples: &[(f64, f64)],
    lines: &[f64],
    mut coord: impl FnMut(f64) -> f64,
) -> Vec<f64> {
    let mut out = Vec::new();
    for pair in samples.windows(2) {
        let [(t0, c0), (t1, c1)] = pair else {
            continue;
        };
        // Only the lines strictly between the pair's values can change sign over it (the
        // pin's `lines_between`): a piece's thousands of knot lines are not each asked.
        let (lo, hi) = (c0.min(*c1), c0.max(*c1));
        let a = lines.partition_point(|&x| x <= lo);
        let z = lines.partition_point(|&x| x < hi).max(a);
        for &b in lines.get(a..z).unwrap_or(&[]) {
            let (f0, f1) = (c0 - b, c1 - b);
            if (f0 * f1).partial_cmp(&0.0) != Some(std::cmp::Ordering::Less) {
                continue;
            }
            let (mut a, mut z, fa) = (*t0, *t1, f0);
            for _ in 0..80 {
                let m = 0.5 * (a + z);
                if !(a < m && m < z) {
                    break;
                }
                if (coord(m) - b) * fa > 0.0 {
                    a = m;
                } else {
                    z = m;
                }
            }
            out.push(0.5 * (a + z));
        }
    }
    for w in samples.windows(3) {
        let [(_, c0), (t, c), (_, c1)] = w else {
            continue;
        };
        for &b in lines {
            if *c == b && ((c0 - b) * (c1 - b)).partial_cmp(&0.0) == Some(std::cmp::Ordering::Less)
            {
                out.push(*t);
            }
        }
    }
    out.sort_by(f64::total_cmp);
    out.dedup();
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_surface::Torus;

    /// The pin's `a_cut_of_a_straight_pcurve_visits_only_the_knot_lines_it_crosses`: of a
    /// thousand lines, a straight piece over `[0, 1]` is bisected against the one it
    /// crosses, and finds it.
    #[test]
    fn a_piece_is_asked_only_against_the_lines_it_crosses() {
        let lines: Vec<f64> = (-500..500).map(|k| f64::from(k) + 0.5).collect();
        let samples = [(0.0, 0.0), (0.5, 0.25), (1.0, 1.0)];
        let mut calls = 0;
        let found = crossings(&samples, &lines, |t| {
            calls += 1;
            t
        });
        assert_eq!(found.len(), 1, "{found:?}");
        assert!((found[0] - 0.5).abs() <= 1e-15, "{found:?}");
        assert!(calls <= 80, "{calls}");
    }

    /// The base is the line where the trims run along it or stay above it, and the lowest
    /// `v` where one that counts rises through it or the line is no rounding away.
    #[test]
    fn the_base_is_the_line_a_trim_runs_along() {
        let mm = Length::from_mm;
        let t = Torus::new(Frame::WORLD, mm(10.0), mm(3.0), Sense::Forward).unwrap();
        let s = Surface::Torus(t);
        let e = |u: (f64, f64), v: (f64, f64)| Extent { u, v };
        let low = 0.25_f64.next_down().next_down();
        let along = e((0.0, 1.0), (low, 0.25_f64.next_up()));
        let top = e((0.0, 1.0), (0.4, 0.4));
        let side = e((0.0, 0.0), (low, 0.4));
        assert_eq!(base_v(&s, &[along, top, side]), 0.25);
        let rising = e((0.0, 0.1), (low, 0.4));
        assert_eq!(base_v(&s, &[along, top, rising]), low);
        let below = e((0.0, 1.0), (0.2499, 0.2499));
        assert_eq!(base_v(&s, &[below, top]), 0.2499);
        assert_eq!(base_v(&s, &[]), 0.0);
    }

    #[test]
    fn knots_inside_are_distinct() {
        assert_eq!(
            inside(&[0.0, 0.0, 0.5, 0.5, 1.0, 2.0, 2.0], 0.0, 2.0),
            vec![0.5, 1.0]
        );
    }

    #[test]
    fn a_join_is_as_smooth_as_its_multiplicity_leaves() {
        let knots = [
            0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.5, 1.5, 1.5, 2.0, 2.0, 2.0, 2.0,
        ];
        assert_eq!(
            joins(&knots, 3, 0.0, 2.0),
            vec![(0.5, 2), (1.0, 1), (1.5, 0)]
        );
        assert_eq!(joins(&knots, 3, 0.5, 1.5), vec![(1.0, 1)]);
    }

    #[test]
    fn a_crossing_is_bisected() {
        let samples: Vec<(f64, f64)> = (0..=4)
            .map(|i| (f64::from(i), f64::from(i) * 0.3))
            .collect();
        let t = crossings(&samples, &[0.45, 2.0], |t| t * 0.3);
        assert_eq!(t.len(), 1);
        assert!((t[0] - 1.5).abs() < 1e-15);
    }

    /// A trim that crosses a break line exactly at one of its samples crosses it there: no
    /// pair of samples changes sign, as the sample's own coordinate is the line's.
    #[test]
    fn a_crossing_at_a_sample_is_that_sample() {
        let samples: Vec<(f64, f64)> = (0..=4).map(|i| (f64::from(i), f64::from(i))).collect();
        assert_eq!(crossings(&samples, &[1.0, 4.0], |t| t), vec![1.0]);
        // a touch at a sample is not a crossing
        let touch: Vec<(f64, f64)> = [(0.0, 0.0), (1.0, 1.0), (2.0, 0.0)].to_vec();
        assert!(crossings(&touch, &[1.0], |t| 1.0 - (t - 1.0).abs()).is_empty());
    }
}
