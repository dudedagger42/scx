// Written for solidcorex. Apache-2.0.

//! The least value over the pairs of two curves that meet a condition (row `PT410`): the
//! pin's `Curve::global_curve_solve` for `Signed3dDirectedMinimize`, `SignedPivotMinimize`
//! and `SignedAngleMinimize`.
//!
//! The pin runs its global solver with a sphere test per operation
//! (`branch_may_contain_answers`), a local solve per pair of leaves (the projected curves
//! intersected for the signed 3D distance, falling back to the signed directed solve for
//! coplanar curves; the pivot equations for the angle), and point solves at each curve's
//! discontinuities. Here one branch and bound runs over pairs of parameter ranges: a pair is
//! dropped where the condition is ruled out over it (an enclosure misses 0) or where the value
//! cannot come within the tolerance of the least found; a pair spreading less than the
//! tolerance on both curves is an answer at its middle. Breaks of a NURBS curve are where
//! the first ranges are cut, so an answer at a discontinuity needs no separate solve.
//!
//! | pin | here |
//! |---|---|
//! | `Signed3dDirectedMinimize` along `opt_vectors[0]` | [`PairLeast::Along`] |
//! | its coplanar fallback (`SignedDirectedMinimize`, the gap within 1° of the vector) | the same search: lined-up pairs of coplanar curves are a line of pairs, over which the least is found |
//! | `SignedPivotMinimize` with `opt_vectors` the view, the pivot and the side | [`PairLeast::Turn`] |
//! | `proj_signed_angle`'s refusals (a point on the axis, the other point behind the side) | the pair is not an answer |
//! | `SignedAngleMinimize` (`solve_min_signed_angle`) with `opt_vectors` the view and the direction the angle is from | [`PairLeast::Bearing`] |
//! | its candidates: the projected tangencies and, at each break of either curve, the least directed angle to the other (`min_signed_angle_into`), a pair meeting in view skipped | the least over all pairs at least the tolerance apart in view: the same where the least is at a tangency or a break; where the curves cross in view (every bearing is met near the crossing) or the bearing passes `±π` the pin gives a larger stationary value, not the least |
//! | the discontinuity end solves of `local_solve_branch` | the first ranges cut at the breaks |
//! | `target_distance` (`best_answer_so_far_sq = t·|t|`) | `cutoff`: answers at most it |
//! | the answers kept within the tolerance of the best | the same band |
//! | `Rayfire` with two curves | not needed: its ray starts at the first tree's box corner, a point only where the first object is one ([`Curve::point_solve`](crate::Curve::point_solve)); no caller passes two curves |

use std::cmp::Ordering;
use std::collections::BinaryHeap;

use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::trig::Trig;
use scx_num::vector3d::{Point3, Vec3};

use super::diff::{Derivs, Diff, Dual, dcross, derivs2, lift};
use super::{Result, cross, dot, halves, ivl3, meet, pt, spread, sub, sum_sq};
use crate::Curve;
use crate::property::{PropertyError, charge, pieces, tolerance};

/// The condition and the value [`Curve::pair_least`] takes the least of, over pairs of a
/// point `A` of this curve and `B` of the other.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum PairLeast {
    /// Pairs lined up along `along` (`(B − A) × along = 0`), valued by the signed distance
    /// `(B − A)·along / |along|` (the pin's `Signed3dDirectedMinimize`).
    Along {
        /// The direction (`opt_vectors[0]`).
        along: Vec3,
    },
    /// Pairs equally far from the axis through `pivot` along `view`, with `B` on the side of
    /// `side` (`(B − P)·side ≥ 0`), valued by the signed angle about `view` from `A − P` to
    /// `B − P`, counterclockwise positive, in `(−π, π]` (the pin's `SignedPivotMinimize` and
    /// `proj_signed_angle`: how far this curve turns about the axis to meet the other).
    Turn {
        /// The axis direction (`opt_vectors[0]`).
        view: Vec3,
        /// A point of the axis (`opt_vectors[1]`).
        pivot: Point3,
        /// The side the other point must be on (`opt_vectors[2]`).
        side: Vec3,
    },
    /// Pairs at least the tolerance apart seen along `view`, valued by the signed angle
    /// about `view` from `from` to `B − A`, counterclockwise positive, in `(−π, π]` (the
    /// pin's `SignedAngleMinimize`: the least bearing of a line from this curve to the
    /// other).
    Bearing {
        /// The axis direction (`opt_vectors[0]`).
        view: Vec3,
        /// The direction the angle is taken from (`opt_vectors[1]`); its part along `view`
        /// is not read.
        from: Vec3,
    },
}

/// One answer of [`Curve::pair_least`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PairValue {
    /// The parameters: the curve asked's, then the other's.
    pub at: [f64; 2],
    /// The points at them.
    pub points: [Point3; 2],
    /// The value there.
    pub value: f64,
    /// The ranges the answer is known within: one of each curve.
    pub within: [Extent1d; 2],
}

impl Curve {
    /// The pairs of a point of this curve over `over` and one of `other` over `other_over`
    /// that meet `least`'s condition, with the least value (the pin's `global_curve_solve`
    /// for `Signed3dDirectedMinimize`, `SignedPivotMinimize` and `SignedAngleMinimize`, module
    /// docs): every pair
    /// within `tol` of the least value and at most `cutoff`, each a group of touching pairs
    /// of ranges given at its least, least first. Each answer meets the condition within the
    /// tolerance (its ranges spread less than `tol` on both curves and the condition is not
    /// ruled out over them), and no pair meeting it exactly has a value more than `tol` below
    /// the first answer's. An angle is compared with `tol` as the pin compares it.
    ///
    /// # Errors
    ///
    /// As [`Curve::pair_extreme`]; [`PropertyError::Parallel`] for a direction, view or side
    /// that is nought or not finite, a `from` along the view, or a pivot that is not finite.
    #[allow(clippy::too_many_arguments)]
    pub fn pair_least(
        &self,
        over: Extent1d,
        other: &Self,
        other_over: Extent1d,
        least: PairLeast,
        tol: f64,
        cutoff: Option<f64>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<PairValue>> {
        let tol = tolerance(tol)?;
        let usable = |v: Vec3| v.is_finite() && v.length_squared() > 0.0;
        let ok = match least {
            PairLeast::Along { along } => usable(along),
            PairLeast::Turn { view, pivot, side } => {
                usable(view) && usable(side) && pivot.is_finite()
            }
            PairLeast::Bearing { view, from } => usable(view) && usable(view.cross(from)),
        };
        if !ok {
            return Err(PropertyError::Parallel);
        }
        let search = Search {
            curves: [self, other],
            least,
            tol,
        };
        let cuts = [pieces(self, over)?, pieces(other, other_over)?];
        let limit = cutoff.unwrap_or(f64::INFINITY);
        let mut heap = BinaryHeap::new();
        for a in cuts[0].windows(2) {
            for b in cuts[1].windows(2) {
                if let ([a0, a1], [b0, b1]) = (a, b)
                    && let Some(cell) = search.cell([[*a0, *a1], [*b0, *b1]], limit)
                {
                    heap.push(cell);
                }
            }
        }
        let mut found: Vec<Found> = Vec::new();
        let mut best = f64::INFINITY;
        while let Some(cell) = heap.pop() {
            if cell.lo > best + tol {
                break;
            }
            if cell.known || cell.spread.iter().all(|&w| w < tol) {
                let at = cell.ranges.map(|[a, b]| a + (b - a) / 2.0);
                let value = search.value(at);
                if value.is_finite() && value <= limit {
                    best = best.min(value);
                    found.push(Found {
                        ranges: cell.ranges,
                        at,
                        value,
                    });
                }
                continue;
            }
            charge(budget, stop)?;
            let Some(halves) = halves(cell.ranges, cell.spread) else {
                return Err(PropertyError::Tolerance { tol });
            };
            for half in halves {
                if let Some(child) = search.cell(half, limit.min(best + tol)) {
                    heap.push(child);
                }
            }
        }
        found.retain(|f| f.value <= best + tol);
        Ok(groups(found)
            .into_iter()
            .filter_map(|f| {
                let [[a0, a1], [b0, b1]] = f.ranges;
                Some(PairValue {
                    at: f.at,
                    points: [self.point(f.at[0]), other.point(f.at[1])],
                    value: f.value,
                    within: [Extent1d::spanning(a0, a1)?, Extent1d::spanning(b0, b1)?],
                })
            })
            .collect())
    }
}

struct Search<'a> {
    curves: [&'a Curve; 2],
    least: PairLeast,
    tol: f64,
}

/// A pair of ranges with the least its value may be.
#[derive(Clone, Copy, Debug)]
struct Cell {
    ranges: [[f64; 2]; 2],
    spread: [f64; 2],
    lo: f64,
    /// Whether the condition holds over the whole pair and the value is known within the
    /// tolerance over it: an answer however wide (a least inside a bearing's pairs, where
    /// every pair within about `√tol` is one).
    known: bool,
}

impl PartialEq for Cell {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}

impl Eq for Cell {}

impl PartialOrd for Cell {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Cell {
    /// The least bound first (the heap pops the greatest).
    fn cmp(&self, other: &Self) -> Ordering {
        other.lo.total_cmp(&self.lo)
    }
}

/// A small pair of ranges taken as an answer.
#[derive(Clone, Copy, Debug)]
struct Found {
    ranges: [[f64; 2]; 2],
    at: [f64; 2],
    value: f64,
}

impl Search<'_> {
    /// The pair of ranges `ranges`, unless the condition is ruled out over it or its value is
    /// above `limit`.
    fn cell(&self, ranges: [[f64; 2]; 2], limit: f64) -> Option<Cell> {
        let [[a0, a1], [b0, b1]] = ranges;
        let p = self.curves[0].point_over(Ivl::new(a0, a1));
        let q = self.curves[1].point_over(Ivl::new(b0, b1));
        let value = meet(self.enclose(pt(p), pt(q))?, self.centred(ranges));
        let known = value.hi - value.lo <= self.tol && self.proved(pt(p), pt(q));
        let lo = if value.lo.is_nan() {
            f64::NEG_INFINITY
        } else {
            value.lo
        };
        if lo > limit {
            return None;
        }
        Some(Cell {
            ranges,
            spread: [spread(p), spread(q)],
            known,
            lo,
        })
    }

    /// Whether the condition holds over all of points `a` and `b` (only a bearing's, an
    /// inequality, can).
    fn proved(&self, a: [Ivl; 3], b: [Ivl; 3]) -> bool {
        match self.least {
            PairLeast::Along { .. } | PairLeast::Turn { .. } => false,
            PairLeast::Bearing { view, .. } => {
                let n = ivl3(view);
                let tt = Ivl::from(self.tol).mul_ulp(Ivl::from(self.tol));
                sum_sq(cross(n, sub(b, a))).lo >= tt.mul_ulp(sum_sq(n)).hi
            }
        }
    }

    /// The value over `ranges` enclosed by its value at their middle and its slopes over
    /// them (the mean value form: its excess shrinks with the square of the ranges, where the
    /// plain enclosure's shrinks with them, so a least inside is closed in on without
    /// halving every pair near it); everything where the angle may jump at `±π` over them.
    fn centred(&self, ranges: [[f64; 2]; 2]) -> Ivl {
        let whole = Ivl::new(f64::NEG_INFINITY, f64::INFINITY);
        if !matches!(self.least, PairLeast::Bearing { .. }) {
            return whole;
        }
        let [[a0, a1], [b0, b1]] = ranges;
        let (am, bm) = (a0 + (a1 - a0) / 2.0, b0 + (b1 - b0) / 2.0);
        let [ja, jb] = [(0, a0, a1), (1, b0, b1)].map(|(i, lo, hi)| {
            self.curves
                .get(i)
                .map(|c| derivs2(&c.enclose_derivs_over::<2>(Ivl::new(lo, hi))))
        });
        let (Some(ja), Some(jb)) = (ja, jb) else {
            return whole;
        };
        let Some(Dual { s, t, .. }) = self.slopes(&ja, &jb) else {
            return whole;
        };
        let pm = self.curves[0].point_over(Ivl::from(am));
        let qm = self.curves[1].point_over(Ivl::from(bm));
        let mid = self.objective(pt(pm), pt(qm));
        mid.add_ulp(s.mul_ulp(Ivl::new(a0 - am, a1 - am)))
            .add_ulp(t.mul_ulp(Ivl::new(b0 - bm, b1 - bm)))
    }

    /// A bearing's slopes by `s` and `t` over derivatives `a` and `b`, enclosed; `None`
    /// where it may jump at `±π` or have no direction, or for the other values (their
    /// condition, an equation, already holds a pair until it spreads less than the
    /// tolerance: the halvings are the same with this form or without it, research 88 curve
    /// slice 18).
    fn slopes(&self, a: &Derivs, b: &Derivs) -> Option<Dual> {
        let PairLeast::Bearing { view, from } = self.least else {
            return None;
        };
        let along = |v: [Dual; 3], c: [Ivl; 3]| {
            let [v0, v1, v2] = v;
            let [c0, c1, c2] = c;
            v0.scale(c0).add(v1.scale(c1)).add(v2.scale(c2))
        };
        let zero3 = [Ivl::from(0.0); 3];
        let (n, f) = (ivl3(view), ivl3(from));
        let pa: [Dual; 3] = lift(a, 0, true, zero3);
        let pb: [Dual; 3] = lift(b, 0, false, zero3);
        let w = [pb[0].sub(pa[0]), pb[1].sub(pa[1]), pb[2].sub(pa[2])];
        let len = sum_sq(n).sqrt();
        let wn = dcross(w, n);
        // y = (F × W)·N |N| = (W × N)·F |N|, x = (N × F)·(N × W) = (F × N)·(W × N); the
        // slope of atan2(y, x) is (x y' − y x') / (x² + y²)
        let y = along(wn, f).scale(Ivl::outward_ulp(len.lo, len.hi));
        let x = along(wn, cross(f, n));
        let r = x.v.mul_ulp(x.v).add_ulp(y.v.mul_ulp(y.v));
        if r.lo <= 0.0 || (x.v.lo <= 0.0 && holds(y.v)) {
            return None;
        }
        let by = |dy: Ivl, dx: Ivl| x.v.mul_ulp(dy).sub_ulp(y.v.mul_ulp(dx)).div_ulp(r);
        Some(Dual {
            v: Ivl::from(0.0),
            s: by(y.s, x.s),
            t: by(y.t, x.t),
        })
    }

    /// The value at the pair `at`, in floating point (the middle of its enclosure).
    fn value(&self, at: [f64; 2]) -> f64 {
        let p = self.curves[0].point_over(Ivl::from(at[0]));
        let q = self.curves[1].point_over(Ivl::from(at[1]));
        self.objective(pt(p), pt(q)).mid()
    }

    /// The value over points `a` of this curve and `b` of the other, enclosed; `None` where
    /// the condition is ruled out.
    fn enclose(&self, a: [Ivl; 3], b: [Ivl; 3]) -> Option<Ivl> {
        let held = match self.least {
            PairLeast::Along { along } => cross(sub(b, a), ivl3(along)).iter().all(|x| holds(*x)),
            PairLeast::Turn { view, pivot, side } => {
                let c = ivl3(pivot - Point3::ORIGIN);
                let (ra, rb) = (sub(a, c), sub(b, c));
                let n = ivl3(view);
                dot(rb, ivl3(side)).hi >= 0.0
                    && holds(sum_sq(cross(n, ra)).sub_ulp(sum_sq(cross(n, rb))))
            }
            PairLeast::Bearing { view, .. } => {
                // |N × W|² ≥ tol² |N|²: the gap seen along N at least the tolerance
                let n = ivl3(view);
                let tt = Ivl::from(self.tol).mul_ulp(Ivl::from(self.tol));
                sum_sq(cross(n, sub(b, a))).hi >= tt.mul_ulp(sum_sq(n)).lo
            }
        };
        held.then(|| self.objective(a, b))
    }

    /// The value over points `a` and `b`, enclosed.
    fn objective(&self, a: [Ivl; 3], b: [Ivl; 3]) -> Ivl {
        match self.least {
            PairLeast::Along { along } => {
                let d = ivl3(along);
                let len = sum_sq(d).sqrt();
                dot(sub(b, a), d).div_ulp(Ivl::outward_ulp(len.lo, len.hi))
            }
            PairLeast::Turn { view, pivot, .. } => {
                let c = ivl3(pivot - Point3::ORIGIN);
                let (ra, rb) = (sub(a, c), sub(b, c));
                let n = ivl3(view);
                // the signed angle from A − P to B − P about N, in [−π, π]: atan2(y, x) with
                // y = (R_A × R_B)·N |N| and x = (N × R_A)·(N × R_B), both |N|² times the
                // shadows' cross and dot
                let len = sum_sq(n).sqrt();
                let y = dot(cross(ra, rb), n).mul_ulp(Ivl::outward_ulp(len.lo, len.hi));
                let x = dot(cross(n, ra), cross(n, rb));
                <Ivl as Trig>::atan2(y, x)
            }
            PairLeast::Bearing { view, from } => {
                let (n, f, w) = (ivl3(view), ivl3(from), sub(b, a));
                // as for the turn, with F and W for R_A and R_B
                let len = sum_sq(n).sqrt();
                let y = dot(cross(f, w), n).mul_ulp(Ivl::outward_ulp(len.lo, len.hi));
                let x = dot(cross(n, f), cross(n, w));
                <Ivl as Trig>::atan2(y, x)
            }
        }
    }
}

/// Whether an enclosure holds 0.
fn holds(x: Ivl) -> bool {
    !(x.lo > 0.0 || x.hi < 0.0)
}

/// The answers grouped where their ranges, each widened by its width on both sides, meet
/// (small pairs along a line of answers are not all side by side: some between are ruled out
/// at their corners), each group given at its least, least first.
fn groups(mut found: Vec<Found>) -> Vec<Found> {
    let touch = |p: &Found, q: &Found| {
        p.ranges
            .iter()
            .zip(q.ranges.iter())
            .all(|([a0, a1], [b0, b1])| {
                let (wa, wb) = (a1 - a0, b1 - b0);
                a0 - wa <= b1 + wb && b0 - wb <= a1 + wa
            })
    };
    found.sort_by(|p, q| p.value.total_cmp(&q.value));
    let mut out: Vec<Found> = Vec::new();
    let mut members: Vec<Vec<Found>> = Vec::new();
    for f in found {
        if let Some(group) = members
            .iter()
            .position(|group| group.iter().any(|g| touch(g, &f)))
            .and_then(|i| members.get_mut(i))
        {
            group.push(f);
        } else {
            out.push(f);
            members.push(vec![f]);
        }
    }
    out
}
