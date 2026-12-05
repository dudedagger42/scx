// Written for solidcorex. Apache-2.0.
//! Two NURBS patches that are one surface over a region (row PF694): the pin's
//! `Surface::base_coincidence_check` for a partial overlap.
//!
//! The pin asks at the points where a side of one patch meets a side of the other, and where
//! there is none at a patch's middle. [`rims`](super::rims) has found every side that lies on
//! the other patch, which is what both look for, so a [`Stretch`] whose kind is coincident is
//! asked, at its middle. The patches share the region beside it when both hold there:
//!
//! - **They have one shape**, by the pin's `check_shape_match` with its limits: the points are
//!   within the tolerance, the normals are parallel within the tolerance over the two boxes'
//!   diagonal, in radians, and the normal curvatures along the first surface's partials and
//!   between them differ by no more than that. ([`Kind::Coincident`]'s own limit is 1e-4.)
//! - **They lie on one side of it.** A stretch inside the other patch has the other on both
//!   sides. One along the other's own side is the pin's test of the two binormals: patches that
//!   only continue each other share nothing.
//!
//! The region's outline is not worked out. It is the faces' own edges, as in the pin, whose
//! classifier is given those and no curve of this pair ([`SharedRegion::InBothFaces`]).
//!
//! # Away from the region
//!
//! The pin looks for no curve of a pair that shares a region. Here the pieces of the patches
//! that are not one place are searched as for any pair ([`Region::is_shared`]), so a crossing
//! elsewhere is found or refused, never left out, and patches that leave each other inside both
//! of them are refused.

use std::collections::BTreeSet;

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::math::UnitVec3;
use scx_num::units::Resolution;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;

use super::loops::Side;
use super::pieces::PiecePair;
use super::rims::{Cut, Kind, Stretch, are_parallel, normal, ordered};
use crate::SsiError;

/// The most Newton steps to a foot near a known one.
const FOOT_STEPS: usize = 12;

/// Where on a piece, in its own parameters, its points are read against the other patch.
const READ_AT: [[f64; 2]; 5] = [[0.5, 0.5], [0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [1.0, 1.0]];

/// The fewest steps of a patch's lattice each way, and the steps to a knot span.
const STEPS: usize = 8;
const STEPS_PER_SPAN: usize = 2;

/// The stretches that bound a region two patches share.
pub(super) struct Region<'s> {
    s: [&'s Surface; 2],
    e: [&'s Extent2d; 2],
    tol: f64,
    /// Which of the stretches given bound it.
    stretches: Vec<bool>,
    /// The middle of each of those, on both patches.
    pub(super) at: Vec<[Point2; 2]>,
}

impl<'s> Region<'s> {
    /// The region `s` share beside `stretches`, `None` where they share none.
    ///
    /// # Errors
    ///
    /// [`Cut::Undecided`] where they are one surface there and leave each other inside both
    /// ([`Self::is_bounded`]).
    pub(super) fn of(
        s: [&'s Surface; 2],
        e: [&'s Extent2d; 2],
        stretches: &[Stretch],
        res: Resolution,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, Cut> {
        let tol = res.approx().mm();
        let ([sa, sb], [ea, eb]) = (s, e);
        let (Some(a), Some(b)) = (sa.box_over(*ea), sb.box_over(*eb)) else {
            return Ok(None);
        };
        let size = a.union(b).size().length();
        let found: Vec<_> = stretches
            .iter()
            .map(|x| shared_at(s, e, x, tol, tol / size))
            .collect();
        let at: Vec<_> = found.iter().copied().flatten().collect();
        if at.is_empty() {
            return Ok(None);
        }
        let region = Self {
            s,
            e,
            tol: res.zone().mm(),
            stretches: found.iter().map(Option::is_some).collect(),
            at,
        };
        if region.is_bounded(budget, stop)? {
            Ok(Some(region))
        } else {
            Err(Cut::Undecided)
        }
    }

    /// Whether the patches stay one place until one of them ends: each patch's lattice is walked
    /// from the region's known points, and a step from a point of both reaches another, or leaves
    /// over a side of the other patch. A step to a point that stands off the other patch's inside
    /// is where they part: the faces' edges do not bound the region, though the patches are alike
    /// to the second order where they were asked.
    fn is_bounded(&self, budget: &mut Budget, stop: &Stop) -> Result<bool, Cut> {
        let ([a, b], [ea, eb]) = (self.s, self.e);
        for (k, s, e, t, te) in [(0, a, ea, b, eb), (1, b, eb, a, ea)] {
            let Some(grid) = Lattice::of(s, e) else {
                return Ok(false);
            };
            let mut seen = BTreeSet::new();
            let mut next: Vec<_> = self
                .at
                .iter()
                .flat_map(|&pair| {
                    let [here, there] = ordered(k, pair);
                    grid.around(here).map(move |at| (at, there))
                })
                .collect();
            while let Some((at, near)) = next.pop() {
                if !seen.insert(at) {
                    continue;
                }
                budget.charge(1).map_err(|x| Cut::End(x.into()))?;
                stop.check().map_err(|_| Cut::End(SsiError::Stopped))?;
                let p = s.point(grid.uv(at));
                let Some(f) = foot(t, te, near, p) else {
                    return Ok(false);
                };
                if (t.point(f.uv) - p).length() <= self.tol {
                    next.extend(grid.beside(at).map(|q| (q, f.uv)));
                } else if !f.held {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    /// Those of `stretches`, the ones given, that do not bound the region: curves of their own.
    pub(super) fn others(&self, stretches: Vec<Stretch>) -> Vec<Stretch> {
        let keep = stretches.into_iter().zip(&self.stretches);
        keep.filter_map(|(x, shared)| (!shared).then_some(x))
            .collect()
    }

    /// Whether `pair`'s flat pieces are one place, or only neighbours, by the points of each read
    /// against the other: one of them is on the other piece with its normal, or none has a foot
    /// inside that piece. Flat pieces that are one place in part, and stay so to the patches'
    /// sides ([`Self::is_bounded`]), do not cross as well.
    pub(super) fn is_shared(&self, pair: &PiecePair) -> bool {
        let [a, b] = self.s;
        let [ea, eb] = self.e;
        let mut apart = false;
        for (s, p, t, te, q) in [(a, &pair.a, b, eb, &pair.b), (b, &pair.b, a, ea, &pair.a)] {
            for [x, y] in READ_AT {
                let uv = Point2::new(p.uv.x_interval().evaluate(x), p.uv.y_interval().evaluate(y));
                let at = s.point(uv);
                let Some(f) = foot(t, te, q.uv.mid(), at) else {
                    apart = true;
                    continue;
                };
                if f.held || !q.uv.contains_point(f.uv, 0.0) {
                    continue;
                }
                apart = true;
                if (t.point(f.uv) - at).length() <= self.tol
                    && let (Some(n), Some(m)) = (normal(s, uv), normal(t, f.uv))
                    && are_parallel(n, m)
                {
                    return true;
                }
            }
        }
        !apart
    }
}

/// The points of a patch the region is walked over: even steps between its sides.
struct Lattice {
    e: Extent2d,
    /// The steps along u and along v.
    n: [usize; 2],
}

impl Lattice {
    fn of(s: &Surface, e: &Extent2d) -> Option<Self> {
        let Surface::Nurbs(n) = s else {
            return None;
        };
        let steps = |axis| STEPS.max(STEPS_PER_SPAN * n.knot_vector(axis).span_count());
        Some(Self {
            e: *e,
            n: [steps(ParamAxis::U), steps(ParamAxis::V)],
        })
    }

    #[allow(clippy::cast_precision_loss)] // a few hundred steps
    fn uv(&self, [i, j]: [usize; 2]) -> Point2 {
        let [m, n] = self.n;
        self.e.evaluate(i as f64 / m as f64, j as f64 / n as f64)
    }

    /// The corners of the cell `uv` is in.
    #[allow(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        clippy::cast_precision_loss
    )]
    fn around(&self, uv: Point2) -> impl Iterator<Item = [usize; 2]> + use<> {
        let [m, n] = self.n;
        let low = |x: f64, lo: f64, len: f64, n: usize| {
            (((x - lo) / len * n as f64).max(0.0) as usize).min(n - 1)
        };
        let i = low(uv.x, self.e.x_min(), self.e.x_length(), m);
        let j = low(uv.y, self.e.y_min(), self.e.y_length(), n);
        [[i, j], [i + 1, j], [i, j + 1], [i + 1, j + 1]].into_iter()
    }

    /// The points a step from `at`, across the cells too.
    fn beside(&self, [i, j]: [usize; 2]) -> impl Iterator<Item = [usize; 2]> + use<> {
        let [m, n] = self.n;
        (i.saturating_sub(1)..=(i + 1).min(m))
            .flat_map(move |p| (j.saturating_sub(1)..=(j + 1).min(n)).map(move |q| [p, q]))
    }
}

/// The middle of `x` on both patches, where they share a region beside it (module docs).
fn shared_at(
    s: [&Surface; 2],
    e: [&Extent2d; 2],
    x: &Stretch,
    tol: f64,
    angle: f64,
) -> Option<[Point2; 2]> {
    if x.kind != Kind::Coincident {
        return None;
    }
    let (k, side) = x.on;
    let t = x.over.mid();
    let [pa, pb] = &x.pcurves;
    let ([this, other], [_, other_e]) = (ordered(k, s), ordered(k, e));
    let [here, near] = ordered(k, [pa.point(t), pb.point(t)]);
    // The pcurve on the other patch may be a fit, so its point there is moved to the foot.
    let there = foot(other, other_e, near, this.point(here))?.uv;
    let uv = ordered(k, [here, there]);
    if !one_shape(s, uv, tol, angle) {
        return None;
    }
    let into = inward(this, side, here)?;
    let jet = other.jet::<1>(there, [Approach::Above; 2]);
    let (du, dv) = (jet.get(1, 0)?.length(), jet.get(0, 1)?.length());
    let sides = [
        (Side::ULow, (there.x - other_e.x_min()) * du),
        (Side::UHigh, (other_e.x_max() - there.x) * du),
        (Side::VLow, (there.y - other_e.y_min()) * dv),
        (Side::VHigh, (other_e.y_max() - there.y) * dv),
    ];
    let mut on = sides.into_iter().filter(|&(_, off)| off <= tol);
    on.all(|(b, _)| inward(other, b, there).is_some_and(|d| into.dot(d) > 0.0))
        .then_some(uv)
}

/// The partial of `s` at `uv` on its side `side` that points into the patch.
fn inward(s: &Surface, side: Side, uv: Point2) -> Option<Vec3> {
    let jet = s.jet::<1>(uv, [Approach::Above; 2]);
    Some(match side {
        Side::ULow => jet.get(1, 0)?,
        Side::UHigh => -jet.get(1, 0)?,
        Side::VLow => jet.get(0, 1)?,
        Side::VHigh => -jet.get(0, 1)?,
    })
}

/// The pin's `check_shape_match`: whether the two surfaces at `uv` are one place, with one
/// tangent plane and one second fundamental form, read along the first one's partials and
/// between them.
fn one_shape(s: [&Surface; 2], uv: [Point2; 2], tol: f64, angle: f64) -> bool {
    let ([a, b], [ua, ub]) = (s, uv);
    if (a.point(ua) - b.point(ub)).length() >= tol {
        return false;
    }
    let (Some(na), Some(nb)) = (normal(a, ua), normal(b, ub)) else {
        return false;
    };
    if na.cross(nb).length() > angle {
        return false;
    }
    let flip = if na.dot(nb) > 0.0 { 1.0 } else { -1.0 };
    let jet = a.jet::<1>(ua, [Approach::Above; 2]);
    let unit = |d: Option<&Vec3>| d.and_then(|d| d.normalized()).map(UnitVec3::as_vec);
    let (Some(du), Some(dv)) = (unit(jet.get(1, 0).as_ref()), unit(jet.get(0, 1).as_ref())) else {
        return false;
    };
    let bend = |s: &Surface, uv, d| {
        s.normal_curvature(uv, [Approach::Above; 2], d)
            .map(|b| b.along)
    };
    [dv, du, du + dv].into_iter().all(|d| {
        bend(a, ua, d)
            .zip(bend(b, ub, d))
            .is_some_and(|(p, q)| (flip * p - q).abs() <= angle)
    })
}

/// A point of a patch nearest another point, near where it was looked for.
struct Foot {
    uv: Point2,
    /// Whether it is on a side with the other point beyond that: no perpendicular foot.
    held: bool,
}

/// The foot of `p` on `s` over `e`, by Newton's method from `near`; `None` where it does not
/// settle.
fn foot(s: &Surface, e: &Extent2d, near: Point2, p: Point3) -> Option<Foot> {
    let size = e.max_dimension();
    let mut uv = near;
    for _ in 0..FOOT_STEPS {
        let jet = s.jet::<2>(uv, [Approach::Above; 2]);
        let r = p - s.point(uv);
        let (du, dv) = (jet.get(1, 0)?, jet.get(0, 1)?);
        let (a, b, c) = (
            du.dot(du) - r.dot(jet.get(2, 0)?),
            du.dot(dv) - r.dot(jet.get(1, 1)?),
            dv.dot(dv) - r.dot(jet.get(0, 2)?),
        );
        let det = a * c - b * b;
        if det <= 0.0 || a <= 0.0 {
            return None;
        }
        let (x, y) = (r.dot(du), r.dot(dv));
        let full = Vec2::new((c * x - b * y) / det, (a * y - b * x) / det);
        // A step over a side stops there, and the other parameter's is the best along the side.
        let aim = uv + full;
        let stop = e.clamp_point(aim);
        let mut to = full;
        if stop.x != aim.x {
            to.x = stop.x - uv.x;
            to.y = (y - b * to.x) / c;
        } else if stop.y != aim.y {
            to.y = stop.y - uv.y;
            to.x = (x - b * to.y) / a;
        }
        let next = e.clamp_point(uv + to);
        let moved = (next - uv).length();
        uv = next;
        if moved <= 1e-12 * size {
            let held = full.length() > 1e-9 * size;
            return Some(Foot { uv, held });
        }
    }
    None
}
