// Written for solidcorex. Apache-2.0.
//! [`BSplineVolume`]: a free-form volume map, a trivariate tensor-product NURBS from
//! parameter space `(u, v, w)` into space (row `PT44`; the pin's `SmBSplineVolume` and its
//! `SmBSplineVolumeNLib` side, `surface::b_spline_volume` and
//! `surface::b_spline_volume_n_lib`).
//!
//! `V(u, v, w) = sum N_i(u) N_j(v) N_k(w) w_ijk P_ijk / sum N_i(u) N_j(v) N_k(w) w_ijk` over
//! the control lattice `P_ijk` (weights `w_ijk`, all one when not rational).
//!
//! Unlike the closed-form [`VolumeMap`](super::VolumeMap)s it has no closed inverse and no
//! enclosure in an interval ring, so it stands beside them rather than as a variant: its
//! box is the hull of its control points (positive weights: the volume lies in their convex
//! hull), and its inverse starts from [`BSplineVolume::guess`]. The pin's pseudo box, on the
//! lattice's own directions, is [`BSplineVolume::pseudo_bound`]. The pin's iso-parameter
//! curve always refuses (its evaluator is off), so it has no counterpart; its knot fixup is
//! [`KnotVector`]'s validation.
//!
//! The pin builds without its volume evaluator (`USE_VOLUMES` is off), so its volume refuses
//! to evaluate, transform or compare; the evaluation here is the standard tensor-product
//! one (Piegl and Tiller, algorithm A4.3 lifted to three directions), exact in the sense that
//! each point is the rounded value of the closed form.

use std::fmt;

use scx_algo::pseudo_box::{BoxBasis, PseudoBox};
use scx_num::extent3d::Extent3d;
use scx_num::math::{Affine, EFF_ZERO, EFF_ZERO_SQ};
use scx_num::vector3d::Point3;
use scx_nurbs::{Approach, KnotVector, NurbsError};

use super::taylor::{Series, TERMS};

/// The three parameter directions of a [`BSplineVolume`], in lattice order.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum VolumeAxis {
    /// The first parameter, the lattice's slowest index.
    U,
    /// The second.
    V,
    /// The third, the lattice's fastest index.
    W,
}

impl fmt::Display for VolumeAxis {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::U => "u",
            Self::V => "v",
            Self::W => "w",
        })
    }
}

impl VolumeAxis {
    /// The three, in order.
    pub const ALL: [Self; 3] = [Self::U, Self::V, Self::W];
}

/// Why a [`BSplineVolume`] cannot be made, or a point not mapped.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum VolumeError {
    /// The knots of `axis` cannot carry a volume: an interior knot is repeated `p + 1` times
    /// (the volume would fall apart there).
    Knots {
        /// The direction.
        axis: VolumeAxis,
        /// Why.
        cause: NurbsError,
    },
    /// The lattice does not hold one point (and one weight, when rational) per basis
    /// function of the three directions.
    LatticeSize {
        /// The count the knots call for.
        expected: usize,
        /// The count given.
        got: usize,
    },
    /// The control point at lattice index `index` has a coordinate that is not finite.
    NotFinite {
        /// Its index in the lattice.
        index: usize,
    },
    /// The weight at lattice index `index` is not positive and finite.
    BadWeight {
        /// Its index in the lattice.
        index: usize,
    },
    /// The parameter point is not finite or lies outside the domain.
    OutsideDomain {
        /// The parameter point.
        uvw: [f64; 3],
    },
    /// The mapped point overflows.
    Overflow {
        /// The parameter point.
        uvw: [f64; 3],
    },
}

impl fmt::Display for VolumeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Knots { axis, .. } => write!(f, "the {axis} knots cannot carry a volume"),
            Self::LatticeSize { expected, got } => {
                write!(
                    f,
                    "the lattice holds {got} points where its knots need {expected}"
                )
            }
            Self::NotFinite { index } => write!(f, "control point {index} is not finite"),
            Self::BadWeight { index } => write!(f, "weight {index} is not positive and finite"),
            Self::OutsideDomain { uvw } => write!(
                f,
                "the point ({}, {}, {}) lies outside the volume's domain",
                uvw[0], uvw[1], uvw[2]
            ),
            Self::Overflow { uvw } => write!(
                f,
                "the volume's point at ({}, {}, {}) overflows",
                uvw[0], uvw[1], uvw[2]
            ),
        }
    }
}

impl std::error::Error for VolumeError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Knots { cause, .. } => Some(cause),
            _ => None,
        }
    }
}

/// How smoothly a [`BSplineVolume`] runs across a knot: from its multiplicity alone (the
/// pin's representational continuity, `knot_continuity`), not from the geometry.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum KnotJoin {
    /// The pieces need not meet: an end of the domain, or a knot repeated more than the
    /// degree.
    Broken,
    /// `C^k`, `k = degree - multiplicity`.
    C(usize),
}

/// A trivariate tensor-product NURBS volume map (see the module docs).
#[derive(Clone, Debug, PartialEq)]
pub struct BSplineVolume {
    knots: [KnotVector; 3],
    /// The lattice, `points[(i n_v + j) n_w + k]`.
    points: Vec<Point3>,
    /// The weights, the lattice's shape; `None` when not rational.
    weights: Option<Vec<f64>>,
}

impl BSplineVolume {
    /// The volume on the knots `knots` (U, V, W) over the lattice `points`, indexed
    /// `(i n_v + j) n_w + k` for the basis functions `i`, `j`, `k` of U, V and W; rational
    /// with `weights`, the lattice's shape.
    ///
    /// # Errors
    ///
    /// [`VolumeError::Knots`] where an interior knot is repeated `p + 1` times,
    /// [`VolumeError::LatticeSize`] where the lattice or weights miscount,
    /// [`VolumeError::NotFinite`] and [`VolumeError::BadWeight`].
    pub fn new(
        knots: [KnotVector; 3],
        points: Vec<Point3>,
        weights: Option<Vec<f64>>,
    ) -> Result<Self, VolumeError> {
        for (axis, kv) in VolumeAxis::ALL.into_iter().zip(&knots) {
            kv.check_continuous()
                .map_err(|cause| VolumeError::Knots { axis, cause })?;
        }
        let expected = knots
            .iter()
            .map(KnotVector::point_count)
            .try_fold(1usize, usize::checked_mul)
            .unwrap_or(usize::MAX);
        for got in [Some(points.len()), weights.as_ref().map(Vec::len)]
            .into_iter()
            .flatten()
        {
            if got != expected {
                return Err(VolumeError::LatticeSize { expected, got });
            }
        }
        if let Some(index) = points.iter().position(|p| !p.is_finite()) {
            return Err(VolumeError::NotFinite { index });
        }
        if let Some(index) = weights
            .iter()
            .flatten()
            .position(|w| !(w.is_finite() && *w > 0.0))
        {
            return Err(VolumeError::BadWeight { index });
        }
        Ok(Self {
            knots,
            points,
            weights,
        })
    }

    /// The knots of `axis`.
    #[must_use]
    pub fn knot_vector(&self, axis: VolumeAxis) -> &KnotVector {
        let [u, v, w] = &self.knots;
        match axis {
            VolumeAxis::U => u,
            VolumeAxis::V => v,
            VolumeAxis::W => w,
        }
    }

    /// The degree of `axis` (`GetDegree`).
    #[must_use]
    pub fn degree(&self, axis: VolumeAxis) -> usize {
        self.knot_vector(axis).degree()
    }

    /// The highest degree of the three (`GetDegree` of no one direction).
    #[must_use]
    pub fn max_degree(&self) -> usize {
        VolumeAxis::ALL
            .map(|a| self.degree(a))
            .into_iter()
            .max()
            .unwrap_or(0)
    }

    /// The control points, `(i n_v + j) n_w + k`.
    #[must_use]
    pub fn points(&self) -> &[Point3] {
        &self.points
    }

    /// The weights, `None` when not rational.
    #[must_use]
    pub fn weights(&self) -> Option<&[f64]> {
        self.weights.as_deref()
    }

    /// The parameter box of the volume (`GetNaturalParamDomain`): each direction's first and
    /// last knot of its domain.
    #[must_use]
    pub fn domain(&self) -> [(f64, f64); 3] {
        VolumeAxis::ALL.map(|a| self.knot_vector(a).ends())
    }

    /// The distinct knots of `axis` in its domain with their multiplicities (`GetKnots`).
    #[must_use]
    pub fn breakpoints(&self, axis: VolumeAxis) -> Vec<(f64, usize)> {
        self.knot_vector(axis).breakpoints().collect()
    }

    /// The join at each distinct knot of `axis` (`CalculateContinuitiesSimple` without the
    /// geometric test): [`KnotJoin::Broken`] at both ends, and `C^(p - m)` at an interior
    /// knot of multiplicity `m` ([`KnotJoin::Broken`] past the degree).
    #[must_use]
    pub fn joins(&self, axis: VolumeAxis) -> Vec<(f64, KnotJoin)> {
        let p = self.degree(axis);
        let knots = self.breakpoints(axis);
        let last = knots.len().saturating_sub(1);
        knots
            .into_iter()
            .enumerate()
            .map(|(i, (t, m))| {
                let join = if i == 0 || i == last {
                    KnotJoin::Broken
                } else {
                    p.checked_sub(m).map_or(KnotJoin::Broken, KnotJoin::C)
                };
                (t, join)
            })
            .collect()
    }

    /// Whether some interior knot of some direction joins below tangent continuity
    /// (`HasDiscontinuitiesSimple` without the geometric test): a knot repeated the degree
    /// or more times.
    #[must_use]
    pub fn has_breaks(&self) -> bool {
        VolumeAxis::ALL.into_iter().any(|a| {
            let joins = self.joins(a);
            let interior = joins.len().saturating_sub(2);
            joins
                .iter()
                .skip(1)
                .take(interior)
                .any(|&(_, j)| j < KnotJoin::C(1))
        })
    }

    /// The point `V(u, v, w)`.
    ///
    /// # Errors
    ///
    /// [`VolumeError::OutsideDomain`] where `uvw` is not finite or lies outside
    /// [`BSplineVolume::domain`], and [`VolumeError::Overflow`] where the point overflows.
    pub fn map(&self, uvw: [f64; 3]) -> Result<Point3, VolumeError> {
        let outside = || VolumeError::OutsideDomain { uvw };
        // the first basis function that is not zero at `t` along `kv`, and the values
        let basis = |kv: &KnotVector, t: f64| -> Result<(usize, Vec<f64>), VolumeError> {
            let (lo, hi) = kv.ends();
            if !(lo..=hi).contains(&t) {
                return Err(outside());
            }
            let span = kv.span(t, Approach::Above).map_err(|_| outside())?;
            let values = kv.basis(t, Approach::Above).map_err(|_| outside())?;
            let first = span.checked_sub(kv.degree()).ok_or_else(outside)?;
            Ok((first, values.values().to_vec()))
        };
        let [ku, kv, kw] = &self.knots;
        let [u, v, w] = uvw;
        let (fu, bu) = basis(ku, u)?;
        let (fv, bv) = basis(kv, v)?;
        let (fw, bw) = basis(kw, w)?;
        let (nv, nw) = (kv.point_count(), kw.point_count());
        let (mut sum, mut weight) = ([0.0f64; 3], 0.0f64);
        for (a, nu_) in bu.iter().enumerate() {
            for (b, nv_) in bv.iter().enumerate() {
                for (c, nw_) in bw.iter().enumerate() {
                    let index = ((fu + a) * nv + fv + b) * nw + fw + c;
                    let p = *self.points.get(index).ok_or_else(outside)?;
                    let w = match &self.weights {
                        None => 1.0,
                        Some(ws) => *ws.get(index).ok_or_else(outside)?,
                    };
                    let f = nu_ * nv_ * nw_ * w;
                    sum[0] += f * p.x;
                    sum[1] += f * p.y;
                    sum[2] += f * p.z;
                    weight += f;
                }
            }
        }
        let q = if self.weights.is_some() {
            Point3::new(sum[0] / weight, sum[1] / weight, sum[2] / weight)
        } else {
            Point3::new(sum[0], sum[1], sum[2])
        };
        if q.is_finite() {
            Ok(q)
        } else {
            Err(VolumeError::Overflow { uvw })
        }
    }

    /// The volume along a parameter path given as three series (the path's value and first
    /// three derivatives in each direction): the series of `V` along it, by each basis
    /// function's Taylor expansion about the path's point, `sum_k N^(k)(u0) du^k / k!`. Each
    /// direction's basis is read from `sides` at a knot (the side the path moves to).
    ///
    /// # Errors
    ///
    /// As [`BSplineVolume::map`].
    pub(crate) fn map_series(
        &self,
        uvw: [Series; 3],
        sides: [Approach; 3],
    ) -> Result<[Series; 3], VolumeError> {
        let at0 = uvw.map(|s| s.0[0]);
        let outside = || VolumeError::OutsideDomain { uvw: at0 };
        // each non-vanishing basis function of one direction as a series along the path
        let along = |kv: &KnotVector, s: Series, side: Approach| {
            let t = s.0[0];
            let (lo, hi) = kv.ends();
            if !(lo..=hi).contains(&t) {
                return Err(outside());
            }
            let jet = kv.basis_jet::<3>(t, side).map_err(|_| outside())?;
            let mut step = s;
            step.0[0] = 0.0;
            let powers = [Series::constant(1.0), step, step * step, step * step * step];
            let factorial = [1.0, 1.0, 2.0, 6.0];
            let count = jet.row(0).map_or(0, <[f64]>::len);
            let series = (0..count)
                .map(|j| {
                    (0..TERMS).fold(Series::constant(0.0), |acc, k| {
                        let d = jet.row(k).and_then(|r| r.get(j)).copied().unwrap_or(0.0);
                        let f = factorial.get(k).copied().unwrap_or(1.0);
                        let p = powers.get(k).copied().unwrap_or(Series::constant(0.0));
                        acc + p * Series::constant(d / f)
                    })
                })
                .collect::<Vec<_>>();
            Ok((jet.first(), series))
        };
        let [ku, kv, kw] = &self.knots;
        let [u, v, w] = uvw;
        let [su, sv, sw] = sides;
        let (fu, bu) = along(ku, u, su)?;
        let (fv, bv) = along(kv, v, sv)?;
        let (fw, bw) = along(kw, w, sw)?;
        let (nv, nw) = (kv.point_count(), kw.point_count());
        let zero = Series::constant(0.0);
        let (mut sum, mut weight) = ([zero; 3], zero);
        for (a, nu_) in bu.iter().enumerate() {
            for (b, nv_) in bv.iter().enumerate() {
                let uv = *nu_ * *nv_;
                for (c, nw_) in bw.iter().enumerate() {
                    let index = ((fu + a) * nv + fv + b) * nw + fw + c;
                    let p = *self.points.get(index).ok_or_else(outside)?;
                    let w = match &self.weights {
                        None => 1.0,
                        Some(ws) => *ws.get(index).ok_or_else(outside)?,
                    };
                    let f = uv * *nw_ * Series::constant(w);
                    for (s, x) in sum.iter_mut().zip([p.x, p.y, p.z]) {
                        *s = *s + f * Series::constant(x);
                    }
                    weight = weight + f;
                }
            }
        }
        let q = if self.weights.is_some() {
            sum.map(|s| s / weight)
        } else {
            sum
        };
        if q.iter().all(|s| s.0.iter().all(|x| x.is_finite())) {
            Ok(q)
        } else {
            Err(VolumeError::Overflow { uvw: at0 })
        }
    }

    /// A box holding the volume's image of the parameter box `within`
    /// (`EvaluateBoundingBoxSimple`): the hull of all the control points, which holds the
    /// whole volume as the weights are positive. `None` where `within` reaches outside the
    /// domain by more than `EFF_ZERO` (the pin refuses it) or is not finite.
    #[must_use]
    pub fn bound(&self, within: [(f64, f64); 3]) -> Option<Extent3d> {
        let inside = self.domain().iter().zip(within).all(|(&(lo, hi), (a, b))| {
            a.is_finite() && b.is_finite() && a <= b && a >= lo - EFF_ZERO && b <= hi + EFF_ZERO
        });
        if !inside {
            return None;
        }
        Extent3d::hull(self.points.iter().copied())
    }

    /// A box on the lattice's own directions holding the volume's image of `within` (the
    /// pseudo box of `EvaluateBoundingBoxSimple`): its first axis along the lattice's U
    /// direction at `w = 0`, `(P_000 - P_m00) + (P_0n0 - P_mn0)`, its second toward the V
    /// direction `(P_000 - P_0n0) + (P_m00 - P_mn0)`, and the hull of every control point on
    /// them; on the coordinate axes where the U direction is within `EFF_ZERO` of nothing.
    /// `None` as [`Self::bound`].
    #[must_use]
    pub fn pseudo_bound(&self, within: [(f64, f64); 3]) -> Option<PseudoBox> {
        self.bound(within)?;
        let [nu, nv, nw] = self.knots.each_ref().map(KnotVector::point_count);
        let at = |i: usize, j: usize| self.points.get((i * nv + j) * nw).copied();
        let (m, n) = (nu.checked_sub(1)?, nv.checked_sub(1)?);
        let (p000, p100, p010, p110) = (at(0, 0)?, at(m, 0)?, at(0, n)?, at(m, n)?);
        let v1 = (p000 - p100) + (p010 - p110);
        let v2 = (p000 - p010) + (p100 - p110);
        let basis = if v1.length_squared() > EFF_ZERO_SQ {
            // v1 is not zero, so it has a direction and the frame is found (on a fallback
            // axis where v2 is parallel to it)
            let [b1, b2, b3] = v1.make_unit_ortho_vectors(Some(v2)).ok()?;
            BoxBasis::new(b1.as_vec(), b2.as_vec(), b3.as_vec())?
        } else {
            BoxBasis::AXES
        };
        PseudoBox::bounding(basis, self.points.iter().copied())
    }

    /// A start for the inverse map near `q` (`InvEvaluateGuessPointSimple`): the Greville
    /// abscissae `(t_(i+1) + ... + t_(i+p)) / p` of the control point nearest `q`, per
    /// direction, clamped to the domain.
    ///
    /// The pin averages the `p + 1` knots `t_i .. t_(i+p)`, which is off the control point's
    /// own parameter (a degree-1 volume's guess for its corner point is not the corner); the
    /// Greville abscissa is the parameter each control point stands for.
    #[must_use]
    pub fn guess(&self, q: Point3) -> [f64; 3] {
        let nearest = self
            .points
            .iter()
            .enumerate()
            .min_by(|a, b| {
                q.distance_squared(*a.1)
                    .total_cmp(&q.distance_squared(*b.1))
            })
            .map_or(0, |(i, _)| i);
        let [ku, kv, kw] = &self.knots;
        let (nv, nw) = (kv.point_count(), kw.point_count());
        let greville = |kv: &KnotVector, i: usize| {
            let p = kv.degree();
            let (lo, hi) = kv.ends();
            #[allow(clippy::cast_precision_loss)]
            let g = kv
                .knots()
                .get(i + 1..=i + p)
                .map_or(lo, |k| k.iter().sum::<f64>() / p as f64);
            g.clamp(lo, hi)
        };
        [
            greville(ku, nearest / (nv * nw)),
            greville(kv, (nearest / nw) % nv),
            greville(kw, nearest % nw),
        ]
    }

    /// Whether the parameter box `b` (say a parameter curve's box) lies in the domain within
    /// `EFF_ZERO`: `Some(true)` inside, `Some(false)` wholly outside, `None` where it straddles
    /// a side (`IsCurveInParamDomainSimple`'s box tests; its tight-box and side-plane tests
    /// need the curve).
    #[must_use]
    pub fn domain_holds(&self, b: [(f64, f64); 3]) -> Option<bool> {
        let d = self.domain();
        let inside = d
            .iter()
            .zip(b)
            .all(|(&(lo, hi), (a, z))| a >= lo - EFF_ZERO && z <= hi + EFF_ZERO);
        let apart = d
            .iter()
            .zip(b)
            .any(|(&(lo, hi), (a, z))| z < lo - EFF_ZERO || a > hi + EFF_ZERO);
        if inside {
            Some(true)
        } else if apart {
            Some(false)
        } else {
            None
        }
    }

    /// The volume moved by `a` (`Transform`): each control point mapped, the weights kept,
    /// which maps the volume exactly as an affine map keeps the convex combinations.
    ///
    /// # Errors
    ///
    /// [`VolumeError::NotFinite`] where a mapped control point is not finite.
    pub fn transformed(&self, a: &Affine) -> Result<Self, VolumeError> {
        let points: Vec<Point3> = self.points.iter().map(|&p| a.apply(p)).collect();
        Self::new(self.knots.clone(), points, self.weights.clone())
    }
}

#[cfg(test)]
#[path = "b_spline/tests.rs"]
mod tests;
