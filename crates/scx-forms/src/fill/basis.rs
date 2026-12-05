// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-kernel/src/geom/form_fill/basis.rs` (pin
// 08ddd4cd09), which has no upstream.
// Changes: axes are `KnotVector`s and the weights a `Net` (u index outer, the scx net order;
// the pin's runs v outer); one-sided bases come from `KnotVector::basis_jet` (one jet for every
// order, where the pin evaluated each order's local basis apart); points are `Point3`.
//! Fixed tensor weights and one-sided rational derivative rows for guided fitting. Knots and
//! weights are validated once; applying a row visits only local controls.
//!
//! | pin | here |
//! |---|---|
//! | `validate_space(degree, knots)` | [`validate_space`] |
//! | `TensorBasis::{new, weight, row, apply, normal}` | [`TensorBasis`] (ops' wrapper of the same names folds in) |
//! | `Term` | [`Term`] |
//! | private `Axis`, `table` | private `Axis`, `table` |

use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, BasisJet, KnotVector};
use scx_nurbs_surface::Net;

use crate::error::{Result, invalid};

const OP: &str = "fill::basis";
/// The most controls along one axis (the pin's `MAX_AXIS`).
pub const MAX_AXIS: usize = 2048;
/// The highest degree of a guided axis (the pin's 16).
pub const MAX_AXIS_DEGREE: usize = 16;
/// The highest total derivative order of a row (the pin's `MAX_ORDER`).
pub const MAX_ORDER: usize = 5;
/// The most terms a row may hold to be applied (the pin's `17 * 17`).
const MAX_ROW: usize = (MAX_AXIS_DEGREE + 1) * (MAX_AXIS_DEGREE + 1);
/// The most controls of a tensor basis (the pin's `MAX_POINTS`).
const MAX_POINTS: usize = 1 << 20;
type Table = [[f64; MAX_ORDER + 1]; MAX_ORDER + 1];
/// The u index, v index and scalar coefficient of a tensor derivative row.
pub type Term = (usize, usize, f64);

/// A clamped guided-fit axis, checked without copying its knots: degree `1..=16`, more
/// controls than the degree and at most [`MAX_AXIS`], clamped, and no interior knot of
/// multiplicity above the degree. Gives the control count.
///
/// # Errors
///
/// [`crate::FormsError::Invalid`] where any of these fails.
pub fn validate_space(kv: &KnotVector) -> Result<usize> {
    let degree = kv.degree();
    let knots = kv.knots();
    if !(1..=MAX_AXIS_DEGREE).contains(&degree) || knots.len() > MAX_AXIS + MAX_AXIS_DEGREE + 1 {
        return Err(invalid(OP, "invalid bounded tensor knot space"));
    }
    let count = kv.point_count();
    if !(degree < count && count <= MAX_AXIS) {
        return Err(invalid(OP, "invalid tensor count"));
    }
    if !kv.is_clamped() {
        return Err(invalid(OP, "tensor knots must be clamped"));
    }
    let (lo, hi) = (kv.domain().min(), kv.domain().max());
    for run in knots.chunk_by(|a, b| a == b) {
        let first = run.first().copied().unwrap_or(lo);
        if run.len() > degree + usize::from(first == lo || first == hi) {
            return Err(invalid(OP, "invalid tensor knot multiplicity"));
        }
    }
    Ok(count)
}

/// One validated axis of a [`TensorBasis`].
#[derive(Clone, Debug)]
struct Axis {
    kv: KnotVector,
    count: usize,
}

impl Axis {
    fn new(kv: KnotVector) -> Result<Self> {
        let count = validate_space(&kv)?;
        Ok(Self { kv, count })
    }

    /// The first index and the basis derivatives through [`MAX_ORDER`] at `t`, clamped to the
    /// domain, from the left (the span ending at `t`) when `left` and `t` is past the start,
    /// and at the domain's end; from the right otherwise.
    fn basis(&self, t: f64, order: usize, left: bool) -> Result<(usize, BasisJet<MAX_ORDER>)> {
        if !t.is_finite() || order > MAX_ORDER {
            return Err(invalid(OP, "invalid tensor differential request"));
        }
        let (lo, hi) = (self.kv.domain().min(), self.kv.domain().max());
        let t = t.max(lo).min(hi);
        let side = if left && t > lo || t >= hi {
            Approach::Below
        } else {
            Approach::Above
        };
        let jet = self
            .kv
            .basis_jet::<MAX_ORDER>(t, side)
            .map_err(|_| invalid(OP, "nonfinite tensor basis"))?;
        Ok((jet.first(), jet))
    }
}

/// The `order`-th derivative row of a basis jet.
fn derivs(jet: &BasisJet<MAX_ORDER>, order: usize) -> Result<&[f64]> {
    jet.row(order)
        .ok_or_else(|| invalid(OP, "missing tensor derivative"))
}

/// A validated immutable basis shared by a guided patch's repeated coordinate solves: two
/// clamped axes and fixed positive weights, independent of the coordinates.
#[derive(Clone, Debug)]
pub struct TensorBasis {
    axes: [Axis; 2],
    weights: Net<f64>,
    rational: bool,
}

impl TensorBasis {
    /// The basis of the axes `u` and `v` (each within [`validate_space`]) and one finite
    /// positive weight per control, `weights` a net of `u`'s count rows by `v`'s.
    ///
    /// # Errors
    ///
    /// [`crate::FormsError::Invalid`] where an axis fails [`validate_space`], the weights' shape does
    /// not match the axes or exceeds `2^20` controls, or a weight is not finite and positive.
    pub fn new(u: KnotVector, v: KnotVector, weights: Net<f64>) -> Result<Self> {
        let axes = [Axis::new(u)?, Axis::new(v)?];
        let [a, b] = &axes;
        if a.count.checked_mul(b.count).filter(|&n| n <= MAX_POINTS) != Some(weights.points().len())
            || weights.rows().len() != a.count
            || weights.points().iter().any(|&w| !w.is_finite() || w <= 0.0)
        {
            return Err(invalid(OP, "invalid fixed tensor weights"));
        }
        let rational = weights.points().iter().any(|&w| w != 1.0);
        Ok(Self {
            axes,
            weights,
            rational,
        })
    }

    /// The weight of control `(i, j)` (u index, v index), `None` outside the net.
    #[must_use]
    pub fn weight(&self, i: usize, j: usize) -> Option<f64> {
        self.weights.get(i, j).copied()
    }

    /// The tensor derivative row of orders `orders` (u, v; total at most [`MAX_ORDER`]) at
    /// `uv`, each axis from the left of a knot where `left` says so: one term per local
    /// control, v index outer, the coefficient of that control's coordinates in the
    /// derivative of the rational surface.
    ///
    /// # Errors
    ///
    /// [`crate::FormsError::Invalid`] for an order above the bound, a parameter not finite, a basis
    /// or a weight sum that is not finite and positive, a coefficient not finite.
    pub fn row(&self, uv: [f64; 2], orders: [usize; 2], left: [bool; 2]) -> Result<Vec<Term>> {
        let [du, dv] = orders;
        if du.checked_add(dv).is_none_or(|n| n > MAX_ORDER) {
            return Err(invalid(
                OP,
                "tensor derivative order exceeds the guided-fit bound",
            ));
        }
        let [au, av] = &self.axes;
        let (iu, bu) = au.basis(uv[0], du, left[0])?;
        let (iv, bv) = av.basis(uv[1], dv, left[1])?;
        if !self.rational {
            let (nu, nv) = (derivs(&bu, du)?, derivs(&bv, dv)?);
            let mut out = Vec::new();
            for (b, n_v) in nv.iter().enumerate() {
                for (a, n_u) in nu.iter().enumerate() {
                    out.push((iu + a, iv + b, n_u * n_v));
                }
            }
            return Ok(out);
        }
        let value = |jet: &BasisJet<MAX_ORDER>, order: usize, i: usize| -> Result<f64> {
            derivs(jet, order)?
                .get(i)
                .copied()
                .ok_or_else(|| invalid(OP, "incomplete tensor derivative table"))
        };
        let width = (derivs(&bu, 0)?.len(), derivs(&bv, 0)?.len());
        let mut wd: Table = [[0.0; MAX_ORDER + 1]; MAX_ORDER + 1];
        for b in 0..width.1 {
            for a in 0..width.0 {
                let w = self
                    .weight(iu + a, iv + b)
                    .ok_or_else(|| invalid(OP, "missing tensor weight"))?;
                for (k, row) in wd.iter_mut().enumerate().take(du + 1) {
                    for (l, out) in row.iter_mut().enumerate().take(dv + 1) {
                        *out += w * value(&bu, k, a)? * value(&bv, l, b)?;
                    }
                }
            }
        }
        let w0 = table(&wd, 0, 0)?;
        if !w0.is_finite() || w0 <= 0.0 {
            return Err(invalid(OP, "a patch's weights vanish"));
        }
        let binomial = |n: usize, k: usize| {
            scx_nurbs::bezier::binomial(n, k)
                .ok_or_else(|| invalid(OP, "tensor derivative binomial"))
        };
        let mut out = Vec::new();
        for b in 0..width.1 {
            for a in 0..width.0 {
                let w = self
                    .weight(iu + a, iv + b)
                    .ok_or_else(|| invalid(OP, "missing tensor weight"))?;
                let mut r: Table = [[0.0; MAX_ORDER + 1]; MAX_ORDER + 1];
                for total in 0..=du + dv {
                    for k in 0..=du.min(total) {
                        let l = total - k;
                        if l > dv {
                            continue;
                        }
                        let mut x = w * value(&bu, k, a)? * value(&bv, l, b)?;
                        for i in 0..=k {
                            for j in 0..=l {
                                if i == 0 && j == 0 {
                                    continue;
                                }
                                x -= binomial(k, i)?
                                    * binomial(l, j)?
                                    * table(&wd, i, j)?
                                    * table(&r, k - i, l - j)?;
                            }
                        }
                        *r.get_mut(k)
                            .and_then(|row| row.get_mut(l))
                            .ok_or_else(|| invalid(OP, "tensor derivative table index"))? = x / w0;
                    }
                }
                let coefficient = table(&r, du, dv)?;
                if !coefficient.is_finite() {
                    return Err(invalid(OP, "nonfinite tensor derivative row"));
                }
                out.push((iu + a, iv + b, coefficient));
            }
        }
        Ok(out)
    }

    /// The combination `row` makes of the control coordinates `point` reads from `points` (in
    /// the net order, u index outer), as a vector: a value row's is the point's position
    /// vector, a derivative row's the derivative. Reads only the row's controls, so the
    /// coordinates may change between calls without copying the net.
    ///
    /// # Errors
    ///
    /// [`crate::FormsError::Invalid`] where `points` is not the net's size, the row is longer than
    /// `17 * 17` terms or names a control outside the net, or a coefficient or the sum is not
    /// finite.
    pub fn apply<C>(
        &self,
        points: &[C],
        row: &[Term],
        point: impl Fn(&C) -> Point3,
    ) -> Result<Vec3> {
        let [au, av] = &self.axes;
        if points.len() != self.weights.points().len() || row.len() > MAX_ROW {
            return Err(invalid(OP, "tensor row or net dimensions"));
        }
        let mut sum = Vec3::ZERO;
        for &(i, j, c) in row {
            if i >= au.count || j >= av.count || !c.is_finite() {
                return Err(invalid(OP, "invalid tensor row identity"));
            }
            let p = point(
                points
                    .get(i * av.count + j)
                    .ok_or_else(|| invalid(OP, "missing tensor row control"))?,
            );
            sum += p.to_vec() * c;
        }
        sum.is_finite()
            .then_some(sum)
            .ok_or_else(|| invalid(OP, "nonfinite tensor row application"))
    }

    /// The unit normal `S_u x S_v` at `uv`, from the right of any knot; `None` where a row
    /// fails or the cross product has no direction.
    #[must_use]
    pub fn normal<C>(
        &self,
        points: &[C],
        uv: [f64; 2],
        point: impl Fn(&C) -> Point3,
    ) -> Option<Vec3> {
        let du = self
            .apply(points, &self.row(uv, [1, 0], [false; 2]).ok()?, &point)
            .ok()?;
        let dv = self
            .apply(points, &self.row(uv, [0, 1], [false; 2]).ok()?, &point)
            .ok()?;
        du.cross(dv)
            .normalized()
            .map(scx_num::math::UnitVec3::as_vec)
    }
}

fn table(table: &Table, i: usize, j: usize) -> Result<f64> {
    table
        .get(i)
        .and_then(|row| row.get(j))
        .copied()
        .ok_or_else(|| invalid(OP, "tensor derivative table index"))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn kv(degree: usize, knots: &[f64]) -> KnotVector {
        KnotVector::new(degree, knots.to_vec()).unwrap()
    }

    /// The pin's net (v outer) as a scx net (u outer).
    fn net<T: Copy>(nu: usize, nv: usize, pin: &[T]) -> Vec<T> {
        (0..nu)
            .flat_map(|i| (0..nv).map(move |j| pin[j * nu + i]))
            .collect()
    }

    fn rational() -> TensorBasis {
        let weights = Net::new(2, 2, net(2, 2, &[1., 2., 1., 2.])).unwrap();
        TensorBasis::new(kv(1, &[0., 0., 1., 1.]), kv(1, &[0., 0., 1., 1.]), weights).unwrap()
    }

    #[test]
    fn rational_tensor_rows_match_closed_form_through_guided_fifth_order() {
        let basis = rational();
        let points = net(
            2,
            2,
            &[
                Point3::ORIGIN,
                Point3::new(1., 0., 0.),
                Point3::new(0., 1., 0.),
                Point3::new(1., 1., 0.),
            ],
        );
        for u in [0., 0.125, 0.5, 0.875, 1.] {
            for v in [0., 0.3, 1.] {
                let row = basis.row([u, v], [0, 0], [false; 2]).unwrap();
                let point = basis.apply(&points, &row, |p| *p).unwrap();
                assert!((point.x - 2. * u / (1. + u)).abs() < 1e-14);
                assert!((point.y - v).abs() < 1e-14);
                assert!((row.iter().map(|&(_, _, c)| c).sum::<f64>() - 1.).abs() < 1e-14);
                let mut factorial = 1.;
                for order in 1..=5_usize {
                    factorial *= order as f64;
                    let row = basis.row([u, v], [order, 0], [false; 2]).unwrap();
                    let actual = basis.apply(&points, &row, |p| *p).unwrap();
                    let sign = if order % 2 == 1 {
                        factorial
                    } else {
                        -factorial
                    };
                    let expected =
                        2. * sign / scx_num::fmath::powi(1. + u, i32::try_from(order).unwrap() + 1);
                    assert!(
                        (actual.x - expected).abs() < 1e-11,
                        "u={u},v={v},order={order}: {} != {expected}",
                        actual.x
                    );
                    assert!(actual.y.abs() < 1e-11);
                    assert!(row.iter().map(|&(_, _, c)| c).sum::<f64>().abs() < 1e-11);
                }
                let mixed = basis
                    .apply(
                        &points,
                        &basis.row([u, v], [2, 1], [false; 2]).unwrap(),
                        |p| *p,
                    )
                    .unwrap();
                assert!(mixed.length() < 1e-12);
                let normal = basis.normal(&points, [u, v], |p| *p).unwrap();
                assert!((normal - Vec3::Z).length() < 1e-12);
            }
        }
    }

    #[test]
    fn one_sided_rows_preserve_c0_knot_ownership_and_mutable_coordinate_updates() {
        let weights = Net::new(3, 2, vec![1.; 6]).unwrap();
        let basis = TensorBasis::new(
            kv(1, &[0., 0., 0.5, 1., 1.]),
            kv(1, &[0., 0., 1., 1.]),
            weights,
        )
        .unwrap();
        let mut points = net(
            3,
            2,
            &[
                Point3::ORIGIN,
                Point3::new(1., 0., 0.),
                Point3::new(3., 0., 0.),
                Point3::new(0., 1., 0.),
                Point3::new(1., 1., 0.),
                Point3::new(3., 1., 0.),
            ],
        );
        let left = basis.row([0.5, 0.3], [1, 0], [true, false]).unwrap();
        let right = basis.row([0.5, 0.3], [1, 0], [false; 2]).unwrap();
        let at = |points: &[Point3], row: &[Term]| basis.apply(points, row, |p| *p).unwrap();
        assert!((at(&points, &left) - Vec3::X * 2.).length() < 1e-14);
        assert!((at(&points, &right) - Vec3::X * 4.).length() < 1e-14);
        let saved = basis.weights.clone();
        for point in &mut points {
            *point += Vec3::new(7., 8., 9.);
        }
        assert!((at(&points, &right) - Vec3::X * 4.).length() < 1e-12);
        assert_eq!(basis.weights, saved);
        assert!(basis.row([0.5, 0.3], [usize::MAX, 0], [false; 2]).is_err());
        assert!(basis.row([f64::NAN, 0.3], [0, 0], [false; 2]).is_err());
        assert!(
            basis
                .apply(&points, &[(usize::MAX, 0, 1.)], |p| *p)
                .is_err()
        );
        // The pin's `TensorBasis::new([usize::MAX, 1], ..)` refusal: a `KnotVector` of that
        // degree cannot be built, so the bound is checked on the knot vector.
        assert!(KnotVector::new(usize::MAX, vec![]).is_err());
        let zero = Net::new(2, 2, net(2, 2, &[1., 0., 1., 1.])).unwrap();
        assert!(
            TensorBasis::new(kv(1, &[0., 0., 1., 1.]), kv(1, &[0., 0., 1., 1.]), zero).is_err()
        );
    }
}
