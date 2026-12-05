// Written for solidcorex. Apache-2.0.
//! A spring half matched to its round's end and to the interior map (the pin's `curved.rs`
//! `Side` and its matching in `graph_g1_curved`).

// `!(x > bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use scx_algo::bernstein::Bernstein2;
use scx_num::vector3d::{Point3, Vec3};

use super::super::algebra;
use super::why;
use crate::corner::curved::certify::CurvedFillWhy;
use crate::fill::{FillError, defect};
use crate::setback::spring_on::SpringHalf;

/// A spring half as a setback patch's fixed column (the pin's `Side`).
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Side {
    /// The column, from the round's end to the base point (weight 1 at its last two
    /// coefficients), of degree `deg`.
    pub col: Vec<[f64; 4]>,
    /// The column's degree, the half's plus 3.
    pub deg: usize,
    /// The face's partials along it, under the same reparametrization.
    pub t: [Vec<[f64; 4]>; 2],
    /// The round's speed off its end there.
    pub lambda: f64,
    /// The base point (the column's last coefficient).
    pub base: Point3,
    /// The interior map's field there: the column's derivative at the base point, negated
    /// (world; the fill takes its part in its plane).
    pub d: Vec3,
}

/// One homogeneous coefficient's Euclidean point.
fn pt(h: [f64; 4]) -> Point3 {
    Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3])
}

/// `half` matched to its round's end: `r0` its rail end there, `r1` its derivative along
/// (homogeneous; the pin's spring matching in `graph_g1_curved`). The half is scaled by
/// `c = w_r0 / w_half0` and reparametrized by the Moebius ratio `rho` that makes its
/// tangent's homogeneous part at the rail end `kappa` times the round's, then multiplied by
/// `[1, 1, q2, q3]` so that its last two weights are 1 (`C1` with the interior map there) and
/// its first two control points stay. `side` names the half in a refusal.
///
/// # Errors
///
/// [`CurvedFillWhy::SpringUnmatched`] where the tangents do not agree in sense or the
/// reparametrization turns back, and [`CurvedFillWhy::SpringWeight`] where the cubic's weight
/// would not stay positive.
pub(crate) fn match_side(
    half: &SpringHalf,
    r0: [f64; 4],
    r1: [f64; 4],
    side: usize,
) -> Result<Side, FillError> {
    let ds = half
        .curve
        .len()
        .checked_sub(1)
        .filter(|&d| d > 0)
        .ok_or(defect("a spring half of degree 0"))?;
    let (Some(&sc0), Some(&sc1)) = (half.curve.first(), half.curve.get(1)) else {
        return Err(defect("a spring half of degree 0"));
    };
    let p = pt(r0);
    let w0 = sc0[3];
    let alpha = sc1[3];
    let sb = Vec3::new(
        sc1[0] - alpha * p.x,
        sc1[1] - alpha * p.y,
        sc1[2] - alpha * p.z,
    );
    let mu = r1[3];
    let nu = Vec3::new(r1[0] - mu * p.x, r1[1] - mu * p.y, r1[2] - mu * p.z);
    // the half's tangent part over the round's (both along the rail)
    let kappa = sb.dot(nu) / nu.dot(nu);
    let rho = w0 / (alpha - kappa * mu);
    let dc = r0[3] / w0;
    #[allow(clippy::cast_precision_loss)] // a degree
    let lambda = ds as f64 * dc * rho * kappa;
    if !(kappa > 0.0) || !(rho > 0.0) || !(lambda > 0.0) {
        return Err(why(CurvedFillWhy::SpringUnmatched { side }));
    }
    let mut sc = half.curve.clone();
    let mut pow = 1.0;
    for h in &mut sc {
        for x in h.iter_mut() {
            *x *= dc * pow;
        }
        pow *= rho;
    }
    // the base point's weights 1, 1: times [1, 1, q2, q3]
    let [.., last1, last] = sc.as_slice() else {
        return Err(defect("a spring half of degree 0"));
    };
    let wl = last[3];
    #[allow(clippy::cast_precision_loss)] // a degree
    let dwl = ds as f64 * (last[3] - last1[3]);
    let q3 = 1.0 / wl;
    let q2 = q3 * (1.0 + dwl / (3.0 * wl));
    if !(q2 > 0.0) {
        return Err(why(CurvedFillWhy::SpringWeight { side }));
    }
    let factor = Bernstein2::new(0, 3, vec![1.0, 1.0, q2, q3]).map_err(algebra)?;
    let deg = ds + 3;
    let mut col = vec![[0.0; 4]; deg + 1];
    for c in 0..4 {
        let coefficients = sc
            .iter()
            .map(|h| h.get(c).copied().ok_or(defect("a homogeneous point")))
            .collect::<Result<Vec<f64>, FillError>>()?;
        let comp = Bernstein2::new(0, ds, coefficients).map_err(algebra)?;
        let prod = comp.mul(&factor).map_err(algebra)?;
        for (ci, &x) in col.iter_mut().zip(prod.coefficients()) {
            if let Some(slot) = ci.get_mut(c) {
                *slot = x;
            }
        }
    }
    let [.., cl1, cl] = col.as_mut_slice() else {
        return Err(defect("a spring column"));
    };
    cl[3] = 1.0;
    cl1[3] = 1.0;
    let (cl, cl1) = (*cl, *cl1);
    // the partials, the same reparametrization (rho^i; a direction's scale is free)
    let t = half.partials.clone().map(|src| {
        let mut pw = 1.0;
        src.into_iter()
            .map(|h| {
                let out = h.map(|x| x * pw);
                pw *= rho;
                out
            })
            .collect()
    });
    // the field: minus the column's derivative at the base point
    #[allow(clippy::cast_precision_loss)] // a degree
    let der = Vec3::new(cl[0] - cl1[0], cl[1] - cl1[1], cl[2] - cl1[2]) * deg as f64;
    Ok(Side {
        base: Point3::new(cl[0], cl[1], cl[2]),
        col,
        deg,
        t,
        lambda,
        d: der * -1.0,
    })
}
