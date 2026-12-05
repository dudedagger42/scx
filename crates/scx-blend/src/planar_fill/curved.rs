// Written for solidcorex. Apache-2.0.
//! The parts of the graph fill beside curved faces (#2343; the pin's `blend_setback/curved.rs`
//! `Strict`, `certified_sign`, `comps`, `first_form`, `net_fairness_rows`, `t_det_with`,
//! `normal_field`, `no_more_concave_net`, `geometric_rows`, `round_row_k` and its `Side`
//! matching; the SolidCraft fork's `sm_SbTDetWith`, `sm_SbNormalField`, `sm_SbNoMoreConcave`,
//! `sm_SbGeometricRows` and `sm_SbRoundRowK`, tangency-labs/smlib 37c9e1d).
//!
//! The fill itself is the planar graph fill ([`super::graph`]) with three changes where a face
//! is curved; these are its pieces:
//! - **The springs' halves** ([`crate::setback::spring_on::spring_halves`]) are setback patch
//!   columns, each matched to its round's end by a scale `c`, the Moebius weight ratio `rho`
//!   and the round's speed `lambda` off its end, then multiplied at the base point by the
//!   cubic `[1, 1, q2, q3]` that makes its last two weights 1 and keeps its first two control
//!   points ([`match_side`]).
//! - **The convexity condition** is the owner's ruling (a) on smlib#85: each patch no more
//!   concave than what it is G1 to, `II + |k| I` positive semidefinite, `k` the most negative
//!   normal curvature of its faces and of its round's end row ([`round_row_k`]), 0 where all
//!   are convex. Beside a face where `k < 0` a setback patch is certified by the faces' normal
//!   field ([`no_more_concave`]), exact along its columns.
//! - **The rounds' end rows** come from their geometry ([`geometric_rows`]: the arc about the
//!   ball's centre and its derivative across the end along the rails), not from their
//!   parametrization.
//!
//! Not in the fork (the owner's answers on #2243, the pin's): the programme also minimises
//! the net's own thin-plate energy ([`fairness_rows`]), and the certificate's slack for
//! rounding grows with the corner's distance from the origin ([`Strict`]).
//!
//! The algebra is the pin's, product for product, in scx-algo's Bernstein forms. The
//! certificate's products reach past [`scx_algo::bernstein::MAX_DEGREE`] (the normal field's
//! discriminant on a degree `(12, 9)` rational setback patch is of degree about `(450, 340)`),
//! so they are taken wide ([`Bernstein2::mul_wide`], up to
//! [`scx_algo::bernstein::MAX_WIDE_DEGREE`]), as the pin's unbounded tensors are.
//!
//! Each polynomial carries the bound of its own rounding ([`Bounded`], Higham's running
//! bound), and every sign is decided at the pin's slack or that bound where it is larger
//! ([`Bounded::nonneg`]). At those degrees the bound is 13 to 28 times the pin's slack, so the
//! pin's plain decision there sits inside its own rounding; the polynomials are the pin's bit
//! for bit, and the bound costs a few passes over coefficients beside each product.

// `!(x > bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use scx_algo::bernstein::{Bernstein2, Bounded, Nonneg, binomial};
use scx_num::vector3d::{Point3, Vec3};

use super::graph::DEPTH;
use super::{HomNet, algebra};
use crate::corner::curved::certify::CurvedFillWhy;
use crate::fill::{FillError, defect};
use crate::planar_fill::certify::fundamentals;
use crate::setback::spring_on::{CurvedFace, SpringFace};

/// How strictly the fill's certificate is taken (the pin's `Strict`). Its tests allow
/// rounding a slack of `1e-12` of each quantity's scale, times `factor`, `1 + |o| / size`:
/// the fill's inputs were made in world coordinates, `|o|` from the origin (`world`), the
/// corner `size` across, and carry rounding of that size. With `margin` (the growth naming a
/// setback), half the slack, so that the same corner built afresh is certified too.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Strict {
    /// `1 + |o| / size`.
    pub factor: f64,
    /// `|o|`.
    pub world: f64,
    /// Whether the certificate must hold by half its slack more.
    pub margin: bool,
}

impl Strict {
    /// The plain certificate of a corner at the origin.
    pub(crate) const PLAIN: Self = Self {
        factor: 1.0,
        world: 0.0,
        margin: false,
    };

    /// The slack allowed below 0 for a quantity of `scale`.
    pub(crate) fn eps(self, scale: f64) -> f64 {
        let eps = 1.0e-12 * self.factor * scale;
        if self.margin { 0.5 * eps } else { eps }
    }
}

/// The sign `t` is certified to have over the whole square (1 or -1, to `strict`'s slack or
/// `t`'s own rounding where larger, [`Bounded::nonneg`]), 0 where neither (the pin's
/// `certified_sign`).
pub(crate) fn certified_sign(t: &Bounded, strict: Strict) -> f64 {
    let eps = strict.eps(t.f.max_abs_coefficient());
    if t.nonneg(eps, DEPTH) == Nonneg::Proved {
        1.0
    } else if t.scale(-1.0).nonneg(eps, DEPTH) == Nonneg::Proved {
        -1.0
    } else {
        0.0
    }
}

/// A net's four components `(w x, w y, w z, w)` as polynomials (the pin's `comps`).
pub(crate) fn comps(net: &HomNet) -> Result<[Bernstein2; 4], FillError> {
    let (x, w) = net.polynomials()?;
    Ok([x.x, x.y, x.z, w])
}

/// `w^4` times the first fundamental form of the net with the components `h` (the pin's
/// `first_form`): `(Xu . Xu, Xu . Xv, Xv . Xv)` with `Xu = w Hu - wu H`, `Xv` likewise.
pub(crate) fn first_form(h: &[Bounded; 4]) -> Result<[Bounded; 3], FillError> {
    let [x, y, z, w] = h;
    let (wu, wv) = (w.deriv_u(), w.deriv_v());
    let partial = |hc: &Bounded, d: &Bounded, wd: &Bounded| {
        w.mul(d)
            .and_then(|a| a.add_scaled(&wd.mul(hc)?, -1.0))
            .map_err(algebra)
    };
    let mut xu = Vec::with_capacity(3);
    let mut xv = Vec::with_capacity(3);
    for hc in [x, y, z] {
        xu.push(partial(hc, &hc.deriv_u(), &wu)?);
        xv.push(partial(hc, &hc.deriv_v(), &wv)?);
    }
    let dot = |a: &[Bounded], b: &[Bounded]| -> Result<Bounded, FillError> {
        let mut terms = a.iter().zip(b);
        let (a0, b0) = terms.next().ok_or(defect("a first form's components"))?;
        let mut s = a0.mul(b0).map_err(algebra)?;
        for (ac, bc) in terms {
            s = s
                .add_scaled(&ac.mul(bc).map_err(algebra)?, 1.0)
                .map_err(algebra)?;
        }
        Ok(s)
    };
    Ok([dot(&xu, &xu)?, dot(&xu, &xv)?, dot(&xv, &xv)?])
}

/// `det(H, Hu, Hv, (V, 0))` of the net with the components `h` and the polynomial vector
/// field `v` (the pin's `t_det_with`, the fork's `sm_SbTDetWith`): along the last row,
/// `sum_c (-1)^(3 + c) V_c M_c`, `M_c` the minor of `H, Hu, Hv` without column `c`.
pub(crate) fn det_with(h: &[Bounded; 4], v: &[Bounded; 3]) -> Result<Bounded, FillError> {
    let hu = h.each_ref().map(Bounded::deriv_u);
    let hv = h.each_ref().map(Bounded::deriv_v);
    let without = |r: &[Bounded; 4], c: usize| -> [Bounded; 3] {
        let [a, b, x, y] = r;
        match c {
            0 => [b.clone(), x.clone(), y.clone()],
            1 => [a.clone(), x.clone(), y.clone()],
            _ => [a.clone(), b.clone(), y.clone()],
        }
    };
    let mut s = exact(0.0);
    for (c, vc) in v.iter().enumerate() {
        let (r0, r1, r2) = (without(h, c), without(&hu, c), without(&hv, c));
        let rows = [r0.each_ref(), r1.each_ref(), r2.each_ref()];
        let minor = Bounded::det3(rows).map_err(algebra)?;
        let sign = if (3 + c) % 2 == 0 { 1.0 } else { -1.0 };
        s = s
            .add_scaled(&vc.mul(&minor).map_err(algebra)?, sign)
            .map_err(algebra)?;
    }
    Ok(s)
}

/// The constant `c`, exact.
pub(crate) fn exact(c: f64) -> Bounded {
    Bounded::exact(Bernstein2::constant(c))
}

/// A setback patch's normal field (the pin's `normal_field`, the fork's `sm_SbNormalField`):
/// `V` and `g > 0` with `V / g = (1 - v) N_A + v N_B`, `N_F` the unit normal field of face `F`
/// (`a` on the column `v = 0`, `b` on `v = 1`) from `F`'s implicit form at the patch's own
/// points, turned to `e`'s side: `N_F = G_F / q_F`, `|G_F| = q_F` wherever the point is on
/// `F`. Cleared: `V = (1 - v) q_B G_A + v q_A G_B`, `g = q_A q_B`. Along a column where the
/// patch is G1 to its face, `V / g` is the patch's unit normal there.
pub(crate) fn normal_field(
    net: &HomNet,
    a: SpringFace,
    b: SpringFace,
    e: Vec3,
) -> Result<([Bounded; 3], Bounded), FillError> {
    let h = comps(net)?.map(Bounded::exact);
    let [hx, hy, hz, w] = &h;
    let about = |p: Point3| -> Result<[Bounded; 3], FillError> {
        let u = |hc: &Bounded, pc: f64| hc.add_scaled(w, -pc).map_err(algebra);
        Ok([u(hx, p.x)?, u(hy, p.y)?, u(hz, p.z)?])
    };
    let mut fields = Vec::with_capacity(2);
    for (face, column) in [(a, 0), (b, net.q)] {
        let (mut g, q): ([Bounded; 3], Bounded) = match face {
            SpringFace::Plane { normal, .. } => {
                ([normal.x, normal.y, normal.z].map(exact), exact(1.0))
            }
            SpringFace::Curved(CurvedFace::Sphere { centre, radius }) => {
                (about(centre)?, w.scale(radius))
            }
            SpringFace::Curved(CurvedFace::Round {
                origin,
                axis,
                radius,
                slope,
            }) => {
                // rho w = R w + slope h; G = U - h a - slope rho w a, |G| = sqrt(1 + slope^2)
                // rho w on the face: the constant kept in q
                let su = about(origin)?;
                let [u0, u1, u2] = &su;
                let sh = u0
                    .scale(axis.x)
                    .add_scaled(u1, axis.y)
                    .and_then(|s| s.add_scaled(u2, axis.z))
                    .map_err(algebra)?;
                let rho = w.scale(radius).add_scaled(&sh, slope).map_err(algebra)?;
                let along = |uc: &Bounded, ac: f64| {
                    uc.add_scaled(&sh, -ac)
                        .and_then(|g| g.add_scaled(&rho, -slope * ac))
                        .map_err(algebra)
                };
                (
                    [along(u0, axis.x)?, along(u1, axis.y)?, along(u2, axis.z)?],
                    rho.scale(scx_num::vector3d::sqrt(1.0 + slope * slope)),
                )
            }
        };
        // its side: G . e > 0 at the column's middle
        let mut dot = 0.0;
        for (gc, ec) in g.iter().zip([e.x, e.y, e.z]) {
            let (gp, gq) = gc.f.degrees();
            let j = if gq == 0 { 0 } else { column };
            let mut mid = 0.0;
            for i in 0..=gp {
                let x = gc.f.coefficients().get(i * (gq + 1) + j);
                mid += x.ok_or(defect("a normal field's column"))? * binomial(gp, i);
            }
            dot += mid * ec;
        }
        if dot < 0.0 {
            g = g.map(|gc| gc.scale(-1.0));
        }
        fields.push((g, q));
    }
    let [(g0, q0), (g1, q1)] = <[_; 2]>::try_from(fields).map_err(|_| defect("normal fields"))?;
    let lo = Bounded::exact(Bernstein2::new(0, 1, vec![1.0, 0.0]).map_err(algebra)?);
    let hi = Bounded::exact(Bernstein2::new(0, 1, vec![0.0, 1.0]).map_err(algebra)?);
    let (lq1, hq0) = (lo.mul(&q1).map_err(algebra)?, hi.mul(&q0).map_err(algebra)?);
    let mut v = Vec::with_capacity(3);
    for (a, b) in g0.iter().zip(&g1) {
        v.push(
            lq1.mul(a)
                .and_then(|s| s.add_scaled(&hq0.mul(b)?, 1.0))
                .map_err(algebra)?,
        );
    }
    let v = <[Bounded; 3]>::try_from(v).map_err(|_| defect("a normal field"))?;
    Ok((v, q0.mul(&q1).map_err(algebra)?))
}

/// Ruling (a)'s certificate on a patch G1 to its faces `a` (along `v = 0`) and `b` (`v = 1`):
/// `II >= k I` (`k < 0`), II with the unit normal toward `e`'s side (the pin's
/// `no_more_concave_net`, the fork's `sm_SbNoMoreConcave`). With `Phi = w^3 |Pu x Pv|` and
/// any `Q > 0`, `Phi >= 2 Q Phi^2 / (Q^2 + Phi^2)`, equal where `Q = Phi`; `Q = s ot / g`,
/// `ot = det(H, Hu, Hv, (V, 0))` ([`normal_field`]), certified one-signed (`s`), `Q = Phi`
/// along a column where the patch is G1 to its face. Cleared of `(ot^2 + g^2 Phi^2) w^2`,
/// with `S = w^2 Phi^2 = J0 J2 - J1^2` ([`first_form`]): `s [D w^3 (l, m, n) + 2 |k| ot g S
/// J]` positive semidefinite, `D = w^2 ot^2 + g^2 S`, certified as `s C11`, `s C22` and
/// `C11 C22 - C12^2` not negative. `ot` not certified one-signed is undecided.
///
/// # Errors
///
/// A defect where `k` is not negative (NaN included; the pin's invalid input) or the
/// algebra's degrees pass [`scx_algo::bernstein::MAX_WIDE_DEGREE`].
pub(crate) fn no_more_concave(
    net: &HomNet,
    a: SpringFace,
    b: SpringFace,
    e: Vec3,
    k: f64,
    strict: Strict,
) -> Result<Nonneg, FillError> {
    if !(k < 0.0) {
        return Err(defect("a concave bound that is not negative"));
    }
    let f = fundamentals(net, e)?;
    let (v, g) = normal_field(net, a, b, e)?;
    let h = comps(net)?.map(Bounded::exact);
    let ot = det_with(&h, &v)?;
    let s = certified_sign(&ot, strict);
    if s == 0.0 {
        return Ok(Nonneg::Undecided);
    }
    let mul = |x: &Bounded, y: &Bounded| x.mul_wide(y).map_err(algebra);
    let j = first_form(&h)?;
    let w = &h[3];
    let w2 = mul(w, w)?;
    let ss = mul(&j[0], &j[2])?
        .add_scaled(&mul(&j[1], &j[1])?, -1.0)
        .map_err(algebra)?;
    let d = mul(&w2, &mul(&ot, &ot)?)?
        .add_scaled(&mul(&mul(&g, &g)?, &ss)?, 1.0)
        .map_err(algebra)?;
    let dw3 = mul(&d, &mul(&w2, w)?)?;
    let lift = mul(&mul(&ot, &g)?, &ss)?;
    // each entry's rounding is that of its two terms (where II + |k| I is singular they
    // cancel)
    let mut cm = Vec::with_capacity(3);
    let mut term = [0.0; 3];
    for ((fk, jk), tk) in f.iter().zip(&j).zip(&mut term) {
        let sa = mul(&dw3, fk)?;
        let sb = mul(&lift, jk)?;
        *tk = sa.f.max_abs_coefficient() + 2.0 * k.abs() * sb.f.max_abs_coefficient();
        cm.push(sa.add_scaled(&sb, -2.0 * k).map_err(algebra)?);
    }
    let [c11, c12, c22] = <[Bounded; 3]>::try_from(cm).map_err(|_| defect("a curvature"))?;
    let disc = mul(&c11, &c22)?
        .add_scaled(&mul(&c12, &c12)?, -1.0)
        .map_err(algebra)?;
    let checks = [
        (c11.scale(s), strict.eps(term[0])),
        (c22.scale(s), strict.eps(term[2])),
        (disc, strict.eps(term[0] * term[2] + term[1] * term[1])),
    ];
    let mut out = Nonneg::Proved;
    for (check, eps) in checks {
        match check.nonneg(eps, DEPTH) {
            Nonneg::Refuted => return Ok(Nonneg::Refuted),
            Nonneg::Undecided => out = Nonneg::Undecided,
            Nonneg::Proved => {}
        }
    }
    Ok(out)
}

/// The thin-plate energy of a net's own control points, as rows whose squares sum to it (the
/// pin's `net_fairness_rows`, #2243): `X_uu ~ p (p - 1) D2_u P`, `X_uv ~ p q D_u D_v P`,
/// `X_vv ~ q (q - 1) D2_v P` on the Euclidean points, each difference standing for its share
/// of the unit square. Unlike the surface's energy at its Gauss points, it sees a net that
/// rings between them.
pub(crate) fn fairness_rows(net: &HomNet) -> Result<Vec<f64>, FillError> {
    let (p, q) = (net.p, net.q);
    let at = |i: usize, j: usize| -> Result<Vec3, FillError> {
        let &[x, y, z, w] = net
            .pts
            .get(i * (q + 1) + j)
            .ok_or(defect("a net's point"))?;
        Ok(Vec3::new(x / w, y / w, z / w))
    };
    let mut rows = Vec::new();
    let mut push = |c: f64, v: Vec3| {
        let w = scx_num::vector3d::sqrt(c);
        rows.extend([w * v.x, w * v.y, w * v.z]);
    };
    #[allow(clippy::cast_precision_loss)] // degrees
    let (pf, qf) = (p as f64, q as f64);
    if p >= 2 {
        let c = pf * pf * (pf - 1.0) / (qf + 1.0);
        for i in 1..p {
            for j in 0..=q {
                push(c, at(i + 1, j)? - at(i, j)? * 2.0 + at(i - 1, j)?);
            }
        }
    }
    if p >= 1 && q >= 1 {
        let c = 2.0 * pf * qf;
        for i in 0..p {
            for j in 0..q {
                push(
                    c,
                    at(i + 1, j + 1)? - at(i + 1, j)? - at(i, j + 1)? + at(i, j)?,
                );
            }
        }
    }
    if q >= 2 {
        let c = qf * qf * (qf - 1.0) / (pf + 1.0);
        for i in 0..=p {
            for j in 1..q {
                push(c, at(i, j + 1)? - at(i, j)? * 2.0 + at(i, j - 1)?);
            }
        }
    }
    Ok(rows)
}

mod rows;
mod side;

pub(crate) use rows::{geometric_rows, line_spine, round_row_k};
pub(crate) use side::{Side, match_side};

#[cfg(test)]
mod tests;

/// A refusal of the curved fill, typed.
fn why(w: CurvedFillWhy) -> FillError {
    FillError::Curved(w)
}
