// Written for solidcorex. Apache-2.0.
// After solidcore at 08ddd4cd09: `solidcore-kernel/src/offset/construction/sheets.rs`
// (`certify_regular` at distance 0: `RegularityForms`, `own_frame`, `reduced_normal_bounded`,
// `certify_regular_on`'s subdivision), as `solidcore-kernel/src/sweep/skin_ends.rs`'s
// `leave_regular` calls it.
// Upstream record (verbatim from the first): Offset-sheet construction for B-spline faces:
// certified offset nets and their regularity.
// Changes: only distance 0, where the forms are the squared reduced normal `X'^2` and its
// square (the curvature terms carry the factor `d` and vanish); the pole factor is the
// surface's ([`crate::PoleFactor`], found once on the net, not on each Bezier patch); no fold
// witness (at distance 0 the middle of `Q` is never below 0, so the pin never looks for one).

//! A certified test that a surface has no zero normal (the pin's `certify_regular` at
//! distance 0, which a loft whose ends turn or stretch must pass: `leave_regular`).
//!
//! **What is proved.** Over every Bezier patch of the surface (its knot spans) the reduced
//! normal `N'` (`P_u × P_v`, or `w P_u × P_v − w_v P_u × P − w_u P × P_v` for a rational
//! patch, `A_u × A_v = w N'`) does not vanish: every Bernstein coefficient of
//! `X'^2 = N' · N'`, less its running error bound, is above 0, and so is every coefficient of
//! `X'^4` past `gamma(8)` of itself. A patch not proved whole is quartered (its forms split,
//! not formed again), the quarter with the least middle first, until [`MAX_REGULARITY_PATCHES`]
//! patches have been examined; past that the answer is [`Regularity::NotCertified`].
//!
//! **Beside a pole.** On a smooth pole's band ([`crate::PoleFactor`]) `N'` vanishes on the
//! side, so the patch there is read from the factor: with `H = (P_x, P_y, λ Z)` the factor's
//! numerators in its frame (`R = H / W`), `W^3 m~ = λ N'_H + W (λ_v H_u x H + λ_u H x H_v)`,
//! `N'_H` the reduced normal of `H` with the weights `W`, and `X'^2 = M . M` for that `M`.
//! `λ > 0` inside the band and `W > 0`, so `M` vanishes nowhere exactly where `S_u x S_v`
//! does not inside the band and its limit on the side is not zero. The factor's numerators
//! carry [`crate::PoleFactor::residual`] in their bounds. A collapsed side that is not smooth
//! has no factor, and its patch is not certified, as before.
//!
//! **How.** Each patch's net is moved by the middle of its points' box first (`P − c w`, one
//! fused multiply-add per coefficient, `gamma(1)` of the moved net), so the forms' rounding
//! follows the patch's size, not its distance from the origin. The Bezier extraction's own
//! rounding is not counted, as the pin does not.
//!
//! | solidcore at the pin (`sheets.rs`) | here |
//! |---|---|
//! | `certify_regular(k, s, 0.0, None)`, `Regularity::{Regular, NotCertified}` | [`NurbsSurface::certify_regular`], [`Regularity`] |
//! | `RegularityForms::{new, certified, middle, quarters}` at `d = 0` | `Forms` |
//! | `own_frame`, `reduced_normal_bounded` | `own_frame`, `reduced_normal` |
//! | `MAX_REGULARITY_PATCHES` | [`MAX_REGULARITY_PATCHES`] |
//! | `detect_pole`, `RegularityForms::new_pole` at `d = 0` | [`NurbsSurface::pole_factors`], `Forms::new_pole` |

use scx_algo::bernstein::{Bernstein2, Bounded, Bounded3, Half, Poly3};
use scx_num::certified::gamma;
use scx_num::eft::fma;
use scx_num::extent2d::Extent2d;

use crate::{BernsteinForm, NurbsSurface, ParamAxis, PoleFactor, Result};

/// The most patches [`NurbsSurface::certify_regular`] examines.
pub const MAX_REGULARITY_PATCHES: usize = 20_000;

/// The answer of [`NurbsSurface::certify_regular`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Regularity {
    /// The normal vanishes nowhere on the surface.
    Regular,
    /// Not proved within [`MAX_REGULARITY_PATCHES`] patches, or a patch's forms are not
    /// finite.
    NotCertified,
}

/// `x > 0` (false for NaN).
fn positive(x: f64) -> bool {
    x > 0.0
}

/// The forms of one patch at distance 0: `x2 = X'^2` and `q0 = X'^4`.
struct Forms {
    q0: Bounded,
    x2: Bounded,
}

impl Forms {
    /// The forms of the patch with homogeneous numerators `p` and weight `w`.
    fn new(p: &[Bernstein2], w: Option<&Bernstein2>) -> Option<Self> {
        let (p, w) = own_frame(p, w)?;
        let n = reduced_normal(&p, w.as_ref())?;
        let x2 = n.dot(&n).ok()?;
        let q0 = x2.mul(&x2).ok()?;
        Some(Self { q0, x2 })
    }

    /// The forms of a patch on `pole`'s band from the factor's form over it, `M` for `N'`
    /// (module docs).
    fn new_pole(form: &BernsteinForm<3>, pole: &PoleFactor) -> Option<Self> {
        let [x, y, z] = form.coordinates() else {
            return None;
        };
        let bounded = |f: &Bernstein2| -> Option<Bounded> {
            let err = gamma(1) * f.max_abs_coefficient() + pole.residual() + f64::MIN_POSITIVE;
            err.is_finite().then(|| Bounded { f: f.clone(), err })
        };
        // `λ` over the patch: 0 on the side, 1 at the band's other end, `λ_c = g`.
        let high = pole.end() == pole.band().1;
        let (ends, g) = if high {
            (vec![1.0, 0.0], -1.0)
        } else {
            (vec![0.0, 1.0], 1.0)
        };
        let lam = match pole.across() {
            ParamAxis::U => Bernstein2::new(1, 0, ends),
            ParamAxis::V => Bernstein2::new(0, 1, ends),
        };
        let lam = Bounded::exact(lam.ok()?);
        let h = Poly3::new(bounded(x)?, bounded(y)?, bounded(z)?.mul(&lam).ok()?);
        let w = form.weight().cloned().map(Bounded::exact);
        let n = reduced_normal(&h, w.as_ref())?;
        let turn = match pole.across() {
            ParamAxis::V => h.deriv_u().cross(&h).ok()?,
            ParamAxis::U => h.cross(&h.deriv_v()).ok()?,
        };
        let turn = match &w {
            Some(w) => turn.mul_each(w).ok()?,
            None => turn,
        };
        let m = n.mul_each(&lam).ok()?.add(&turn.scale(g)).ok()?;
        let x2 = m.dot(&m).ok()?;
        let q0 = x2.mul(&x2).ok()?;
        Some(Self { q0, x2 })
    }

    /// `X'^2 > 0` and `X'^4 > 0` over the whole patch, from their coefficients.
    fn certified(&self) -> bool {
        if !(self.q0.is_finite() && self.x2.is_finite()) {
            return false;
        }
        if !positive(self.x2.f.min_coefficient() - self.x2.err) {
            return false;
        }
        let q0_min = self.q0.f.min_coefficient() - self.q0.err;
        q0_min > gamma(8) * q0_min.abs() + f64::MIN_POSITIVE
    }

    /// `X'^4` at the patch's middle.
    fn middle(&self) -> f64 {
        self.q0.f.eval(0.5, 0.5)
    }

    fn quarters(&self) -> [Self; 4] {
        let r = |u: Half, v: Half| Self {
            q0: self.q0.quarter(u, v),
            x2: self.x2.quarter(u, v),
        };
        [
            r(Half::Lower, Half::Lower),
            r(Half::Upper, Half::Lower),
            r(Half::Lower, Half::Upper),
            r(Half::Upper, Half::Upper),
        ]
    }
}

/// The patch moved by minus the middle of its points' box: `P − c w` (`P − c` polynomial),
/// each coefficient one fused multiply-add, bounded by `gamma(1)` of the moved net; the
/// weight exact. `None` for a weight that is not positive or a point that is not finite.
fn own_frame(p: &[Bernstein2], w: Option<&Bernstein2>) -> Option<(Bounded3, Option<Bounded>)> {
    let [px, py, pz] = p else {
        return None;
    };
    let ws: Vec<f64> = match w {
        Some(w) => w.coefficients().to_vec(),
        None => vec![1.0; px.coefficients().len()],
    };
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for (i, &wi) in ws.iter().enumerate() {
        if !positive(wi) || !wi.is_finite() {
            return None;
        }
        for (k, c) in [px, py, pz].into_iter().enumerate() {
            let x = c.coefficients().get(i).copied().unwrap_or(f64::NAN) / wi;
            if !x.is_finite() {
                return None;
            }
            if let (Some(l), Some(h)) = (lo.get_mut(k), hi.get_mut(k)) {
                *l = l.min(x);
                *h = h.max(x);
            }
        }
    }
    let moved = |c: &Bernstein2, k: usize| -> Option<Bounded> {
        let mid = match (lo.get(k), hi.get(k)) {
            (Some(&l), Some(&h)) => 0.5 * l + 0.5 * h,
            _ => 0.0,
        };
        let coefficients = c
            .coefficients()
            .iter()
            .zip(&ws)
            .map(|(&x, &wi)| fma(-mid, wi, x))
            .collect();
        let (du, dv) = c.degrees();
        let f = Bernstein2::new(du, dv, coefficients).ok()?;
        let size = f.max_abs_coefficient();
        let err = if size.is_finite() {
            gamma(1) * size + f64::MIN_POSITIVE
        } else {
            f64::INFINITY
        };
        Some(Bounded { f, err })
    };
    Some((
        Poly3::new(moved(px, 0)?, moved(py, 1)?, moved(pz, 2)?),
        w.cloned().map(Bounded::exact),
    ))
}

/// The reduced normal `N'` of the net `p` with weights `w`, with error bounds.
fn reduced_normal(p: &Bounded3, w: Option<&Bounded>) -> Option<Bounded3> {
    let (pu, pv) = (p.deriv_u(), p.deriv_v());
    let n = pu.cross(&pv).ok()?;
    match w {
        None => Some(n),
        Some(w) => {
            let a = n.mul_each(w).ok()?;
            let b = pu.cross(p).ok()?.mul_each(&w.deriv_v()).ok()?;
            let c = p.cross(&pv).ok()?.mul_each(&w.deriv_u()).ok()?;
            a.sub(&b).ok()?.sub(&c).ok()
        }
    }
}

impl NurbsSurface<3> {
    /// Whether the surface's normal vanishes nowhere (see the module): it neither folds to
    /// a cusp nor turns over. [`Regularity::NotCertified`] where that is not proved.
    ///
    /// # Errors
    ///
    /// Those of [`NurbsSurface::bernstein_over`].
    pub fn certify_regular(&self) -> Result<Regularity> {
        let spans = |axis| -> Vec<f64> {
            self.knot_vector(axis)
                .breakpoints()
                .map(|(k, _)| k)
                .collect()
        };
        let (us, vs) = (spans(ParamAxis::U), spans(ParamAxis::V));
        let poles = self.pole_factors();
        let mut stack: Vec<(f64, Forms)> = Vec::new();
        for u in us.windows(2) {
            for v in vs.windows(2) {
                let (&[u0, u1], &[v0, v1]) = (u, v) else {
                    continue;
                };
                let Some(b) = Extent2d::from_bounds(u0, v0, u1, v1) else {
                    continue;
                };
                if !(u0 < u1 && v0 < v1) {
                    continue;
                }
                let on_band = |p: &&PoleFactor| match p.across() {
                    ParamAxis::U => p.band() == (u0, u1),
                    ParamAxis::V => p.band() == (v0, v1),
                };
                let forms = if let Some(p) = poles.iter().find(on_band) {
                    Forms::new_pole(&p.factor().bernstein_over(&b)?, p)
                } else {
                    let form = self.bernstein_over(&b)?;
                    Forms::new(form.coordinates(), form.weight())
                };
                let Some(forms) = forms else {
                    return Ok(Regularity::NotCertified);
                };
                stack.push((forms.middle(), forms));
            }
        }
        let mut examined = 0usize;
        while let Some((_, forms)) = stack.pop() {
            examined += 1;
            if forms.certified() {
                continue;
            }
            if examined > MAX_REGULARITY_PATCHES {
                return Ok(Regularity::NotCertified);
            }
            let mut quarters: Vec<(f64, Forms)> = forms
                .quarters()
                .into_iter()
                .map(|q| (q.middle(), q))
                .collect();
            // The least middle first: a zero is met before the budget runs out along it.
            quarters.sort_by(|a, b| b.0.total_cmp(&a.0));
            stack.extend(quarters);
        }
        Ok(Regularity::Regular)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_nurbs::KnotVector;

    use crate::Net;

    /// A bilinear patch: the square `[0, 1]²` scaled by `a` along `x`.
    fn square(a: f64, z: [f64; 4]) -> NurbsSurface<3> {
        let k = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(
            2,
            2,
            vec![
                [0.0, 0.0, z[0]],
                [0.0, 1.0, z[1]],
                [a, 0.0, z[2]],
                [a, 1.0, z[3]],
            ],
        )
        .unwrap();
        NurbsSurface::new(k.clone(), k, net, None).unwrap()
    }

    #[test]
    fn a_flat_square_and_a_saddle_are_regular() {
        assert_eq!(
            square(1.0, [0.0; 4]).certify_regular().unwrap(),
            Regularity::Regular
        );
        assert_eq!(
            square(2.0, [0.0, 1.0, 1.0, 0.0]).certify_regular().unwrap(),
            Regularity::Regular
        );
    }

    /// A patch collapsed to a line (its `x` scale 0) has no normal anywhere.
    #[test]
    fn a_patch_with_no_normal_is_not_certified() {
        assert_eq!(
            square(0.0, [0.0; 4]).certify_regular().unwrap(),
            Regularity::NotCertified
        );
    }

    /// A bowtie (the corners `(1, 0)` and `(1, 1)` swapped) turns over along a line: its
    /// normal vanishes there and the budget runs out along it.
    #[test]
    fn a_patch_that_turns_over_is_not_certified() {
        let k = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(
            2,
            2,
            vec![
                [0.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [1.0, 1.0, 0.0],
                [1.0, 0.0, 0.0],
            ],
        )
        .unwrap();
        let s = NurbsSurface::new(k.clone(), k, net, None).unwrap();
        assert_eq!(s.certify_regular().unwrap(), Regularity::NotCertified);
    }

    /// The pin's smooth polar cap is regular up to its pole (its normal there is the limit),
    /// also turned over (`u` and `v` swapped, the pole across `u`); a cone's apex is not
    /// (the pin's `sharp_cone_pole_is_not_falsely_certified`).
    #[test]
    fn a_smooth_pole_is_regular_and_a_sharp_one_is_not() {
        use crate::pole_factor::tests::{cone, polar_cap, rational};
        let cap = polar_cap();
        assert_eq!(cap.certify_regular().unwrap(), Regularity::Regular);
        let (pts, ws) = (cap.points(), cap.weights().unwrap());
        let rows: Vec<Vec<([f64; 3], f64)>> = (0..3)
            .map(|j| {
                (0..3)
                    .map(|i| (*pts.get(i, j).unwrap(), *ws.get(i, j).unwrap()))
                    .collect()
            })
            .collect();
        let rows: Vec<&[([f64; 3], f64)]> = rows.iter().map(Vec::as_slice).collect();
        assert_eq!(
            rational(2, 2, &rows).certify_regular().unwrap(),
            Regularity::Regular
        );
        assert_eq!(cone().certify_regular().unwrap(), Regularity::NotCertified);
    }
}
