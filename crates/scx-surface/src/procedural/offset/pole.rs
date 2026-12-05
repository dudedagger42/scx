// Written for solidcorex. Apache-2.0.
//! The offset's fold check up to a pole of a NURBS base (PF971; the pin's
//! `ErrorForms::new_pole` and `RegularityForms::new_pole`, `offset/construction/sheets.rs`).
//!
//! The base's factor beside a smooth pole is the surface's own
//! ([`scx_nurbs_surface::PoleFactor`]): `B = A + λ R` on the band, `B_u x B_v = λ m~`, and
//! the offset's normal there is `m~ / |m~|` ([`super::Def`]). A pole that is not smooth has no
//! factor, and the offset is refused there as before ([`super::ProceduralError::NoNormal`]).
//!
//! With `a` the parameter along the side and `c` across it, `E F G` and `L' M' N'` (module
//! docs of [`super`]) of `B` carry powers of `λ`: `B_aa = λ R_aa`, `B_ac = λ R_ac + g R_a`,
//! `B_cc = λ R_cc + 2 g R_c`, `R_a . m~ = 0`, so
//!
//! ```text
//! E N' - 2 F M' + G L' = λ^3 (|R_a|^2 (λ R_cc + 2 g R_c) . m~
//!                             - 2 R_a . (λ R_c + g R) R_ac . m~ + |λ R_c + g R|^2 k),
//! L' N' - M'^2 = λ^4 (k (λ R_cc + 2 g R_c) . m~ - (R_ac . m~)^2),
//! ```
//!
//! with `k = R_aa . m~ / λ = [R_aa, R_a, R_c] + g [R_aa, R_a, R] / λ`. On a smooth pole the
//! fan is flat, `[R_aa, R_a, R]` vanishes on the side, and in the frame it is `λ` times
//! `det(e1, e2, n) (Z_aa P_a x P - Z_a P_aa x P + Z P_aa x P_a)` (`x` the plane's cross
//! product). So `Phi = λ^4 Phi~`, `Psi = λ^3 Psi~` with `Phi~`, `Psi~` the forms with `W~ = |m~|`
//! and the brackets above, both enclosed up to the side ([`shape`]). `λ > 0` inside the
//! band, so their signs are `Phi`'s and `Psi`'s.

use scx_num::trig::Trig;
use scx_nurbs_surface::{ParamAxis, PoleFactor};

use super::{Shape, cross, dot};

/// The fold check's quantities divided by their powers of `λ` (module docs), from the
/// factor's `(P_x, P_y, Z)` and its partials `[r, r_u, r_v, r_uu, r_uv, r_vv]` and `λ`.
pub(super) fn shape<T: Trig>(pole: &PoleFactor, j: [[T; 3]; 6], l: T, d: f64) -> Shape<T> {
    let [r, ru, rv, ruu, ruv, rvv] = j;
    let (ra, rc, raa, rac, rcc, sigma) = match pole.across() {
        ParamAxis::V => (ru, rv, ruu, ruv, rvv, 1.0),
        ParamAxis::U => (rv, ru, rvv, ruv, ruu, -1.0),
    };
    let g = T::lift(pole.slope());
    let two = T::lift(2.0);
    let lifted = |[x, y, z]: [T; 3], below: T| pole.world([x, y, l * z + below]);
    let zero = T::lift(0.0);
    let [r2, ra2, rc2] = [r[2], ra[2], rc[2]];
    let big = lifted(r, zero);
    let ba = lifted(ra, zero);
    let bc = lifted(rc, g * r2);
    let baa = lifted(raa, zero);
    let bac = lifted(rac, g * ra2);
    let bcc = lifted(rcc, two * g * rc2);
    let combine = |a: T, x: [T; 3], b: T, y: [T; 3]| {
        let [x0, x1, x2] = x;
        let [y0, y1, y2] = y;
        [a * x0 + b * y0, a * x1 + b * y1, a * x2 + b * y2]
    };
    let m = combine(l, cross(ba, bc), g, cross(ba, big));
    let w2 = dot(m, m);
    let flat = |[a0, a1, _]: [T; 3], [b0, b1, _]: [T; 3]| a0 * b1 - a1 * b0;
    let [e1, e2, n] = pole.frame().map(|e| e.map(T::lift));
    let det = dot(e1, cross(e2, n));
    let fan = raa[2] * flat(ra, r) - ra2 * flat(raa, r) + r2 * flat(raa, ra);
    let k = dot(baa, cross(ba, bc)) + g * det * fan;
    // `B_c` and `B_cc` over `λ^0` and `λ^1`.
    let along_c = combine(l, bc, g, big);
    let ncc = dot(combine(l, bcc, two * g, bc), m);
    let mac = dot(bac, m);
    let mean = T::lift(sigma)
        * (dot(ba, ba) * ncc - two * dot(ba, along_c) * mac + dot(along_c, along_c) * k);
    let gauss = k * ncc - mac.sqr();
    let w = w2.sqrt();
    let d = T::lift(d);
    Shape {
        w2,
        phi: w2.sqr() - d * w * mean + d.sqr() * gauss,
        psi: w2 * w - d * mean / two,
        mean,
        gauss,
    }
}
