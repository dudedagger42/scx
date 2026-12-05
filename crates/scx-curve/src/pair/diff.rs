// Written for solidcorex. Apache-2.0.

//! The equations of [`Curve::pair_zeros`](crate::Curve::pair_zeros) written once over
//! enclosed derivatives in the two parameters `s` and `t`: to first order ([`Dual`], the
//! Jacobian the Krawczyk test needs) or to second ([`Dual2`], the curvature of a stretch's
//! other equation along it).

use scx_num::interval::Ivl;
use scx_num::jet::CurveJet;
use scx_num::vector3d::Point3;

use super::{PairEquations, Seen, dot, ivl3, pt, square_pair, vc};

/// A value with enclosed derivatives in `s` and `t`.
pub(super) trait Diff: Copy {
    /// A quantity of the first curve: its value and its first and second derivatives by `s`.
    fn of_s(x: [Ivl; 3]) -> Self;
    /// A quantity of the second curve, by `t`.
    fn of_t(x: [Ivl; 3]) -> Self;
    fn add(self, o: Self) -> Self;
    fn sub(self, o: Self) -> Self;
    fn mul(self, o: Self) -> Self;
    fn scale(self, c: Ivl) -> Self;
    /// The value less a constant.
    fn less(self, c: Ivl) -> Self;
}

/// A value and its first derivatives in `s` and `t`, enclosed.
#[derive(Clone, Copy, Debug)]
pub(super) struct Dual {
    pub(super) v: Ivl,
    pub(super) s: Ivl,
    pub(super) t: Ivl,
}

impl Diff for Dual {
    fn of_s([v, s, _]: [Ivl; 3]) -> Self {
        Self {
            v,
            s,
            t: Ivl::from(0.0),
        }
    }

    fn of_t([v, t, _]: [Ivl; 3]) -> Self {
        Self {
            v,
            s: Ivl::from(0.0),
            t,
        }
    }

    fn add(self, o: Self) -> Self {
        Self {
            v: self.v.add_ulp(o.v),
            s: self.s.add_ulp(o.s),
            t: self.t.add_ulp(o.t),
        }
    }

    fn sub(self, o: Self) -> Self {
        Self {
            v: self.v.sub_ulp(o.v),
            s: self.s.sub_ulp(o.s),
            t: self.t.sub_ulp(o.t),
        }
    }

    fn mul(self, o: Self) -> Self {
        Self {
            v: self.v.mul_ulp(o.v),
            s: self.s.mul_ulp(o.v).add_ulp(self.v.mul_ulp(o.s)),
            t: self.t.mul_ulp(o.v).add_ulp(self.v.mul_ulp(o.t)),
        }
    }

    fn scale(self, c: Ivl) -> Self {
        Self {
            v: self.v.mul_ulp(c),
            s: self.s.mul_ulp(c),
            t: self.t.mul_ulp(c),
        }
    }

    fn less(self, c: Ivl) -> Self {
        Self {
            v: self.v.sub_ulp(c),
            ..self
        }
    }
}

/// A value and its first and second derivatives in `s` and `t`, enclosed.
#[derive(Clone, Copy, Debug)]
pub(super) struct Dual2 {
    pub(super) d: Dual,
    pub(super) ss: Ivl,
    pub(super) st: Ivl,
    pub(super) tt: Ivl,
}

impl Diff for Dual2 {
    fn of_s(x: [Ivl; 3]) -> Self {
        let zero = Ivl::from(0.0);
        Self {
            d: Dual::of_s(x),
            ss: x[2],
            st: zero,
            tt: zero,
        }
    }

    fn of_t(x: [Ivl; 3]) -> Self {
        let zero = Ivl::from(0.0);
        Self {
            d: Dual::of_t(x),
            ss: zero,
            st: zero,
            tt: x[2],
        }
    }

    fn add(self, o: Self) -> Self {
        Self {
            d: self.d.add(o.d),
            ss: self.ss.add_ulp(o.ss),
            st: self.st.add_ulp(o.st),
            tt: self.tt.add_ulp(o.tt),
        }
    }

    fn sub(self, o: Self) -> Self {
        Self {
            d: self.d.sub(o.d),
            ss: self.ss.sub_ulp(o.ss),
            st: self.st.sub_ulp(o.st),
            tt: self.tt.sub_ulp(o.tt),
        }
    }

    fn mul(self, o: Self) -> Self {
        let (a, b) = (self.d, o.d);
        // (ab)'' = a''b + 2a'b' + ab''
        let second = |a2: Ivl, b2: Ivl, a1x: Ivl, b1y: Ivl, a1y: Ivl, b1x: Ivl| {
            a2.mul_ulp(b.v)
                .add_ulp(a1x.mul_ulp(b1y))
                .add_ulp(a1y.mul_ulp(b1x))
                .add_ulp(a.v.mul_ulp(b2))
        };
        Self {
            d: a.mul(b),
            ss: second(self.ss, o.ss, a.s, b.s, a.s, b.s),
            st: second(self.st, o.st, a.s, b.t, a.t, b.s),
            tt: second(self.tt, o.tt, a.t, b.t, a.t, b.t),
        }
    }

    fn scale(self, c: Ivl) -> Self {
        Self {
            d: self.d.scale(c),
            ss: self.ss.mul_ulp(c),
            st: self.st.mul_ulp(c),
            tt: self.tt.mul_ulp(c),
        }
    }

    fn less(self, c: Ivl) -> Self {
        Self {
            d: self.d.less(c),
            ..self
        }
    }
}

fn ddot<D: Diff>(a: [D; 3], b: [D; 3]) -> D {
    a[0].mul(b[0]).add(a[1].mul(b[1])).add(a[2].mul(b[2]))
}

/// `a × n` for a fixed `n`.
pub(super) fn dcross<D: Diff>(a: [D; 3], n: [Ivl; 3]) -> [D; 3] {
    [
        a[1].scale(n[2]).sub(a[2].scale(n[1])),
        a[2].scale(n[0]).sub(a[0].scale(n[2])),
        a[0].scale(n[1]).sub(a[1].scale(n[0])),
    ]
}

/// `|n|² a − (a·n) n` for a fixed `n`: `n × a × n`, the shadow of `a` along `n` scaled by
/// `|n|²` (the pin's projection).
fn dshadow<D: Diff>(a: [D; 3], n: [Ivl; 3]) -> [D; 3] {
    let nn = dot(n, n);
    let along = a[0].scale(n[0]).add(a[1].scale(n[1])).add(a[2].scale(n[2]));
    [
        a[0].scale(nn).sub(along.scale(n[0])),
        a[1].scale(nn).sub(along.scale(n[1])),
        a[2].scale(nn).sub(along.scale(n[2])),
    ]
}

/// A curve's point and its first three derivatives (the third nought where only the first
/// order is wanted), each as three coordinates.
pub(super) type Derivs = [[Ivl; 3]; 4];

/// The derivatives of a jet of order 2, the third nought.
pub(super) fn derivs2(j: &CurveJet<2, Ivl>) -> Derivs {
    let zero = Ivl::from(0.0);
    [pt(j.point), vc(j.d[0]), vc(j.d[1]), [zero; 3]]
}

/// The derivatives of a jet of order 3.
pub(super) fn derivs3(j: &CurveJet<3, Ivl>) -> Derivs {
    [pt(j.point), vc(j.d[0]), vc(j.d[1]), vc(j.d[2])]
}

/// The `k`th derivative of a curve less `less` (the point when `k` is 0, the first
/// derivative when 1), with its next two, as a quantity of `s` (`by_s`) or of `t`.
pub(super) fn lift<D: Diff>(x: &Derivs, k: usize, by_s: bool, less: [Ivl; 3]) -> [D; 3] {
    std::array::from_fn(|i| {
        let at = |j: usize| x.get(k + j).and_then(|v| v.get(i)).copied();
        let zero = Ivl::from(0.0);
        let c = [
            at(0)
                .unwrap_or(zero)
                .sub_ulp(less.get(i).copied().unwrap_or(zero)),
            at(1).unwrap_or(zero),
            at(2).unwrap_or(zero),
        ];
        if by_s { D::of_s(c) } else { D::of_t(c) }
    })
}

/// `v·c` for a fixed `c`.
fn along<D: Diff>(v: [D; 3], c: [Ivl; 3]) -> D {
    let [v0, v1, v2] = v;
    let [c0, c1, c2] = c;
    v0.scale(c0).add(v1.scale(c1)).add(v2.scale(c2))
}

/// The two equations of `equations` at the curves' derivatives `a` (in `s`) and `b` (in
/// `t`): `W = A − B` the gap.
pub(super) fn equations<D: Diff>(equations: PairEquations, a: &Derivs, b: &Derivs) -> [D; 2] {
    let zero3 = [Ivl::from(0.0); 3];
    let pa = lift::<D>(a, 0, true, zero3);
    let a1 = lift::<D>(a, 1, true, zero3);
    let pb = lift::<D>(b, 0, false, zero3);
    let b1 = lift::<D>(b, 1, false, zero3);
    let w = [pa[0].sub(pb[0]), pa[1].sub(pb[1]), pa[2].sub(pb[2])];
    match equations {
        PairEquations::Normal(Seen::Whole) => [ddot(w, a1), ddot(w, b1)],
        PairEquations::Normal(Seen::Along(v)) => {
            let sw = dshadow(w, ivl3(v));
            [ddot(sw, a1), ddot(sw, b1)]
        }
        PairEquations::AtDistance(d) => {
            let dd = Ivl::from(d).mul_ulp(Ivl::from(d));
            [ddot(w, b1), ddot(w, w).less(dd)]
        }
        PairEquations::Directed { normal, along } => {
            let n = ivl3(normal);
            let v = ivl3(along.cross(normal));
            let wv = w[0].scale(v[0]).add(w[1].scale(v[1])).add(w[2].scale(v[2]));
            [ddot(dcross(a1, n), b1), wv]
        }
        PairEquations::Tangent { view } => {
            let n = ivl3(view);
            [ddot(dcross(a1, n), w), ddot(dcross(b1, n), w)]
        }
        PairEquations::Pivot { view, pivot } => {
            let (n, c) = (ivl3(view), ivl3(pivot - Point3::ORIGIN));
            let ra = lift::<D>(a, 0, true, c);
            let rb = lift::<D>(b, 0, false, c);
            let (na, nb) = (dcross(ra, n), dcross(rb, n));
            let (ta, tb) = (dcross(a1, n), dcross(b1, n));
            // σ = (R × X′)·N = (X′ × N)·R; κ = (R × N)·(X′ × N).
            let (sa, sb) = (ddot(ta, ra), ddot(tb, rb));
            let (ka, kb) = (ddot(na, ta), ddot(nb, tb));
            [ddot(na, na).sub(ddot(nb, nb)), sa.mul(kb).sub(sb.mul(ka))]
        }
        PairEquations::Crossing { view } => {
            let (u, v) = square_pair(view);
            [along(w, ivl3(u)), along(w, ivl3(v))]
        }
        PairEquations::Sighted { eye, normal } => {
            let (u, v) = square_pair(normal);
            let e = ivl3(eye - Point3::ORIGIN);
            let ra = lift::<D>(a, 0, true, e);
            let rb = lift::<D>(b, 0, false, e);
            // (R_A × R_B)·U = (R_B × U)·R_A
            [ddot(dcross(rb, ivl3(u)), ra), ddot(dcross(rb, ivl3(v)), ra)]
        }
        PairEquations::Turned { point, axis } => {
            let (n, c) = (ivl3(axis), ivl3(point - Point3::ORIGIN));
            let (na, nb) = (
                dcross(lift::<D>(a, 0, true, c), n),
                dcross(lift::<D>(b, 0, false, c), n),
            );
            [along(w, n), ddot(na, na).sub(ddot(nb, nb))]
        }
    }
}
