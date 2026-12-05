// Written for solidcorex. Apache-2.0.
//! Whether a curve comes near another in one run at most (research 88, curve port slice
//! 19): the pin's WR-647 certificates that a contact of two curves is their only one, for
//! the places [`Curve::proved_places`] cannot settle (a touch, a crossing at a small angle).
//!
//! A function of the other curve's parameter that every point near this curve keeps small
//! proves it: where the function is strictly monotone over the range, or strictly convex,
//! the parameters at which it is within any bound form one interval, so the points within
//! any distance of this curve do too.
//!
//! - **A conic.** A point within `d` of an ellipse with semi-axes `a`, `b` about `c` (axes
//!   `X`, `Y`) has `|G| ≤ 2ρ + ρ²`, `ρ = d / min(a, b)`, where `G(x) = ((x − c)·X / a)² +
//!   ((x − c)·Y / b)² − 1` (the cylinder through the ellipse). The other curve meets it in one
//!   run where `G` along it is strictly monotone.
//! - **A line.** A point within `d` of the line through `q` has `|g| ≤ d`, where `g(u) = n·(x(u)
//!   − q)` for a unit `n` square to the line. The other curve meets it in one run where `g`
//!   is strictly convex or concave along it; `n` is taken along the part of its second
//!   derivative across the line at the middle of the range, where a touch bends away.
//!
//! The slope or the second derivative is enclosed over the range, cut into 1, 2, 4, … equal
//! pieces up to [`MAX_SLOPE_PIECES`], and must keep one strict sign over all of them.
//!
//! | pin (`curve/curve/p8.rs`) | here |
//! |---|---|
//! | `curves_meet_at_most_once`'s cone test and `subdivision_parts` | [`Curve::proved_places`]: the tangent cones of the pieces left part |
//! | `conic_parts` (an ellipse, or its parallel projection, against a B-spline): the Bezier coefficients of `w² G` along the other strictly increase or decrease in turn | a circle or ellipse against any curve: `G`'s slope along it enclosed |
//! | `touch_is_alone` (a line or degree 1 span against a B-spline or Hermite cubic): `g`'s second derivative coefficients at least `κ > 0` | a line (or a curve that is one) against any curve: `g''` enclosed |
//! | `touch_is_alone`'s run within the meeting zero no longer than the tolerance | not needed: [`Curve::meetings`] gives a place's contact as one point, and an overlap shorter than a place is one point |
//! | `StretchSpline`, the rounding sums | interval enclosures of the derivatives (`Curve::enclose_derivs_over`) |

use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};

use crate::Curve;

/// The most pieces a range is cut into (the pin's `MAX_SLOPE_PIECES`, bounded work).
const MAX_SLOPE_PIECES: u32 = 64;

impl Curve {
    /// Whether the points of `other` over `other_over` within any one distance of this curve
    /// are proved to lie in one run of `other`'s parameter (module docs): this curve a circle
    /// or an ellipse along whose quadratic `other` moves monotonically, or a line from which
    /// `other` bends away all along. `false` proves nothing.
    #[must_use]
    pub fn one_run(&self, other: &Self, other_over: Extent1d) -> bool {
        let (a, b) = (other_over.min(), other_over.max());
        if !(a.is_finite() && b.is_finite() && a < b) {
            return false;
        }
        let sign = |f: &dyn Fn(Ivl) -> Option<Ivl>| one_sign(a, b, f);
        if let Some(line) = self.as_line() {
            let mid = other.jet::<2>(a + (b - a) / 2.0, scx_nurbs::Approach::Above);
            let d = line.direction();
            let [_, bend] = mid.d;
            let across = bend - d * (bend.dot(d) / d.dot(d));
            let n = across * (1.0 / across.length());
            if !(n.is_finite() && n.length() > 0.0) {
                return false;
            }
            return sign(&|t| {
                let [_, x2] = other.enclose_derivs_over::<2>(t).d;
                Some(dot(x2, n))
            });
        }
        let (centre, x, y, sx, sy) = match self {
            Self::Circle(c) => {
                let r = c.radius().mm();
                (c.frame().origin(), *c.frame().x(), *c.frame().y(), r, r)
            }
            Self::Ellipse(e) => (
                e.frame().origin(),
                *e.frame().x(),
                *e.frame().y(),
                e.semi_x().mm(),
                e.semi_y().mm(),
            ),
            _ => return false,
        };
        if !(sx > 0.0 && sy > 0.0) {
            return false;
        }
        // G' = 2 ((x − c)·X (x′·X) / a² + (x − c)·Y (x′·Y) / b²), the 2 left out
        sign(&|t| {
            let j = other.enclose_derivs_over::<1>(t);
            let r = less(j.point, centre);
            let [v] = j.d;
            let part = |axis: Vec3, s: f64| {
                let s2 = Ivl::from(s).mul_ulp(Ivl::from(s));
                dot(r, axis).mul_ulp(dot(v, axis)).div_ulp(s2)
            };
            Some(part(x, sx).add_ulp(part(y, sy)))
        })
    }
}

/// Whether `f` over `[a, b]`, cut into 1, 2, 4, … equal pieces, is enclosed away from 0 with
/// one sign over every piece.
fn one_sign(a: f64, b: f64, f: &dyn Fn(Ivl) -> Option<Ivl>) -> bool {
    let mut m = 1;
    while m <= MAX_SLOPE_PIECES {
        let mut side = 0.0_f64;
        let mut held = true;
        for i in 0..m {
            let at = |k: u32| {
                if k == m {
                    b
                } else {
                    a + (b - a) * f64::from(k) / f64::from(m)
                }
            };
            let Some(v) = f(Ivl::new(at(i), at(i + 1))) else {
                return false;
            };
            let s = if v.lo > 0.0 {
                1.0
            } else if v.hi < 0.0 {
                -1.0
            } else {
                held = false;
                break;
            };
            if side != 0.0 && s != side {
                // a strict sign change: no finer cut joins the two
                return false;
            }
            side = s;
        }
        if held {
            return true;
        }
        m *= 2;
    }
    false
}

/// `v·n`, enclosed.
fn dot(v: Vec3<Ivl>, n: Vec3) -> Ivl {
    v.x.mul_ulp(Ivl::from(n.x))
        .add_ulp(v.y.mul_ulp(Ivl::from(n.y)))
        .add_ulp(v.z.mul_ulp(Ivl::from(n.z)))
}

/// `p − c`, enclosed.
fn less(p: Point3<Ivl>, c: Point3) -> Vec3<Ivl> {
    Vec3::new(
        p.x.sub_ulp(Ivl::from(c.x)),
        p.y.sub_ulp(Ivl::from(c.y)),
        p.z.sub_ulp(Ivl::from(c.z)),
    )
}
