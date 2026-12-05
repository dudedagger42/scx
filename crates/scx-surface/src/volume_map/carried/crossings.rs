// Written for solidcorex. Apache-2.0.
//! Where a base curve crosses a knot plane of a lattice (the pin's classification of the
//! base curve against the volume's discontinuity planes, `volume_discontinuity_intervals`
//! under `SmCrvInVolume::GetKnots`): the parameters where one coordinate of the curve is
//! the knot.
//!
//! - A line: `o + t d = k`, one root.
//! - A circle or an ellipse: `o + A cos t + B sin t = k`, so `R cos(t - phi) = k - o` with
//!   `R = hypot(A, B)` and `phi = atan2(B, A)`: `t = phi +- acos((k - o) / R)`, and every turn
//!   of each in the span.
//! - A parabola: `o + a t^2 + b t = k`, a quadratic.
//! - A hyperbola's branch: `o + A cosh t + B sinh t = k`; with `x = e^t`,
//!   `(A + B) x^2 + 2 (o - k) x + (A - B) = 0`, a quadratic whose positive roots are the
//!   crossings.
//! - A NURBS curve: `sum N_i(t) w_i (x_i - k) = 0` (the weights are positive), a B-spline
//!   function cut into its Bézier pieces over the span, the roots of each by
//!   [`bernstein_roots`].
//!
//! A stretch whose coordinate stays within `tol` of the knot lies in the plane, as the pin's
//! classification makes it an interval of its own and adds its ends: a line or a conic in
//! the plane over the whole span adds no break (its ends are the span's), and a NURBS
//! Bézier piece in it adds its two ends, where the curve leaves the plane (a polynomial
//! piece is in the plane throughout or meets it at isolated points). A NURBS piece whose
//! roots [`bernstein_roots`] cannot isolate (a touch it cannot resolve, a root of even
//! multiplicity) is refused ([`Undecided`]), as is a curve kind not listed.

use std::cmp::Ordering;

use scx_algo::bernstein::{RootLimits, bernstein_roots};
use scx_algo::polynomial::solve_quadratic;
use scx_curve::Curve;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::Vec3;
use scx_nurbs::NurbsCurve;

use super::super::VolumeAxis;

/// The crossings are not decided (see the module docs).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct Undecided;

/// The parameters in `(ta, tb)` where `curve`'s coordinate `axis` is `knot` or where it
/// leaves the plane there, in increasing order; `tol` is the distance within which the curve
/// is taken to lie in the plane.
pub(super) fn crossings(
    curve: &Curve,
    axis: VolumeAxis,
    knot: f64,
    (ta, tb): (f64, f64),
    tol: f64,
) -> Result<Vec<f64>, Undecided> {
    let pick = |v: Vec3| match axis {
        VolumeAxis::U => v.x,
        VolumeAxis::V => v.y,
        VolumeAxis::W => v.z,
    };
    let mut out = match curve {
        Curve::Line(l) => {
            let (o, d) = (pick(l.origin().to_vec()), pick(l.direction()));
            if in_plane(d.abs() * (tb - ta), o - knot, tol) {
                return Ok(Vec::new());
            }
            vec![(knot - o) / d]
        }
        Curve::Circle(c) => {
            let r = c.radius().mm();
            trig(
                c.frame(),
                r,
                r * c.sense().sign(),
                pick,
                knot,
                (ta, tb),
                tol,
            )
        }
        Curve::Ellipse(e) => trig(
            e.frame(),
            e.semi_x().mm(),
            e.semi_y().mm() * e.sense().sign(),
            pick,
            knot,
            (ta, tb),
            tol,
        ),
        Curve::Parabola(p) => {
            let f = p.focal().mm();
            let (o, x, y) = parts(p.frame(), pick);
            let (a, b) = (f * x, 2.0 * f * p.sense().sign() * y);
            let m = ta.abs().max(tb.abs());
            let reach = a.abs() * m * m + b.abs() * (tb - ta);
            if in_plane(reach, o - knot, tol) {
                return Ok(Vec::new());
            }
            quadratic([o - knot, b, a])
        }
        Curve::Hyperbola(h) => {
            let (o, x, y) = parts(h.frame(), pick);
            let (a, b) = (h.semi_x().mm() * x, h.semi_y().mm() * h.sense().sign() * y);
            if in_plane(a.abs().max(b.abs()), o - knot, tol) {
                return Ok(Vec::new());
            }
            quadratic([a - b, 2.0 * (o - knot), a + b])
                .into_iter()
                .filter(|&x| x > 0.0)
                .map(fmath::ln)
                .collect()
        }
        Curve::Nurbs(n) => nurbs(n, pick, knot, (ta, tb), tol)?,
        _ => return Err(Undecided),
    };
    out.retain(|&t| ta < t && t < tb);
    out.sort_by(f64::total_cmp);
    out.dedup();
    Ok(out)
}

/// Whether the coordinate, `off` from the knot and moving by at most `reach` over the
/// span, stays within `tol` of it: the curve lies in the plane.
fn in_plane(reach: f64, off: f64, tol: f64) -> bool {
    reach <= tol && off.abs() <= tol
}

/// A frame's origin and axes along the chosen coordinate.
fn parts(f: &Frame, pick: impl Fn(Vec3) -> f64) -> (f64, f64, f64) {
    (
        pick(f.origin().to_vec()),
        pick(f.x().as_vec()),
        pick(f.y().as_vec()),
    )
}

/// The real roots of `c[2] x^2 + c[1] x + c[0]`.
fn quadratic(c: [f64; 3]) -> Vec<f64> {
    solve_quadratic(&c, f64::MIN_POSITIVE).to_vec()
}

/// The crossings of `o + a cos t + b sin t` (a circle's or an ellipse's coordinate).
fn trig(
    f: &Frame,
    a: f64,
    b: f64,
    pick: impl Fn(Vec3) -> f64,
    knot: f64,
    (ta, tb): (f64, f64),
    tol: f64,
) -> Vec<f64> {
    let (o, x, y) = parts(f, pick);
    let (a, b) = (a * x, b * y);
    let r = fmath::hypot(a, b);
    let c = (knot - o) / r;
    // a NaN `c` (no radius along the axis) has no crossing either
    let beyond = matches!(c.abs().partial_cmp(&1.0), None | Some(Ordering::Greater));
    if in_plane(r, o - knot, tol) || beyond {
        return Vec::new();
    }
    let (phi, half) = (fmath::atan2(b, a), fmath::acos(c));
    let turn = std::f64::consts::TAU;
    let mut out = Vec::new();
    for t0 in [phi - half, phi + half] {
        // the first turn of t0 at or past ta, then every turn up to tb
        let mut t = t0 + turn * ((ta - t0) / turn).ceil();
        while t < tb {
            out.push(t);
            t += turn;
        }
    }
    out
}

/// The crossings of a NURBS curve's coordinate over its Bézier pieces in the span.
fn nurbs(
    n: &NurbsCurve<3>,
    pick: impl Fn(Vec3) -> f64,
    knot: f64,
    (ta, tb): (f64, f64),
    tol: f64,
) -> Result<Vec<f64>, Undecided> {
    let p = n.degree();
    let weights = n.weights();
    let mut wmax = 1.0_f64;
    let mut g: Vec<[f64; 1]> = Vec::with_capacity(n.points().len());
    for (i, q) in n.points().iter().enumerate() {
        let w = weights.and_then(|w| w.get(i).copied()).unwrap_or(1.0);
        wmax = wmax.max(w);
        let [x, y, z] = *q;
        g.push([w * (pick(Vec3::new(x, y, z)) - knot)]);
    }
    let mut g = NurbsCurve::new(n.knot_vector().clone(), g, None).map_err(|_| Undecided)?;
    let mut cuts = vec![ta];
    cuts.extend(
        n.knot_vector()
            .breakpoints()
            .map(|(t, _)| t)
            .filter(|&t| ta < t && t < tb),
    );
    cuts.push(tb);
    for &u in &cuts {
        let m = g.knot_vector().multiplicity(u);
        if m < p {
            g = g.insert_knot(u, p - m).map_err(|_| Undecided)?;
        }
    }
    let mut out: Vec<f64> = Vec::new();
    for pair in cuts.windows(2) {
        let [a, b] = *pair else {
            return Err(Undecided);
        };
        let s = g.knots().partition_point(|&k| k <= a);
        let c: Vec<f64> = s
            .checked_sub(p + 1)
            .and_then(|from| g.points().get(from..s))
            .ok_or(Undecided)?
            .iter()
            .map(|[x]| *x)
            .collect();
        let places = if c.iter().all(|x| x.abs() <= tol * wmax) {
            // the piece lies in the plane: it leaves it at its ends
            vec![a, b]
        } else {
            let roots = bernstein_roots(&c, a, b, RootLimits::DEFAULT);
            if !roots.isolated {
                return Err(Undecided);
            }
            roots.places
        };
        for t in places {
            if out.last() != Some(&t) {
                out.push(t);
            }
        }
    }
    Ok(out)
}
