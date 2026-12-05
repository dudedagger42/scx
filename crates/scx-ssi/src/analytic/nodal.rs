// Written for solidcorex. Apache-2.0.
//! Two quadrics tangent at one point where both are smooth meet in a nodal quartic: the
//! curve crosses itself there (research 73 §4.6), and projecting it from the node makes it
//! rational (`CO6b`, research 74 §82). This module answers the classes the kernel's
//! models build, the last (`PF895`) a torus's section, whose node is the same:
//!
//! - **a sphere and a cylinder** whose axis stands `R - r` from the centre (`R` the
//!   sphere's radius, `r < R` the cylinder's): the cylinder's wall passes through the
//!   centre's far side at `p = c + R u` (`u` the unit vector from the centre towards the
//!   axis), the surfaces are tangent there, and Viviani's curve is the case `R = 2r`;
//! - **two cylinders with square axes** a distance `R - r` apart (`r < R`): the smaller
//!   lies inside the larger and touches it at `p`, where the common perpendicular leaves
//!   the larger's axis towards the smaller's (the tangent tee);
//! - **a ring torus and a plane** touching its inner equator (radii `R > r`, the plane along
//!   the axis and `R - r` from it): a spiric section with a node at the touch point, a figure
//!   of eight (Bernoulli's lemniscate at `R = 2r`). A round of `r` about an arc whose wall
//!   runs on smoothly into a flat one meets that flat wall so.
//!
//! **The closed form.** With `Q_a`, `Q_b` the two quadrics, tangent at `p` with
//! `grad Q_a(p) = k grad Q_b(p)`, the pencil member `K = Q_a - k Q_b` is singular at `p`:
//! `K(p + l v) = l^2 K_2(v)`, a cone with its apex at the node. Every point of the curve is
//! `p + l v` with `K_2(v) = 0` and `l = -(grad Q_b(p) . v) / B_2(v)` from `Q_b`
//! (Levin's pencil method; the projection from a singular point, Wang, Goldman and Tu 2002;
//! Dupont, Lazard, Lazard and Petitjean 2008 classify these as the nodal quartics). Each
//! class's cone is circular or elliptic, parametrised by an angle `phi`, so the curve is a
//! trigonometric polynomial of degree two in `phi` over another (the homogeneous form
//! below), passing through `p` where `l = 0`, at two opposite angles:
//!
//! - sphere and cylinder, `d = R - r`, `y = z x u`: `x(phi) = p - 2 r cos(phi) (cos(phi) u +
//!   sin(phi) y + sqrt(d / r) z)`, weight one;
//! - square cylinders, the larger's axis `a`, the smaller's `b`, `n` from the larger's axis
//!   to the smaller's, `e = R - r`, `D(phi) = e sin^2 + R cos^2`: `x(phi) = p - (2 r
//!   sqrt(R e) sin(phi) cos(phi) a + 2 R sqrt(r e) cos(phi) b + 2 R r cos^2(phi) n) / D(phi)`;
//! - torus and plane, `d = R - r`, `n` the plane's normal, `z` the axis, `x = z x n`, `D(phi) =
//!   d cos^2 + R sin^2`: `x(phi) = p + (2 d sqrt(R r) cos(phi) x + 2 r sqrt(R d) sin(phi)
//!   cos(phi) z) / D(phi)`. With `u` and `v` the offsets from `p` along `x` and `z`, the torus's
//!   equation on the plane is `(u^2 + v^2)^2 = 4 R (r u^2 - d v^2)`, which it satisfies.
//!
//! The node is at `phi = +- pi/2`; each of the two lobes between visits to it is one closed
//! piece of the curve, from the node back to it. With `t = tan(psi/2)`, `psi` the lobe's
//! angle in `[-pi/2, pi/2]`, a lobe is a rational quartic in `t` on `[-1, 1]`; its two
//! Bezier pieces on `[-1, 0]` and `[0, 1]` have positive weights (the whole interval's do
//! not: they vanish at its interior control points), so a lobe is one NURBS of degree four
//! with nine control points.
//!
//! **Certified, not toleranced.** The class is decided exactly on the input doubles
//! ([`Expansion`]): the axis's squared distance from the centre (or between the axes) equals
//! `(R - r)^2`, and two cylinders' axes are square. An input off the class by any rounding
//! falls through to the next closed form or the general path, which traces it, but for the
//! torus's near planes (below). The control
//! points are computed in interval arithmetic ([`Ivl`]); their widths bound how far the
//! rounded curve can stand from the exact one (a rational curve with positive weights is a
//! convex combination of its control points), and a bound past a sixteenth of the tolerance
//! is [`Closed::General`].
//!
//! **A plane near the inner equator.** The general path refuses a crossing node, and the
//! round above never touches its plane to the bit (its radii are sums). Off the touch by a
//! `gap` the section near the node is `v^2 / 2r - u^2 / 2d = gap`, two branches that pass the
//! node at `sqrt(2 r gap - gap^2)` or `sqrt(2 d gap - gap^2)`, whichever side the plane is
//! on; along the rest of the curve they are nearer, by the surfaces' angle. The node is put
//! under the torus's point whose normal is the plane's, so a plane leaning by `tilt` along the
//! axis changes nothing there, and elsewhere stands at most `tilt r` off the upright one (`r`
//! is the curve's height), which is taken twice for the angle. So the section stands within
//! `sqrt(2 max(r, d) gap) + 2 tilt r` of the nodal curve, and that curve is the answer where
//! this, rounded up, is within the tolerance and a [`SMALL`]th of `r` and `d`. Each curve
//! states it ([`IntersectionCurve::near`]), and whatever keeps the curve records it. Any other
//! plane is the next closed form's.
//!
//! **Clipped and oriented.** Each lobe is cut where it crosses a side of either extent (the
//! roots of a quartic in Bernstein form per piece, [`bernstein_roots`]), and the spans whose
//! middles lie in both extents are kept. A lobe runs along `n_a x n_b`: that product
//! vanishes only at the node, so the lobe's middle decides its direction. The node is an
//! answer point, `Tangent`, so a caller cuts the curves there and makes it a vertex.

use std::sync::Arc;

use scx_algo::bernstein::{RootLimits, bernstein_roots};
use scx_curve::Curve;
use scx_num::expansion::Expansion;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_surface::{Closed, Cylinder};

use super::Contact::{Tangent, Transversal};
use super::clip::{Axes, Clip};
use super::coaxial::{Form, Revolution};
use super::{Intersection, IntersectionCurve};

/// A vector of intervals.
type V = [Ivl; 3];

/// The coefficients of `1, cos(phi), sin(phi), cos(2 phi), sin(2 phi)` in a lobe's
/// homogeneous point `(N, W)`.
struct Trig {
    n: [V; 5],
    w: [Ivl; 5],
}

/// The pair `ra`, `rb` when it is one of this module's classes (module docs): `None` for any
/// other pair, `General` where the curve's rounding or its crossings with the extents'
/// sides cannot be decided.
pub(super) fn nodal(
    [ra, rb]: [&Revolution; 2],
    clip: &Clip<'_>,
    tol: f64,
) -> Option<Closed<Intersection>> {
    let (trig, node) = match (ra.form, rb.form) {
        (Form::Sphere { r: big }, Form::Cylinder { r }) => sphere_cylinder(ra, big, rb, r)?,
        (Form::Cylinder { r }, Form::Sphere { r: big }) => sphere_cylinder(rb, big, ra, r)?,
        (Form::Cylinder { r: r1 }, Form::Cylinder { r: r2 }) if r1 > r2 => {
            square_cylinders(ra, r1, rb, r2)?
        }
        (Form::Cylinder { r: r1 }, Form::Cylinder { r: r2 }) if r2 > r1 => {
            square_cylinders(rb, r2, ra, r1)?
        }
        _ => return None,
    };
    Some(answer(&trig, node, clip, &[], 0.0, tol).map_or(Closed::General, Closed::Solved))
}

/// The curves and the node, clipped (module docs), also at the sides `tube`; `None` for
/// `General`. The section stands within `near` of the exact form's curves.
fn answer(
    trig: &Trig,
    node: V,
    clip: &Clip<'_>,
    tube: &[(Vec3, f64)],
    near: f64,
    tol: f64,
) -> Option<Intersection> {
    let mut curves = Vec::new();
    for second in [false, true] {
        let (forward, off) = lobe(trig, second, false, tol)?;
        let at = |c: &NurbsCurve<3>, t| c.derivs::<2>(t, Approach::Above).ok();
        let [p, d] = at(&forward, 0.0)?;
        let backwards = clip.backwards(Point3::from(p), Vec3::from(d));
        let curve = if backwards {
            lobe(trig, second, true, tol)?.0
        } else {
            forward
        };
        // An exact pair's rounding is not stated, as no closed form's is.
        let near = if near > 0.0 { near + off } else { 0.0 };
        for [t0, t1] in spans(&curve, clip, tube, tol)? {
            curves.push(IntersectionCurve {
                curve: Curve::Nurbs(Arc::new(curve.clone())),
                span: Extent1d::new(t0, t1)?,
                contact: Transversal,
                near: Length::from_mm(near),
            });
        }
    }
    let mut points = Vec::new();
    clip.point(point(node), Tangent, &mut points);
    Some(Intersection::pieces(curves, points))
}

/// The spans of `c`'s domain `[-1, 1]` inside both extents, cut at their sides and `tube`'s; `None` when a crossing with a
/// side is not isolated (the curve grazing it).
fn spans(
    c: &NurbsCurve<3>,
    clip: &Clip<'_>,
    tube: &[(Vec3, f64)],
    tol: f64,
) -> Option<Vec<[f64; 2]>> {
    let (Some(wp), Some(w)) = (c.weighted_points(), c.weights()) else {
        return None;
    };
    let mut cuts = vec![-1.0, 1.0];
    for (n, k) in clip.sides().into_iter().chain(tube.iter().copied()) {
        for (piece, lo) in [(0..5, -1.0), (4..9, 0.0)] {
            let f: Vec<f64> = piece
                .clone()
                .filter_map(|i| Some(n.dot(Vec3::from(*wp.get(i)?)) + k * w.get(i)?))
                .collect();
            let roots = bernstein_roots(&f, lo, lo + 1.0, RootLimits::DEFAULT);
            if !roots.isolated {
                return None;
            }
            cuts.extend(roots.places);
        }
    }
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    let at = |t: f64| c.point(t, Approach::Above).ok().map(Point3::from);
    let mut out: Vec<[f64; 2]> = Vec::new();
    for w in cuts.windows(2) {
        let &[t0, t1] = w else { continue };
        if t1 <= t0 || !clip.contains(at(0.5 * (t0 + t1))?) {
            continue;
        }
        match out.last_mut() {
            Some([_, end]) if *end == t0 => *end = t1,
            _ => out.push([t0, t1]),
        }
    }
    // A piece no longer than the tolerance is no curve (its point is the node's or a
    // corner's, answered elsewhere).
    let mut kept = Vec::with_capacity(out.len());
    for [t0, t1] in out {
        let (p0, pm, p1) = (at(t0)?, at(0.5 * (t0 + t1))?, at(t1)?);
        if p0.distance(pm) > tol || p1.distance(pm) > tol || p0.distance(p1) > tol {
            kept.push([t0, t1]);
        }
    }
    Some(kept)
}

/// The powers of `t` in `(1 + t^2)^2` times each of [`Trig`]'s functions of `phi`
/// (`cos(phi) = (1 - t^2) / (1 + t^2)`, `sin(phi) = 2 t / (1 + t^2)`).
const POWERS: [[f64; 5]; 5] = [
    [1.0, 0.0, 2.0, 0.0, 1.0],
    [1.0, 0.0, 0.0, 0.0, -1.0],
    [0.0, 2.0, 0.0, 2.0, 0.0],
    [1.0, 0.0, -6.0, 0.0, 1.0],
    [0.0, 4.0, 0.0, -4.0, 0.0],
];

/// `C(i, j) / C(4, j)`, the Bernstein coefficient's share of each power on `[0, 1]`.
const SHARE: [[f64; 5]; 5] = [
    [1.0, 0.0, 0.0, 0.0, 0.0],
    [1.0, 1.0, 0.0, 0.0, 0.0],
    [1.0, 2.0, 1.0, 0.0, 0.0],
    [1.0, 3.0, 3.0, 1.0, 0.0],
    [1.0, 4.0, 6.0, 4.0, 1.0],
];
const BINOMIAL: [f64; 5] = [1.0, 4.0, 6.0, 4.0, 1.0];

/// The lobe through `psi` in `[-pi/2, pi/2]` (`phi = psi`, or `psi + pi` for the
/// `second`), run backwards (`psi` to `-psi`) when `flip`: a NURBS of degree four on
/// `[-1, 1]` (module docs), and the rounding bound. `None` when a weight is not certainly positive or the rounding
/// bound passes `tol / 16`.
fn lobe(trig: &Trig, second: bool, flip: bool, tol: f64) -> Option<(NurbsCurve<3>, f64)> {
    let sign = |k: usize| {
        let odd_order = k == 1 || k == 2;
        let odd_angle = k == 2 || k == 4;
        let mut s = 1.0;
        if second && odd_order {
            s = -s;
        }
        if flip && odd_angle {
            s = -s;
        }
        s
    };
    // Homogeneous power coefficients `[x, y, z, w]` of `t^j`.
    let zero = Ivl::from(0.0);
    let mut power = [[zero; 4]; 5];
    for (k, row) in POWERS.iter().enumerate() {
        let s = sign(k);
        let n = trig.n.get(k)?;
        let w = trig.w.get(k)?;
        let [nx, ny, nz] = *n;
        let coef = [nx, ny, nz, *w].map(|c| c.times_point(s));
        for (j, &m) in row.iter().enumerate() {
            if m != 0.0 {
                let slot = power.get_mut(j)?;
                for (x, c) in slot.iter_mut().zip(coef) {
                    *x = *x + c.times_point(m);
                }
            }
        }
    }
    let bernstein = |odd: f64| -> Option<[[Ivl; 4]; 5]> {
        let mut b = [[zero; 4]; 5];
        for (i, row) in SHARE.iter().enumerate() {
            for (j, &m) in row.iter().enumerate().take(i + 1) {
                let scale = Ivl::from(m * if j % 2 == 1 { odd } else { 1.0 })
                    / Ivl::from(*BINOMIAL.get(j)?);
                let pj = power.get(j)?;
                let slot = b.get_mut(i)?;
                for (x, &c) in slot.iter_mut().zip(pj) {
                    *x = *x + c * scale;
                }
            }
        }
        Some(b)
    };
    // `[-1, 0]` as `t = -s`, `s` from 1 down to 0, then `[0, 1]`.
    let mut below = bernstein(-1.0)?;
    below.reverse();
    let above = bernstein(1.0)?;
    let homogeneous: Vec<[Ivl; 4]> = below.iter().chain(above.iter().skip(1)).copied().collect();
    let mut points = Vec::with_capacity(9);
    let mut weights = Vec::with_capacity(9);
    let (mut delta, mut eta) = (0.0_f64, 0.0_f64);
    for [x, y, z, w] in homogeneous {
        if !w.is_positive() {
            return None;
        }
        let p = [x / w, y / w, z / w];
        let mid = p.map(Ivl::mid);
        let off = p
            .iter()
            .zip(mid)
            .map(|(c, m)| (*c - Ivl::from(m)).mag())
            .map(|m| m * m)
            .sum::<f64>()
            .sqrt();
        delta = delta.max(off);
        eta = eta.max((w.hi - w.lo) / w.lo);
        points.push(mid);
        weights.push(w.mid());
    }
    let mut diam = 0.0_f64;
    for p in &points {
        for q in &points {
            diam = diam.max(Point3::from(*p).distance(Point3::from(*q)));
        }
    }
    // A convex combination of the points moved by `delta` each, with weights off by a
    // relative `eta` each (moving each share by at most about `2 eta`): with slack.
    let bound = (delta + 3.0 * eta * diam) * (1.0 + 1e-6);
    if bound.is_nan() || bound > tol / 16.0 {
        return None;
    }
    // Both ends are the node, the same exact point with the same exact weight (the
    // closed forms are even in the angle there): the last is the first's copy, within
    // `delta` and `eta` of it as of its own, so the lobe is closed to the bit.
    if let Some(&first) = points.first()
        && let Some(last) = points.last_mut()
    {
        *last = first;
    }
    if let Some(&first) = weights.first()
        && let Some(last) = weights.last_mut()
    {
        *last = first;
    }
    let mut knots = vec![-1.0; 5];
    knots.extend([0.0; 4]);
    knots.extend([1.0; 5]);
    let curve = NurbsCurve::new(KnotVector::new(4, knots).ok()?, points, Some(weights)).ok()?;
    Some((curve, bound))
}

/// The sphere of radius `big` (`s`'s) against the cylinder of radius `r` (`c`'s), when
/// the axis stands exactly `big - r > 0` from the centre: the lobes' form and the node.
fn sphere_cylinder(s: &Revolution, big: f64, c: &Revolution, r: f64) -> Option<(Trig, V)> {
    let (centre, o, z) = (s.axes.o, c.axes.o, c.axes.z);
    // |w|^2 |z|^2 - (w . z)^2 = (R - r)^2 |z|^2, exactly, with w = centre - o.
    let w = [
        Expansion::difference(centre.x, o.x),
        Expansion::difference(centre.y, o.y),
        Expansion::difference(centre.z, o.z),
    ];
    let zs = [z.x, z.y, z.z].map(Expansion::of);
    let gap = Expansion::difference(big, r);
    if gap.sign() <= 0 {
        return None;
    }
    let ww = dot_e(&w, &w);
    let zz = dot_e(&zs, &zs);
    let wz = dot_e(&w, &zs);
    let lhs = ww.mul(&zz).sub(&wz.mul(&wz));
    let rhs = gap.mul(&gap).mul(&zz);
    if lhs.sub(&rhs).sign() != 0 {
        return None;
    }
    // The frame, in intervals.
    let (cv, ov, zv) = (ivp(centre), ivp(o), ivv(z));
    let (bi, ri) = (Ivl::from(big), Ivl::from(r));
    let d = bi - ri;
    let zn = dot(zv, zv).sqrt();
    let zh = scale(zv, Ivl::from(1.0) / zn);
    let wv = sub(cv, ov);
    let foot = add(ov, scale(zh, dot(wv, zh)));
    let u = scale(sub(foot, cv), Ivl::from(1.0) / d);
    let y = cross(zh, u);
    let p = add(cv, scale(u, bi));
    let root = (d / ri).sqrt();
    let two = Ivl::from(2.0);
    let neg = |v: V| v.map(|x| x.times_point(-1.0));
    let zero = [Ivl::from(0.0); 3];
    // x - p = -r (1 + cos 2phi) u - r sin 2phi y - 2 r sqrt(d / r) cos phi z.
    let n = [
        sub(p, scale(u, ri)),
        neg(scale(zh, two * ri * root)),
        zero,
        neg(scale(u, ri)),
        neg(scale(y, ri)),
    ];
    let o = Ivl::from(0.0);
    let w = [Ivl::from(1.0), o, o, o, o];
    Some((Trig { n, w }, p))
}

/// The ring torus of radii `[big, small]` about `axes` cut by the plane through `p0` normal
/// to `n`, when it touches the inner equator exactly or the curve that it would give stands
/// within `tol` of the section (module docs): `None` for any other plane, `General` as
/// [`nodal`]'s.
pub(super) fn torus_plane(
    axes: &Axes,
    [big, small]: [f64; 2],
    (n, p0): (Vec3, Point3),
    clip: &Clip<'_>,
    tol: f64,
) -> Option<Closed<Intersection>> {
    let inner = big - small;
    if inner <= 0.0 {
        return None;
    }
    // Most planes stand far off the class, so it is asked in plain arithmetic first.
    let nz = n.dot(axes.z);
    let s = (n - axes.z * nz).length();
    let rough = (n.dot(p0 - axes.o).abs() - (s * big - small)).abs();
    if !(nz.abs() * small <= tol && rough * inner.max(small) <= tol * tol) {
        return None;
    }
    let one = Ivl::from(1.0);
    let unit = |v: V| scale(v, one / dot(v, v).sqrt());
    let (nv, zv) = (unit(ivv(n)), unit(ivv(axes.z)));
    let (o, bi, ri) = (ivp(axes.o), Ivl::from(big), Ivl::from(small));
    let d = bi - ri;
    let two = Ivl::from(2.0);
    let at = dot(sub(ivp(p0), o), nv);
    // The node, and how far the section may stand from the curve through it.
    let (p, near) = if touches(axes, [big, small], (n, p0)) {
        (add(o, scale(nv, at)), 0.0)
    } else {
        let tilt = Ivl::from(dot(nv, zv).mag());
        let square = (one - tilt * tilt).sqrt();
        let gap = Ivl::from(at.mag()).hull(Ivl::from(at.mig())) - (square * bi - ri);
        let reach = Ivl::from(d.hi.max(small));
        let near = ((two * reach * Ivl::from(gap.mag())).sqrt() + two * tilt * ri).hi;
        // The bound is the node's, where the curve stands farthest off: that holds while the
        // opening is small beside the radii there.
        if !(near <= tol && near * SMALL <= inner.min(small)) {
            return None;
        }
        // The torus's point nearest the plane, where its normal is the plane's, dropped onto it.
        let side = Ivl::from(if at.mid() < 0.0 { -1.0 } else { 1.0 });
        let flat = unit(sub(nv, scale(zv, dot(nv, zv))));
        let out = add(scale(flat, side * bi), scale(nv, at - side * square * bi));
        (add(o, out), near)
    };
    let x = unit(cross(zv, nv));
    let z = cross(nv, x);
    // N = D p + 2 d sqrt(R r) cos phi x + r sqrt(R d) sin 2phi z, D = (d + R)/2 + (d - R)/2
    // cos 2phi.
    let half = Ivl::from(0.5);
    let (d0, d2) = ((d + bi) * half, (d - bi) * half);
    let (none, zero) = ([Ivl::from(0.0); 3], Ivl::from(0.0));
    let trig = Trig {
        n: [
            scale(p, d0),
            scale(x, two * d * (bi * ri).sqrt()),
            none,
            scale(p, d2),
            scale(z, ri * (bi * d).sqrt()),
        ],
        w: [d0, zero, zero, d2, zero],
    };
    // The curve meets the meridian circles' angle `psi` at the height `r sin psi`, and where
    // `x^2 = (R + r cos psi)^2 - d^2`: of the two, the one it crosses rather than grazes.
    let mut tube = Vec::new();
    for psi in clip.tube().into_iter().flatten() {
        let (sn, cs) = fmath::sin_cos(psi);
        if sn.abs() <= cs.abs() {
            tube.push((axes.z, -axes.z.dot(axes.o.to_vec()) - small * sn));
        } else {
            let rho = big + small * cs;
            let h = ((rho - inner) * (rho + inner)).max(0.0).sqrt();
            let along = Vec3::from(x.map(Ivl::mid));
            let c = along.dot(axes.o.to_vec());
            tube.extend([(along, -c - h), (along, -c + h)]);
        }
    }
    Some(answer(&trig, p, clip, &tube, near, tol).map_or(Closed::General, Closed::Solved))
}

/// How many times the opening a ring torus's radii at the node are at least.
const SMALL: f64 = 16.0;

/// Whether the plane through `p0` normal to `n` touches the inner equator exactly: `n` square
/// to the axis and `(n . (p0 - o))^2 = (R - r)^2 |n|^2`, on the input doubles.
fn touches(axes: &Axes, [big, small]: [f64; 2], (n, p0): (Vec3, Point3)) -> bool {
    let ne = [n.x, n.y, n.z].map(Expansion::of);
    let ze = [axes.z.x, axes.z.y, axes.z.z].map(Expansion::of);
    if dot_e(&ne, &ze).sign() != 0 {
        return false;
    }
    let w = [
        Expansion::difference(p0.x, axes.o.x),
        Expansion::difference(p0.y, axes.o.y),
        Expansion::difference(p0.z, axes.o.z),
    ];
    let (at, gap) = (dot_e(&w, &ne), Expansion::difference(big, small));
    let rhs = gap.mul(&gap).mul(&dot_e(&ne, &ne));
    at.mul(&at).sub(&rhs).sign() == 0
}

/// Whether two cylinders are the tangent tee (module docs) on their input doubles: their
/// axes exactly square and exactly `R - r > 0` apart, `R` the larger radius. The class
/// [`intersect`](super::intersect) answers with the nodal quartic, so a caller can decide
/// on it before asking: the pair is that closed form's, certified to a sixteenth of the
/// tolerance, or [`Closed::General`] where its rounding cannot be bounded so; never
/// another closed form or the general path's trace. Either order; the senses do not
/// matter.
#[must_use]
pub fn tangent_tee(a: &Cylinder, b: &Cylinder) -> bool {
    let (ra, rb) = (a.radius().mm(), b.radius().mm());
    let axis = |c: &Cylinder| (c.frame().origin(), *c.frame().z());
    if ra > rb {
        tee([axis(a), axis(b)], ra, rb).is_some()
    } else {
        tee([axis(b), axis(a)], rb, ra).is_some()
    }
}

/// Whether the axes `[(o_a, z_a), (o_b, z_b)]` of a cylinder of radius `big` and one of
/// radius `r` are exactly square and `big - r > 0` apart, on the input doubles: `(o_b -
/// o_a) . (z_a x z_b)` (its sign says on which side of `a`'s axis `b`'s lies), `None`
/// off the class.
fn tee([(oa, za), (ob, zb)]: [(Point3, Vec3); 2], big: f64, r: f64) -> Option<Expansion> {
    let ae = [za.x, za.y, za.z].map(Expansion::of);
    let be = [zb.x, zb.y, zb.z].map(Expansion::of);
    if dot_e(&ae, &be).sign() != 0 {
        return None;
    }
    let gap = Expansion::difference(big, r);
    if gap.sign() <= 0 {
        return None;
    }
    // (w . (a x b))^2 = (R - r)^2 |a|^2 |b|^2 (|a x b|^2 = |a|^2 |b|^2, square axes).
    let w = [
        Expansion::difference(ob.x, oa.x),
        Expansion::difference(ob.y, oa.y),
        Expansion::difference(ob.z, oa.z),
    ];
    let [a0, a1, a2] = &ae;
    let [b0, b1, b2] = &be;
    let axb = [
        a1.mul(b2).sub(&a2.mul(b1)),
        a2.mul(b0).sub(&a0.mul(b2)),
        a0.mul(b1).sub(&a1.mul(b0)),
    ];
    let triple = dot_e(&w, &axb);
    let lhs = triple.mul(&triple);
    let rhs = gap.mul(&gap).mul(&dot_e(&ae, &ae)).mul(&dot_e(&be, &be));
    (lhs.sub(&rhs).sign() == 0).then_some(triple)
}

/// The cylinder of radius `big` (`a`'s) against the smaller one of radius `r` (`b`'s),
/// when they are the tangent tee ([`tee`]): the lobes' form and the node.
fn square_cylinders(a: &Revolution, big: f64, b: &Revolution, r: f64) -> Option<(Trig, V)> {
    let (oa, za, ob, zb) = (a.axes.o, a.axes.z, b.axes.o, b.axes.z);
    let triple = tee([(oa, za), (ob, zb)], big, r)?;
    let one = Ivl::from(1.0);
    let unit = |v: V| scale(v, one / dot(v, v).sqrt());
    let (ah, bh) = (unit(ivv(za)), unit(ivv(zb)));
    let wv = sub(ivp(ob), ivp(oa));
    let nn = cross(ah, bh);
    let side = if triple.sign() > 0 { 1.0 } else { -1.0 };
    let n = unit(nn).map(|x| x.times_point(side));
    let foot = add(ivp(oa), scale(ah, dot(wv, ah)));
    let (bi, ri) = (Ivl::from(big), Ivl::from(r));
    let e = bi - ri;
    let p = add(foot, scale(n, bi));
    let two = Ivl::from(2.0);
    let half = Ivl::from(0.5);
    let neg = |v: V| v.map(|x| x.times_point(-1.0));
    let zero = [Ivl::from(0.0); 3];
    // N = D p - r sqrt(R e) sin 2phi a - 2 R sqrt(r e) cos phi b - R r (1 + cos 2phi) n,
    // D = (R + e)/2 + (R - e)/2 cos 2phi.
    let (d0, d2) = ((bi + e) * half, (bi - e) * half);
    let rr = bi * ri;
    let n_ = [
        sub(scale(p, d0), scale(n, rr)),
        neg(scale(bh, two * bi * (ri * e).sqrt())),
        zero,
        sub(scale(p, d2), scale(n, rr)),
        neg(scale(ah, ri * (bi * e).sqrt())),
    ];
    let z = Ivl::from(0.0);
    Some((
        Trig {
            n: n_,
            w: [d0, z, z, d2, z],
        },
        p,
    ))
}

fn dot_e(a: &[Expansion; 3], b: &[Expansion; 3]) -> Expansion {
    let [a0, a1, a2] = a;
    let [b0, b1, b2] = b;
    a0.mul(b0).add(&a1.mul(b1)).add(&a2.mul(b2))
}

fn ivp(p: Point3) -> V {
    [p.x, p.y, p.z].map(Ivl::from)
}

fn ivv(v: Vec3) -> V {
    [v.x, v.y, v.z].map(Ivl::from)
}

fn point(v: V) -> Point3 {
    let [x, y, z] = v.map(Ivl::mid);
    Point3::new(x, y, z)
}

fn add([a0, a1, a2]: V, [b0, b1, b2]: V) -> V {
    [a0 + b0, a1 + b1, a2 + b2]
}

fn sub([a0, a1, a2]: V, [b0, b1, b2]: V) -> V {
    [a0 - b0, a1 - b1, a2 - b2]
}

fn scale(a: V, k: Ivl) -> V {
    a.map(|x| x * k)
}

fn dot([a0, a1, a2]: V, [b0, b1, b2]: V) -> Ivl {
    a0 * b0 + a1 * b1 + a2 * b2
}

fn cross([a0, a1, a2]: V, [b0, b1, b2]: V) -> V {
    [a1 * b2 - a2 * b1, a2 * b0 - a0 * b2, a0 * b1 - a1 * b0]
}

#[cfg(test)]
mod tests;
