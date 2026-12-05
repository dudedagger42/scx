// Written for solidcorex. Apache-2.0.
//! The kept NURBS face beside a local replacement as a net, and where an edge's normal
//! sections meet it (offset-loops reach slices R5 and R6, research 88; the pin's
//! `offset_executive::reach::net`).
//!
//! **The net as continued.** The pin's net is its surface over its knots and, past each side,
//! the Ruled extension its offset executive builds (tangent lines from the side, in two weight
//! forms, both enclosed). scx continues a kept NURBS face naturally instead
//! ([`scx_surface::extend_by_margin`]): past a side the surface is its end span's own
//! polynomial carried on, exactly, and a periodic direction is not continued but runs on round
//! its seam. So the net here is the surface's polynomial pieces, continued past the domain
//! ([`scx_nurbs_surface::NurbsSurface::partials_over_continued`]) and wrapped by whole periods
//! round a seam ([`Net::parts`], the pin's closed arm of `Net::parts`). The pin's `Lines`,
//! `kappa`, `kappa2`, `Form` and `Part::Past` model the Ruled extension and are replaced by
//! that continuation; its `continues`/`jet_as_built` (a revolution's turn continued only
//! within the tolerance) have no case: every point a box holds is on the continued surface.
//! A meeting past the margin the face is then continued by is still on that surface; the
//! margin is sized from these meetings, so it reaches them.
//!
//! **Meetings.** A meeting is proved by Krawczyk's operator ([`scx_algo::krawczyk`]): a
//! box about Newton's root whose image lies strictly inside it holds a root, whatever the
//! edge parameter in the enclosures. Along a piece of edge the root's first-order motion is
//! taken out (a linear predictor), so the residual box shrinks with the square of the piece
//! (the pin's `line_meets_piece` and `section_quadric_meets`):
//!
//! - [`line_meets_piece`]: a plane's trace in the normal section, `x0(t) + tau u(t)`, meets
//!   the net at `(u, v, tau)`;
//! - [`section_quadric_meets`]: the normal section and a quadric meet the net at `(u, v)`.
//!
//! Newton's start is carried from piece to piece ([`Guess`]); where none is carried, or the
//! carried one leads nowhere, the foot of the section's point on the net from the edge's own
//! parameters there ([`Net::foot`]). The start only steers Newton: what is proved is
//! decided by the box alone.

use core::convert::Infallible;

use scx_algo::krawczyk::{Invert, krawczyk, newton};
use scx_num::interval::Ivl;
use scx_num::jet::norm;
use scx_num::vector3d::Vec3;
use scx_nurbs_surface::{About, NurbsSurface, ParamAxis};
use scx_ssi::general::axial::{Axial, on_nappe, value_and_gradient};
use scx_surface::Surface;

/// A point or vector enclosed.
pub(super) type I3 = Vec3<Ivl>;

/// The value of a callback that cannot fail.
fn sure<T>(r: Result<T, Infallible>) -> T {
    match r {
        Ok(t) => t,
        Err(e) => match e {},
    }
}

/// A point enclosure of `v`.
pub(super) fn point(v: Vec3) -> I3 {
    v.map(Ivl::from)
}

/// The middle of each component.
pub(super) fn middle(a: I3) -> Vec3 {
    a.map(Ivl::mid)
}

fn array(a: I3) -> [Ivl; 3] {
    [a.x, a.y, a.z]
}

/// An upper bound on the length of every vector in `a`.
pub(super) fn length_bound(a: I3) -> f64 {
    norm([a.x.mag(), a.y.mag(), a.z.mag()].map(Ivl::from)).hi
}

/// Each component of `a` met with `b`'s, `b`'s where they do not overlap or `a`'s is not a
/// number (the pin's `intersect3`).
fn meet3(a: I3, b: I3) -> I3 {
    let one = |a: Ivl, b: Ivl| {
        if a.lo.is_nan() || a.hi.is_nan() {
            return b;
        }
        if b.lo.is_nan() || b.hi.is_nan() {
            return a;
        }
        let (lo, hi) = (a.lo.max(b.lo), a.hi.min(b.hi));
        if lo <= hi { Ivl::new(lo, hi) } else { b }
    };
    Vec3::new(one(a.x, b.x), one(a.y, b.y), one(a.z, b.z))
}

/// A net's point and first partials over a box of its parameters, enclosed.
#[derive(Debug, Clone, Copy)]
pub(super) struct Jet {
    pub(super) p: I3,
    pub(super) su: I3,
    pub(super) sv: I3,
}

impl Jet {
    fn hull(self, o: Self) -> Self {
        let h = |a: I3, b: I3| Vec3::new(a.x.hull(b.x), a.y.hull(b.y), a.z.hull(b.z));
        Self {
            p: h(self.p, o.p),
            su: h(self.su, o.su),
            sv: h(self.sv, o.sv),
        }
    }
}

/// A kept NURBS surface as continued (module docs).
#[derive(Debug, Clone, Copy)]
pub(super) struct Net<'s> {
    n: &'s NurbsSurface<3>,
    /// The parameter range of each periodic direction (u, v); `None` where it is open.
    period: [Option<(f64, f64)>; 2],
}

/// Newton's starts, carried from one piece of an edge to the next: the last root of a line
/// meeting, the last root of a quadric meeting, and the parameters of the last foot (first
/// those of the edge's start on the net).
#[derive(Debug, Clone)]
pub(super) struct Guess {
    pub(super) line: Option<[f64; 3]>,
    pub(super) section: Option<[f64; 2]>,
    pub(super) foot: [f64; 2],
}

impl Guess {
    /// Starts from the parameters `foot` on the net.
    pub(super) fn from(foot: [f64; 2]) -> Self {
        Self {
            line: None,
            section: None,
            foot,
        }
    }
}

impl<'s> Net<'s> {
    /// `s` as a net: a NURBS surface; `None` for any other kind (scx continues no other, so
    /// the pin's nets of an extrusion, a revolution or an offset have no case here).
    pub(super) fn of(s: &'s Surface) -> Option<Self> {
        let Surface::Nurbs(n) = s else {
            return None;
        };
        let d = n.domain();
        let range = |axis: ParamAxis, e: scx_num::extent1d::Extent1d| {
            n.period(axis).map(|_| (e.min(), e.max()))
        };
        Some(Self {
            n,
            period: [
                range(ParamAxis::U, d.x_interval()),
                range(ParamAxis::V, d.y_interval()),
            ],
        })
    }

    /// Whether the net closes in a direction.
    pub(super) fn is_closed(&self) -> bool {
        self.period.iter().any(Option::is_some)
    }

    /// The parts of `t` in direction `axis` (0 for u): `t` itself in an open direction (on
    /// the pieces continued past the domain); in a closed one, at most one period, moved by
    /// whole turns to start on the range and each part past an end taken round the seam by
    /// one period (the pin's closed arm of `Net::parts`, its moves rounded outward). `None`
    /// for a range not finite and in order, or wider than the period.
    fn parts(&self, axis: usize, t: Ivl) -> Option<Vec<Ivl>> {
        let (a, b) = (t.lo, t.hi);
        if !(a <= b && a.is_finite() && b.is_finite()) {
            return None;
        }
        let Some((r0, r1)) = *self.period.get(axis)? else {
            return Some(vec![t]);
        };
        let period = r1 - r0;
        if period.is_nan() || period <= 0.0 || b - a > period {
            return None;
        }
        let wrap = Ivl::from(r1) - Ivl::from(r0);
        let (a, b) = if r0 <= a && a < r1 {
            (a, b)
        } else {
            let turns = Ivl::from(((a - r0) / period).floor());
            let moved = Ivl::new(a, b) - turns * wrap;
            (moved.lo, moved.hi)
        };
        if !(a <= b && a.is_finite() && b.is_finite()) {
            return None;
        }
        let mut out = Vec::with_capacity(2);
        if a < r0 {
            let hi = if b < r0 {
                (Ivl::from(b) + wrap).hi.min(r1)
            } else {
                r1
            };
            out.push(Ivl::new((Ivl::from(a) + wrap).lo.min(hi), hi));
        }
        let (c0, c1) = (a.max(r0), b.min(r1));
        if c0 <= c1 {
            out.push(Ivl::new(c0, c1));
        }
        if b > r1 {
            let lo = if a > r1 {
                (Ivl::from(a) - wrap).lo.max(r0)
            } else {
                r0
            };
            out.push(Ivl::new(lo, (Ivl::from(b) - wrap).hi.max(lo)));
        }
        out.iter()
            .all(|p| p.lo >= r0 && p.hi <= r1 && p.lo <= p.hi)
            .then_some(out)
    }

    /// The point and first partials over the box `u x v`, enclosed: the hull of each part's
    /// ([`Net::parts`]), each on its pieces as continued, about the surface's point at the
    /// part's middle (narrow far from the origin, the pin's `jet_near`). `None` where a
    /// part's weights are not proved positive or a range is not usable.
    pub(super) fn jet(&self, u: Ivl, v: Ivl) -> Option<Jet> {
        let (us, vs) = (self.parts(0, u)?, self.parts(1, v)?);
        let mut out: Option<Jet> = None;
        for &pu in &us {
            for &pv in &vs {
                let j = self
                    .n
                    .partials_over_continued::<1>([pu, pv], 0, About::Middle)
                    .ok()?;
                let jet = Jet {
                    p: Vec3::from(j.point()),
                    su: Vec3::from(j.get(1, 0)?),
                    sv: Vec3::from(j.get(0, 1)?),
                };
                out = Some(out.map_or(jet, |h| h.hull(jet)));
            }
        }
        out
    }

    /// The point and first partials at `(u, v)` as numbers (Newton's steps only).
    fn at(&self, u: f64, v: f64) -> Option<(Vec3, Vec3, Vec3)> {
        let j = self.jet(Ivl::from(u), Ivl::from(v))?;
        let (p, su, sv) = (middle(j.p), middle(j.su), middle(j.sv));
        let finite = |a: Vec3| a.x.is_finite() && a.y.is_finite() && a.z.is_finite();
        (finite(p) && finite(su) && finite(sv)).then_some((p, su, sv))
    }

    /// The foot of `x` on the net by Gauss-Newton steps from `start` (the pin's
    /// `Net::foot`'s descent; Newton's start only, so not proved). `None` where a step is
    /// not defined at the start.
    pub(super) fn foot(&self, x: Vec3, start: [f64; 2]) -> Option<[f64; 2]> {
        let [mut u, mut v] = start;
        for _ in 0..scx_algo::krawczyk::NEWTON_STEPS {
            let (g, gu, gv) = self.at(u, v)?;
            let r = g - x;
            let (a, b, c) = (gu.dot(gu), gu.dot(gv), gv.dot(gv));
            let det = a * c - b * b;
            if !(det.is_finite() && det > 0.0) {
                break;
            }
            let (e, f) = (r.dot(gu), r.dot(gv));
            let (nu, nv) = (u - (c * e - b * f) / det, v - (a * f - b * e) / det);
            if !(nu.is_finite() && nv.is_finite()) {
                break;
            }
            #[allow(clippy::float_cmp)] // a step that changes nothing
            let still = nu == u && nv == v;
            (u, v) = (nu, nv);
            if still {
                break;
            }
        }
        Some([u, v])
    }
}

/// A line `x0(t) + tau u(t)` over a piece `[t0, t1]` of an edge about its middle `tm`
/// (the pin's `LinePiece`): the point enclosures at `tm`, the centred enclosures and the
/// rates over the piece, the middle's values and rates as numbers (for Newton and the
/// predictor), and `dt = [t0 - tm, t1 - tm]`, which holds 0.
#[derive(Debug, Clone, Copy)]
pub(super) struct LinePiece {
    pub(super) x0_mid: I3,
    pub(super) u_mid: I3,
    pub(super) x0_over: I3,
    pub(super) dx0_over: I3,
    pub(super) u_over: I3,
    pub(super) du_over: I3,
    pub(super) mid_x0: Vec3,
    pub(super) mid_u: Vec3,
    pub(super) mid_dx0: Vec3,
    pub(super) mid_du: Vec3,
    pub(super) dt: Ivl,
}

/// The Newton root of `S(a, b) - mx0 - tau mu = 0` and the inverse of its Jacobian there
/// (the pin's `solve_line_root`): from the carried root, else (or where that leads nowhere)
/// from the foot of `mx0` on the net. On a closed net a carried root from the far side of
/// the loop may converge on a far crossing: where `|tau|` jumps past twice the carried one
/// and the pin's `1e-3`, Newton also runs from the foot and the nearer crossing is kept.
fn solve_line_root(
    net: &Net<'_>,
    mx0: Vec3,
    mu: Vec3,
    guess: &mut Guess,
) -> Option<([f64; 3], [[f64; 3]; 3])> {
    let at = |y: [f64; 3]| -> Result<scx_algo::krawczyk::Linearised<3>, Infallible> {
        let [a, b, tau] = y;
        Ok(net.at(a, b).map(|(p, su, sv)| {
            let f = p - mx0 - mu * tau;
            (
                [f.x, f.y, f.z],
                [
                    [su.x, su.y, su.z],
                    [sv.x, sv.y, sv.z],
                    [-mu.x, -mu.y, -mu.z],
                ],
            )
        }))
    };
    let from_foot = |foot: &mut [f64; 2]| -> Option<[f64; 3]> {
        let [u, v] = net.foot(mx0, *foot)?;
        let (p, _, _) = net.at(u, v)?;
        *foot = [u, v];
        Some([u, v, (p - mx0).dot(mu)])
    };
    let carried = guess.line;
    let start = match carried {
        Some(g) => g,
        None => from_foot(&mut guess.foot)?,
    };
    let mut root = sure(newton(start, at));
    if root.is_none() && carried.is_some() {
        root = from_foot(&mut guess.foot).and_then(|g| sure(newton(g, at)));
    }
    if net.is_closed()
        && let (Some([_, _, tau_g]), Some([_, _, tau_r])) = (carried, root)
        // the pin's jump test (`solve_line_root`)
        && tau_r.abs() > tau_g.abs() * 2.0 + 1e-3
        && let Some(near) = from_foot(&mut guess.foot).and_then(|g| sure(newton(g, at)))
        && near[2].abs() < tau_r.abs()
    {
        root = Some(near);
    }
    let root = root?;
    guess.line = Some(root);
    let (_, j) = sure(at(root))?;
    let c = j.inverse_of_columns()?;
    Some((root, c))
}

fn scale(a: I3, s: Ivl) -> I3 {
    a * s
}

/// Where the line of `piece` meets the net for every parameter of the piece (the pin's
/// `line_meets_piece`): the enclosure of `tau` there, and at the middle where proved (that
/// one only steers the halving). The unknown is `y(d) = root + d slope + z(d)` for `d` in
/// `dt`, `slope` the root's first-order rate (`C (x0' + tau u')` at the middle): `F` at
/// `z = 0` is enclosed by its mean-value form in `d`, met with the plain enclosure, and
/// Krawczyk's test proves `z` in one small box. Any finite slope is sound; a slope whose
/// enclosure fails is zero. `None` where nothing is proved.
pub(super) fn line_meets_piece(
    net: &Net<'_>,
    piece: &LinePiece,
    guess: &mut Guess,
) -> Option<(Ivl, Option<Ivl>)> {
    let (mx0, mu) = (piece.mid_x0, piece.mid_u);
    let (root, c) = solve_line_root(net, mx0, mu, guess)?;
    let [a_m, b_m, tau_m] = root;
    let j_mid = net.jet(Ivl::from(a_m), Ivl::from(b_m))?;
    let g0 = j_mid.p - piece.x0_mid - scale(piece.u_mid, Ivl::from(tau_m));
    let dt = piece.dt;
    let dt_has_zero = dt.lo <= 0.0 && dt.hi >= 0.0;
    let rhs = piece.mid_dx0 + piece.mid_du * tau_m;
    let cand = c.map(|[c0, c1, c2]| c0 * rhs.x + c1 * rhs.y + c2 * rhs.z);
    let fixed = ([0.0; 3], Ivl::from(a_m), Ivl::from(b_m), j_mid);
    let (slope, a_lin, b_lin, j_lin) = if dt_has_zero && cand.iter().all(|x| x.is_finite()) {
        let a_l = Ivl::from(a_m) + dt * Ivl::from(cand[0]);
        let b_l = Ivl::from(b_m) + dt * Ivl::from(cand[1]);
        match net.jet(a_l, b_l) {
            Some(jet) => (cand, a_l, b_l, jet),
            None => fixed,
        }
    } else {
        fixed
    };
    let [a_p, b_p, tau_p] = slope;
    let tau_lin = Ivl::from(tau_m) + dt * Ivl::from(tau_p);
    let plain = j_lin.p - piece.x0_over - scale(piece.u_over, tau_lin);
    let f0 = if dt_has_zero {
        let dphi = scale(j_lin.su, Ivl::from(a_p)) + scale(j_lin.sv, Ivl::from(b_p))
            - piece.dx0_over
            - scale(piece.u_over, Ivl::from(tau_p))
            - scale(piece.du_over, tau_lin);
        meet3(g0 + scale(dphi, dt), plain)
    } else {
        plain
    };
    let minus_u = scale(piece.u_over, Ivl::from(-1.0));
    let value = |_: [Ivl; 3]| -> Result<Option<[Ivl; 3]>, Infallible> { Ok(Some(array(f0))) };
    let jacobian = |z: [Ivl; 3]| -> Result<Option<[[Ivl; 3]; 3]>, Infallible> {
        let [za, zb, _] = z;
        Ok(net
            .jet(a_lin + za, b_lin + zb)
            .map(|jet| [array(jet.su), array(jet.sv), array(minus_u)]))
    };
    let [_, _, ztau] = sure(krawczyk([0.0; 3], c, value, jacobian))?;
    let tau_piece = tau_lin + ztau;
    let minus_u_mid = scale(piece.u_mid, Ivl::from(-1.0));
    let mid_value = |_: [Ivl; 3]| -> Result<Option<[Ivl; 3]>, Infallible> { Ok(Some(array(g0))) };
    let mid_jacobian = |y: [Ivl; 3]| -> Result<Option<[[Ivl; 3]; 3]>, Infallible> {
        let [a, b, _] = y;
        Ok(net
            .jet(a, b)
            .map(|jet| [array(jet.su), array(jet.sv), array(minus_u_mid)]))
    };
    let tau_mid = sure(krawczyk(root, c, mid_value, mid_jacobian)).map(|[_, _, t]| t);
    Some((tau_piece, tau_mid))
}

/// A piece of an edge, enclosed over its parameters (the pin's `Moving`): the point `p` and
/// its rate, the tangent `t` (the normal section's normal) and its rate.
#[derive(Debug, Clone, Copy)]
pub(super) struct Moving {
    pub(super) p: I3,
    pub(super) p_rate: I3,
    pub(super) t: I3,
    pub(super) t_rate: I3,
}

/// Where the quadric `q` and the net meet in the normal sections of a piece of an edge
/// (the pin's `section_quadric_meets`): certified upper and lower bounds on the distance
/// from the edge point of a meeting proved in every section, or `None`.
///
/// The meeting solves `F(u, v; t) = (t . (N - p), Q(N)) = 0`. The root's first-order motion
/// along the edge is taken out (`(u, v) = root + s (t - tm) + d`, `s = -C dF/dt` at the
/// middle), `F` at `d = 0` enclosed by its mean-value form in `t` over the box `B = root + s
/// h`, `F'` over `B + d`, and Krawczyk's operator proves `d` for every `t` of the piece. The
/// meeting must lie on the quadric's own nappe. Its offset from the edge point is, by the
/// mean-value form from the root, `N(root) - p(tm) + (N_u s_u + N_v s_v - p') h + N_u d_u +
/// N_v d_v`, the partials over the hull of the root and the proved box; the upper bound is
/// that vector's length, the lower its least length at the middle.
pub(super) fn section_quadric_meets(
    net: &Net<'_>,
    q: &Axial,
    over: &Moving,
    mid: &Moving,
    h: Ivl,
    guess: &mut Guess,
) -> Option<(f64, f64)> {
    let (mp, mt) = (middle(mid.p), middle(mid.t));
    let grad = |x: I3| value_and_gradient(q, array(x)).map(|(f, g)| (f, Vec3::from(g)));
    let at = |y: [f64; 2]| -> Result<scx_algo::krawczyk::Linearised<2>, Infallible> {
        let [u, v] = y;
        let Some((x, su, sv)) = net.at(u, v) else {
            return Ok(None);
        };
        let Some((f, g)) = grad(point(x)) else {
            return Ok(None);
        };
        let g = middle(g);
        Ok(Some((
            [(x - mp).dot(mt), f.mid()],
            [[mt.dot(su), g.dot(su)], [mt.dot(sv), g.dot(sv)]],
        )))
    };
    // Newton from the edge point's own parameters on the net (the meeting nearest it)
    let start = net.foot(mp, guess.section.unwrap_or(guess.foot))?;
    guess.section = Some(start);
    let root = sure(newton(start, at))?;
    let (x, _, _) = net.at(root[0], root[1])?;
    let (_, j) = sure(at(root))?;
    let c = j.inverse_of_columns()?;
    // the root's rate along the edge (a choice of centre only)
    let f_t = (x - mp).dot(middle(mid.t_rate)) - mt.dot(middle(mid.p_rate));
    let [[c00, _], [c10, _]] = c;
    let rate = [-c00 * f_t, -c10 * f_t];
    if !rate.iter().all(|r| r.is_finite()) {
        return None;
    }
    let [ru, rv] = rate.map(Ivl::from);
    let [u0, v0] = root.map(Ivl::from);
    let (bu, bv) = (u0 + ru * h, v0 + rv * h);
    let (at_root, over_b) = (net.jet(u0, v0)?, net.jet(bu, bv)?);
    let ((q_root, _), (_, g_b)) = (grad(at_root.p)?, grad(over_b.p)?);
    let moves = scale(over_b.su, ru) + scale(over_b.sv, rv);
    let f0 = mid.t.dot(at_root.p - mid.p);
    let d0 = over.t_rate.dot(over_b.p - over.p) + over.t.dot(moves - over.p_rate);
    let d1 = g_b.dot(moves);
    let at_zero = [f0 + d0 * h, q_root + d1 * h];
    let value = |_: [Ivl; 2]| -> Result<Option<[Ivl; 2]>, Infallible> { Ok(Some(at_zero)) };
    let jacobian = |y: [Ivl; 2]| -> Result<Option<[[Ivl; 2]; 2]>, Infallible> {
        let [du, dv] = y;
        let Some(jet) = net.jet(bu + du, bv + dv) else {
            return Ok(None);
        };
        Ok(grad(jet.p).map(|(_, g)| {
            [
                [over.t.dot(jet.su), g.dot(jet.su)],
                [over.t.dot(jet.sv), g.dot(jet.sv)],
            ]
        }))
    };
    let [du, dv] = sure(krawczyk([0.0; 2], c, value, jacobian))?;
    let (fu, fv) = (bu + du, bv + dv);
    let met = net.jet(fu, fv)?;
    if !on_nappe(q, array(met.p)) {
        return None;
    }
    // the partials over the hull of the root and the proved box
    let hull = net.jet(fu.hull(u0), fv.hull(v0))?;
    let along = scale(hull.su, ru) + scale(hull.sv, rv) - over.p_rate;
    let off = (at_root.p - mid.p) + scale(along, h) + scale(hull.su, du) + scale(hull.sv, dv);
    let upper = length_bound(off);
    let least = (at_root.p - mid.p).map(|x| Ivl::from(x.mig()));
    let lower = norm(array(least)).lo;
    upper.is_finite().then_some((upper, lower))
}

#[cfg(test)]
pub(super) mod tests;
