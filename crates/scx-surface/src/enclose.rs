// Written for solidcorex. Apache-2.0.
//! Certified boxes of a surface over a uv box (research 63 §6.9, BR4): [`Surface::box_over`].
//!
//! Each analytic kind is evaluated in intervals over parts of the box: cut at its arc breaks
//! (each arc is its own rational formula, so a part never crosses one) and each arc in
//! quarters, the parts' hull taken. A NURBS surface is cut at its knot lines, each part's
//! polynomial piece enclosed ([`NurbsSurface::partials_over_piece`]) and, where the box lies
//! in the domain, met with the control points that act on it (the convex-hull property).
//! Never a sampled box: every point of the surface over the box lies in the result, for any
//! box, inside the domain or past it where the kind continues.

use core::ops::{Add, Div, Mul, Sub};
use scx_curve::arcs::Arcs;
use scx_num::domain::UvDomain;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;

use scx_num::ring::Ring;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{About, EnclosureCause, NurbsSurface, NurbsSurfaceError, ParamAxis};

use crate::patch::{Jet, Jet1, Patch};
use crate::surface::Surface;
use crate::{Definition, Procedural, cone, sphere, torus};

/// The parts each arc is cut into. An interval form's excess shrinks with the part's width
/// (first order); on a full turn of a tilted unit cylinder a quarter arc whole gives sides
/// 1.6 to 1.9 times the exact ones, in quarters 1.1 to 1.24 for about four times the cost
/// (63 §6.9 has the table, and why not Taylor models).
const PER_ARC: usize = 4;

/// The parts a cone's height is cut into: `v` appears twice in its formula (the radius
/// and the height), so the interval form widens with the height's width.
const CONE_HEIGHT: usize = 2;

/// The most knot-span patches a NURBS box encloses one by one; past it the control points
/// alone bound it when they may (a fine net), else every patch is still enclosed.
const MAX_PATCHES: usize = 64;

/// The bisections a patch whose weights the form cannot prove positive is given.
const BISECT: u32 = 6;

impl Surface {
    /// A box holding `S(u, v)` for every `(u, v)` in `uv`, certified: interval arithmetic
    /// on the kind's own formulas, rounded outward, never samples. Past the domain it holds
    /// the kind's continuation (a NURBS surface's end pieces, a sphere's end arcs).
    ///
    /// `None` when the box cannot be enclosed: a value not finite, or a periodic range of
    /// over a thousand turns.
    #[must_use]
    pub fn box_over(&self, uv: Extent2d) -> Option<Extent3d> {
        let u = (uv.min().x, uv.max().x);
        let v = (uv.min().y, uv.max().y);
        match self {
            Self::Plane(s) => analytic(u, v, (None, 1), (None, 1), |a, b, n| s.eval(a, b, n)),
            Self::Cylinder(s) => analytic(u, v, (Some(s.arcs()), PER_ARC), (None, 1), |a, b, n| {
                s.eval(a, b, n)
            }),
            Self::Cone(s) => analytic(
                u,
                v,
                (Some(cone::U), PER_ARC),
                (None, CONE_HEIGHT),
                |a, b, n| s.eval(a, b, n),
            ),
            Self::Sphere(s) => analytic(
                u,
                v,
                (Some(sphere::U), PER_ARC),
                (Some(sphere::V), PER_ARC),
                |a, b, n| s.eval(a, b, n),
            ),
            Self::Torus(s) => analytic(
                u,
                v,
                (Some(torus::TURN), PER_ARC),
                (Some(torus::TURN), PER_ARC),
                |a, b, n| s.eval(a, b, n),
            ),
            Self::Nurbs(n) => nurbs(n, uv),
            Self::Procedural(p) => procedural(p, uv),
        }
    }

    /// The lines strictly inside `lo..hi` across `axis` where the surface's formula changes:
    /// an analytic kind's arc breaks (a cylinder's, cone's, sphere's or torus's quarter arcs
    /// round a turn, a sphere's half turn in `v`) and a NURBS surface's knots. None for a
    /// plane or a procedural surface, and none across an axis with no arcs (a cylinder's or
    /// cone's height). A box cut at them lies on one formula each, as [`crate::patch::Patch`]
    /// reads a box's formula from the piece that holds it: a box over more than one arc
    /// reads the arc's rational quadratic past its own arc, where its weight may vanish.
    ///
    /// `None` when `lo..hi` is not a finite range, or a periodic range of over a few
    /// thousand turns.
    #[must_use]
    pub fn piece_breaks(&self, axis: ParamAxis, lo: f64, hi: f64) -> Option<Vec<f64>> {
        if !(lo.is_finite() && hi.is_finite() && lo <= hi) {
            return None;
        }
        let u = axis == ParamAxis::U;
        let arcs = match self {
            Self::Plane(_) | Self::Procedural(_) => None,
            Self::Cylinder(s) => u.then(|| s.arcs()),
            Self::Cone(_) => u.then_some(cone::U),
            Self::Sphere(_) => Some(if u { sphere::U } else { sphere::V }),
            Self::Torus(_) => Some(torus::TURN),
            Self::Nurbs(n) => {
                let parts = knot_parts(n.knot_vector(axis), lo, hi)?;
                return Some(parts.iter().skip(1).map(|&(a, ..)| a).collect());
            }
        };
        match arcs {
            Some(a) => a.breaks(lo, hi),
            None => Some(Vec::new()),
        }
    }

    /// Certified boxes of the pieces of `uv`: a NURBS surface's cut at its knot lines (each
    /// piece's box as [`Surface::box_over`] gives it, so met with the control points that act
    /// on it), any other kind's the one box over the whole. Their union holds the surface
    /// over `uv`, and a bound read piece by piece (a radial range about an axis, say) is
    /// tighter than one read from the union.
    ///
    /// `None` when a piece cannot be enclosed (as [`Surface::box_over`]).
    #[must_use]
    pub fn piece_boxes(&self, uv: Extent2d) -> Option<Vec<Extent3d>> {
        let Self::Nurbs(n) = self else {
            return Some(vec![self.box_over(uv)?]);
        };
        let us = knot_parts(n.knot_vector(ParamAxis::U), uv.min().x, uv.max().x)?;
        let vs = knot_parts(n.knot_vector(ParamAxis::V), uv.min().y, uv.max().y)?;
        let mut out = Vec::with_capacity(us.len() * vs.len());
        for &(u0, u1, _) in &us {
            for &(v0, v1, _) in &vs {
                let cell = Extent2d::from_corners(Point2::new(u0, v0), Point2::new(u1, v1))?;
                out.push(self.box_over(cell)?);
            }
        }
        Some(out)
    }

    /// An interval holding `dir . S(u, v)` for every `(u, v)` in `uv`, certified as
    /// [`Surface::box_over`] is (outward interval arithmetic, never samples): the range of
    /// the surface along a direction, for proofs that two pieces lie on opposite sides of a
    /// plane across `dir`. `dir` is any vector, taken as given (the range scales with its
    /// length).
    ///
    /// Each part of the box (cut at the arc breaks of an analytic kind, whole between them,
    /// and at the knot lines of a NURBS surface) is the mean-value form `dir . S(m) + (dir . S_u) [-hu, hu] + (dir . S_v) [-hv, hv]`
    /// about the part's middle `m`, with the partials enclosed over the part (an analytic
    /// kind's by the same formulas in a ring of values with their two partials, a NURBS
    /// surface's by [`NurbsSurface::partials_over_piece`]), met with the natural range of
    /// the part. A piece seen along its normal then has a width second order in its size.
    ///
    /// `None` when the box cannot be enclosed (as [`Surface::box_over`]).
    #[must_use]
    pub fn range_along(&self, dir: Vec3, uv: Extent2d) -> Option<Ivl> {
        self.along(dir, uv).map(|a| a.range)
    }

    /// [`Surface::range_along`] with the enclosures of the two partials of `dir . S` over
    /// the same box: where either excludes 0, `dir . S` has no critical point in `uv`, so
    /// over a region its extremes are on the region's boundary. A partial is the hull over
    /// the parts of the box (a NURBS surface's knot lines among them, so across a knot
    /// where it is only continuous the partial holds both sides' values).
    ///
    /// `None` when the box cannot be enclosed (as [`Surface::box_over`]).
    #[must_use]
    pub fn along(&self, dir: Vec3, uv: Extent2d) -> Option<Along> {
        let u = (uv.min().x, uv.max().x);
        let v = (uv.min().y, uv.max().y);
        let d = [Ivl::from(dir.x), Ivl::from(dir.y), Ivl::from(dir.z)];
        // The kind's own formula twice, in the ring of values with partials and in intervals.
        macro_rules! along {
            ($s:expr, $cu:expr, $cv:expr) => {{
                let s = $s;
                along_parts(
                    u,
                    v,
                    $cu,
                    $cv,
                    d,
                    |a, b, n| s.eval(a, b, n),
                    |a, b, n| s.eval(a, b, n),
                )
            }};
        }
        match self {
            Self::Plane(s) => along!(s, (None, 1), (None, 1)),
            Self::Cylinder(s) => along!(s, (Some(s.arcs()), 1), (None, 1)),
            Self::Cone(s) => along!(s, (Some(cone::U), 1), (None, 1)),
            Self::Sphere(s) => along!(s, (Some(sphere::U), 1), (Some(sphere::V), 1)),
            Self::Torus(s) => along!(s, (Some(torus::TURN), 1), (Some(torus::TURN), 1)),
            Self::Nurbs(n) => nurbs_along(n, d, uv),
            Self::Procedural(p) => procedural_along(p, d, uv),
        }
    }

    /// A box holding the normal vector `S_u x S_v` (not unit: its length is the area
    /// element) for every `(u, v)` in `uv`, certified as [`Surface::box_over`] is (outward
    /// interval arithmetic, never samples). Its direction is [`Surface::normal`]'s wherever
    /// that is defined; where the surface is degenerate (a cone's apex, a sphere's pole) the
    /// box holds the zero vector.
    ///
    /// Each part of the box (cut at the arc breaks of an analytic kind, at the knot lines of
    /// a NURBS surface) has its two partials enclosed over the part, an analytic kind's by
    /// its own formulas in a ring of values with their two partials, a NURBS surface's by
    /// [`NurbsSurface::partials_over_piece`]; the result is the hull over the parts, so
    /// across a knot where the surface is only continuous it holds both sides' normals.
    ///
    /// `None` when the box cannot be enclosed (as [`Surface::box_over`]) and for a
    /// procedural surface other than one that is exactly its net
    /// ([`Procedural::exact_net`](crate::Procedural::exact_net), a blend's), whose
    /// partials have no enclosure yet.
    #[must_use]
    pub fn normal_over(&self, uv: Extent2d) -> Option<Vec3<Ivl>> {
        let u = (uv.min().x, uv.max().x);
        let v = (uv.min().y, uv.max().y);
        macro_rules! normal {
            ($s:expr, $cu:expr, $cv:expr) => {{
                let s = $s;
                normal_parts(u, v, $cu, $cv, |a, b, n| s.eval(a, b, n))
            }};
        }
        match self {
            Self::Plane(s) => normal!(s, (None, 1), (None, 1)),
            Self::Cylinder(s) => normal!(s, (Some(s.arcs()), 1), (None, 1)),
            Self::Cone(s) => normal!(s, (Some(cone::U), 1), (None, 1)),
            Self::Sphere(s) => normal!(s, (Some(sphere::U), 1), (Some(sphere::V), 1)),
            Self::Torus(s) => normal!(s, (Some(torus::TURN), 1), (Some(torus::TURN), 1)),
            Self::Nurbs(n) => nurbs_normal(n, uv),
            Self::Procedural(p) => nurbs_normal(p.exact_net()?, uv),
        }
    }

    /// A box holding, for every `(u, v)` in `uv`, a positive multiple of the surface's normal
    /// `S_u x S_v`: [`Surface::normal_over`]'s, or an offset's read from its base
    /// ([`Offset`](crate::Offset)), whose own length is not the offset's. For what asks only
    /// which way the normal points.
    ///
    /// `None` as [`Surface::normal_over`], and for an offset past the box it was made over or
    /// not proved free of folds.
    #[must_use]
    pub fn normal_direction_over(&self, uv: Extent2d) -> Option<Vec3<Ivl>> {
        match self {
            Self::Procedural(p) => match p.definition() {
                Definition::Offset(o) => o.normal_direction_over(uv),
                _ => self.normal_over(uv),
            },
            _ => self.normal_over(uv),
        }
    }

    /// The point and partials to order 2 over every `(u, v)` in `uv`, certified: the hull
    /// of [`Patch::jet`] over the parts of the box cut at an analytic kind's arc breaks and
    /// a NURBS surface's knot lines, each part on its own piece's formula. Across a knot
    /// line where the surface is only continuous it holds both sides' partials (a
    /// mean-value form over the box still holds, [`Jet::hull`]).
    ///
    /// `None` when a part cannot be enclosed (as [`Patch::jet`]), and for a procedural
    /// surface, whose partials have no enclosure yet.
    #[must_use]
    pub fn jet_over(&self, uv: Extent2d) -> Option<Jet> {
        self.over_pieces(uv, Patch::jet, |a, b| a.hull(&b))
    }

    /// The point and first partials over `uv`, as [`Surface::jet_over`] encloses them, at
    /// about a third of its cost ([`Patch::jet1`]).
    #[must_use]
    pub fn jet1_over(&self, uv: Extent2d) -> Option<Jet1> {
        self.over_pieces(uv, Patch::jet1, |a, b| a.hull(&b))
    }

    /// `each` over the parts of `uv` (module docs: arc breaks, knot lines), joined.
    fn over_pieces<'s, R>(
        &'s self,
        uv: Extent2d,
        each: impl Fn(&Patch<'s>, Ivl, Ivl) -> Option<R>,
        join: impl Fn(R, R) -> R,
    ) -> Option<R> {
        let u = (uv.min().x, uv.max().x);
        let v = (uv.min().y, uv.max().y);
        let cut = |arcs_u: Option<Arcs>, arcs_v: Option<Arcs>| {
            Some((parts(u, (arcs_u, 1))?, parts(v, (arcs_v, 1))?))
        };
        let knots = |n: &NurbsSurface<3>| {
            let ends = |k: Vec<(f64, f64, usize)>| k.into_iter().map(|(a, b, _)| (a, b)).collect();
            Some((
                ends(knot_parts(n.knot_vector(ParamAxis::U), u.0, u.1)?),
                ends(knot_parts(n.knot_vector(ParamAxis::V), v.0, v.1)?),
            ))
        };
        let (us, vs): (Vec<Span>, Vec<Span>) = match self {
            Self::Plane(_) => cut(None, None)?,
            Self::Cylinder(s) => cut(Some(s.arcs()), None)?,
            Self::Cone(_) => cut(Some(cone::U), None)?,
            Self::Sphere(_) => cut(Some(sphere::U), Some(sphere::V))?,
            Self::Torus(_) => cut(Some(torus::TURN), Some(torus::TURN))?,
            Self::Nurbs(n) => knots(n)?,
            Self::Procedural(_) => return None,
        };
        let mut out: Option<R> = None;
        for &(u0, u1) in &us {
            for &(v0, v1) in &vs {
                let patch = Patch::at(self, Point2::new(u0, v0))?;
                let r = each(&patch, Ivl::new(u0, u1), Ivl::new(v0, v1))?;
                out = Some(match out {
                    None => r,
                    Some(o) => join(o, r),
                });
            }
        }
        out
    }
}

/// A part's ends in one parameter.
type Span = (f64, f64);

/// The componentwise hull of two interval vectors.
fn vec_hull(a: Vec3<Ivl>, b: Vec3<Ivl>) -> Vec3<Ivl> {
    Vec3::new(a.x.hull(b.x), a.y.hull(b.y), a.z.hull(b.z))
}

/// `Some(n)` when every component of `n` is finite.
fn finite_vec(n: Vec3<Ivl>) -> Option<Vec3<Ivl>> {
    (n.x.is_finite() && n.y.is_finite() && n.z.is_finite()).then_some(n)
}

/// The hull over the parts of `u x v` of `S_u x S_v` (see [`Surface::normal_over`]):
/// `eval_g` is the kind's formula in [`Grad`], each part with the arc that holds its start.
fn normal_parts(
    u: (f64, f64),
    v: (f64, f64),
    cut_u: (Option<Arcs>, usize),
    cut_v: (Option<Arcs>, usize),
    eval_g: impl Fn(Grad, Grad, Point2) -> Point3<Grad>,
) -> Option<Vec3<Ivl>> {
    let us = parts(u, cut_u)?;
    let vs = parts(v, cut_v)?;
    let one = Ivl::from(1.0);
    let zero = Ivl::from(0.0);
    let mut out: Option<Vec3<Ivl>> = None;
    for &(u0, u1) in &us {
        for &(v0, v1) in &vs {
            let g = eval_g(
                Grad {
                    f: Ivl::new(u0, u1),
                    u: one,
                    v: zero,
                },
                Grad {
                    f: Ivl::new(v0, v1),
                    u: zero,
                    v: one,
                },
                Point2::new(u0, v0),
            );
            let su = Vec3::new(g.x.u, g.y.u, g.z.u);
            let sv = Vec3::new(g.x.v, g.y.v, g.z.v);
            let n = finite_vec(su.cross(sv))?;
            out = Some(out.map_or(n, |o| vec_hull(o, n)));
        }
    }
    out
}

/// The hull of `S_u x S_v` of a NURBS surface over its knot-span parts of `uv`.
fn nurbs_normal(n: &NurbsSurface<3>, uv: Extent2d) -> Option<Vec3<Ivl>> {
    if let Some(d) = nurbs_domain(n)
        && let Periods::Over(r) = over_periods(d, uv, |e| nurbs_normal(n, e), vec_hull)
    {
        return r;
    }
    let ku = n.knot_vector(ParamAxis::U);
    let kv = n.knot_vector(ParamAxis::V);
    let us = knot_parts(ku, uv.min().x, uv.max().x)?;
    let vs = knot_parts(kv, uv.min().y, uv.max().y)?;
    let mut out: Option<Vec3<Ivl>> = None;
    for &(u0, u1, su) in &us {
        for &(v0, v1, sv) in &vs {
            let r = patch_normal(n, [su, sv], [Ivl::new(u0, u1), Ivl::new(v0, v1)], BISECT)?;
            out = Some(out.map_or(r, |o| vec_hull(o, r)));
        }
    }
    out
}

/// `S_u x S_v` of the piece on `span` over `uv`, bisected where the form cannot prove its
/// weights positive, `depth` times at most.
fn patch_normal(
    n: &NurbsSurface<3>,
    span: [usize; 2],
    uv: [Ivl; 2],
    depth: u32,
) -> Option<Vec3<Ivl>> {
    match n.partials_over_piece::<1>(span, uv, About::Middle) {
        Ok(j) => {
            let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
            finite_vec(Vec3::from(su).cross(Vec3::from(sv)))
        }
        Err(NurbsSurfaceError::Enclosure(EnclosureCause::WeightsNotPositive { .. }))
            if depth > 0 =>
        {
            let halves = halves(n, span, uv);
            let a = patch_normal(n, span, halves[0], depth - 1)?;
            let b = patch_normal(n, span, halves[1], depth - 1)?;
            Some(vec_hull(a, b))
        }
        Err(_) => None,
    }
}

/// The range of `dir . S` over a box and the ranges of its two partials there (see
/// [`Surface::along`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Along {
    /// Holds `dir . S(u, v)` over the box.
    pub range: Ivl,
    /// Holds `dir . S_u` over the box.
    pub du: Ivl,
    /// Holds `dir . S_v` over the box.
    pub dv: Ivl,
}

impl Along {
    /// The hull of two.
    fn hull(self, b: Self) -> Self {
        Self {
            range: self.range.hull(b.range),
            du: self.du.hull(b.du),
            dv: self.dv.hull(b.dv),
        }
    }
}

/// A value with its two partials, each an enclosure over the same box: the ring the kinds'
/// formulas are evaluated in to enclose their partials (forward-mode differentiation in
/// interval arithmetic). A quotient by a value that holds 0 is the whole line.
#[derive(Clone, Copy)]
struct Grad {
    f: Ivl,
    u: Ivl,
    v: Ivl,
}

impl Add for Grad {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        Self {
            f: self.f + b.f,
            u: self.u + b.u,
            v: self.v + b.v,
        }
    }
}

impl Sub for Grad {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        Self {
            f: self.f - b.f,
            u: self.u - b.u,
            v: self.v - b.v,
        }
    }
}

impl Mul for Grad {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        Self {
            f: self.f * b.f,
            u: self.u * b.f + self.f * b.u,
            v: self.v * b.f + self.f * b.v,
        }
    }
}

impl Div for Grad {
    type Output = Self;
    fn div(self, b: Self) -> Self {
        if !(b.f.lo > 0.0 || b.f.hi < 0.0) {
            let w = Ivl::whole();
            return Self { f: w, u: w, v: w };
        }
        // q = a / b, and (a / b)' = (a' - q b') / b.
        let q = self.f / b.f;
        Self {
            f: q,
            u: (self.u - q * b.u) / b.f,
            v: (self.v - q * b.v) / b.f,
        }
    }
}

impl Ring for Grad {
    fn lift(d: f64) -> Self {
        Self {
            f: Ivl::from(d),
            u: Ivl::from(0.0),
            v: Ivl::from(0.0),
        }
    }
}

/// The hull over the parts of `u x v` of each part's mean-value range along `d` (see
/// [`Surface::range_along`]): `eval_g` is the kind's formula in [`Grad`], `eval_i` in
/// intervals.
fn along_parts(
    u: (f64, f64),
    v: (f64, f64),
    cut_u: (Option<Arcs>, usize),
    cut_v: (Option<Arcs>, usize),
    d: [Ivl; 3],
    eval_g: impl Fn(Grad, Grad, Point2) -> Point3<Grad>,
    eval_i: impl Fn(Ivl, Ivl, Point2) -> Point3<Ivl>,
) -> Option<Along> {
    let us = parts(u, cut_u)?;
    let vs = parts(v, cut_v)?;
    let mut out: Option<Along> = None;
    for &(u0, u1) in &us {
        for &(v0, v1) in &vs {
            let (ui, vi) = (Ivl::new(u0, u1), Ivl::new(v0, v1));
            let near = Point2::new(u0, v0);
            let (mu, mv) = (ui.mid(), vi.mid());
            let one = Ivl::from(1.0);
            let zero = Ivl::from(0.0);
            let g = eval_g(
                Grad {
                    f: ui,
                    u: one,
                    v: zero,
                },
                Grad {
                    f: vi,
                    u: zero,
                    v: one,
                },
                near,
            );
            // The kind's formula in intervals over the part: tight where it is monotone per arc.
            let natural = dot_ivl(d, eval_i(ui, vi, near));
            let su = dot_ivl(d, Point3::new(g.x.u, g.y.u, g.z.u));
            let sv = dot_ivl(d, Point3::new(g.x.v, g.y.v, g.z.v));
            let m = dot_ivl(d, eval_i(Ivl::from(mu), Ivl::from(mv), near));
            let (hu, hv) = (ivl_half(ui, mu), ivl_half(vi, mv));
            let mean = m + su * Ivl::new(-hu, hu) + sv * Ivl::new(-hv, hv);
            let r = meet(mean, natural);
            if !r.is_finite() {
                return None;
            }
            let a = Along {
                range: r,
                du: su,
                dv: sv,
            };
            out = Some(out.map_or(a, |o| o.hull(a)));
        }
    }
    out
}

/// `d . p` in interval arithmetic.
fn dot_ivl(d: [Ivl; 3], p: Point3<Ivl>) -> Ivl {
    d[0] * p.x + d[1] * p.y + d[2] * p.z
}

/// The range along `d` of a NURBS surface over `uv`: the hull over its knot-span parts of
/// each part's mean-value range (see [`Surface::range_along`]).
fn nurbs_along(n: &NurbsSurface<3>, d: [Ivl; 3], uv: Extent2d) -> Option<Along> {
    if let Some(dom) = nurbs_domain(n)
        && let Periods::Over(r) = over_periods(dom, uv, |e| nurbs_along(n, d, e), Along::hull)
    {
        return r;
    }
    let ku = n.knot_vector(ParamAxis::U);
    let kv = n.knot_vector(ParamAxis::V);
    let us = knot_parts(ku, uv.min().x, uv.max().x)?;
    let vs = knot_parts(kv, uv.min().y, uv.max().y)?;
    let mut out: Option<Along> = None;
    for &(u0, u1, su) in &us {
        for &(v0, v1, sv) in &vs {
            let r = patch_along(n, d, [su, sv], [Ivl::new(u0, u1), Ivl::new(v0, v1)], BISECT)?;
            out = Some(out.map_or(r, |o| o.hull(r)));
        }
    }
    out
}

/// The mean-value range along `d` of the piece on `span` over `uv`, bisected where the
/// form cannot prove its weights positive, `depth` times at most.
fn patch_along(
    n: &NurbsSurface<3>,
    d: [Ivl; 3],
    span: [usize; 2],
    uv: [Ivl; 2],
    depth: u32,
) -> Option<Along> {
    let dot = |a: [Ivl; 3]| d[0] * a[0] + d[1] * a[1] + d[2] * a[2];
    let [u, v] = uv;
    let (mu, mv) = (u.mid(), v.mid());
    let whole = n.partials_over_piece::<1>(span, uv, About::Middle);
    let mid = n.partials_over_piece::<0>(span, [Ivl::from(mu), Ivl::from(mv)], About::Middle);
    match (whole, mid) {
        (Ok(j), Ok(m)) => {
            let (Some(su), Some(sv)) = (j.get(1, 0), j.get(0, 1)) else {
                return None;
            };
            // |x - m| over the part, each end rounded outward.
            let hu = Ivl::new(-ivl_half(u, mu), ivl_half(u, mu));
            let hv = Ivl::new(-ivl_half(v, mv), ivl_half(v, mv));
            let mean = dot(m.point()) + dot(su) * hu + dot(sv) * hv;
            let boxed = dot(j.point());
            let (du, dv) = (dot(su), dot(sv));
            Some(Along {
                range: meet(mean, boxed),
                du,
                dv,
            })
        }
        (Err(NurbsSurfaceError::Enclosure(EnclosureCause::WeightsNotPositive { .. })), _)
        | (_, Err(NurbsSurfaceError::Enclosure(EnclosureCause::WeightsNotPositive { .. })))
            if depth > 0 =>
        {
            let halves = halves(n, span, [u, v]);
            let a = patch_along(n, d, span, halves[0], depth - 1)?;
            let b = patch_along(n, d, span, halves[1], depth - 1)?;
            Some(a.hull(b))
        }
        _ => None,
    }
}

/// The distance from `m` to the far end of `t`, rounded up: `|x - m| <= this` over `t`.
fn ivl_half(t: Ivl, m: f64) -> f64 {
    let a = Ivl::from(t.hi) - Ivl::from(m);
    let b = Ivl::from(m) - Ivl::from(t.lo);
    a.hi.max(b.hi)
}

/// The meet of two enclosures of the same value (so they intersect); were rounding to
/// part them, the first stands.
fn meet(a: Ivl, b: Ivl) -> Ivl {
    let (lo, hi) = (a.lo.max(b.lo), a.hi.min(b.hi));
    if lo <= hi { Ivl::new(lo, hi) } else { a }
}

/// The hull of `eval` over the parts of `u × v`, each evaluated with the formula of the arc
/// that holds its start (its own arc: a part ends at the next break).
fn analytic(
    u: (f64, f64),
    v: (f64, f64),
    cut_u: (Option<Arcs>, usize),
    cut_v: (Option<Arcs>, usize),
    eval: impl Fn(Ivl, Ivl, Point2) -> Point3<Ivl>,
) -> Option<Extent3d> {
    analytic_with(u, v, cut_u, cut_v, eval, ivl_box, Extent3d::union)
}

/// [`analytic`] with the finish of each part (`fin`) and the join of the parts' results.
fn analytic_with<R>(
    u: (f64, f64),
    v: (f64, f64),
    cut_u: (Option<Arcs>, usize),
    cut_v: (Option<Arcs>, usize),
    eval: impl Fn(Ivl, Ivl, Point2) -> Point3<Ivl>,
    fin: impl Fn(Point3<Ivl>) -> Option<R>,
    join: impl Fn(R, R) -> R,
) -> Option<R> {
    let us = parts(u, cut_u)?;
    let vs = parts(v, cut_v)?;
    let mut out: Option<R> = None;
    for &(u0, u1) in &us {
        for &(v0, v1) in &vs {
            let b = fin(eval(
                Ivl::new(u0, u1),
                Ivl::new(v0, v1),
                Point2::new(u0, v0),
            ))?;
            out = Some(match out {
                None => b,
                Some(o) => join(o, b),
            });
        }
    }
    out
}

/// `[lo, hi]` cut at the breaks of `arcs` strictly inside it, and each piece in `per` equal
/// parts, consecutive parts sharing their ends bit for bit. A range over more than two
/// turns gives way to one whole turn (the surface over it is the same set). `None` when
/// the range is not finite or spans over a thousand turns.
fn parts((lo, hi): (f64, f64), (arcs, per): (Option<Arcs>, usize)) -> Option<Vec<(f64, f64)>> {
    let mut cuts = vec![lo];
    if let Some(a) = arcs {
        let breaks = a.breaks(lo, hi)?;
        if breaks.len() > 8 {
            // Breaks 0..=4 bound one whole turn.
            cuts = breaks.get(..5)?.to_vec();
        } else {
            cuts.extend(breaks);
            cuts.push(hi);
        }
    } else {
        cuts.push(hi);
    }
    let mut out = Vec::with_capacity((cuts.len() - 1) * per);
    for (&a, &b) in cuts.iter().zip(cuts.iter().skip(1)) {
        let n = if b > a { per } else { 1 };
        let mut prev = a;
        for i in 1..=n {
            let x = if i == n {
                b
            } else {
                (a + (b - a) * (i as f64 / n as f64)).clamp(prev, b)
            };
            out.push((prev, x));
            prev = x;
        }
    }
    Some(out)
}

/// The box of an interval point, `None` when a bound is not finite.
fn ivl_box(p: Point3<Ivl>) -> Option<Extent3d> {
    Extent3d::from_bounds(p.x.lo, p.y.lo, p.z.lo, p.x.hi, p.y.hi, p.z.hi)
}

/// A procedural surface's box: inside its net's box, the net's box (its control points
/// read, as a NURBS surface's are) widened outward by the net's bound; past it, interval
/// arithmetic on the definition, cut at the arc breaks of each turn as a torus is.
#[inline(never)]
fn procedural(p: &Procedural, uv: Extent2d) -> Option<Extent3d> {
    if let Some((n, bound)) = p.net_over(&uv) {
        let b = nurbs(n, uv)?;
        let (lo, hi) = (b.min(), b.max());
        let r = Ivl::new(-bound, bound);
        let w = |x: f64| Ivl::from(x) + r;
        let (l, h) = (
            Point3::new(w(lo.x), w(lo.y), w(lo.z)),
            Point3::new(w(hi.x), w(hi.y), w(hi.z)),
        );
        return Extent3d::from_bounds(l.x.lo, l.y.lo, l.z.lo, h.x.hi, h.y.hi, h.z.hi);
    }
    // A periodic direction's range brought into the period the net covers: the surface
    // over it is the same set, and a face's box past the seam by a rounding (a seam
    // pcurve at `-1e-16`) is then the net's, not the definition's interval form, which a
    // NURBS generator's spans make far wider or not finite.
    if let Periods::Over(b) = over_periods(p.domain(), uv, |e| procedural(p, e), Extent3d::union) {
        return b;
    }
    let (cu, cv) = p.cuts(PER_ARC);
    let u = (uv.min().x, uv.max().x);
    let v = (uv.min().y, uv.max().y);
    analytic(u, v, cu, cv, |a, b, n| p.eval(a, b, n))
}

/// A procedural surface's range along `d`: for a line or conic generator, the mean-value
/// form on the definition's closed form (as an analytic kind's); for a NURBS generator, the
/// net's range widened by its bound (inside its box) or the definition's interval range
/// (past it), with the partials left unbounded (the net's partials are not within the
/// bound of the definition's).
#[inline(never)]
fn procedural_along(p: &Procedural, d: [Ivl; 3], uv: Extent2d) -> Option<Along> {
    let u = (uv.min().x, uv.max().x);
    let v = (uv.min().y, uv.max().y);
    let (cu, cv) = p.cuts(1);
    if let Some(c) = p.closed_form() {
        return along_parts(
            u,
            v,
            cu,
            cv,
            d,
            |a, b, n| c.eval(a, b, n),
            |a, b, n| c.eval(a, b, n),
        );
    }
    let range = if let Some((n, bound)) = p.net_over(&uv) {
        let r = nurbs_along(n, d, uv)?.range;
        let m = |x: Ivl| Ivl::from(x.mag());
        let pad = (m(d[0]) + m(d[1]) + m(d[2])) * Ivl::from(bound);
        r + Ivl::new(-pad.hi, pad.hi)
    } else {
        analytic_with(
            u,
            v,
            cu,
            cv,
            |a, b, n| p.eval(a, b, n),
            |q| {
                let r = d[0] * q.x + d[1] * q.y + d[2] * q.z;
                r.is_finite().then_some(r)
            },
            Ivl::hull,
        )?
    };
    Some(Along {
        range,
        du: Ivl::whole(),
        dv: Ivl::whole(),
    })
}

/// Whether a range needed splitting into its period, and if it did, the joined result.
enum Periods<T> {
    /// No direction needed it: the caller works on `uv` itself.
    Within,
    /// The joined result over the parts; `None` when a part had none.
    Over(Option<T>),
}

/// `f` over the parts of `uv` taken by whole periods into `d`'s base period in each
/// periodic direction, joined by `join`: [`Periods::Within`] when no direction needs it
/// (the range is in its period, or the direction is not periodic).
/// The parts hold every parameter of `uv` taken into the period, so an enclosure over
/// them holds the surface's values over `uv`.
fn over_periods<T>(
    d: UvDomain,
    uv: Extent2d,
    mut f: impl FnMut(Extent2d) -> Option<T>,
    join: impl Fn(T, T) -> T,
) -> Periods<T> {
    let (us, vs) = (
        d.u.wrapped(uv.min().x, uv.max().x),
        d.v.wrapped(uv.min().y, uv.max().y),
    );
    if us.is_none() && vs.is_none() {
        return Periods::Within;
    }
    let us = us.unwrap_or_else(|| vec![(uv.min().x, uv.max().x)]);
    let vs = vs.unwrap_or_else(|| vec![(uv.min().y, uv.max().y)]);
    let mut out: Option<T> = None;
    for &(u0, u1) in &us {
        for &(v0, v1) in &vs {
            let Some(b) = Extent2d::from_bounds(u0, v0, u1, v1).and_then(&mut f) else {
                return Periods::Over(None);
            };
            out = Some(match out {
                Some(o) => join(o, b),
                None => b,
            });
        }
    }
    Periods::Over(out)
}

/// A NURBS surface's parameter domain, periodic in a direction its period was proved in;
/// `None` where it has no period (no range needs taking into one).
fn nurbs_domain(n: &NurbsSurface<3>) -> Option<UvDomain> {
    (n.period(ParamAxis::U).is_some() || n.period(ParamAxis::V).is_some())
        .then(|| UvDomain::new(n.param_domain(ParamAxis::U), n.param_domain(ParamAxis::V)))
}

/// A NURBS surface's box: each knot-span patch of the box enclosed on its piece, met with
/// the control hull where it holds; the hull alone past [`MAX_PATCHES`].
fn nurbs(n: &NurbsSurface<3>, uv: Extent2d) -> Option<Extent3d> {
    if let Some(d) = nurbs_domain(n)
        && let Periods::Over(b) = over_periods(d, uv, |e| nurbs(n, e), Extent3d::union)
    {
        return b;
    }
    let ku = n.knot_vector(ParamAxis::U);
    let kv = n.knot_vector(ParamAxis::V);
    let us = knot_parts(ku, uv.min().x, uv.max().x)?;
    let vs = knot_parts(kv, uv.min().y, uv.max().y)?;
    let hull = control_hull(n, uv);
    if us.len().saturating_mul(vs.len()) > MAX_PATCHES
        && let Some(h) = hull
    {
        return Some(h);
    }
    let mut out: Option<Extent3d> = None;
    for &(u0, u1, su) in &us {
        for &(v0, v1, sv) in &vs {
            let b = patch(n, [su, sv], [Ivl::new(u0, u1), Ivl::new(v0, v1)], BISECT)?;
            out = Some(out.map_or(b, |o| o.union(b)));
        }
    }
    let out = out?;
    // Both hold the surface, so they meet; were rounding to part them, the enclosure stands.
    Some(hull.and_then(|h| out.intersect(h)).unwrap_or(out))
}

/// `[lo, hi]` cut at the distinct knots strictly inside it, each part with the span whose
/// piece holds it (past an end, the end span: the surface continues it). `None` when the
/// range is not finite.
fn knot_parts(k: &KnotVector, lo: f64, hi: f64) -> Option<Vec<(f64, f64, usize)>> {
    if !(lo.is_finite() && hi.is_finite() && lo <= hi) {
        return None;
    }
    let knots = k.knots();
    let (a, b) = (
        knots.partition_point(|&x| x <= lo),
        knots.partition_point(|&x| x < hi),
    );
    // `a > b` for a range of zero width on a knot: none lie strictly inside.
    let inner = knots.get(a..b.max(a)).unwrap_or_default();
    let mut cuts = vec![lo];
    for &x in inner {
        if cuts.last() != Some(&x) {
            cuts.push(x);
        }
    }
    cuts.push(hi);
    cuts.iter()
        .zip(cuts.iter().skip(1))
        .map(|(&a, &b)| Some((a, b, k.span(a, Approach::Above).ok()?)))
        .collect()
}

/// `uv` cut in two across the side that is wider relative to its knot span, so a net whose
/// spans differ in length (a spine parametrised over `-5..5` against a section over `0..1`)
/// is split where its form is coarse, not where its parameter happens to run longer. Equal
/// spans cut exactly as by raw width.
fn halves(n: &NurbsSurface<3>, span: [usize; 2], uv: [Ivl; 2]) -> [[Ivl; 2]; 2] {
    let width = |axis, s: usize| {
        let k = n.knot_vector(axis).knots();
        match (k.get(s), k.get(s + 1)) {
            (Some(a), Some(b)) if b > a => b - a,
            _ => 1.0,
        }
    };
    let [u, v] = uv;
    let ru = (u.hi - u.lo) / width(ParamAxis::U, span[0]);
    let rv = (v.hi - v.lo) / width(ParamAxis::V, span[1]);
    if ru >= rv {
        let m = u.mid();
        [[Ivl::new(u.lo, m), v], [Ivl::new(m, u.hi), v]]
    } else {
        let m = v.mid();
        [[u, Ivl::new(v.lo, m)], [u, Ivl::new(m, v.hi)]]
    }
}

/// The box of the piece on `span` over `uv`, bisected (the wider side first) where the
/// form cannot prove its weights positive, `depth` times at most.
fn patch(n: &NurbsSurface<3>, span: [usize; 2], uv: [Ivl; 2], depth: u32) -> Option<Extent3d> {
    match n.partials_over_piece::<0>(span, uv, About::Middle) {
        Ok(j) => {
            let p = j.point();
            Extent3d::from_bounds(p[0].lo, p[1].lo, p[2].lo, p[0].hi, p[1].hi, p[2].hi)
        }
        Err(NurbsSurfaceError::Enclosure(EnclosureCause::WeightsNotPositive { .. }))
            if depth > 0 =>
        {
            let halves = halves(n, span, uv);
            let a = patch(n, span, halves[0], depth - 1)?;
            let b = patch(n, span, halves[1], depth - 1)?;
            Some(a.union(b))
        }
        Err(_) => None,
    }
}

/// The box of the control points acting on `uv` (spans `span(lo) - p ..= span(hi)` each
/// way), which holds the surface there when every weight among them is positive (the
/// convex-hull property); `None` when `uv` leaves the domain (the continuation past it is
/// not in the hull) or a weight is not positive. Exact: a min and max of stored values.
fn control_hull(n: &NurbsSurface<3>, uv: Extent2d) -> Option<Extent3d> {
    let d = n.domain();
    let inside = d.min().x <= uv.min().x
        && uv.max().x <= d.max().x
        && d.min().y <= uv.min().y
        && uv.max().y <= d.max().y;
    if !inside {
        return None;
    }
    let range = |axis: ParamAxis, lo: f64, hi: f64| -> Option<(usize, usize)> {
        let k = n.knot_vector(axis);
        let (a, p) = (k.span(lo, Approach::Above).ok()?, k.degree());
        let b = k.span(hi, Approach::Below).ok()?;
        let first = a.checked_sub(p)?;
        if lo == hi {
            // at a knot as often as the degree one row alone carries the surface
            let at = |i: usize| k.knots().get(i) == Some(&lo);
            if at(first + 1) {
                return Some((first, first));
            }
            if a <= b && at(b + p) {
                return Some((b, b));
            }
        }
        Some((first, b.max(a)))
    };
    let (i0, i1) = range(ParamAxis::U, uv.min().x, uv.max().x)?;
    let (j0, j1) = range(ParamAxis::V, uv.min().y, uv.max().y)?;
    let pts = n.points();
    let w = n.weights();
    let mut corners = Vec::with_capacity((i1 - i0 + 1) * (j1 - j0 + 1));
    for i in i0..=i1 {
        for j in j0..=j1 {
            if let Some(w) = w
                && w.get(i, j)?.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater)
            {
                return None;
            }
            let p = pts.get(i, j)?;
            corners.push(Point3::new(p[0], p[1], p[2]));
        }
    }
    Extent3d::hull(corners)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Cone, Cylinder, Plane, Sphere, Torus};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::Vec3;
    use std::sync::Arc;

    fn mm(x: f64) -> Length {
        Length::from_mm(x)
    }

    /// Every sampled point (with a relative slack for the f64 evaluation's own rounding)
    /// lies in the box.
    fn holds(s: &Surface, uv: Extent2d) -> Extent3d {
        let b = s
            .box_over(uv)
            .unwrap_or_else(|| panic!("no box for {uv:?}"));
        let n = 40;
        for i in 0..=n {
            for j in 0..=n {
                let t = |a: f64, b: f64, k: usize| a + (b - a) * (k as f64 / n as f64);
                let p = s.point(Point2::new(
                    t(uv.min().x, uv.max().x, i),
                    t(uv.min().y, uv.max().y, j),
                ));
                let slack = 1e-12 * (1.0 + p.x.abs().max(p.y.abs()).max(p.z.abs()));
                let grown = b.expanded(slack).unwrap_or(b);
                assert!(
                    grown.contains_point(p, 0.0),
                    "{p:?} outside {b:?} over {uv:?}"
                );
            }
        }
        b
    }

    fn frame() -> Frame {
        Frame::new(
            Point3::new(1.0, 2.0, -3.0),
            Vec3::new(0.3, -0.2, 0.9),
            Vec3::new(1.0, 0.1, 0.0),
        )
        .unwrap_or_else(|| panic!("frame"))
    }

    fn uv(a: f64, b: f64, c: f64, d: f64) -> Extent2d {
        Extent2d::from_bounds(a, b, c, d).unwrap_or_else(|| panic!("box"))
    }

    #[test]
    fn analytic_boxes_hold_the_surface() {
        let f = frame();
        let kinds: Vec<(Surface, Extent2d)> = vec![
            (Plane::new(f).into(), uv(-2.0, -1.0, 3.0, 0.5)),
            (
                Cylinder::new(f, mm(1.5), Sense::Forward)
                    .unwrap_or_else(|e| panic!("{e}"))
                    .into(),
                uv(0.3, -1.0, 7.9, 2.0),
            ),
            (
                Cone::new(f, mm(1.0), 0.4, Sense::Reversed)
                    .unwrap_or_else(|e| panic!("{e}"))
                    .into(),
                uv(-0.1, 0.0, 0.8, 2.0),
            ),
            (
                Sphere::new(f, mm(2.0), Sense::Forward)
                    .unwrap_or_else(|e| panic!("{e}"))
                    .into(),
                uv(0.1, 0.05, 0.6, 0.95),
            ),
            (
                Torus::new(f, mm(3.0), mm(1.0), Sense::Forward)
                    .unwrap_or_else(|e| panic!("{e}"))
                    .into(),
                uv(-0.2, 0.3, 0.45, 1.2),
            ),
        ];
        for (s, b) in &kinds {
            holds(s, *b);
            // A point box holds as well.
            holds(s, uv(b.min().x, b.min().y, b.min().x, b.min().y));
        }
    }

    /// The normal box over `uv` holds the point normal at every sample, and the point normal
    /// (a point box's) is along the kind's own unit normal, same way.
    fn normal_holds(s: &Surface, uv: Extent2d) {
        let wide = s
            .normal_over(uv)
            .unwrap_or_else(|| panic!("no normal box for {uv:?}"));
        let n = 12;
        for i in 0..=n {
            for j in 0..=n {
                let t = |a: f64, b: f64, k: usize| a + (b - a) * (k as f64 / n as f64);
                let q = Point2::new(t(uv.min().x, uv.max().x, i), t(uv.min().y, uv.max().y, j));
                let at = s
                    .normal_over(
                        Extent2d::from_bounds(q.x, q.y, q.x, q.y).unwrap_or_else(|| panic!("box")),
                    )
                    .unwrap_or_else(|| panic!("no point normal at {q:?}"));
                let m = Vec3::new(at.x.mid(), at.y.mid(), at.z.mid());
                let len = m.length();
                let slack = 1e-9 * (1.0 + len);
                for (c, w) in [(m.x, wide.x), (m.y, wide.y), (m.z, wide.z)] {
                    assert!(
                        w.lo - slack <= c && c <= w.hi + slack,
                        "{m:?} outside {wide:?} at {q:?}"
                    );
                }
                let unit = s
                    .normal(q, [Approach::Above, Approach::Above])
                    .unwrap_or_else(|| panic!("no normal at {q:?}"));
                let cross = m.cross(unit.as_vec()).length();
                assert!(
                    cross <= 1e-9 * (1.0 + len),
                    "{m:?} not along {unit:?} at {q:?}"
                );
                assert!(
                    m.dot(unit.as_vec()) > 0.0,
                    "{m:?} against {unit:?} at {q:?}"
                );
            }
        }
    }

    #[test]
    fn normal_boxes_hold_the_normal() {
        let f = frame();
        let t = Torus::new(f, mm(3.0), mm(1.0), Sense::Forward).unwrap_or_else(|e| panic!("{e}"));
        let tn: Surface = Arc::new(
            t.to_nurbs(&uv(0.0, 0.0, 1.0, 1.0))
                .unwrap_or_else(|e| panic!("{e}")),
        )
        .into();
        let kinds: Vec<(Surface, Extent2d)> = vec![
            (Plane::new(f).into(), uv(-2.0, -1.0, 3.0, 0.5)),
            (
                Cylinder::new(f, mm(1.5), Sense::Reversed)
                    .unwrap_or_else(|e| panic!("{e}"))
                    .into(),
                uv(0.3, -1.0, 7.9, 2.0),
            ),
            (
                Cone::new(f, mm(1.0), 0.4, Sense::Reversed)
                    .unwrap_or_else(|e| panic!("{e}"))
                    .into(),
                uv(-0.1, 0.0, 0.8, 2.0),
            ),
            (
                Sphere::new(f, mm(2.0), Sense::Forward)
                    .unwrap_or_else(|e| panic!("{e}"))
                    .into(),
                uv(0.1, 0.05, 0.6, 0.95),
            ),
            (t.into(), uv(-0.2, 0.3, 0.45, 1.2)),
            (tn.clone(), uv(0.1, 0.2, 0.3, 0.9)),
            (tn, uv(0.0, 0.0, 1.0, 1.0)),
        ];
        for (s, b) in &kinds {
            normal_holds(s, *b);
        }
    }

    #[test]
    fn a_full_turn_of_a_cylinder_is_tight() {
        let c: Surface = Cylinder::new(frame(), mm(1.0), Sense::Forward)
            .unwrap_or_else(|e| panic!("{e}"))
            .into();
        let period = 2.0 * core::f64::consts::PI;
        let b = holds(&c, uv(0.0, 0.0, period, 1.0));
        // The exact box of a unit circle's turn, one unit high along the axis, is the
        // circle's extent per side plus the height's share; quarters of quarter arcs keep the
        // interval form within 25% of each side of the exact one.
        let f = frame();
        let z = f.z();
        let exact = |zc: f64| 2.0 * (1.0 - zc * zc).max(0.0).sqrt() + zc.abs();
        let size = b.size();
        for (got, zc) in [(size.x, z.x), (size.y, z.y), (size.z, z.z)] {
            assert!(got <= 1.25 * exact(zc), "{got} against {}", exact(zc));
        }
        // Many turns give the box of one (up to the breaks' own rounding).
        let many = holds(&c, uv(-50.0 * period, 0.0, 50.0 * period, 1.0));
        assert!(many.size().x <= 1.0001 * size.x, "{many:?} against {b:?}");
        assert!(c.box_over(uv(0.0, 0.0, 1e4 * period, 1.0)).is_none());
    }

    #[test]
    fn nurbs_boxes_hold_the_surface() {
        let t =
            Torus::new(frame(), mm(3.0), mm(1.0), Sense::Forward).unwrap_or_else(|e| panic!("{e}"));
        let n: Surface = Arc::new(
            t.to_nurbs(&uv(0.0, 0.0, 1.0, 1.0))
                .unwrap_or_else(|e| panic!("{e}")),
        )
        .into();
        let whole = holds(&n, uv(0.0, 0.0, 1.0, 1.0));
        holds(&n, uv(0.1, 0.2, 0.3, 0.9));
        holds(&n, uv(0.25, 0.25, 0.25, 0.25));
        // Past the domain the end pieces continue; no control hull bounds them.
        holds(&n, uv(-0.2, 0.9, 0.1, 1.3));
        // The torus's own box is exact (tight cos and sin on the arcs); the NURBS one's is the
        // quarter arcs' control hull, up to 12 percent wider on this torus.
        let a = holds(&Surface::from(t), uv(0.0, 0.0, 1.0, 1.0));
        assert!(
            a.size().x <= whole.size().x && whole.size().x <= 1.12 * a.size().x,
            "{whole:?} against {a:?}"
        );
    }

    /// A NURBS torus's pieces are its knot-span patches, each holding its own part of the
    /// surface and inside the whole box; their union is the whole box, and every piece is far
    /// smaller than it. An analytic kind is one piece, its box.
    #[test]
    fn piece_boxes_are_the_knot_span_patches() {
        let t =
            Torus::new(frame(), mm(3.0), mm(1.0), Sense::Forward).unwrap_or_else(|e| panic!("{e}"));
        let n: Surface = Arc::new(
            t.to_nurbs(&uv(0.0, 0.0, 1.0, 1.0))
                .unwrap_or_else(|e| panic!("{e}")),
        )
        .into();
        let all = uv(0.0, 0.0, 1.0, 1.0);
        let whole = holds(&n, all);
        let Surface::Nurbs(net) = &n else {
            panic!("a NURBS surface")
        };
        let spans = |axis| {
            let k = net.knot_vector(axis).knots();
            k.windows(2).filter(|w| w[1] > w[0]).count()
        };
        let pieces = n.piece_boxes(all).unwrap_or_else(|| panic!("pieces"));
        assert_eq!(pieces.len(), spans(ParamAxis::U) * spans(ParamAxis::V));
        assert!(pieces.len() > 1, "{}", pieces.len());
        let mut union: Option<Extent3d> = None;
        for b in &pieces {
            assert!(b.is_contained_by(&whole, 1e-12), "{b:?} past {whole:?}");
            assert!(b.size().length() < 0.75 * whole.size().length(), "{b:?}");
            union = Some(union.map_or(*b, |u| u.union(*b)));
        }
        let union = union.unwrap_or_else(|| panic!("no piece"));
        assert!(
            whole.is_contained_by(&union, 1e-12),
            "{union:?} against {whole:?}"
        );
        let s = Surface::from(t);
        assert_eq!(s.piece_boxes(all), s.box_over(all).map(|b| vec![b]));
    }

    /// Every sampled `dir . S` (with the evaluation's own rounding as slack) lies in the
    /// range; a flat NURBS piece seen along its normal is far narrower than its box.
    #[test]
    fn ranges_along_a_direction_hold_the_surface() {
        let t =
            Torus::new(frame(), mm(3.0), mm(1.0), Sense::Forward).unwrap_or_else(|e| panic!("{e}"));
        let nurbs: Surface = Arc::new(
            t.to_nurbs(&uv(0.0, 0.0, 1.0, 1.0))
                .unwrap_or_else(|e| panic!("{e}")),
        )
        .into();
        let dirs = [
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.3, -0.5, 0.8),
            Vec3::new(-2.0, 0.25, 0.1),
        ];
        let kinds = [
            (Surface::from(t), uv(0.2, 0.1, 5.0, 4.0)),
            (nurbs, uv(0.1, 0.2, 0.9, 0.7)),
            (
                Surface::from(
                    Sphere::new(frame(), mm(2.0), Sense::Forward).unwrap_or_else(|e| panic!("{e}")),
                ),
                uv(0.3, -0.4, 2.0, 0.9),
            ),
        ];
        for (s, e) in &kinds {
            for d in dirs {
                let r = s.range_along(d, *e).unwrap_or_else(|| panic!("no range"));
                let n = 30;
                for i in 0..=n {
                    for j in 0..=n {
                        let f = |a: f64, b: f64, k: usize| a + (b - a) * (k as f64 / n as f64);
                        let p = s.point(Point2::new(
                            f(e.min().x, e.max().x, i),
                            f(e.min().y, e.max().y, j),
                        ));
                        let x = d.x * p.x + d.y * p.y + d.z * p.z;
                        assert!(r.lo - 1e-12 <= x && x <= r.hi + 1e-12, "{x} outside {r:?}");
                    }
                }
            }
        }
    }

    /// At a knot as often as the degree one row of control points alone carries the surface:
    /// a collapsed side's hull is its one point, not the patch beside it.
    #[test]
    fn a_hull_at_a_full_knot_is_its_own_rows() {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::Net;
        let knots =
            |p: usize, k: &[f64]| KnotVector::new(p, k.to_vec()).unwrap_or_else(|e| panic!("{e}"));
        let ku = knots(2, &[0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]);
        let pts = (0..5)
            .flat_map(|i| {
                let x = f64::from(i);
                [[x, 0.0, 1.0], [x, x, 1.0 + x * x]]
            })
            .collect();
        let net = Net::new(5, 2, pts).unwrap_or_else(|e| panic!("{e}"));
        let n = NurbsSurface::new(ku, knots(1, &[0.0, 0.0, 1.0, 1.0]), net, None)
            .unwrap_or_else(|e| panic!("{e}"));
        let hull = |a: f64, b: f64| {
            let h = control_hull(&n, uv(a, 0.0, b, 1.0)).unwrap_or_else(|| panic!("no hull"));
            (h.min().x, h.max().x)
        };
        for (u, row) in [(0.0, 0.0), (0.5, 2.0), (1.0, 4.0)] {
            assert_eq!(hull(u, u), (row, row));
        }
        assert_eq!(hull(0.25, 0.25), (0.0, 2.0));
        assert_eq!(hull(0.0, 0.25), (0.0, 2.0));
        assert_eq!(hull(0.25, 0.75), (0.0, 4.0));
    }

    #[test]
    fn a_flat_piece_along_its_normal_has_second_order_width() {
        // A bilinear patch z = 0.01 u v over [0, 1]^2 as a NURBS surface.
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::Net;
        let k = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap_or_else(|e| panic!("{e}"));
        let pts = Net::new(
            2,
            2,
            vec![
                [0.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [1.0, 0.0, 0.0],
                [1.0, 1.0, 0.01],
            ],
        )
        .unwrap_or_else(|e| panic!("{e}"));
        let n: Surface =
            Arc::new(NurbsSurface::new(k.clone(), k, pts, None).unwrap_or_else(|e| panic!("{e}")))
                .into();
        let z = Vec3::new(0.0, 0.0, 1.0);
        let r = n
            .range_along(z, uv(0.0, 0.0, 1.0, 1.0))
            .unwrap_or_else(|| panic!("range"));
        assert!(r.lo <= 0.0 && r.hi >= 0.01 && r.hi - r.lo < 0.02, "{r:?}");
    }

    /// A sphere's boxes are the exact extrema of the kind where they are closed form: an
    /// octant is `[0, r]` on each axis, the whole sphere `[-r, r]`, to rounding, and the
    /// range along an axis of the frame is its own extent.
    #[test]
    fn a_spheres_extrema_are_exact() {
        let r = 1.5;
        let axes = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap_or_else(|| panic!("frame"));
        let s: Surface = Sphere::new(axes, mm(r), Sense::Forward)
            .unwrap_or_else(|e| panic!("{e}"))
            .into();
        let close = |a: f64, b: f64| (a - b).abs() <= 1e-13;
        // The whole sphere.
        let b = holds(&s, uv(0.0, 0.0, 1.0, 1.0));
        for (lo, hi) in [
            (b.min().x, b.max().x),
            (b.min().y, b.max().y),
            (b.min().z, b.max().z),
        ] {
            assert!(close(lo, -r) && close(hi, r), "{b:?}");
        }
        // The octant over the first quarter turn and the northern half.
        let b = holds(&s, uv(0.0, 0.5, 0.25, 1.0));
        assert!(close(b.min().x, 0.0) && close(b.max().x, r), "{b:?}");
        assert!(close(b.min().y, 0.0) && close(b.max().y, r), "{b:?}");
        assert!(close(b.min().z, 0.0) && close(b.max().z, r), "{b:?}");
        // The range along z over the whole sphere, and along x over the octant.
        let z = s
            .range_along(Vec3::new(0.0, 0.0, 1.0), uv(0.0, 0.0, 1.0, 1.0))
            .unwrap_or_else(|| panic!("range"));
        assert!(close(z.lo, -r) && close(z.hi, r), "{z:?}");
        let x = s
            .range_along(Vec3::new(1.0, 0.0, 0.0), uv(0.0, 0.5, 0.25, 1.0))
            .unwrap_or_else(|| panic!("range"));
        assert!(close(x.lo, 0.0) && close(x.hi, r), "{x:?}");
    }

    /// A cylinder's and a torus's boxes along their own frame's axes are tight too: a quarter
    /// turn of a cylinder of radius `r` and height `h` is `[0, r] x [0, r] x [0, h]`.
    #[test]
    fn a_cylinder_quarter_is_exact() {
        let axes = Frame::new(
            Point3::new(1.0, -2.0, 3.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap_or_else(|| panic!("frame"));
        let c: Surface = Cylinder::new(axes, mm(2.0), Sense::Forward)
            .unwrap_or_else(|e| panic!("{e}"))
            .into();
        let period = 2.0 * core::f64::consts::PI * 2.0;
        let b = holds(&c, uv(0.0, 0.0, period / 4.0, 5.0));
        let close = |a: f64, b: f64| (a - b).abs() <= 1e-12;
        assert!(close(b.min().x, 1.0) && close(b.max().x, 3.0), "{b:?}");
        assert!(close(b.min().y, -2.0) && close(b.max().y, 0.0), "{b:?}");
        assert!(close(b.min().z, 3.0) && close(b.max().z, 8.0), "{b:?}");
    }

    /// A cylinder's formula changes at its quarter arcs round `u` and nowhere in `v`; a
    /// sphere's at its quarter arcs in `u` and its half turn in `v`; a plane's nowhere. Only
    /// the breaks strictly inside the range are named.
    #[test]
    fn piece_breaks_are_the_arc_breaks_inside_the_range() {
        use core::f64::consts::PI;
        let f = Frame::WORLD;
        let r = 18.0;
        let cyl: Surface = Cylinder::new(f, mm(r), Sense::Forward)
            .unwrap_or_else(|e| panic!("{e}"))
            .into();
        let q = PI * r / 2.0;
        let got = cyl
            .piece_breaks(ParamAxis::U, -2.0 * q, 2.0 * q)
            .unwrap_or_default();
        let want = [-q, 0.0, q];
        assert_eq!(got.len(), want.len(), "{got:?}");
        for (g, w) in got.iter().zip(want) {
            assert!((g - w).abs() <= 1e-12 * r, "{got:?}");
        }
        assert_eq!(cyl.piece_breaks(ParamAxis::U, 0.0, q), Some(Vec::new()));
        assert_eq!(cyl.piece_breaks(ParamAxis::V, -5.0, 20.0), Some(Vec::new()));
        assert_eq!(cyl.piece_breaks(ParamAxis::U, f64::NAN, 1.0), None);
        let plane: Surface = Plane::new(f).into();
        assert_eq!(
            plane.piece_breaks(ParamAxis::U, -9.0, 9.0),
            Some(Vec::new())
        );
        let sphere: Surface = Sphere::new(f, mm(2.0), Sense::Forward)
            .unwrap_or_else(|e| panic!("{e}"))
            .into();
        let u = sphere
            .piece_breaks(ParamAxis::U, 0.1, 0.9)
            .unwrap_or_default();
        assert_eq!(u.len(), 3, "{u:?}");
    }
}
