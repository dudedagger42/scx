// Written for solidcorex. Apache-2.0.
//! A surface of extrusion lying in a plane (row `PT64c`; research 88, `PT64c` as built):
//! the pin's `surface::surf_of_extrusion::plane_patch` in scx's shape.
//!
//! The extrusion `S(u, v) = G(u) + v E` over its extent `[u0, u1] x [v0, v1]` lies in the
//! plane, within the tolerance, when every point `G(u)` of the generator over `[u0, u1]` is
//! within `h` of the plane and `|v| |n . E| <= w` over `[v0, v1]`, with `h + w` and their
//! rounding within the tolerance. `h` is bounded on the generator's own data, so the answer
//! is certified, not sampled: a line's ends, a conic's centre and semi-diameters
//! (`|n . (o - p)| + |n . a| + |n . b|`), a NURBS curve's control points of the spans that
//! meet `[u0, u1]` (with positive weights a rational curve lies in their convex hull). The
//! pin's `certify_in_plane` bounds the same two parts on the same control points, to the
//! working precision; here the bar is the pair's tolerance, as for two planes.
//!
//! The answer is [`Intersection::Coincident`]: the extrusion's extent carried into the
//! plane's uv and cut to the plane's extent. The image of a piece `[a, b] x [v0, v1]` is
//! affine in `(u, v)` along `v` exactly (`E` is a constant vector) and along `u` when the
//! generator's piece runs along its chord: each piece is halved until its plane uv at a
//! quarter, the middle and three quarters of `u` lies within half the tolerance of the
//! chord's (the general field path's rule for its coincident squares,
//! `general::field` `overlap`, which samples the same way). Each piece's quadrilateral is
//! clipped to the plane's extent (Sutherland and Hodgman) and carried back by the inverse
//! of the piece's affine map, so the pieces are convex polygons in both uv, vertex for
//! vertex, as the closed forms' other coincident answers.
//!
//! | pin | here |
//! |---|---|
//! | `certify_in_plane`, `generator_in_plane` (control net within the working precision) | [`in_plane`]'s bound (control data within the tolerance), certified |
//! | `net_points` (the split's rounding of the control net) | not needed: the bound reads the stored control points of the spans that meet the range, not a split |
//! | the region `R = I cut to D` (monotone sweep, slab), its boundary curves, `close_ring`, `merged_corner`, vertex merges | the pieces cut to the plane's extent: the boolean takes a coincident region's boundary from its lying edges (`scx_boolean` stage 4), not from the intersection |
//! | ranges of the generator in the plane, `past_end`, `extended_ranges`, the point solutions beside them | Open: an extrusion only partly in the plane meets it along curves (the directrices where it leaves) as well as over a region, which [`Intersection`] cannot hold together; such a pair stays [`Closed::General`] |
//!
//! A plane across the sweep (PF543; research 88, `PF543` as built): the pin's
//! `IntersectWithPlane` branch for a planar generator whose plane is parallel to the cutting
//! one (`Perpendicular`, `Independent`), there the generator projected along `E`
//! (`create_plane_projection`), here for any NURBS generator (no planarity needed). The
//! section is the affine image `P(G)`, `P(x) = x + E (n . (p0 - x)) / (n . E)`: a NURBS
//! curve with the generator's knots and weights and `P` of its control points, exact up to
//! `P`'s rounding. It is certified on the same control points: their `v` (where each is
//! carried to) inside the sweep's extent and their plane uv inside the plane's, so the
//! curve, in their hull, is in both. A plane past the sweep by more than the tolerance
//! meets nothing ([`Intersection::Empty`]); one through the sweep's end stays
//! [`Closed::General`]. [`ruled`] takes scx's own extrude of a NURBS generator, a ruled
//! net of two rows one vector apart (within `off`), as the same extrusion: the pin's
//! `IsNurbSurfaceSurfOfExtrusion`.
//!
//! | pin | here |
//! |---|---|
//! | `IsNurbSurfaceSurfOfExtrusion` (any net whose rows are translates) | [`ruled`]: a net of degree 1 and two rows along the sweep, the rows' difference within `off` of one vector (scx's extrude makes no other extrusion net) |
//! | the plane's distance along `E` snapped to the sweep's ends within `tol` | not snapped: a plane within the tolerance of an end is [`Closed::General`], a plane past it [`Intersection::Empty`] |
//! | the projected curve's box against the plane's, then `trim_curve_to_plane_domain` | every carried control point inside the plane's extent, else [`Closed::General`] (no trim) |

use std::sync::Arc;

use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Extrusion, Generator, Plane, Surface};

use super::section::Order;
use super::{Contact, Intersection, IntersectionCurve, Overlap};

/// The relative rounding allowed each bound's terms: well above the rounding of a dot
/// product of a few terms (a few `gamma(8)`), well below any tolerance.
const REL_SLACK: f64 = 1e-12;

/// The most pieces one answer may cut the generator into; past it the pair is
/// [`Closed::General`](scx_surface::Closed::General).
const MAX_PIECES: usize = 4096;

/// The narrowest piece, relative to the range, a halving may make.
const MIN_SPLIT: f64 = 1.0 / 1_048_576.0; // 2^-20

/// The coincidence of the extrusion `s` (whose definition is `e`) over `se` with `plane`
/// over `pe` within `tol` mm (module docs): `Some` answer when `s` lies in the plane over
/// `se` (coincident pieces, or [`Intersection::Empty`] when the extents do not meet);
/// `None` when it is not proved to (the general method answers).
pub(super) fn in_plane(
    s: &Surface,
    e: &Extrusion,
    se: &Extent2d,
    plane: &Plane,
    pe: &Extent2d,
    tol: f64,
) -> Option<Intersection> {
    let f = plane.frame();
    let (n, p0) = (*f.z(), f.origin());
    let (u0, u1) = (se.min().x, se.max().x);
    let (v0, v1) = (se.min().y, se.max().y);
    let along = e.along();
    let v_most = v0.abs().max(v1.abs());
    let w = v_most * n.dot(along).abs();
    let w_slack = REL_SLACK * v_most * along.length();
    let (h, h_slack) = generator_bound(&e.generator(), u0, u1, n, p0)?;
    // A NaN anywhere fails the comparison.
    let within = h + h_slack + w + w_slack <= tol;
    if !within {
        return None;
    }
    let uv = |q: Point3| {
        let d = q - p0;
        Point2::new(d.dot(*f.x()), d.dot(*f.y()))
    };
    let ev = Vec2::new(along.dot(*f.x()), along.dot(*f.y()));
    // The plane uv of `G(u)` (the surface at `v = 0`, `E` added per `v` below).
    let base = |u: f64| uv(s.point(Point2::new(u, 0.0)));
    let cuts = joints(&e.generator(), u0, u1);
    let to_uv = |u: f64, v: f64| clamp(Point2::new(u, v), se);
    let out = region(&base, &cuts, [u0, u1], (ev, [v0, v1]), &to_uv, pe, tol)?;
    Some(if out.is_empty() {
        Intersection::Empty
    } else {
        Intersection::Coincident(out)
    })
}

/// The coincident pieces of the sweep `base(u) + v ev` (plane uv) over `[a, b] x [v0, v1]`
/// cut to the plane's extent `pe` (module docs): `[a, b]` cut at `cuts` and halved until the
/// plane uv at a quarter, the middle and three quarters lies within half of `tol` of the chord,
/// each piece's parallelogram clipped to `pe` and carried back to the surface's uv by
/// `to_uv(u, v)` (clamped to its extent there). Pieces that only touch `pe` (within `tol`)
/// when none crosses it; empty when none meets it. `None` past [`MAX_PIECES`] or a piece
/// with no area.
fn region(
    base: &dyn Fn(f64) -> Point2,
    cuts: &[f64],
    [a, b]: [f64; 2],
    (ev, [v0, v1]): (Vec2, [f64; 2]),
    to_uv: &dyn Fn(f64, f64) -> Point2,
    pe: &Extent2d,
    tol: f64,
) -> Option<Vec<Overlap>> {
    let pieces = pieces(cuts, a, b, |a, b| {
        let (qa, qb) = (base(a), base(b));
        [0.25, 0.5, 0.75].into_iter().all(|t| {
            let m = a + (b - a) * t;
            let chord = qa + (qb - qa) * t;
            (base(m) - chord).length() <= 0.5 * tol
        })
    })?;
    let mut out = Vec::new();
    for slack in [0.0, tol] {
        for &[a, b] in &pieces {
            let q0 = base(a) + ev * v0;
            let e1 = base(b) - base(a);
            let e3 = ev * (v1 - v0);
            let det = e1.x * e3.y - e1.y * e3.x;
            if det == 0.0 || !det.is_finite() {
                return None;
            }
            let quad = [q0, q0 + e1, q0 + e1 + e3, q0 + e3];
            let clipped = clip(&quad, pe, slack);
            let area = polygon_area(&clipped);
            let keep = if slack == 0.0 {
                clipped.len() >= 3 && area > 0.0
            } else {
                clipped.len() >= 2
            };
            if !keep {
                continue;
            }
            let on_b: Vec<Point2> = dedup(clipped.iter().map(|&q| clamp(q, pe)).collect());
            let on_a = on_b
                .iter()
                .map(|&q| {
                    let d = q - q0;
                    let x = (d.x * e3.y - d.y * e3.x) / det;
                    let y = (e1.x * d.y - e1.y * d.x) / det;
                    to_uv(a + (b - a) * x, v0 + (v1 - v0) * y)
                })
                .collect();
            out.push(Overlap { on_a, on_b });
        }
        if !out.is_empty() {
            return Some(out);
        }
    }
    Some(out)
}

/// The section of the extrusion `e` over `se` by `plane` over `pe` where the sweep crosses
/// the plane (row `PF543`; research 88, `PF543` as built): the pin's
/// `SurfOfExtrusion::IntersectWithPlane` gives the generator carried along the extrusion
/// onto a plane square to it; here any crossing plane ([`carried`]). `None` for a line or
/// conic generator (the kinds' own closed forms take their surfaces) and where [`carried`]
/// gives none.
pub(super) fn across(
    e: &Extrusion,
    se: &Extent2d,
    plane: &Plane,
    pe: &Extent2d,
    tol: f64,
    order: Order,
) -> Option<Intersection> {
    let Generator::Nurbs(c) = e.generator() else {
        return None;
    };
    let sweep = Sweep {
        generator: &c,
        along: e.along(),
        u: [se.min().x, se.max().x],
        v: [se.min().y, se.max().y],
        v_at: 0.0,
        off: 0.0,
        swapped: false,
    };
    meet(&sweep, plane, pe, tol, order)
}

/// A ruled net's pair of control points along the sweep at one generator index, with
/// their weights when rational.
type Rung = ([f64; 3], [f64; 3], Option<[f64; 2]>);

/// The section of a NURBS surface that is an extrusion, by `plane` (row `PF543`): the pin's
/// `IsNurbSurfaceSurfOfExtrusion` recognises a B-spline surface of degree one and two rows
/// in one direction whose rows differ by one vector, and intersects it as the extrusion. Here
/// the two rows `B` and `T` over `[lo, hi]`, with `D = T_0 - B_0`, make the surface
/// `B(t) + s D + s (T(t) - B(t) - D)` (`s` the place in `[lo, hi]`), within
/// `max |T_i - B_i - D|` of the extrusion `B(t) + s D` (equal weights in each pair; the
/// convex hull); that bound and the section's rounding within `tol` give [`carried`]'s
/// answer for the extrusion. `None` otherwise.
pub(super) fn ruled(
    n: &NurbsSurface<3>,
    se: &Extent2d,
    plane: &Plane,
    pe: &Extent2d,
    tol: f64,
    order: Order,
) -> Option<Intersection> {
    let (gen_axis, sweep_axis, swapped) = if n.degree(ParamAxis::V) == 1 && n.points().ncols() == 2
    {
        (ParamAxis::U, ParamAxis::V, false)
    } else if n.degree(ParamAxis::U) == 1 && n.points().nrows() == 2 {
        (ParamAxis::V, ParamAxis::U, true)
    } else {
        return None;
    };
    let sk = n.knots(sweep_axis);
    let (lo, hi) = (*sk.first()?, *sk.last()?);
    if !(sk.len() == 4 && lo < hi) {
        return None;
    }
    let pair = |i: usize| -> Option<Rung> {
        let ((a, b), w) = if swapped {
            (
                (*n.points().get(0, i)?, *n.points().get(1, i)?),
                n.weights().map(|w| Some([*w.get(0, i)?, *w.get(1, i)?])),
            )
        } else {
            (
                (*n.points().get(i, 0)?, *n.points().get(i, 1)?),
                n.weights().map(|w| Some([*w.get(i, 0)?, *w.get(i, 1)?])),
            )
        };
        Some((a, b, w.flatten()))
    };
    let count = if swapped {
        n.points().ncols()
    } else {
        n.points().nrows()
    };
    let (b0, t0, _) = pair(0)?;
    let d = Vec3::new(t0[0] - b0[0], t0[1] - b0[1], t0[2] - b0[2]);
    let mut bottom = Vec::with_capacity(count);
    let mut weights = n.weights().map(|_| Vec::with_capacity(count));
    let mut off = 0.0_f64;
    for i in 0..count {
        let (b, t, w) = pair(i)?;
        if let (Some(ws), Some([wb, wt])) = (weights.as_mut(), w) {
            if wb != wt {
                return None;
            }
            ws.push(wb);
        }
        let gap = Vec3::new(t[0] - b[0], t[1] - b[1], t[2] - b[2]) - d;
        off = off.max(gap.length());
        bottom.push(b);
    }
    let c = NurbsCurve::new(n.knot_vector(gen_axis).clone(), bottom, weights).ok()?;
    let along = d * (1.0 / (hi - lo));
    let (us, vs) = ([se.min().x, se.max().x], [se.min().y, se.max().y]);
    let (u, v) = if swapped { (vs, us) } else { (us, vs) };
    let sweep = Sweep {
        generator: &c,
        along,
        u,
        v: v.map(|v| v - lo),
        v_at: lo,
        off,
        swapped,
    };
    meet(&sweep, plane, pe, tol, order)
}

/// A NURBS generator swept along a vector: `S = G(u) + v along` over `u` and `v`, within
/// `off` of the surface asked; `swapped` when the surface's own parameters are `(v, u)`
/// (its natural normal then `along x G'`).
struct Sweep<'a> {
    generator: &'a NurbsCurve<3>,
    along: Vec3,
    u: [f64; 2],
    v: [f64; 2],
    /// The surface's own sweep parameter at `v = 0`.
    v_at: f64,
    off: f64,
    swapped: bool,
}

/// The section of `sweep` by `plane` over `pe`: [`parallel::parallel`] where the sweep runs
/// along the plane, else [`carried`] (where it crosses).
fn meet(
    sweep: &Sweep<'_>,
    plane: &Plane,
    pe: &Extent2d,
    tol: f64,
    order: Order,
) -> Option<Intersection> {
    if parallel::along(sweep, plane) {
        parallel::parallel(sweep, plane, pe, tol, order)
    } else {
        carried(sweep, plane, pe, tol, order)
    }
}

/// The section of `sweep` by `plane` over `pe` where the sweep crosses the plane: the point
/// of the line `G(u) + v E` on the plane is `P(G(u))`, with `P(x) = x + E (n . (p0 - x)) /
/// (n . E)` affine, so the section is the generator with each control point carried by `P`
/// (an affine map keeps a NURBS curve's weights and knots), exact to the rounding of `P`.
/// The curve runs along `u` where `n_s x n_plane` does (`n_s = G' x E`:
/// `(G' x E) x n = -(n . E) P'(G')`), so `order` (and a swapped surface) picks it or its
/// reversal.
///
/// `Some` answer when the control points of the spans that meet `u` (the curve lies in their
/// hull, positive weights) carry to heights inside `v` and to plane points inside `pe` (the
/// whole piece), or all to heights more than `tol` from the sweep (`Empty`); `None`
/// otherwise: a section cut by the extents' sides stays general (Open).
fn carried(
    sweep: &Sweep<'_>,
    plane: &Plane,
    pe: &Extent2d,
    tol: f64,
    order: Order,
) -> Option<Intersection> {
    let c = sweep.generator;
    let f = plane.frame();
    let (n, p0) = (*f.z(), f.origin());
    let along = sweep.along;
    let ne = n.dot(along);
    let [u0, u1] = sweep.u;
    let [v0, v1] = sweep.v;
    let dom = c.domain();
    if !(ne.is_finite() && ne != 0.0 && dom.min() <= u0 && u1 <= dom.max() && u0 < u1) {
        return None;
    }
    let carry = |q: Point3| -> (Point3, f64) {
        let v = n.dot(p0 - q) / ne;
        (q + along * v, v)
    };
    let p = c.degree();
    let knots = c.knots();
    let weights = c.weights();
    let mut pts = Vec::with_capacity(c.points().len());
    let (mut v_lo, mut v_hi) = (f64::INFINITY, f64::NEG_INFINITY);
    let mut in_plane_extent = true;
    let mut slack = 0.0_f64;
    for (i, q) in c.points().iter().enumerate() {
        let q = Point3::new(q[0], q[1], q[2]);
        let (on, v) = carry(q);
        if !(on.is_finite() && v.is_finite()) {
            return None;
        }
        pts.push([on.x, on.y, on.z]);
        // The basis function `N_i` lives on `[t_i, t_(i+p+1)]`.
        let (lo, hi) = (*knots.get(i)?, *knots.get(i + p + 1)?);
        if hi <= u0 || lo >= u1 {
            continue;
        }
        if let Some(w) = weights {
            let w = *w.get(i)?;
            if !(w > 0.0 && w.is_finite()) {
                return None;
            }
        }
        v_lo = v_lo.min(v);
        v_hi = v_hi.max(v);
        // `P`'s rounding: a few units of the last place of each term, carried by `E / ne`.
        let d = q - p0;
        slack = slack.max(
            REL_SLACK
                * (d.length() + q.to_vec().length() + p0.to_vec().length())
                * (1.0 + along.length() / ne.abs()),
        );
        let w = on - p0;
        in_plane_extent &= pe.contains_point(Point2::new(w.dot(*f.x()), w.dot(*f.y())), 0.0);
    }
    // Every point of the sweep is `|ne| |v - v*(u)|` from the plane, the surface within
    // `off` of it.
    let away = ne.abs() * (v_lo - v1).max(v0 - v_hi);
    if away > tol + sweep.off {
        return Some(Intersection::Empty);
    }
    if !(slack + sweep.off <= tol && v0 <= v_lo && v_hi <= v1 && in_plane_extent) {
        return None;
    }
    let curve = NurbsCurve::new(
        KnotVector::new(p, knots.to_vec()).ok()?,
        pts,
        weights.map(<[f64]>::to_vec),
    )
    .ok()?;
    let forward = match order {
        Order::PlaneSecond => ne < 0.0,
        Order::PlaneFirst => ne > 0.0,
    } != sweep.swapped;
    let (curve, span) = if forward {
        (curve, Extent1d::new(u0, u1)?)
    } else {
        (curve.reversed(), Extent1d::new(-u1, -u0)?)
    };
    Some(Intersection::pieces(
        vec![IntersectionCurve {
            curve: Curve::Nurbs(Arc::new(curve)),
            span,
            contact: Contact::Transversal,
            near: Length::ZERO,
        }],
        Vec::new(),
    ))
}

/// A bound `h` of `|n . (G(u) - p0)|` over `[u0, u1]` and the rounding of its terms; `None`
/// for data that is not finite or a weight that is not positive.
fn generator_bound(g: &Generator, u0: f64, u1: f64, n: Vec3, p0: Point3) -> Option<(f64, f64)> {
    let at = |q: Point3| -> (f64, f64) {
        let d = q - p0;
        (
            n.dot(d).abs(),
            REL_SLACK * (d.length() + q.to_vec().length() + p0.to_vec().length()),
        )
    };
    let (h, slack) = match g {
        Generator::Line { origin, direction } => {
            let (ha, sa) = at(*origin + *direction * u0);
            let (hb, sb) = at(*origin + *direction * u1);
            (ha.max(hb), sa.max(sb))
        }
        // `o + a c + b s` with `|c|, |s| <= 1` over every angle.
        Generator::Conic { origin, a, b } => {
            let (ho, so) = at(*origin);
            (
                ho + n.dot(*a).abs() + n.dot(*b).abs(),
                so + REL_SLACK * (a.length() + b.length()),
            )
        }
        Generator::Nurbs(c) => {
            let p = c.degree();
            let knots = c.knots();
            let weights = c.weights();
            let mut h = 0.0_f64;
            let mut slack = 0.0_f64;
            for (i, q) in c.points().iter().enumerate() {
                // The basis function `N_i` lives on `[t_i, t_(i+p+1)]`.
                let (lo, hi) = (knots.get(i)?, knots.get(i + p + 1)?);
                if *hi < u0 || *lo > u1 {
                    continue;
                }
                if let Some(w) = weights {
                    let w = *w.get(i)?;
                    if !(w > 0.0 && w.is_finite()) {
                        return None;
                    }
                }
                let (hq, sq) = at(Point3::new(q[0], q[1], q[2]));
                h = h.max(hq);
                slack = slack.max(sq);
            }
            (h, slack)
        }
        _ => return None,
    };
    (h.is_finite() && slack.is_finite()).then_some((h, slack))
}

/// The generator's own joints strictly inside `[u0, u1]`: a NURBS curve's knots, a conic's
/// quarter arcs; none for a line.
fn joints(g: &Generator, u0: f64, u1: f64) -> Vec<f64> {
    let mut cuts = Vec::new();
    match g {
        Generator::Nurbs(c) => cuts.extend(c.knots().iter().copied().filter(|&k| k > u0 && k < u1)),
        Generator::Conic { .. } => {
            let mut k = (u0 * 4.0).floor() + 1.0;
            while k / 4.0 < u1 {
                cuts.push(k / 4.0);
                k += 1.0;
            }
        }
        _ => {}
    }
    cuts
}

/// The pieces `[a, b]` of `[u0, u1]`: cut at `joints` (those strictly inside) and halved
/// until `flat(a, b)` holds; `None` past [`MAX_PIECES`] or [`MIN_SPLIT`].
fn pieces(
    joints: &[f64],
    u0: f64,
    u1: f64,
    flat: impl Fn(f64, f64) -> bool,
) -> Option<Vec<[f64; 2]>> {
    let mut cuts = vec![u0];
    cuts.extend(joints.iter().copied().filter(|&k| k > u0 && k < u1));
    cuts.push(u1);
    cuts.dedup();
    let narrowest = (u1 - u0) * MIN_SPLIT;
    let mut todo: Vec<[f64; 2]> = cuts
        .iter()
        .zip(cuts.iter().skip(1))
        .rev()
        .map(|(&a, &b)| [a, b])
        .collect();
    let mut out = Vec::new();
    while let Some([a, b]) = todo.pop() {
        if out.len() + todo.len() >= MAX_PIECES {
            return None;
        }
        if flat(a, b) {
            out.push([a, b]);
            continue;
        }
        if b - a <= narrowest {
            return None;
        }
        let m = 0.5 * (a + b);
        todo.push([m, b]);
        todo.push([a, m]);
    }
    Some(out)
}

/// The convex polygon `poly` cut to the rectangle `e` grown by `slack`.
fn clip(poly: &[Point2], e: &Extent2d, slack: f64) -> Vec<Point2> {
    let (lo, hi) = (e.min(), e.max());
    let mut poly = poly.to_vec();
    for (on_y, bound, sign) in [
        (false, lo.x - slack, -1.0),
        (false, hi.x + slack, 1.0),
        (true, lo.y - slack, -1.0),
        (true, hi.y + slack, 1.0),
    ] {
        let side = |p: Point2| sign * (if on_y { p.y } else { p.x } - bound);
        poly = half(&poly, side);
        if poly.is_empty() {
            break;
        }
    }
    poly
}

/// The convex polygon `poly` cut to `side(p) <= 0`.
fn half(poly: &[Point2], side: impl Fn(Point2) -> f64) -> Vec<Point2> {
    let mut out = Vec::with_capacity(poly.len() + 1);
    for (&p, &q) in poly.iter().zip(poly.iter().cycle().skip(1)) {
        let (fp, fq) = (side(p), side(q));
        if fp <= 0.0 {
            out.push(p);
        }
        if (fp < 0.0 && fq > 0.0) || (fp > 0.0 && fq < 0.0) {
            let t = fp / (fp - fq);
            out.push(p + (q - p) * t);
        }
    }
    out
}

/// The signed area of a polygon (shoelace).
fn polygon_area(poly: &[Point2]) -> f64 {
    0.5 * poly
        .iter()
        .zip(poly.iter().cycle().skip(1))
        .map(|(p, q)| p.x * q.y - p.y * q.x)
        .sum::<f64>()
}

fn clamp(p: Point2, e: &Extent2d) -> Point2 {
    let (lo, hi) = (e.min(), e.max());
    Point2::new(p.x.clamp(lo.x, hi.x), p.y.clamp(lo.y, hi.y))
}

/// `poly` without a vertex equal to the one before it (round the turn).
fn dedup(mut poly: Vec<Point2>) -> Vec<Point2> {
    poly.dedup();
    while poly.len() > 1 && poly.first() == poly.last() {
        poly.pop();
    }
    poly
}

mod parallel;

#[cfg(test)]
mod tests;
