// Written for solidcorex. Apache-2.0.
//! A screw-swept wall cut by a cylinder on the screw's axis, in closed form (row `PF19-a4`;
//! research 88, `PF19-a4` as built): the pin's `procedural_sweep::cylinder_section` (#23611)
//! in scx's shape.
//!
//! The wall's net turns every profile point on an exact rational quadratic arc about the
//! axis, and at one net parameter `u` every row turns by the same angle and lifts by the same
//! amount, so the net's point at `(u, v)` stands as far from the axis as the profile's point
//! `P(v)`. A cylinder of radius `R` on the axis therefore meets the wall where
//! `|P(v)|_axis = R`: at each such `v0` the net's whole row through `P(v0)`
//! ([`Screw::path`](scx_surface::Screw::path), the same curve the screw build gives a profile vertex's edge) lies on
//! the cylinder exactly, and on the wall within the net's bound of its definition. The
//! answer is those rows, each a helix of radius `R` and the screw's pitch, clipped to the
//! wall's turn and to the cylinder's heights.
//!
//! The cases taken: a screw sweep with no radial law (a law moves the profile off its radius
//! as it turns), a profile of straight spans (a line, or a degree-1 NURBS curve with unit
//! weights) crossing the radius inside them at more than a thousandth of a radian, a
//! cylinder whose axis is the screw's within a thousandth of the tolerance over its reach
//! and whose extent goes round the whole turn. Every other pair is `None`, and the general
//! intersector answers.
//!
//! | pin | here |
//! |---|---|
//! | `line_crossings` (roots of `\|a + d s\|^2 = R^2` per span, cancellation-free; tangent, grazing, end and count refusals) | [`crossings`], the same |
//! | the net's iso curve at `w0` | [`Screw::path`](scx_surface::Screw::path) of `P(v0)`: the net's row through it, the same control data |
//! | `on_cylinder` (each Bezier span an exact arc of radius `R`, to `ARC_SLACK`) | [`on_cylinder`], the same |
//! | `clip`: 256 samples to check the height runs one way, bisection for the face's heights | [`clip`]: the control points' heights strictly monotone (with positive weights the curve's height then is, by variation diminishing), certified; bisection the same |
//! | `seam_cuts`: the helix cut at the cylinder face's seam | not needed: the seam edge meets the wall at a point, and the boolean cuts each curve at its points |
//! | a wall of less than a whole turn goes the general way (to keep saved names' face order) | taken: the order is the app's, and a part turn's helix is as exact |
//! | the wall's uv line as its pcurve | the curve only, as every closed form here (63 §4.2) |
//! | the deviation `residual + off radius + 2 ARC_SLACK R + misaligned + rounding` | the same, with the net's bound, within the tolerance or `None` |

// `!(x <= bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use core::f64::consts::TAU;

use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_surface::{Cylinder, Definition, Generator, Motion, Procedural, Surface};

use super::coaxial::{Form, Revolution};
use super::{Contact, Intersection, IntersectionCurve};

/// Bisection steps per crossing of a height: enough to reach the last bit of a parameter.
const BISECTIONS: usize = 128;

/// How far, relative to the radius, a span may be from the conditions of an exact arc
/// ([`on_cylinder`]): the rounding of the net's construction.
const ARC_SLACK: f64 = 1e-11;

/// The most crossings taken; a profile that crosses the radius more often goes the general
/// way.
const MAX_ROOTS: usize = 8;

/// The least sine of the angle between the profile and the radius at a crossing: a grazing
/// crossing goes the general way.
const MIN_SINE: f64 = 1e-3;

/// The wall `wall` over `we` cut by the cylinder `cyl` (the surface `c`) over `ce`, within
/// `tol` mm (module docs): `Some` pieces when the module's cases hold and a helix lies inside
/// both extents; `None` otherwise (the general intersector answers). Each curve runs along
/// `n_first x n_second`, the wall first when `wall_first`.
pub(super) fn screw_cylinder(
    wall: &Procedural,
    we: &Extent2d,
    (c, cyl): (&Surface, &Cylinder),
    ce: &Extent2d,
    tol: f64,
    wall_first: bool,
) -> Option<Intersection> {
    let Definition::Sweep(sweep) = wall.definition() else {
        return None;
    };
    let Motion::Screw(m) = sweep.motion() else {
        return None;
    };
    if m.law().is_some() || !(tol > 0.0) {
        return None;
    }
    let rev = Revolution::of(c, ce)?;
    let Form::Cylinder { r: radius } = rev.form else {
        return None;
    };
    let [a0, a1] = rev.around;
    let whole = TAU - 1e-12 * (1.0 + a0.abs().max(a1.abs()));
    if !(radius > 0.0 && a1 - a0 >= whole) {
        return None;
    }
    // The cylinder's axis against the screw's: a thousandth of the tolerance over the reach,
    // and that much added to each curve's deviation.
    let (o, k) = (m.origin(), m.axis().as_vec());
    let w = o - rev.axes.o;
    let reach = rev.reach + w.length();
    let off = (w - rev.axes.z * w.dot(rev.axes.z)).length();
    let tilt = rev.axes.z.cross(k).length();
    let misaligned = off + tilt * reach;
    if !(off <= 1e-3 * tol && tilt * reach <= 1e-3 * tol) {
        return None;
    }
    let range = sweep.range();
    let lo = we.min().y.max(range.min());
    let hi = we.max().y.min(range.max());
    let spans = straight_spans(&sweep.generator(), range)?;
    let roots = crossings(&spans, o, k, radius, [lo, hi], tol)?;
    let turn = m.turn();
    let u = [we.min().x.max(turn.min()), we.max().x.min(turn.max())];
    let [h_lo, h_hi] = rev.heights;
    let rounding = 64.0 * f64::EPSILON * (reach + h_lo.abs().max(h_hi.abs()));
    let sense = cyl.sense().sign();
    let mut curves = Vec::new();
    for (v0, p) in roots {
        let q = p - o;
        let residual = ((q - k * q.dot(k)).length() - radius).abs();
        let path = m.path(p).ok()?;
        let off_radius = on_cylinder(&path, o, k, radius)?;
        let deviation = residual.max(off_radius) + 2.0 * ARC_SLACK * radius + misaligned + rounding;
        if !(deviation + wall.bound() <= tol) {
            return None;
        }
        let height = |t: f64| {
            path.point(t, Approach::Above)
                .map_or(f64::NAN, |x| rev.axes.local(Point3::from_array(x))[2])
        };
        let Clipped::Span([t0, t1]) =
            clip(&path, &height, u, [h_lo - tol, h_hi + tol], &rev.axes.z)?
        else {
            continue;
        };
        // The direction `n_first x n_second` at the middle, against the helix's own tangent
        // there (the turn grows with the net's `u`): `k x r` round the axis and the lift.
        let mid = 0.5 * (t0 + t1);
        let at = Point3::from_array(path.point(mid, Approach::Above).ok()?);
        let r = at - o;
        let r = r - k * r.dot(k);
        let tangent = k.cross(r) + k * (m.pitch() / TAU);
        let n_wall = wall
            .normal(Point2::new(mid, v0), [Approach::Above; 2])?
            .as_vec();
        let n_cyl = r * (sense / r.length());
        let along = if wall_first {
            n_wall.cross(n_cyl)
        } else {
            n_cyl.cross(n_wall)
        };
        let forward = tangent.dot(along);
        if !(forward.abs() > 0.0) {
            return None;
        }
        let (curve, span) = if forward > 0.0 {
            (path, Extent1d::new(t0, t1)?)
        } else {
            (path.reversed(), Extent1d::new(-t1, -t0)?)
        };
        curves.push(IntersectionCurve {
            curve: Curve::Nurbs(curve.into()),
            span,
            contact: Contact::Transversal,
            near: Length::ZERO,
        });
    }
    // Nothing inside the extents: the general intersector decides, as the pin's.
    if curves.is_empty() {
        return None;
    }
    Some(Intersection::Pieces {
        curves,
        points: Vec::new(),
    })
}

/// One straight span of the profile: its ends and their parameters.
struct Span {
    a: Point3,
    b: Point3,
    v: [f64; 2],
}

/// The profile's straight spans over `range`: a line's one, a degree-1 NURBS curve's with
/// unit weights one per knot span; `None` for any other generator.
fn straight_spans(g: &Generator, range: Extent1d) -> Option<Vec<Span>> {
    match g {
        Generator::Line { origin, direction } => {
            let (v0, v1) = (range.min(), range.max());
            Some(vec![Span {
                a: *origin + *direction * v0,
                b: *origin + *direction * v1,
                v: [v0, v1],
            }])
        }
        Generator::Nurbs(n) => {
            if n.degree() != 1 || n.weights().is_some_and(|w| w.iter().any(|&w| w != 1.0)) {
                return None;
            }
            let (pts, knots) = (n.points(), n.knots());
            let mut out = Vec::new();
            for (i, pair) in pts.windows(2).enumerate() {
                let (&[a, b], Some(&k0), Some(&k1)) = (pair, knots.get(i + 1), knots.get(i + 2))
                else {
                    return None;
                };
                if k1 > k0 {
                    out.push(Span {
                        a: Point3::from_array(a),
                        b: Point3::from_array(b),
                        v: [k0, k1],
                    });
                }
            }
            Some(out)
        }
        // A conic, or a kind added later: the general way.
        _ => None,
    }
}

/// The profile parameters in `[lo, hi]` where the straight spans cross the cylinder of
/// `radius` about the axis through `o` along the unit `k`, with each crossing's point, in
/// closed form: on a span from `A` to `B`, with `a`, `d` the radial parts of `A - o` and
/// `B - A`, the crossings of `|a + d s| = radius` are the roots of
/// `|d|^2 s^2 + 2 a.d s + |a|^2 - radius^2 = 0` in `s` in `[0, 1]`. `None` (the general way)
/// for a span along the axis on the radius, one whose foot from the axis is within `tol` of
/// the radius (a tangent contact), a root within `tol` of a span's end or of `[lo, hi]`'s
/// ends, a grazing crossing ([`MIN_SINE`]), or more than [`MAX_ROOTS`] crossings.
fn crossings(
    spans: &[Span],
    o: Point3,
    k: Vec3,
    radius: f64,
    [lo, hi]: [f64; 2],
    tol: f64,
) -> Option<Vec<(f64, Point3)>> {
    if !(lo < hi) {
        return None;
    }
    let radial = |v: Vec3| v - k * v.dot(k);
    let mut roots = Vec::new();
    for sp in spans {
        let [k0, k1] = sp.v;
        let a = radial(sp.a - o);
        let d = radial(sp.b - sp.a);
        let (qa, qb, qc) = (d.dot(d), 2.0 * a.dot(d), a.dot(a) - radius * radius);
        let length = d.length();
        if !(qa > 0.0) {
            // A span along the axis: on the radius everywhere or nowhere.
            if (a.length() - radius).abs() <= tol {
                return None;
            }
            continue;
        }
        let disc = qb * qb - 4.0 * qa * qc;
        if !disc.is_finite() {
            return None;
        }
        // Tangent or nearly: the span's foot from the axis within the tolerance of the radius.
        let closest = (a - d * (a.dot(d) / qa)).length();
        if (closest - radius).abs() <= tol {
            return None;
        }
        if disc <= 0.0 {
            continue;
        }
        // The two roots without cancellation.
        let q = -0.5 * (qb + qb.signum() * disc.sqrt());
        for s in [q / qa, qc / q] {
            if !s.is_finite() {
                continue;
            }
            let reach = tol / length;
            if s < -reach || s > 1.0 + reach {
                continue;
            }
            if s <= reach || s >= 1.0 - reach {
                return None;
            }
            let v = k0 + (k1 - k0) * s;
            if v <= lo + tol || v >= hi - tol {
                if v > lo - tol && v < hi + tol {
                    return None;
                }
                continue;
            }
            let at = a + d * s;
            let sine = (at.dot(d) / (at.length() * length)).abs();
            if !(sine > MIN_SINE) {
                return None;
            }
            roots.push((v, sp.a + (sp.b - sp.a) * s));
        }
    }
    if roots.len() > MAX_ROOTS {
        return None;
    }
    roots.sort_by(|x, y| x.0.total_cmp(&y.0));
    Some(roots)
}

/// How far `curve` lies from the cylinder of `radius` about the axis through `o` along the
/// unit `k`, when its projection square to the axis is a chain of exact circular arcs about
/// the axis: degree 2, each Bezier span `(q0, q1, q2)` with weights `(w0, w1, w2)` having its
/// ends at `radius`, its middle point where the end tangents meet and
/// `w1^2 / (w0 w2) = (1 + cos theta) / 2`, `theta` the arc's angle (the conditions of a
/// rational quadratic circle), each to [`ARC_SLACK`] of the radius. The answer is the largest
/// end's distance from the radius; `None` for a curve of another form.
fn on_cylinder(curve: &NurbsCurve<3>, o: Point3, k: Vec3, radius: f64) -> Option<f64> {
    let pts = curve.points();
    let n = pts.len();
    let kv = curve.knot_vector();
    let inner_double = kv
        .breakpoints()
        .filter(|&(t, _)| t > kv.domain().min() && t < kv.domain().max())
        .all(|(_, m)| m >= 2);
    if curve.degree() != 2 || n < 3 || n % 2 == 0 || !inner_double {
        return None;
    }
    let weight = |i: usize| curve.weights().map_or(Some(1.0), |w| w.get(i).copied());
    let radial = |i: usize| {
        let q = Point3::from_array(*pts.get(i)?) - o;
        Some(q - k * q.dot(k))
    };
    let slack = ARC_SLACK * radius;
    let mut worst = 0.0_f64;
    for s in 0..(n - 1) / 2 {
        let (q0, q1, q2) = (radial(2 * s)?, radial(2 * s + 1)?, radial(2 * s + 2)?);
        let (w0, w1, w2) = (weight(2 * s)?, weight(2 * s + 1)?, weight(2 * s + 2)?);
        let ends = (q0.length() - radius)
            .abs()
            .max((q2.length() - radius).abs());
        let tangents = (q0.dot(q1 - q0).abs() / radius).max(q2.dot(q1 - q2).abs() / radius);
        let cos = q0.dot(q2) / (radius * radius);
        let weights = (w1 * w1 / (w0 * w2) - 0.5 * (1.0 + cos)).abs() * radius;
        let arc = ends <= slack
            && tangents <= slack
            && weights <= slack
            && w0 > 0.0
            && w1 > 0.0
            && w2 > 0.0
            && cos > 0.0;
        if !arc {
            return None;
        }
        worst = worst.max(ends);
    }
    Some(worst)
}

/// What [`clip`] keeps of a helix.
enum Clipped {
    /// No part lies within the heights.
    Empty,
    /// The parameters of the part within them.
    Span([f64; 2]),
}

/// The stretch of `[u0, u1]` where `height` lies within `[h_lo, h_hi]`: `Clipped::Empty` when
/// none does, `None` when the height is not certified to run one way. The certificate is the
/// control points' heights along `z`, strictly monotone with positive weights: a rational
/// curve crosses a plane no more often than its control polygon (variation diminishing), so
/// each height level is met once. Each end inside is found by bisection.
fn clip(
    curve: &NurbsCurve<3>,
    height: &dyn Fn(f64) -> f64,
    [u0, u1]: [f64; 2],
    [h_lo, h_hi]: [f64; 2],
    z: &Vec3,
) -> Option<Clipped> {
    if !(u0 < u1) {
        return Some(Clipped::Empty);
    }
    if curve
        .weights()
        .is_some_and(|w| w.iter().any(|&w| !(w > 0.0)))
    {
        return None;
    }
    let hs: Vec<f64> = curve
        .points()
        .iter()
        .map(|&p| Vec3::from_array(p).dot(*z))
        .collect();
    let rising = hs.windows(2).all(|w| matches!(w, [a, b] if a < b));
    let falling = hs.windows(2).all(|w| matches!(w, [a, b] if a > b));
    if !(rising || falling) {
        return None;
    }
    let (f0, f1) = (height(u0), height(u1));
    if !(f0.is_finite() && f1.is_finite()) {
        return None;
    }
    let (lowest, highest) = if rising { (f0, f1) } else { (f1, f0) };
    if highest <= h_lo || lowest >= h_hi {
        return Some(Clipped::Empty);
    }
    // The parameter where the height reaches `h`, by bisection.
    let reach = |h: f64| {
        let (mut a, mut b) = (u0, u1);
        for _ in 0..BISECTIONS {
            let mid = 0.5 * (a + b);
            if !(a < mid && mid < b) {
                break;
            }
            if (height(mid) < h) == rising {
                a = mid;
            } else {
                b = mid;
            }
        }
        0.5 * (a + b)
    };
    let start = (lowest < h_lo).then(|| reach(h_lo));
    let end = (highest > h_hi).then(|| reach(h_hi));
    let (t0, t1) = if rising {
        (start.unwrap_or(u0), end.unwrap_or(u1))
    } else {
        (end.unwrap_or(u0), start.unwrap_or(u1))
    };
    Some(if t0 < t1 {
        Clipped::Span([t0, t1])
    } else {
        Clipped::Empty
    })
}
