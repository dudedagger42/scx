// Written for solidcorex. Apache-2.0.
//! The base tests 1, 4, 5 and 6 of the pin's `SmSurface::AssertValid` on a NURBS surface
//! (row `PT44b`): a flat corner, a crease across a knot, a nearly singular side, and an
//! open surface whose opposite sides partly coincide.

use scx_num::consts::ZONE_DEFAULT;
use scx_num::domain::ParamDomain;
use scx_num::extent3d::Extent3d;
use scx_num::math::{EFF_ZERO, EFF_ZERO_SQRT};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::{Flaw, NET_TOL};
use crate::Surface;
use scx_nurbs_surface::closure::{Tol, closes, join_lines};

/// `SM_ANG_TOL_DEG`: the angle under which `Su` and `Sv` at a corner are parallel (test 1).
const FLAT_CORNER_DEG: f64 = 0.5;

/// The cosine of the curve continuity angle, half a degree: one-sided tangents of an iso line
/// closer than this are one direction (test 4).
const COS_HALF_DEG: f64 = 0.999_961_923_064_171_3;

/// The cosine of one degree: one-sided normals closer than this make a smooth join (test 4,
/// "our standard angle limit").
const COS_ONE_DEG: f64 = 0.999_847_695_156_391_3;

/// The section tolerance of the default zone, `2 SM_ZONE_TOL_3D`: below it a vector is zero
/// (test 1's degenerate partials).
const XSECT: f64 = 2.0 * ZONE_DEFAULT;

/// The approximation tolerance of the default zone, `SM_ZONE_TOL_3D / 2` (tests 5 and 6).
const APPROX: f64 = 0.5 * ZONE_DEFAULT;

/// Samples along a side (test 5) and along a boundary (test 6).
const SIDE_SAMPLES: usize = 5;
const BOUNDARY_SAMPLES: usize = 17;

fn ends(s: &NurbsSurface<3>, axis: ParamAxis) -> (f64, f64) {
    s.knot_vector(axis).ends()
}

fn uv_of(axis: ParamAxis, along: f64, across: f64) -> [f64; 2] {
    match axis {
        ParamAxis::U => [along, across],
        ParamAxis::V => [across, along],
    }
}

fn other(axis: ParamAxis) -> ParamAxis {
    match axis {
        ParamAxis::U => ParamAxis::V,
        ParamAxis::V => ParamAxis::U,
    }
}

fn index(axis: ParamAxis) -> usize {
    match axis {
        ParamAxis::U => 0,
        ParamAxis::V => 1,
    }
}

fn partials_from(s: &NurbsSurface<3>, uv: [f64; 2], side: [Approach; 2]) -> Option<[Vec3; 2]> {
    let jet = s.jet::<1>(uv, side).ok()?;
    Some([
        Vec3::from_array(jet.get(1, 0)?),
        Vec3::from_array(jet.get(0, 1)?),
    ])
}

fn point_at(s: &NurbsSurface<3>, uv: [f64; 2], side: [Approach; 2]) -> Option<Point3> {
    s.point(uv, side).ok().map(Point3::from_array)
}

/// The approach from inside the domain at `t` of `[t0, t1]`.
fn inward(t: f64, t1: f64) -> Approach {
    if t >= t1 {
        Approach::Below
    } else {
        Approach::Above
    }
}

/// Test 1, `GetFlatCorners`: the first natural corner whose partials are both non-zero and
/// parallel within half a degree, corners in the pin's order `(u0, v0)`, `(u0, v1)`,
/// `(u1, v0)`, `(u1, v1)`.
pub(super) fn flat_corner(s: &NurbsSurface<3>) -> Option<Flaw> {
    let (u0, u1) = ends(s, ParamAxis::U);
    let (v0, v1) = ends(s, ParamAxis::V);
    let angle = FLAT_CORNER_DEG.to_radians();
    [(false, false), (false, true), (true, false), (true, true)]
        .into_iter()
        .find(|&(at_u1, at_v1)| {
            let (u, v) = (if at_u1 { u1 } else { u0 }, if at_v1 { v1 } else { v0 });
            let Some([su, sv]) = partials_from(s, [u, v], [inward(u, u1), inward(v, v1)]) else {
                return false;
            };
            su.length() > XSECT && sv.length() > XSECT && su.is_parallel_to(sv, angle)
        })
        .map(|(u_max, v_max)| Flaw::FlatCorner { u_max, v_max })
}

/// The ends of a direction of a surface's natural domain: a range's, or one period's from its
/// base; `None` for a direction without both.
fn natural_ends(d: ParamDomain) -> Option<(f64, f64)> {
    match d {
        ParamDomain::Bounded(e) => Some((e.min(), e.max())),
        ParamDomain::Periodic { period, base, .. } => Some((base, base + period)),
        _ => None,
    }
}

/// The flat corners of surface `s` (the pin's `Surface::flat_corners` with its points, which
/// test 1 reads): the corners of its natural domain where `Su` and `Sv`, read from inside the
/// domain, are both longer than the section tolerance and parallel within half a degree, so
/// the surface has no normal there. Their points, in the pin's corner order `(u0, v0)`,
/// `(u0, v1)`, `(u1, v0)`, `(u1, v1)`, each tested (the pin's WR-384 reads every corner). A
/// domain with a direction that has no two ends has no corners, and a corner where a partial
/// vanishes (a pole) is not flat.
#[must_use]
pub fn flat_corners(s: &Surface) -> Vec<Point3> {
    let dom = s.domain();
    let (Some((u0, u1)), Some((v0, v1))) = (natural_ends(dom.u), natural_ends(dom.v)) else {
        return Vec::new();
    };
    let angle = FLAT_CORNER_DEG.to_radians();
    [(u0, v0), (u0, v1), (u1, v0), (u1, v1)]
        .into_iter()
        .filter_map(|(u, v)| {
            let uv = Point2::new(u, v);
            let jet = s.jet::<1>(uv, [inward(u, u1), inward(v, v1)]);
            let (su, sv) = (jet.get(1, 0)?, jet.get(0, 1)?);
            let flat = su.length() > XSECT && sv.length() > XSECT && su.is_parallel_to(sv, angle);
            flat.then(|| s.point(uv))
        })
        .collect()
}

/// Test 4, `CalculateContinuities` of both directions at least G1: at each interior knot
/// of `axis` repeated at least the degree (a lower multiplicity keeps the iso lines C1, so
/// their tangents turn only where they vanish, which tests 3 and the B-spline tests read),
/// at the lines [`join_lines`] reads (the pin's samples of the other direction, an iso line
/// that is a point skipped, PF1069), the iso line's one-sided tangents turn by
/// more than half a degree and the one-sided normals by more than one degree. U knots
/// first; the first crease found.
pub(super) fn crease(s: &NurbsSurface<3>) -> Option<Flaw> {
    [ParamAxis::U, ParamAxis::V].into_iter().find_map(|axis| {
        let p = s.degree(axis);
        let (t0, t1) = ends(s, axis);
        let kv = s.knot_vector(axis);
        let knots: Vec<f64> = kv
            .breakpoints()
            .filter(|&(t, m)| t0 < t && t < t1 && m >= p)
            .map(|(t, _)| t)
            .collect();
        if knots.is_empty() {
            return None;
        }
        let across = join_lines(s, axis);
        let (_, w1) = ends(s, other(axis));
        knots.into_iter().find_map(|knot| {
            let creased = across.iter().any(|&w| {
                let side = |a| {
                    let mut sides = [a, a];
                    if let Some(x) = sides.get_mut(index(other(axis))) {
                        *x = inward(w, w1);
                    }
                    sides
                };
                let uv = uv_of(axis, knot, w);
                let (Some(below), Some(above)) = (
                    partials_from(s, uv, side(Approach::Below)),
                    partials_from(s, uv, side(Approach::Above)),
                ) else {
                    return false;
                };
                let k = index(axis);
                let (Some(&tb), Some(&ta)) = (below.get(k), above.get(k)) else {
                    return false;
                };
                let (lb, la) = (tb.length(), ta.length());
                if lb <= EFF_ZERO || la <= EFF_ZERO || tb.dot(ta) > COS_HALF_DEG * lb * la {
                    return false;
                }
                let [bu, bv] = below;
                let [au, av] = above;
                let (nb, na) = (bu.cross(bv), au.cross(av));
                let (mb, ma) = (nb.length(), na.length());
                mb > EFF_ZERO && ma > EFF_ZERO && nb.dot(na) <= COS_ONE_DEG * mb * ma
            });
            creased.then_some(Flaw::Crease { axis, knot })
        })
    })
}

/// The mean partial lengths over the pin's 4 x 4 grid (`ApproxDerivativeLengths`).
fn mean_partials(s: &NurbsSurface<3>) -> [f64; 2] {
    const AT: [f64; 4] = [0.15, 0.35, 0.65, 0.85];
    let (u0, u1) = ends(s, ParamAxis::U);
    let (v0, v1) = ends(s, ParamAxis::V);
    let (mut sum, mut n) = ([0.0, 0.0], 0.0);
    for a in AT {
        for b in AT {
            let uv = [u0 + a * (u1 - u0), v0 + b * (v1 - v0)];
            if let Some([su, sv]) = partials_from(s, uv, [Approach::Below; 2]) {
                sum = [sum[0] + su.length(), sum[1] + sv.length()];
                n += 1.0;
            }
        }
    }
    if n == 0.0 {
        [0.0, 0.0]
    } else {
        [sum[0] / n, sum[1] / n]
    }
}

/// Test 5, `GetSingularities`: the first natural side (`u0`, `v0`, `u1`, `v1`, the pin's
/// order) that is approximately singular (its 5 samples' speed along it times its length
/// and its box within the approximation tolerance) but not singular (speeds within
/// `10 sqrt(EFF_ZERO)` of the surface's size and box within the scaled zero).
pub(super) fn nearly_singular(s: &NurbsSurface<3>) -> Option<Flaw> {
    let mean = mean_partials(s);
    let (u0, u1) = ends(s, ParamAxis::U);
    let (v0, v1) = ends(s, ParamAxis::V);
    let size = [mean[0] * (u1 - u0), mean[1] * (v1 - v0)];
    let deriv_tol = (size[0] * size[0] + size[1] * size[1]).sqrt().max(1.0) * EFF_ZERO_SQRT * 10.0;
    // (constant axis, at its max end): u0, v0, u1, v1
    [
        (ParamAxis::U, false),
        (ParamAxis::V, false),
        (ParamAxis::U, true),
        (ParamAxis::V, true),
    ]
    .into_iter()
    .find(|&(axis, at_max)| {
        let along = other(axis);
        let (c0, c1) = ends(s, axis);
        let c = if at_max { c1 } else { c0 };
        let (a0, a1) = ends(s, along);
        let len = a1 - a0;
        let mut singular = true;
        let mut pts = Vec::with_capacity(SIDE_SAMPLES);
        for j in 0..SIDE_SAMPLES {
            #[allow(clippy::cast_precision_loss)]
            let f = j as f64 / (SIDE_SAMPLES - 1) as f64;
            let t = a0 + f * len;
            let uv = uv_of(along, t, c);
            let Some(d) = partials_from(s, uv, [Approach::Below; 2]) else {
                return false;
            };
            let Some(p) = point_at(s, uv, [Approach::Below; 2]) else {
                return false;
            };
            let speed = d.get(index(along)).map_or(0.0, |v| v.length());
            if len * speed > APPROX {
                return false;
            }
            singular &= len * speed <= deriv_tol;
            pts.push(p);
        }
        let Some(b) = Extent3d::hull(pts) else {
            return false;
        };
        if b.max_length() > APPROX {
            return false;
        }
        let size_along = size.get(index(along)).copied().unwrap_or(0.0);
        !(singular && b.max_length() <= EFF_ZERO * (1.0 + size_along))
    })
    .map(|(axis, at_max)| Flaw::NearlySingular { axis, at_max })
}

/// `points` sampled along the iso line of `axis` at `c` (constant `axis`, the other
/// parameter running), approached from inside.
fn boundary(s: &NurbsSurface<3>, axis: ParamAxis, c: f64, n: usize) -> Option<Vec<Point3>> {
    let along = other(axis);
    let (a0, a1) = ends(s, along);
    let (_, c1) = ends(s, axis);
    (0..n)
        .map(|j| {
            #[allow(clippy::cast_precision_loss)]
            let f = j as f64 / (n - 1) as f64;
            let t = a0 + f * (a1 - a0);
            let mut side = [Approach::Above; 2];
            if let Some(x) = side.get_mut(index(axis)) {
                *x = inward(c, c1);
            }
            point_at(s, uv_of(along, t, c), side)
        })
        .collect()
}

/// The distance from `p` to the polyline through `line`.
fn polyline_distance(p: Point3, line: &[Point3]) -> f64 {
    line.windows(2)
        .filter_map(|w| match w {
            [a, b] => {
                let d = *b - *a;
                let dd = d.dot(d);
                let t = if dd > 0.0 {
                    ((p - *a).dot(d) / dd).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                Some(p.distance(*a + d * t))
            }
            _ => None,
        })
        .fold(f64::INFINITY, f64::min)
}

/// The distance from `p` to the iso line of `axis` at `c`: the nearest of a fine polyline,
/// polished by a golden-section search on the parameter about it.
fn iso_distance(s: &NurbsSurface<3>, axis: ParamAxis, c: f64, p: Point3, fine: &[Point3]) -> f64 {
    let along = other(axis);
    let (a0, a1) = ends(s, along);
    let n = fine.len();
    let Some((best, _)) = fine
        .iter()
        .enumerate()
        .map(|(i, q)| (i, p.distance_squared(*q)))
        .min_by(|a, b| a.1.total_cmp(&b.1))
    else {
        return f64::INFINITY;
    };
    #[allow(clippy::cast_precision_loss)]
    let step = (a1 - a0) / (n - 1) as f64;
    #[allow(clippy::cast_precision_loss)]
    let mid = a0 + step * best as f64;
    let (_, c1) = ends(s, axis);
    let dist = |t: f64| {
        let mut side = [Approach::Above; 2];
        if let Some(x) = side.get_mut(index(axis)) {
            *x = inward(c, c1);
        }
        point_at(s, uv_of(along, t.clamp(a0, a1), c), side).map_or(f64::INFINITY, |q| p.distance(q))
    };
    let (mut lo, mut hi) = ((mid - step).max(a0), (mid + step).min(a1));
    let g = 0.618_033_988_749_894_8;
    for _ in 0..40 {
        let (x1, x2) = (hi - g * (hi - lo), lo + g * (hi - lo));
        if dist(x1) <= dist(x2) {
            hi = x2;
        } else {
            lo = x1;
        }
    }
    dist(0.5 * (lo + hi)).min(polyline_distance(p, fine))
}

/// Test 6, the opposite natural sides of an open direction do not partly coincide: for
/// each direction (U then V) not closed, with neither side point sized, two neighbouring
/// samples of the first side within the section tolerance of the second side, while the
/// sides are not one (that is a closed direction). The pin's coincidence checker's
/// `RangeOfValues`, read on 17 samples.
pub(super) fn sides_overlap(s: &NurbsSurface<3>) -> Option<Flaw> {
    const FINE: usize = 129;
    // the pin's section tolerance of two boundaries of the default zone: their zones summed
    let x_tol = 2.0 * ZONE_DEFAULT;
    [ParamAxis::U, ParamAxis::V].into_iter().find_map(|axis| {
        if closes(s, axis, Tol::Within(NET_TOL)) {
            return None;
        }
        let (c0, c1) = ends(s, axis);
        let first = boundary(s, axis, c0, BOUNDARY_SAMPLES)?;
        let second = boundary(s, axis, c1, BOUNDARY_SAMPLES)?;
        let hull = |pts: &[Point3]| Extent3d::hull(pts.iter().copied());
        let (h1, h2) = (hull(&first)?, hull(&second)?);
        if h1.max_length() <= APPROX || h2.max_length() <= APPROX {
            return None;
        }
        // the sides' boxes, each grown by the chord's slack, must meet
        let slack = (h1.max_length() + h2.max_length()) / 8.0 + x_tol;
        h1.expanded(slack)?.intersect(h2.expanded(slack)?)?;
        // a first screen on the second side's coarse polyline, its chords' sag allowed
        let sag = h2.max_length() / 4.0;
        let close: Vec<bool> = first
            .iter()
            .map(|&p| polyline_distance(p, &second) <= x_tol + sag)
            .collect();
        if !close.windows(2).any(|w| matches!(w, [true, true])) {
            return None;
        }
        let fine = boundary(s, axis, c1, FINE)?;
        let near: Vec<bool> = first
            .iter()
            .zip(&close)
            .map(|(&p, &c)| c && iso_distance(s, axis, c1, p, &fine) <= x_tol)
            .collect();
        near.windows(2)
            .any(|w| matches!(w, [true, true]))
            .then_some(Flaw::SidesOverlap { axis })
    })
}
