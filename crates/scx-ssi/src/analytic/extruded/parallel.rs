// Written for solidcorex. Apache-2.0.
//! A plane along the sweep (row `PT64c`, the pin's `IntersectWithPlane` sweep-parallel
//! branch with `plane_patch`; research 88, surface port slice 18 as built): the sweep `E` is
//! square to the plane's normal `n`, so the height of `S(u, v) = G(u) + v E` over the plane is
//! the generator's height `f(u) = n . (G(u) - p0)` plus `v (n . E)`, which the extent keeps
//! within `w = max |v| |n . E|` (the drift). Where the generator meets the plane the surface
//! meets it along the line `G(t) + v E` (a directrix); where a stretch of the generator lies
//! in the plane the surfaces coincide over that stretch swept along `E`.
//!
//! The generator's zeros over its range are the certified search's
//! ([`Curve::property_zeros`] for [`Property::Plane`], to `room = tol - w - off`, the
//! tolerance less the drift and the ruled net's offset): a [`Zero::At`] is a proved
//! crossing, a [`Zero::Near`] a zero not ruled out (a touch), a [`Zero::Along`] a stretch
//! enclosed within `room` of the plane. A stretch of a NURBS generator in the plane is whole
//! spans (a polynomial or rational span in a plane over an interval is in it everywhere), so
//! the ranges are the whole spans inside an `Along` stretch whose control points are within
//! `room` ([`lying`], the in-plane answer's bound); an `Along` stretch holding none is a
//! touch, at its extreme height (the zeros of [`Property::Across`]). Past a range's end the
//! stretch may run on while the generator stays within `room`: no farther than a departure
//! at the tangent angle (2 degrees) would, `room / sin 2deg`, else the pair is the general
//! method's (a tangential or slow departure, as the pin's). Each range is the coincident
//! pieces of the range swept over the extent and cut to the plane's (the in-plane answer's
//! [`region`]); each point is the directrix cut to the plane's extent and the sweep's, a
//! point where that is no longer than the tolerance. A directrix along a side of the plane's
//! extent and within the tolerance of it is on that side (kept, cut exactly along it).
//!
//! | pin | here |
//! |---|---|
//! | the solver's ranges, `extended_ranges` and `past_end` (a span certified in the plane at the working precision, the departure past it certified by a Bernstein bound, else declined) | the search's `Along` stretches, cut to the whole spans whose control points are within `room` (the in-plane answer's bar, the tolerance, where the pin's is the working precision); the stretch past a range end no longer than `room / sin 2deg` (a departure steeper than the tangent angle), else declined: the departure certificate, and the departure zone's point solutions are inside the stretch |
//! | `range_piece`, `monotone_region`, `slab_region`, `close_ring`, `merged_corner`, `directrix`, `segment` (the region's boundary curves, from the monotone sweep's copies and sides or the slab's cut polygon, vertices merged within their bounds) | [`region`]'s pieces: each a convex polygon in both uv, the boolean taking a coincident region's boundary from its lying edges; the polygons' sides at the range ends are the end directrices cut to the extents exactly, the sides along `u` the copies at `v0` and `v1`, so the boundary is the pin's without a merge. A folded range (no monotone `mu`) is its pieces, overlapping where it folds, where the pin needs the slab's certificate |
//! | a point solution whose directrix `mu` lies within a region's `[alpha, beta]` declines | the same: a directrix met by a range (the search for `mu (G - G(t)) = 0` over it, to the tolerance) declines (Open: the region would hold a crossing curve) |
//! | `create_directrix_from_point` trimmed by `trim_plane_line_to_plane_domain`, `length < tol` made a degenerate (touching) line | the line `G(t) + v E` cut to the plane's extent and to `[v0, v1]` (both exact); no longer than the tolerance: an [`IntersectionPoint`] |
//! | tangent when the generator's unit tangent is square to `n` within 2 degrees (and its speed above the scaled zero) | the same rule |
//! | close tangent hits and a closed generator's seam hits deduplicated, the smaller solution value kept | consecutive points within the tolerance in space (and a closed generator's first and last) are one, the one nearer the plane kept |
//! | the curve types `Crossing`, `Tangent`, `Touching`, `RegionBoundary` in one list | [`Intersection::Mixed`] when a stretch lies in the plane and another meets it, else [`Intersection::Coincident`] or [`Intersection::Pieces`] |
//!
//! [`Intersection::Empty`] needs the generator's control points (of the spans meeting the
//! range, positive weights) all on one side of the plane, more than `tol + w + off` from it;
//! without zeros otherwise the pair stays [`Closed::General`](scx_surface::Closed::General).

use std::sync::Arc;

use scx_curve::{Curve, Line, Property, Zero};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::math::{EFF_ZERO, EFF_ZERO_SQRT};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Plane;

use super::super::section::Order;
use super::super::{Contact, Intersection, IntersectionCurve, IntersectionPoint};
use super::{REL_SLACK, Sweep, region};

/// The pieces the searches of one answer may look at (the pin's `PIECE_BUDGET`, the share
/// of its patch's searches).
const PIECE_BUDGET: u64 = 4000;

/// The sine of the angle within which a crossing is a tangent: `sin 2deg` (the pin's
/// `deg2rad(2.0)` with `is_perpendicular_to`).
const TANGENT_SINE: f64 = 0.034_899_496_702_500_97;

/// Whether the sweep runs along the plane: `E` square to `n` within `EFF_ZERO_SQRT` (the
/// pin's `sweep_parallel_to_plane`, `is_perpendicular_to` with that angle).
pub(super) fn along(sweep: &Sweep<'_>, plane: &Plane) -> bool {
    let e = sweep.along;
    let ne = plane.frame().z().dot(e);
    ne.abs() <= EFF_ZERO_SQRT * e.length()
}

/// The section of `sweep` by `plane` over `pe` where the sweep runs along the plane (module
/// docs): `Some` answer, or `None` where no rule above proves one (the general method).
pub(super) fn parallel(
    sweep: &Sweep<'_>,
    plane: &Plane,
    pe: &Extent2d,
    tol: f64,
    order: Order,
) -> Option<Intersection> {
    let c = sweep.generator;
    let f = plane.frame();
    let (n, p0) = (*f.z(), f.origin());
    let normal = n.normalized()?;
    let along = sweep.along;
    let [u0, u1] = sweep.u;
    let [v0, v1] = sweep.v;
    let dom = c.domain();
    if !(dom.min() <= u0
        && u1 <= dom.max()
        && u0 < u1
        && v0 < v1
        && v0.is_finite()
        && v1.is_finite())
    {
        return None;
    }
    let v_most = v0.abs().max(v1.abs());
    let w = v_most * n.dot(along).abs() + REL_SLACK * v_most * along.length();
    let room = tol - w - sweep.off;
    // (a NaN fails the comparison)
    let roomy = room > 0.0;
    if !roomy {
        return None;
    }
    let curve = Curve::Nurbs(Arc::new(c.clone()));
    let range = Extent1d::new(u0, u1)?;
    let mut budget = Budget::new(PIECE_BUDGET);
    let stop = Stop::new();
    let zeros = curve
        .property_zeros(
            range,
            Property::Plane { origin: p0, normal },
            room,
            &mut budget,
            &stop,
        )
        .ok()?;
    let height = |t: f64| n.dot(curve.point(t) - p0);
    if zeros.is_empty() {
        return apart(sweep, n, p0, tol + w + sweep.off).then_some(Intersection::Empty);
    }

    // The ranges in the plane, and the points where the generator meets it.
    let spill = room / TANGENT_SINE;
    let mut ranges: Vec<[f64; 2]> = Vec::new();
    let mut sols: Vec<f64> = Vec::new();
    for z in zeros {
        match z {
            Zero::At(t) | Zero::Near(t) => sols.push(t),
            Zero::Along(e) => {
                let runs = lying(sweep, n, p0, room, [e.min(), e.max()])?;
                if runs.is_empty() {
                    // A touch: where the height is extreme (the tangent square to `n`).
                    let flat = curve
                        .property_zeros(e, Property::Across(normal), EFF_ZERO, &mut budget, &stop)
                        .ok()?;
                    let t = flat
                        .iter()
                        .map(Zero::start)
                        .chain([e.min(), e.max()])
                        .min_by(|&x, &y| height(x).abs().total_cmp(&height(y).abs()))?;
                    sols.push(t);
                    continue;
                }
                // Past a range's end the generator stays within the tolerance of the plane
                // only for as long as a departure steeper than the tangent angle would: a
                // flatter one (or a stretch between ranges not certified) is the general
                // method's, as the pin's departure certificate.
                let mut ends = vec![e.min()];
                for r in &runs {
                    ends.extend(r);
                }
                ends.push(e.max());
                for gap in ends.chunks(2) {
                    let [x, y] = *gap else { return None };
                    if (curve.point(y) - curve.point(x)).length() > spill {
                        return None;
                    }
                }
                ranges.extend(runs);
            }
        }
    }
    let sols = one_each(&curve, sols, &height, tol, [u0, u1]);

    // A directrix that meets a range would cross the region or run along its edge (Open,
    // as the pin): the general method.
    let across = n.cross(along).normalized()?;
    for &t in &sols {
        let q = curve.point(t);
        for &[a, b] in &ranges {
            let met = curve
                .property_zeros(
                    Extent1d::new(a, b)?,
                    Property::Plane {
                        origin: q,
                        normal: across,
                    },
                    tol,
                    &mut budget,
                    &stop,
                )
                .ok()?;
            if !met.is_empty() {
                return None;
            }
        }
    }

    let uv = |q: Point3| {
        let d = q - p0;
        Point2::new(d.dot(*f.x()), d.dot(*f.y()))
    };
    let ev = Vec2::new(along.dot(*f.x()), along.dot(*f.y()));
    let mut curves = Vec::new();
    let mut points = Vec::new();
    for t in sols {
        let jet = curve.jet::<1>(t, Approach::Above);
        let (q, d1) = (jet.point, jet.d[0]);
        let Some([va, vb]) = clip_line(uv(q), ev, [v0, v1], pe, tol) else {
            continue;
        };
        let near = height(t).abs() + w + sweep.off;
        let claimed = near <= tol;
        if !claimed {
            return None;
        }
        let speed = d1.length();
        let scaled_zero = EFF_ZERO * (1.0 + speed.max(q.to_vec().max_dimension()));
        let tangent = speed > scaled_zero && (d1.dot(n) / speed).abs() <= TANGENT_SINE;
        let contact = if tangent {
            Contact::Tangent
        } else {
            Contact::Transversal
        };
        let (pa, pb) = (q + along * va, q + along * vb);
        if (pb - pa).length() <= tol {
            points.push(IntersectionPoint {
                point: pa + (pb - pa) * 0.5,
                contact,
            });
            continue;
        }
        // `n_s x n` (the surface first) is `E (G' . n)`: along `E` where the generator
        // rises through the plane.
        let forward = ((d1.dot(n) >= 0.0) == matches!(order, Order::PlaneSecond)) != sweep.swapped;
        let (line, span) = if forward {
            (Line::new(q, along).ok()?, Extent1d::new(va, vb)?)
        } else {
            (Line::new(q, -along).ok()?, Extent1d::new(-vb, -va)?)
        };
        curves.push(IntersectionCurve {
            curve: Curve::Line(line),
            span,
            contact,
            near: Length::from_mm(near),
        });
    }

    // The coincident pieces of each range.
    let base = |u: f64| uv(curve.point(u));
    let to_uv = |u: f64, v: f64| {
        let (u, v) = (u.clamp(u0, u1), v.clamp(v0, v1) + sweep.v_at);
        if sweep.swapped {
            Point2::new(v, u)
        } else {
            Point2::new(u, v)
        }
    };
    let mut overlaps = Vec::new();
    for [a, b] in ranges {
        let cuts: Vec<f64> = c
            .knots()
            .iter()
            .copied()
            .filter(|&k| a < k && k < b)
            .collect();
        overlaps.extend(region(
            &base,
            &cuts,
            [a, b],
            (ev, [v0, v1]),
            &to_uv,
            pe,
            tol,
        )?);
    }
    Some(if overlaps.is_empty() {
        Intersection::pieces(curves, points)
    } else if curves.is_empty() && points.is_empty() {
        Intersection::Coincident(overlaps)
    } else {
        Intersection::Mixed {
            overlaps,
            curves,
            points,
        }
    })
}

/// The points `sols` (in increasing order), each place once: of consecutive points within
/// `tol` of each other in space, and of a closed generator's first and last, the one nearer
/// the plane kept (the pin's close tangent hits and seam hits).
fn one_each(
    curve: &Curve,
    sols: Vec<f64>,
    height: &impl Fn(f64) -> f64,
    tol: f64,
    [u0, u1]: [f64; 2],
) -> Vec<f64> {
    let nearer = |a: f64, b: f64| {
        if height(b).abs() < height(a).abs() {
            b
        } else {
            a
        }
    };
    let mut out: Vec<f64> = Vec::with_capacity(sols.len());
    for t in sols {
        match out.last_mut() {
            Some(last) if (curve.point(*last) - curve.point(t)).length() < tol => {
                *last = nearer(*last, t);
            }
            _ => out.push(t),
        }
    }
    let closed = (curve.point(u0) - curve.point(u1)).length() < tol;
    if closed
        && out.len() >= 2
        && let (Some(&first), Some(&last)) = (out.first(), out.last())
        && (curve.point(first) - curve.point(last)).length() < tol
    {
        let keep = nearer(first, last);
        out.pop();
        if let Some(f) = out.first_mut() {
            *f = keep;
        }
    }
    out
}

/// The runs of whole spans of `sweep`'s generator inside `[a, b]` (cut at the range's ends
/// where those are the extent's) whose control points are all within `room` of the plane
/// `(n, p0)` (positive weights: the span lies in their hull). A polynomial or rational span
/// within the plane over a stretch is within it everywhere, so a stretch of the generator
/// in the plane is whole spans. `None` for a weight that is not positive.
fn lying(
    sweep: &Sweep<'_>,
    n: Vec3,
    p0: Point3,
    room: f64,
    [a, b]: [f64; 2],
) -> Option<Vec<[f64; 2]>> {
    let c = sweep.generator;
    let [u0, u1] = sweep.u;
    let p = c.degree();
    let knots = c.knots();
    let mut cuts: Vec<f64> = Vec::new();
    if a <= u0 {
        cuts.push(u0);
    }
    cuts.extend(
        knots
            .iter()
            .copied()
            .filter(|&k| a <= k && k <= b && u0 <= k && k <= u1),
    );
    if b >= u1 {
        cuts.push(u1);
    }
    cuts.dedup();
    let mut runs: Vec<[f64; 2]> = Vec::new();
    for w in cuts.windows(2) {
        let [s, t] = *w else { continue };
        if s >= t {
            continue;
        }
        let mut within = true;
        for (i, q) in c.points().iter().enumerate() {
            let (lo, hi) = (*knots.get(i)?, *knots.get(i + p + 1)?);
            if hi <= s || lo >= t {
                continue;
            }
            if let Some(w) = c.weights().and_then(|w| w.get(i))
                && !(*w > 0.0 && w.is_finite())
            {
                return None;
            }
            let q = Point3::new(q[0], q[1], q[2]);
            let slack =
                REL_SLACK * ((q - p0).length() + q.to_vec().length() + p0.to_vec().length());
            within &= n.dot(q - p0).abs() + slack <= room;
        }
        if !within {
            continue;
        }
        match runs.last_mut() {
            Some(r) if r[1] == s => r[1] = t,
            _ => runs.push([s, t]),
        }
    }
    Some(runs)
}

/// Whether every control point of the spans of `sweep`'s generator that meet its range is on
/// one side of the plane `(n, p0)`, more than `gap` from it (positive weights: the generator
/// lies in their hull).
fn apart(sweep: &Sweep<'_>, n: Vec3, p0: Point3, gap: f64) -> bool {
    let c = sweep.generator;
    let [u0, u1] = sweep.u;
    let p = c.degree();
    let knots = c.knots();
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for (i, q) in c.points().iter().enumerate() {
        let (Some(&a), Some(&b)) = (knots.get(i), knots.get(i + p + 1)) else {
            return false;
        };
        if b <= u0 || a >= u1 {
            continue;
        }
        if let Some(w) = c.weights().and_then(|w| w.get(i))
            && !(*w > 0.0 && w.is_finite())
        {
            return false;
        }
        let q = Point3::new(q[0], q[1], q[2]);
        let h = n.dot(q - p0);
        let slack = REL_SLACK * ((q - p0).length() + q.to_vec().length() + p0.to_vec().length());
        lo = lo.min(h - slack);
        hi = hi.max(h + slack);
    }
    lo > gap || hi < -gap
}

/// The parameters `[va, vb]` within `[v0, v1]` where the plane-uv line `q + v ev` is inside
/// `pe` (sides included), or `None` where it misses (Liang and Barsky). A line along a
/// side is inside up to `slack` past it (on the side to rounding); across a side the cut
/// is exact.
fn clip_line(
    q: Point2,
    ev: Vec2,
    [v0, v1]: [f64; 2],
    pe: &Extent2d,
    slack: f64,
) -> Option<[f64; 2]> {
    let (lo, hi) = (pe.min(), pe.max());
    let (mut a, mut b) = (v0, v1);
    for (x, dx, l, h) in [(q.x, ev.x, lo.x, hi.x), (q.y, ev.y, lo.y, hi.y)] {
        if dx == 0.0 {
            if !(l - slack <= x && x <= h + slack) {
                return None;
            }
            continue;
        }
        let (s, t) = ((l - x) / dx, (h - x) / dx);
        let (s, t) = if s <= t { (s, t) } else { (t, s) };
        a = a.max(s);
        b = b.min(t);
    }
    (a <= b && a.is_finite() && b.is_finite()).then_some([a, b])
}

#[cfg(test)]
mod tests;
