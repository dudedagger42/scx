// Written for solidcorex. Apache-2.0.
//! A face's loops read back as plane segments, so a stage can check that they still bound a
//! region (no two of their segments cross or touch): a plane face's in the plane's own
//! coordinates ([`plane_loops`]), a curved face's in its uv ([`uv_loops`]). Shared by
//! [`extend`](crate::extend) and [`replace`](crate::replace).

use core::f64::consts::{FRAC_PI_2, PI, TAU};
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{EdgeId, EdgeShape, Face, UseGeom, VertexId};
use scx_curve::{Curve, Curve2};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::NurbsCurve;
use scx_planar::Segment;
use scx_surface::Surface;
/// Face `face`'s loops as plane segments, outer first, one segment a use: `None` when the face
/// is not on a plane, or an edge is other than a line, a circle or an ellipse arc
/// ([`use_segment`]).
pub(crate) fn plane_loops(face: Face<'_>) -> Option<Vec<Vec<Segment>>> {
    plane_use_pieces(face)?
        .into_iter()
        .map(|lp| {
            lp.into_iter()
                .map(|mut p| (p.len() == 1).then(|| p.remove(0)))
                .collect()
        })
        .collect()
}

/// Face `face`'s loops as plane segments, outer first, for a region check only: as
/// [`plane_loops`], but a polynomial NURBS edge of degree at most 3 is read as its Bezier
/// spans, several segments for the one use.
pub(crate) fn plane_region_loops(face: Face<'_>) -> Option<Vec<Vec<Segment>>> {
    Some(
        plane_use_pieces(face)?
            .into_iter()
            .map(|lp| lp.into_iter().flatten().collect())
            .collect(),
    )
}

/// Each use of each loop of plane face `face` as its plane segments: one for a line, a circle
/// or an ellipse arc ([`use_segment`]), a polynomial NURBS edge's Bezier spans over the edge's
/// interval. `None` when the face is not on a plane or an edge is of another kind.
fn plane_use_pieces(face: Face<'_>) -> Option<Vec<Vec<Vec<Segment>>>> {
    let Surface::Plane(pl) = face.surface() else {
        return None;
    };
    let fr = pl.frame();
    let mut loops = Vec::new();
    for lp in face.loops() {
        let mut uses = Vec::new();
        for u in lp.uses() {
            let ends = (u.start(), u.end());
            let closed = ends.0.id() == ends.1.id();
            let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
                return None;
            };
            let piece = if let Curve::Nurbs(n) = curve {
                nurbs_spans(n, *interval, u.sense(), fr)?
            } else {
                vec![use_segment(
                    curve,
                    u.sense(),
                    [ends.0.point(), ends.1.point()],
                    closed,
                    fr,
                )?]
            };
            uses.push(piece);
        }
        loops.push(uses);
    }
    Some(loops)
}

/// A polynomial NURBS edge over `interval` in the plane frame `fr`'s coordinates (an affine
/// image, exact on its control points), read as its Bezier spans in the use's `sense`. `None`
/// for a rational curve or one of degree above 3.
fn nurbs_spans(
    n: &NurbsCurve<3>,
    interval: Extent1d,
    sense: Sense,
    fr: &Frame,
) -> Option<Vec<Segment>> {
    if n.is_rational() {
        return None;
    }
    let flat: Vec<[f64; 2]> = n
        .points()
        .iter()
        .map(|p| {
            let q = plane_point(fr, Point3::new(p[0], p[1], p[2]));
            [q.x, q.y]
        })
        .collect();
    let flat = NurbsCurve::new(n.knot_vector().clone(), flat, None).ok()?;
    let mut piece = cubic_spans(&flat, interval.min(), interval.max())?;
    if sense == Sense::Reversed {
        piece.reverse();
        for p in &mut piece {
            *p = p.reversed();
        }
    }
    Some(piece)
}

/// One use of an edge lying in a plane as a plane segment, in the coordinates
/// `((p - o).x, (p - o).y)` of the plane's frame `fr` (origin `o`, axes `x`, `y`): the line,
/// the circle's arc from `ends[0]` to `ends[1]` (the whole circle where the use is `closed`),
/// or the ellipse's arc between them, turning about the frame's `z` by the use's `sense`.
/// `None` for another curve, or a whole ellipse.
pub(crate) fn use_segment(
    curve: &Curve,
    sense: Sense,
    [s, e]: [Point3; 2],
    closed: bool,
    fr: &Frame,
) -> Option<Segment> {
    let at = |p: Point3| plane_point(fr, p);
    let turning = |z: Vec3, own: Sense| {
        if z.dot(fr.z().as_vec()) * own.sign() * sense.sign() > 0.0 {
            Sense::Forward
        } else {
            Sense::Reversed
        }
    };
    match curve {
        Curve::Line(_) => Some(Segment::line(at(s), at(e))),
        Curve::Circle(c) => {
            let sense = turning(c.frame().z().as_vec(), c.sense());
            let centre = at(c.frame().origin());
            Some(if closed {
                Segment::circle(centre, c.radius().mm(), sense)
            } else {
                Segment::arc(centre, at(s), at(e), sense)
            })
        }
        Curve::Ellipse(c) if !closed => {
            let sense = turning(c.frame().z().as_vec(), c.sense());
            let a = c.semi_x().mm();
            let major = c.frame().x().as_vec() * a;
            let major = Vec2::new(major.dot(fr.x().as_vec()), major.dot(fr.y().as_vec()));
            let centre = at(c.frame().origin());
            Some(Segment::ellipse(
                centre,
                major,
                c.semi_y().mm() / a,
                [at(s), at(e)],
                sense,
            ))
        }
        _ => None,
    }
}

/// `p` in the coordinates `((p - o).x, (p - o).y)` of the plane frame `fr`.
pub(crate) fn plane_point(fr: &Frame, p: Point3) -> Point2 {
    let d = p - fr.origin();
    Point2::new(d.dot(fr.x().as_vec()), d.dot(fr.y().as_vec()))
}

/// A plane face's loops where they pass a vertex more than once, as where two walls standing
/// on the face touch along an edge (the pin's #25285): split there into the simple loops they
/// are made of.
pub(crate) struct Lobes {
    /// Each lobe's segments, with whether it starts at such a vertex, the outer loop's first.
    lobes: Vec<Vec<(Segment, Option<VertexId>)>>,
    /// The loop each lobe comes from.
    pub(crate) from: Vec<usize>,
}

impl Lobes {
    /// The lobes of `face`, whose loops `loops` are [`plane_loops`]'s (one segment a use):
    /// `None` when its loops pass every vertex once.
    pub(crate) fn of(face: Face<'_>, loops: &[Vec<Segment>]) -> Option<Self> {
        let starts: Vec<Vec<VertexId>> = face
            .loops()
            .map(|lp| lp.uses().map(|u| u.start().id()).collect())
            .collect();
        let mut seen = BTreeSet::new();
        let shared: BTreeSet<VertexId> = starts
            .iter()
            .flatten()
            .copied()
            .filter(|&v| !seen.insert(v))
            .collect();
        if shared.is_empty() {
            return None;
        }
        let Surface::Plane(pl) = face.surface() else {
            return None;
        };
        let place: BTreeMap<VertexId, Point3> = face
            .uses()
            .map(|u| (u.start().id(), u.start().point()))
            .collect();
        let fr = pl.frame();
        // A whole circle through a shared vertex is the arc from there round to there.
        let opened = |s: Segment, v: VertexId| match (s, place.get(&v)) {
            (Segment::Circle { centre, sense, .. }, Some(&p)) if shared.contains(&v) => {
                let d = p - fr.origin();
                let at = Point2::new(d.dot(fr.x().as_vec()), d.dot(fr.y().as_vec()));
                Segment::arc(centre, at, at, sense)
            }
            _ => s,
        };
        let mut lobes = Vec::new();
        let mut from = Vec::new();
        for (i, (segs, vs)) in loops.iter().zip(&starts).enumerate() {
            // The walk so far; a vertex met again closes the lobe walked since.
            let mut walk: Vec<(Segment, VertexId)> = Vec::new();
            let mut close = |lobe: Vec<(Segment, VertexId)>| {
                if !lobe.is_empty() {
                    let at = |v: VertexId| shared.contains(&v).then_some(v);
                    lobes.push(lobe.into_iter().map(|(s, v)| (s, at(v))).collect());
                    from.push(i);
                }
            };
            for (&s, &v) in segs.iter().zip(vs) {
                if let Some(k) = walk.iter().position(|&(_, w)| w == v) {
                    close(walk.split_off(k));
                }
                walk.push((opened(s, v), v));
            }
            close(walk);
        }
        // The outer loop's widest lobe is the face's outer one.
        let width = |l: &Vec<(Segment, Option<VertexId>)>| {
            let b = l.iter().map(|(s, _)| seg_box(s, 0.0));
            let b = b.reduce(|a, q| {
                [
                    a[0].min(q[0]),
                    a[1].max(q[1]),
                    a[2].min(q[2]),
                    a[3].max(q[3]),
                ]
            });
            b.map_or(0.0, |b| (b[1] - b[0]).max(b[3] - b[2]))
        };
        let outer = (0..lobes.len())
            .filter(|&k| from.get(k) == Some(&0))
            .max_by(|&a, &b| {
                let w = |k: usize| lobes.get(k).map_or(0.0, width);
                w(a).total_cmp(&w(b)).then(b.cmp(&a))
            })?;
        lobes.swap(0, outer);
        from.swap(0, outer);
        Some(Self { lobes, from })
    }

    /// The lobes with each corner at a shared vertex cut off by the chord between the points
    /// `s` along its two segments, and the most, over those vertices, that the nearest cut
    /// ends of two corners there stand apart. `None` where a segment is not longer than four
    /// such cuts.
    pub(crate) fn cut(&self, s: f64) -> Option<(Vec<Vec<Segment>>, f64)> {
        let mut ends: BTreeMap<VertexId, Vec<[Point2; 2]>> = BTreeMap::new();
        let mut out = Vec::new();
        for lobe in &self.lobes {
            let n = lobe.len();
            let mut segs = Vec::new();
            for (i, &(seg, at)) in lobe.iter().enumerate() {
                let next = lobe.get((i + 1) % n).and_then(|l| l.1);
                segs.push(shortened(&seg, at.is_some(), next.is_some(), s)?);
            }
            let mut closed = Vec::new();
            for (i, &(_, at)) in lobe.iter().enumerate() {
                let (before, seg) = (segs.get((i + n - 1) % n)?, *segs.get(i)?);
                if let Some(v) = at {
                    let chord = [before.end(), seg.start()];
                    closed.push(Segment::line(chord[0], chord[1]));
                    ends.entry(v).or_default().push(chord);
                }
                closed.push(seg);
            }
            out.push(closed);
        }
        let nearest = |corners: &Vec<[Point2; 2]>| {
            let mut near = f64::INFINITY;
            for (i, a) in corners.iter().enumerate() {
                for b in corners.iter().skip(i + 1) {
                    for (p, q) in a.iter().flat_map(|p| b.iter().map(move |q| (p, q))) {
                        near = near.min(p.distance(*q));
                    }
                }
            }
            near
        };
        let apart = ends.values().map(nearest).fold(0.0, f64::max);
        Some((out, apart))
    }
}

/// `seg` less the length `s` at its start and its end, where asked: `None` where it is not
/// longer than four such lengths, or is neither a line nor of a circle. An arc with equal
/// ends is a whole circle started there.
fn shortened(seg: &Segment, start: bool, end: bool, s: f64) -> Option<Segment> {
    if !(start || end) {
        return Some(*seg);
    }
    let turn = |c: Point2, p: Point2, a: f64| {
        let (sin, cos) = fmath::sin_cos(a);
        let d = p - c;
        c + Vec2::new(cos * d.x - sin * d.y, sin * d.x + cos * d.y)
    };
    match *seg {
        Segment::Line { start: a, end: b } => {
            let l = a.distance(b);
            let step = (b - a) * (s / l);
            (l > 4.0 * s).then(|| {
                Segment::line(
                    if start { a + step } else { a },
                    if end { b - step } else { b },
                )
            })
        }
        Segment::Arc {
            centre,
            start: a,
            end: b,
            sense,
        } => {
            let r = centre.distance(a);
            let (da, db) = (a - centre, b - centre);
            let sweep =
                sense.sign() * fmath::atan2(da.x * db.y - da.y * db.x, da.x * db.x + da.y * db.y);
            // A whole turn where the ends are one point (a circle started at its vertex).
            let sweep = if a == b { TAU } else { sweep.rem_euclid(TAU) };
            let by = sense.sign() * s / r;
            (sweep * r > 4.0 * s).then(|| {
                Segment::arc(
                    centre,
                    if start { turn(centre, a, by) } else { a },
                    if end { turn(centre, b, -by) } else { b },
                    sense,
                )
            })
        }
        _ => None,
    }
}

/// A curved face's loops in its uv, outer first, when every pcurve is straight there or a
/// traced (polynomial NURBS) curve of degree at most 3, and each loop closes in uv within
/// `tol` (it crosses no seam). A traced pcurve is read as its Bezier spans, each a cubic,
/// over the use's interval. A pole's point use adds nothing. `None` for any other face: it
/// is not checked (research 78 `LO8n`; task `CO29b`).
pub(crate) fn uv_loops(face: Face<'_>, tol: f64) -> Option<Vec<Vec<Segment>>> {
    let mut loops: Vec<Vec<Segment>> = Vec::new();
    for lp in face.loops() {
        let mut segs: Vec<Segment> = Vec::new();
        for u in lp.uses() {
            let mut piece: Vec<Segment> = match u.geom() {
                UseGeom::Pcurve {
                    curve: c @ (Curve2::Line(_) | Curve2::AngleLine(_)),
                    interval,
                } => vec![Segment::line(
                    c.point(interval.min()),
                    c.point(interval.max()),
                )],
                UseGeom::Pcurve {
                    curve: Curve2::Nurbs(n),
                    interval,
                } => cubic_spans(n, interval.min(), interval.max())?,
                UseGeom::Point(_) => continue,
                UseGeom::Pcurve { .. } => return None,
            };
            if u.sense() == Sense::Reversed {
                piece.reverse();
                for s in &mut piece {
                    *s = s.reversed();
                }
            }
            segs.extend(piece);
        }
        let next = segs.iter().cycle().skip(1);
        if segs.len() < 2
            || segs
                .iter()
                .zip(next)
                .any(|(a, b)| a.end().distance(b.start()) > tol)
        {
            return None;
        }
        loops.push(segs);
    }
    Some(loops)
}

/// The Bezier spans of the polynomial curve `n` of degree 1 to 3 over `[a, b]`, each a cubic
/// (a line for degree 1): `None` for a rational, unclamped or higher-degree curve.
fn cubic_spans(n: &NurbsCurve<2>, a: f64, b: f64) -> Option<Vec<Segment>> {
    let p = n.degree();
    if n.is_rational() || !(1..=3).contains(&p) {
        return None;
    }
    let clamped = |k: &[f64]| {
        let (Some(&lo), Some(&hi)) = (k.first(), k.last()) else {
            return false;
        };
        k.len() > 2 * p + 1
            && k.iter().take(p + 1).all(|&t| t == lo)
            && k.iter().rev().take(p + 1).all(|&t| t == hi)
    };
    if !clamped(n.knots()) {
        return None;
    }
    let d = n.domain();
    let eps = 1e-12 * (d.max() - d.min()).abs().max(1.0);
    let mut c = n.clone();
    if a > d.min() + eps {
        c = c.split(a).ok()?.1;
    }
    if b < c.domain().max() - eps {
        c = c.split(b).ok()?.0;
    }
    // Every inner knot raised to the degree: the points then fall into spans of p + 1.
    let knots = c.knots().to_vec();
    let inner = knots
        .get(p + 1..knots.len().saturating_sub(p + 1))
        .unwrap_or(&[]);
    let mut at = 0;
    while let Some(&t) = inner.get(at) {
        let m = inner.iter().skip(at).take_while(|&&k| k == t).count();
        if m < p {
            c = c.insert_knot(t, p - m).ok()?;
        }
        at += m;
    }
    let q: Vec<Point2> = c.points().iter().map(|x| Point2::new(x[0], x[1])).collect();
    let mut out = Vec::with_capacity(q.len() / p);
    for w in q.windows(p + 1).step_by(p) {
        out.push(match *w {
            [s, e] => Segment::line(s, e),
            [s, m, e] => Segment::cubic(s, s + (m - s) * (2.0 / 3.0), e + (m - e) * (2.0 / 3.0), e),
            [s, c1, c2, e] => Segment::cubic(s, c1, c2, e),
            _ => return None,
        });
    }
    Some(out)
}

/// Points whose hull holds segment `seg`, in its order from start to end: a line's and a
/// cubic's control points; an arc's ends with, for each piece of at most a quarter turn, the
/// meeting of its end tangents and its end (each piece lies in that triangle). `None` for
/// any other kind.
fn hull(seg: &Segment) -> Option<Vec<Point2>> {
    match *seg {
        Segment::Line { start, end } => Some(vec![start, end]),
        Segment::Cubic { start, c1, c2, end } => Some(vec![start, c1, c2, end]),
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let r = start.distance(centre);
            let a0 = fmath::atan2(start.y - centre.y, start.x - centre.x);
            let a1 = fmath::atan2(end.y - centre.y, end.x - centre.x);
            let sign = sense.sign();
            let sweep = (sign * (a1 - a0)).rem_euclid(TAU);
            if !r.is_finite() || sweep <= 0.0 {
                return None;
            }
            let pieces: u32 = if sweep <= FRAC_PI_2 {
                1
            } else if sweep <= PI {
                2
            } else if sweep <= 3.0 * FRAC_PI_2 {
                3
            } else {
                4
            };
            let step = sweep / f64::from(pieces);
            let reach = r / fmath::cos(0.5 * step);
            let on = |rad: f64, ang: f64| {
                Point2::new(
                    centre.x + rad * fmath::cos(ang),
                    centre.y + rad * fmath::sin(ang),
                )
            };
            let mut pts = vec![start];
            for k in 0..pieces {
                let a = a0 + sign * step * f64::from(k);
                pts.push(on(reach, a + sign * 0.5 * step));
                pts.push(if k + 1 == pieces {
                    end
                } else {
                    on(r, a + sign * step)
                });
            }
            Some(pts)
        }
        _ => None,
    }
}

/// Whether two segments with hulls `ha` and `hb` (hull points from start to end), the first
/// ending at `p` where the second starts, are shown to meet only there: a line through the
/// joint, square to the mean of their directions at it, has every other hull point of the
/// first strictly on one side and of the second strictly on the other.
fn joint_clear(ha: &[Point2], hb: &[Point2], p: Point2) -> bool {
    let ha = ha.split_last().map_or(ha, |(_, rest)| rest);
    let before = ha.iter().rev().find(|q| q.distance(p) > 0.0);
    let after = hb.iter().skip(1).find(|q| q.distance(p) > 0.0);
    let (Some(&qa), Some(&qb)) = (before, after) else {
        return false;
    };
    let (da, db) = (p - qa, qb - p);
    let t = da * (1.0 / da.length()) + db * (1.0 / db.length());
    if t.length().is_nan() || t.length() <= 1e-9 {
        return false;
    }
    ha.iter().all(|q| (*q - p).dot(t) < 0.0) && hb.iter().skip(1).all(|q| (*q - p).dot(t) > 0.0)
}

/// Whether loop `lp` is shown by boxes and joints not to cross or touch itself: no two
/// segments apart in the loop have boxes (grown by `pad`) that meet, or where two do, a line
/// separates their hulls by `pad` ([`hulls_apart`]); and at each joint the two segments meet
/// only there ([`joint_clear`]). A loop of one segment (a whole circle) is
/// clear; one of two is left to the exact check. `false` says nothing either way.
fn loop_clear(lp: &[Segment], pad: f64) -> bool {
    let n = lp.len();
    if n < 2 {
        return true;
    }
    if n == 2 {
        return false;
    }
    let Some(hulls) = lp.iter().map(hull).collect::<Option<Vec<Vec<Point2>>>>() else {
        return false;
    };
    if !hulls
        .iter()
        .zip(hulls.iter().cycle().skip(1))
        .zip(lp.iter().cycle().skip(1))
        .all(|((a, b), s)| joint_clear(a, b, s.start()))
    {
        return false;
    }
    // Sweep the hulls' boxes along x: each meets only those still open when it starts.
    let apart = |i: usize, j: usize| match (hulls.get(i), hulls.get(j)) {
        (Some(a), Some(b)) => hulls_apart(a, b, pad),
        _ => false,
    };
    let mut boxes: Vec<(usize, [f64; 4])> = hulls
        .iter()
        .map(|h| points_box(h, pad))
        .enumerate()
        .collect();
    boxes.sort_by(|(i, a), (j, b)| a[0].total_cmp(&b[0]).then(i.cmp(j)));
    let mut open: Vec<(usize, [f64; 4])> = Vec::new();
    for (i, bi) in boxes {
        open.retain(|(_, bj)| bj[1] >= bi[0]);
        for (j, bj) in &open {
            let apart_in_loop = (i + 1) % n != *j && (j + 1) % n != i;
            if apart_in_loop && meet(&bi, bj) && !apart(i, *j) {
                return false;
            }
        }
        open.push((i, bi));
    }
    true
}

/// The box `[x_lo, x_hi, y_lo, y_hi]` of points `h`, grown by `pad`.
fn points_box(h: &[Point2], pad: f64) -> [f64; 4] {
    let b = h.iter().fold(
        [
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
        ],
        |b, q| [b[0].min(q.x), b[1].max(q.x), b[2].min(q.y), b[3].max(q.y)],
    );
    [b[0] - pad, b[1] + pad, b[2] - pad, b[3] + pad]
}

/// Whether a line separates point sets `a` and `b` (each a hull's points) by more than
/// `pad`, tried square to each side of either polygon as listed. A pair of convex hulls
/// that are apart is not always shown so when its points are not in hull order: `false`
/// says nothing either way.
fn hulls_apart(a: &[Point2], b: &[Point2], pad: f64) -> bool {
    let sides = |h: &[Point2]| {
        h.iter()
            .zip(h.iter().cycle().skip(1))
            .map(|(p, q)| *q - *p)
            .collect::<Vec<_>>()
    };
    let span = |h: &[Point2], n: Vec2| {
        h.iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), q| {
                let d = Vec2::new(q.x, q.y).dot(n);
                (lo.min(d), hi.max(d))
            })
    };
    sides(a).into_iter().chain(sides(b)).any(|d| {
        let len = d.length();
        if len.is_nan() || len <= 0.0 {
            return false;
        }
        let n = Vec2::new(-d.y / len, d.x / len);
        let ((alo, ahi), (blo, bhi)) = (span(a, n), span(b, n));
        ahi + pad < blo || bhi + pad < alo
    })
}

/// A box `[x_lo, x_hi, y_lo, y_hi]` holding segment `seg`, grown by `pad`: a line's ends,
/// an arc's [`hull`] (its whole circle if it has none), a circle's circle, an ellipse's
/// circle on its longer semi-axis, a cubic's control points.
fn seg_box(seg: &Segment, pad: f64) -> [f64; 4] {
    let round = |c: Point2, r: f64| [c.x - r, c.x + r, c.y - r, c.y + r];
    let pts = |p: &[Point2]| {
        p.iter().fold(
            [
                f64::INFINITY,
                f64::NEG_INFINITY,
                f64::INFINITY,
                f64::NEG_INFINITY,
            ],
            |b, q| [b[0].min(q.x), b[1].max(q.x), b[2].min(q.y), b[3].max(q.y)],
        )
    };
    let b = match *seg {
        Segment::Line { start, end } => pts(&[start, end]),
        Segment::Arc { centre, start, .. } => {
            hull(seg).map_or_else(|| round(centre, start.distance(centre)), |h| pts(&h))
        }
        Segment::Circle { centre, radius, .. } => round(centre, radius),
        Segment::Ellipse {
            centre,
            major,
            ratio,
            ..
        } => round(centre, major.length() * ratio.max(1.0)),
        Segment::Cubic { start, c1, c2, end } => pts(&[start, c1, c2, end]),
        // A kind this box does not know: the whole plane, so nothing is cleared by it.
        _ => [
            f64::NEG_INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::INFINITY,
        ],
    };
    [b[0] - pad, b[1] + pad, b[2] - pad, b[3] + pad]
}

/// Whether boxes `a` and `b` share a point.
fn meet(a: &[f64; 4], b: &[f64; 4]) -> bool {
    a[0] <= b[1] && b[0] <= a[1] && a[2] <= b[3] && b[2] <= a[3]
}

/// Whether a face's loops (`loops`, outer first) are shown apart by boxes alone, so that
/// the exact planar check could find no segment crossing or touching another, in its own
/// loop or another, and no hole outside the outer loop or inside another hole: each loop is
/// clear of itself ([`loop_clear`], task `CO32d`), the holes' boxes, grown by `pad`, meet no
/// other hole's box and no box of an outer segment, and each hole lies inside the outer
/// loop by a ray cast against it. Only an outer loop of lines is cast against. `false`
/// says nothing either way: the exact check decides.
pub(crate) fn loops_apart(loops: &[Vec<Segment>], pad: f64) -> bool {
    if !loops.iter().all(|lp| loop_clear(lp, pad)) {
        return false;
    }
    let Some((outer, holes)) = loops.split_first() else {
        return true;
    };
    if holes.is_empty() {
        return true;
    }
    let outer_boxes: Vec<[f64; 4]> = outer.iter().map(|s| seg_box(s, pad)).collect();
    let mut hole_boxes: Vec<[f64; 4]> = Vec::with_capacity(holes.len());
    for hole in holes {
        let Some(first) = hole.first() else {
            return false;
        };
        let b = hole.iter().map(|s| seg_box(s, pad)).fold(
            [
                f64::INFINITY,
                f64::NEG_INFINITY,
                f64::INFINITY,
                f64::NEG_INFINITY,
            ],
            |b, q| {
                [
                    b[0].min(q[0]),
                    b[1].max(q[1]),
                    b[2].min(q[2]),
                    b[3].max(q[3]),
                ]
            },
        );
        if outer_boxes.iter().any(|o| meet(o, &b)) || hole_boxes.iter().any(|h| meet(h, &b)) {
            return false;
        }
        // The hole meets no outer segment's box, so it lies wholly on one side of the outer
        // loop: one point of it decides which, by the parity of a ray cast along +x. No
        // outer box holds that point, so a segment whose box lies past it in x crosses the
        // ray as often, mod 2, as its ends lie on two sides of it, and any other segment
        // misses the ray.
        let p = first.start();
        let mut inside = false;
        for (seg, o) in outer.iter().zip(&outer_boxes) {
            if o[0] > p.x && (seg.start().y > p.y) != (seg.end().y > p.y) {
                inside = !inside;
            }
        }
        if !inside {
            return false;
        }
        hole_boxes.push(b);
    }
    true
}

/// What [`uv_boxes_apart`] finds of a face's loops.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum BoxVerdict {
    /// Every two loops' enclosures stand more than the zone apart, across the seam too, and
    /// no loop comes back near itself.
    Apart,
    /// Two loops come within the zone of each other: enclosures of both no wider than the
    /// zone still overlap.
    Near,
    /// One loop comes back within the zone of itself away from its own joints.
    NearItself,
    /// Neither within the piece budget, a use has no pcurve to enclose, or two pieces
    /// that meet at a joint (or are one edge seen a period apart) cannot be shown to meet
    /// only there.
    Unchecked,
}

/// A piece's box in uv: `x0..x1` by `y0..y1`.
#[derive(Clone, Copy, Debug)]
struct Bx {
    x0: f64,
    x1: f64,
    y0: f64,
    y1: f64,
}

/// Pieces [`uv_boxes_apart`] may hold before it gives up.
const MAX_BOX_PIECES: usize = 1 << 15;

/// The directions a run of pieces may advance along ([`uv_boxes_apart`]): sixteen round
/// the circle, exact in binary, each opposite the one eight on. Two tangents less than
/// about 153 degrees apart both advance along one of them.
const RUN_DIRS: [(f64, f64); 16] = [
    (1.0, 0.0),
    (2.0, 1.0),
    (1.0, 1.0),
    (1.0, 2.0),
    (0.0, 1.0),
    (-1.0, 2.0),
    (-1.0, 1.0),
    (-2.0, 1.0),
    (-1.0, 0.0),
    (-2.0, -1.0),
    (-1.0, -1.0),
    (-1.0, -2.0),
    (0.0, -1.0),
    (1.0, -2.0),
    (1.0, -1.0),
    (2.0, -1.0),
];

/// The [`RUN_DIRS`] every tangent in `d` advances along, as bits.
fn advance_mask(d: Vec2<Ivl>) -> u16 {
    let mut m = 0u16;
    for (k, &(c, s)) in RUN_DIRS.iter().enumerate() {
        let dot = Ivl::from(c) * d.x + Ivl::from(s) * d.y;
        if dot.lo > 0.0 {
            m |= 1 << k;
        }
    }
    m
}

/// One piece of a loop's use: its pcurve over `a..b`, read against the use's sense when
/// `rev`, lifted by `off` so the loop runs on unbroken across a seam.
struct Piece<'c> {
    edge: EdgeId,
    curve: &'c Curve2,
    a: f64,
    b: f64,
    rev: bool,
    off: Vec2,
    bx: Bx,
    /// The [`RUN_DIRS`] the piece advances along in the loop's sense.
    mask: u16,
}

/// The piece of `curve` over `ab`, its box lifted by `off`, scaled by `sc` ([`uv_scale`])
/// and grown by `pad`.
fn piece(
    edge: EdgeId,
    curve: &Curve2,
    ab: [f64; 2],
    rev: bool,
    off: Vec2,
    sc: [f64; 2],
    pad: f64,
) -> Piece<'_> {
    let [a, b] = ab;
    let (su, sv) = (Ivl::from(sc[0]), Ivl::from(sc[1]));
    let j = Curve2::enclose_jet_over(curve, a, b);
    let p = Vec2::new(
        j.point.x.add_ulp(Ivl::from(off.x)).mul_ulp(su),
        j.point.y.add_ulp(Ivl::from(off.y)).mul_ulp(sv),
    );
    let mut mask = j.d.first().map_or(0, |&d| {
        advance_mask(Vec2::new(d.x.mul_ulp(su), d.y.mul_ulp(sv)))
    });
    if rev {
        mask = mask.rotate_left(8);
    }
    Piece {
        edge,
        curve,
        a,
        b,
        rev,
        off,
        bx: Bx {
            x0: p.x.lo - pad,
            x1: p.x.hi + pad,
            y0: p.y.lo - pad,
            y1: p.y.hi + pad,
        },
        mask,
    }
}

/// A loop as [`uv_boxes_apart`] holds it: its pieces in order round the loop, which
/// joints between consecutive pieces are unbroken in the lifted uv (`joined[k]`, between
/// `k` and the next), and the whole periods its lift advances once round (`turn`).
struct Ring<'c> {
    pieces: Vec<Piece<'c>>,
    joined: Vec<bool>,
    turn: [i64; 2],
}

/// The run of pieces round ring index `i` that advance along each of [`RUN_DIRS`]: the
/// first and last index (counting on round the ring past its end, so a run may pass the
/// end and wrap; unbounded for a ring that advances along it all the way round and turns),
/// `None` where `i` does not advance along that direction.
type Runs = [Option<(i64, i64)>; 16];

fn runs(ring: &Ring<'_>) -> Vec<Runs> {
    let n = ring.pieces.len();
    let mut out = vec![[None; 16]; n];
    for bit in 0..16 {
        let has = |k: usize| {
            ring.pieces
                .get(k % n)
                .is_some_and(|p| p.mask & (1 << bit) != 0)
        };
        let link =
            |k: usize| has(k) && has(k + 1) && ring.joined.get(k % n).copied().unwrap_or(false);
        // A cut: a joint the run does not pass.
        let Some(cut) = (0..n).find(|&k| !link(k)) else {
            for r in &mut out {
                if let Some(slot) = r.get_mut(bit) {
                    *slot = Some((i64::MIN, i64::MAX));
                }
            }
            continue;
        };
        let mut start: Option<usize> = None;
        for step in 1..=n {
            let k = cut + step;
            if has(k) && start.is_none() {
                start = Some(k);
            }
            if let Some(s) = start
                && !link(k)
            {
                // The run s..=k (absolute), recorded for each of its pieces in its own
                // ring index.
                for at in s..=k {
                    let base = i64::try_from(at - at % n).unwrap_or(0);
                    let (s, e) = (
                        i64::try_from(s).unwrap_or(0) - base,
                        i64::try_from(k).unwrap_or(0) - base,
                    );
                    if let Some(slot) = out.get_mut(at % n).and_then(|r| r.get_mut(bit)) {
                        *slot = Some((s, e));
                    }
                }
                start = None;
            }
        }
    }
    out
}

/// How two pieces of one loop, the second seen `shift` whole periods on, stand along the
/// loop.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Along {
    /// One run advances through both: they meet nowhere but at a joint they share.
    OneRun,
    /// Neighbours, or one edge seen a period apart, that no run shows apart.
    Joint,
    /// Apart along the loop.
    Far,
}

fn along(ring: &Ring<'_>, runs: &[Runs], i: usize, j: usize, shift: [i64; 2]) -> Along {
    let n = ring.pieces.len();
    let ni = i64::try_from(n).unwrap_or(i64::MAX);
    let (Ok(ii), Ok(ji)) = (i64::try_from(i), i64::try_from(j)) else {
        return Along::Far;
    };
    let t = ring.turn;
    let laps: Vec<i64> = if t == [0, 0] {
        if shift == [0, 0] {
            vec![-1, 0, 1]
        } else {
            Vec::new()
        }
    } else {
        let lap = if t[0] != 0 {
            shift[0] / t[0]
        } else {
            shift[1] / t[1]
        };
        if [lap * t[0], lap * t[1]] == shift {
            vec![lap]
        } else {
            Vec::new()
        }
    };
    let mut joint = false;
    for lap in laps {
        let jj = ji + lap * ni;
        if let Some(r) = runs.get(i)
            && r.iter().flatten().any(|&(lo, hi)| lo <= jj && jj <= hi)
        {
            return Along::OneRun;
        }
        joint |= (jj - ii).abs() == 1;
    }
    let same_edge =
        shift != [0, 0] && ring.pieces.get(i).map(|p| p.edge) == ring.pieces.get(j).map(|p| p.edge);
    if joint || same_edge {
        Along::Joint
    } else {
        Along::Far
    }
}

/// The largest speed of a rational quadratic quarter arc of a unit circle over a unit
/// parameter span, `4 (sqrt 2 - 1)` at its middle, rounded up.
const QUARTER_SPEED: f64 = 1.656_854_249_492_381;

/// Bounds on `|S_u|` and `|S_v|` over the face, `vs` the raw `v` its pcurves reach: the
/// scale [`uv_boxes_apart`] reads uv in, so that its zone and its run directions mean
/// about what they mean in the model (a cone's or a sphere's `u` counts turns). Each is an
/// upper bound, at least the least speed within a factor of about 1.2 (the quarter arcs'
/// spread) where the surface does not pinch. The scale is linear, so no verdict's
/// certificate depends on it: boxes apart stay apart, and a tangent strictly advancing
/// along a direction keeps advancing along its image. NURBS and procedural surfaces keep
/// raw uv (scale 1), as before.
fn uv_scale(surface: &Surface, vs: Ivl) -> [f64; 2] {
    // One turn is four quarter arcs, each a quarter of the period.
    let turn = 4.0 * QUARTER_SPEED;
    let up = |x: f64| x * (1.0 + 1e-12);
    let s = match surface {
        // `u` over `[0, 2 pi r]`: four arcs, each `pi r / 2` of the parameter and of length.
        Surface::Cylinder(_) => [up(QUARTER_SPEED / FRAC_PI_2), 1.0],
        Surface::Cone(c) => {
            let k = c.slope();
            let r = c.radius().mm();
            let rho = (r + k * vs.lo).abs().max((r + k * vs.hi).abs());
            [up(turn * rho), up((k * k + 1.0).sqrt())]
        }
        Surface::Sphere(sp) => {
            let r = sp.radius().mm();
            // `v` over `[0, 1]`: two quarter arcs of latitude, each half the range.
            [up(turn * r), up(2.0 * QUARTER_SPEED * r)]
        }
        Surface::Torus(t) => {
            let (big, small) = (t.major().mm(), t.minor().mm());
            [up(turn * (big.abs() + small.abs())), up(turn * small.abs())]
        }
        _ => [1.0, 1.0],
    };
    s.map(|x| if x.is_finite() && x > 0.0 { x } else { 1.0 })
}

/// Whether face `face`'s loops stand apart in its uv, and each clear of itself, read
/// through enclosures of their own pcurves rather than segments ([`Curve2::enclose_over`]),
/// for a face [`uv_loops`] does not read (tasks `CO29d`, `CO29e`): a pcurve read exactly
/// through a chart, or a dense traced curve.
///
/// Each use's interval is cut in pieces, boxed and grown by half the zone `zone`. A loop
/// is lifted across the seam (each use moved by the whole periods that join it to the one
/// before), and where the face has no seam edge along a periodic direction, or a loop
/// turns round it, the boxes are also met with each other's moved by whole periods. A
/// piece is kept while its box meets no box it must stand apart from; pieces that do are
/// halved. Two pieces of one loop need not stand apart where one run advances through both
/// along one of [`RUN_DIRS`] (their tangents' enclosures say so): such a stretch is one to
/// one. A piece that advances along none of them is halved until it does or is no wider
/// than the zone.
///
/// `Apart` once nothing meets; `Near` once two pieces of different loops that meet are both
/// no wider than the zone; `NearItself` the same for two pieces of one loop apart along
/// it; `Unchecked` for neighbours (or one edge's two uses a period apart) no run shows
/// apart at that size, past [`MAX_BOX_PIECES`], or for a non-finite box.
pub(crate) fn uv_boxes_apart(face: Face<'_>, zone: f64) -> BoxVerdict {
    let pad = 0.5 * zone;
    let domain = face.surface().domain();
    let periods = [domain.u.period(), domain.v.period()];
    // The raw `v` the face's pcurves reach, for a cone's radius.
    let mut vs = Ivl::from(0.0);
    let mut first = true;
    for l in face.loops() {
        for u in l.uses() {
            if let UseGeom::Pcurve { curve, interval } = u.geom() {
                let y = Curve2::enclose_over(curve, interval.min(), interval.max()).y;
                vs = if first { y } else { vs.hull(y) };
                first = false;
            }
        }
    }
    let sc = uv_scale(face.surface(), vs);
    let boxed = |edge, curve, a, b, rev, off| piece(edge, curve, [a, b], rev, off, sc, pad);
    // The whole periods that bring `gap` within the zone of nought, if any.
    let whole = |gap: Vec2| -> Option<[i64; 2]> {
        let mut m = [0i64; 2];
        for (d, g) in [gap.x, gap.y].into_iter().enumerate() {
            let k = match periods.get(d).copied().flatten() {
                Some(p) if p > 0.0 => (g / p).round(),
                _ => 0.0,
            };
            if !k.is_finite() || k.abs() > 1e6 {
                return None;
            }
            #[allow(clippy::cast_possible_truncation)]
            let ki = k as i64;
            let r = g - k * periods.get(d).copied().flatten().unwrap_or(0.0);
            if r.abs() * sc.get(d).copied().unwrap_or(1.0) > zone {
                return None;
            }
            if let Some(slot) = m.get_mut(d) {
                *slot = ki;
            }
        }
        Some(m)
    };
    let by = |m: [i64; 2]| -> Vec2 {
        #[allow(clippy::cast_precision_loss)]
        Vec2::new(
            m[0] as f64 * periods[0].unwrap_or(0.0),
            m[1] as f64 * periods[1].unwrap_or(0.0),
        )
    };
    let mut rings: Vec<Ring<'_>> = Vec::new();
    // A periodic direction the face's seam edge cuts: an edge it uses twice, a period apart.
    let mut seamed = [false; 2];
    let mut seen: Vec<(EdgeId, Point2)> = Vec::new();
    for l in face.loops() {
        let mut pieces: Vec<Piece<'_>> = Vec::new();
        let mut joined: Vec<bool> = Vec::new();
        let mut off = Vec2::new(0.0, 0.0);
        let mut last_end: Option<Point2> = None;
        let mut first_start: Option<Point2> = None;
        for u in l.uses() {
            let UseGeom::Pcurve { curve, interval } = u.geom() else {
                continue;
            };
            let edge = u.record().edge;
            let (a, b) = (interval.min(), interval.max());
            let rev = u.sense() == Sense::Reversed;
            let at_min = curve.point(a);
            if let Some(&(_, q)) = seen.iter().find(|(e, _)| *e == edge) {
                for (d, g) in [at_min.x - q.x, at_min.y - q.y].into_iter().enumerate() {
                    if let (Some(p), Some(s)) =
                        (periods.get(d).copied().flatten(), seamed.get_mut(d))
                        && (g.abs() - p).abs() * sc.get(d).copied().unwrap_or(1.0) <= zone
                    {
                        *s = true;
                    }
                }
            } else {
                seen.push((edge, at_min));
            }
            let (s0, e0) = if rev { (b, a) } else { (a, b) };
            let (ps, pe) = (curve.point(s0), curve.point(e0));
            match last_end {
                Some(end) => {
                    // `end` is the use before's end, lifted: this use is lifted by the
                    // whole periods that bring its start there.
                    let m = whole(end - ps);
                    if let Some(m) = m {
                        off = by(m);
                    }
                    if let Some(j) = joined.last_mut() {
                        *j = m.is_some();
                    }
                }
                None => first_start = Some(ps),
            }
            let n = 8;
            let mut part: Vec<Piece<'_>> = (0..n)
                .map(|i| {
                    let s = a + (b - a) * f64::from(i) / f64::from(n);
                    let e = if i + 1 == n {
                        b
                    } else {
                        a + (b - a) * f64::from(i + 1) / f64::from(n)
                    };
                    boxed(edge, curve, s, e, rev, off)
                })
                .collect();
            if rev {
                part.reverse();
            }
            joined.extend(core::iter::repeat_n(true, part.len()));
            pieces.extend(part);
            last_end = Some(pe + off);
        }
        let mut turn = [0, 0];
        if let (Some(end), Some(start), Some(j)) = (last_end, first_start, joined.last_mut()) {
            match whole(end - start) {
                Some(m) => turn = m,
                None => *j = false,
            }
        }
        if !pieces.is_empty() {
            rings.push(Ring {
                pieces,
                joined,
                turn,
            });
        }
    }
    let wraps = |d: usize| rings.iter().any(|r| r.turn.get(d).is_some_and(|&t| t != 0));
    let shifted: [bool; 2] = [0, 1].map(|d| {
        periods.get(d).copied().flatten().is_some()
            && (!seamed.get(d).copied().unwrap_or(false) || wraps(d))
    });
    loop {
        let total: usize = rings.iter().map(|r| r.pieces.len()).sum();
        if total > MAX_BOX_PIECES
            || rings.iter().flat_map(|r| &r.pieces).any(|p| {
                ![p.bx.x0, p.bx.x1, p.bx.y0, p.bx.y1]
                    .iter()
                    .all(|v| v.is_finite())
            })
        {
            return BoxVerdict::Unchecked;
        }
        let small =
            |r: &Piece<'_>| r.bx.x1 - r.bx.x0 <= 2.0 * zone && r.bx.y1 - r.bx.y0 <= 2.0 * zone;
        let run_sets: Vec<Vec<Runs>> = rings.iter().map(runs).collect();
        // Every piece, then its copies moved by whole periods where they may meet another.
        let mut all = Bx {
            x0: f64::INFINITY,
            x1: f64::NEG_INFINITY,
            y0: f64::INFINITY,
            y1: f64::NEG_INFINITY,
        };
        for p in rings.iter().flat_map(|r| &r.pieces) {
            all.x0 = all.x0.min(p.bx.x0);
            all.x1 = all.x1.max(p.bx.x1);
            all.y0 = all.y0.min(p.bx.y0);
            all.y1 = all.y1.max(p.bx.y1);
        }
        let reach = |d: usize, w: f64| -> i64 {
            match (shifted.get(d), periods.get(d).copied().flatten()) {
                (Some(true), Some(p)) if p > 0.0 => {
                    let p = p * sc.get(d).copied().unwrap_or(1.0);
                    #[allow(clippy::cast_possible_truncation)]
                    let k = (w / p).floor().min(4.0) as i64;
                    k.max(0)
                }
                _ => 0,
            }
        };
        let (ku, kv) = (reach(0, all.x1 - all.x0), reach(1, all.y1 - all.y0));
        let mut entries: Vec<(usize, usize, [i64; 2], Bx)> = Vec::new();
        for su in -ku..=ku {
            for sv in -kv..=kv {
                let d = by([su, sv]);
                let d = Vec2::new(d.x * sc[0], d.y * sc[1]);
                for (li, r) in rings.iter().enumerate() {
                    for (pi, p) in r.pieces.iter().enumerate() {
                        let b = Bx {
                            x0: p.bx.x0 + d.x,
                            x1: p.bx.x1 + d.x,
                            y0: p.bx.y0 + d.y,
                            y1: p.bx.y1 + d.y,
                        };
                        if (su, sv) == (0, 0)
                            || (b.x0 <= all.x1
                                && all.x0 <= b.x1
                                && b.y0 <= all.y1
                                && all.y0 <= b.y1)
                        {
                            entries.push((li, pi, [su, sv], b));
                        }
                    }
                }
            }
        }
        entries.sort_by(|a, b| a.3.x0.total_cmp(&b.3.x0));
        let mut suspect: Vec<Vec<bool>> =
            rings.iter().map(|r| vec![false; r.pieces.len()]).collect();
        let (mut near, mut near_self, mut stuck) = (false, false, false);
        let piece = |l: usize, i: usize| rings.get(l).and_then(|r| r.pieces.get(i));
        for (k, &(li, pi, ps, pb)) in entries.iter().enumerate() {
            for &(lj, pj, qs, qb) in entries.iter().skip(k + 1) {
                if qb.x0 > pb.x1 {
                    break;
                }
                if ps != [0, 0] && qs != [0, 0] {
                    continue;
                }
                if (li, pi) == (lj, pj) || !(qb.y0 <= pb.y1 && pb.y0 <= qb.y1) {
                    continue;
                }
                let (Some(p), Some(q)) = (piece(li, pi), piece(lj, pj)) else {
                    continue;
                };
                let both_small = small(p) && small(q);
                if li == lj {
                    // `pi` seen at `ps`, `pj` at `qs`: one of them unmoved.
                    let (i, j, s) = if ps == [0, 0] {
                        (pi, pj, qs)
                    } else {
                        (pj, pi, ps)
                    };
                    let (Some(ring), Some(rs)) = (rings.get(li), run_sets.get(li)) else {
                        continue;
                    };
                    match along(ring, rs, i, j, s) {
                        Along::OneRun => continue,
                        Along::Joint => stuck |= both_small,
                        Along::Far => near_self |= both_small,
                    }
                } else {
                    near |= both_small;
                }
                for (l, i) in [(li, pi), (lj, pj)] {
                    if let Some(sm) = suspect.get_mut(l).and_then(|v| v.get_mut(i)) {
                        *sm = true;
                    }
                }
            }
        }
        // A piece no direction runs along may turn back on itself: halved until it does,
        // or is no wider than the zone.
        for (r, sv) in rings.iter().zip(&mut suspect) {
            for (p, s) in r.pieces.iter().zip(sv.iter_mut()) {
                if p.mask == 0 && !small(p) {
                    *s = true;
                }
            }
        }
        if near {
            return BoxVerdict::Near;
        }
        if near_self {
            return BoxVerdict::NearItself;
        }
        if stuck {
            return BoxVerdict::Unchecked;
        }
        if !suspect.iter().flatten().any(|&s| s) {
            return BoxVerdict::Apart;
        }
        for (r, sv) in rings.iter_mut().zip(suspect) {
            let old = core::mem::take(&mut r.pieces);
            let old_joined = core::mem::take(&mut r.joined);
            for ((p, s), j) in old.into_iter().zip(sv).zip(old_joined) {
                if !s {
                    r.pieces.push(p);
                    r.joined.push(j);
                    continue;
                }
                let m = 0.5 * (p.a + p.b);
                if !(p.a < m && m < p.b) {
                    return BoxVerdict::Unchecked;
                }
                let lo = boxed(p.edge, p.curve, p.a, m, p.rev, p.off);
                let hi = boxed(p.edge, p.curve, m, p.b, p.rev, p.off);
                let (first, second) = if p.rev { (hi, lo) } else { (lo, hi) };
                r.pieces.push(first);
                r.joined.push(true);
                r.pieces.push(second);
                r.joined.push(j);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use scx_brep::{Brep, Document, Draft, EdgeGeom, EdgeUse, FaceRecord, LoopRecord, ShellRecord};
    use scx_brep::{RegionId, VertexRecord};
    use scx_curve::{Curve, Line, Line2};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Frame;
    use scx_num::vector3d::Vec3;
    use scx_surface::Plane;

    use super::*;

    /// A sheet face of the plane `z = 0` (its uv the xy) bounded by one loop of straight
    /// edges through `corners` in order, each edge's pcurve its exact line.
    fn polygon(corners: &[(f64, f64)]) -> Brep {
        let unit = || Extent1d::new(0.0, 1.0).unwrap();
        let mut d = Draft::new();
        let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let vs: Vec<_> = corners
            .iter()
            .map(|&(x, y)| {
                d.add_vertex(VertexRecord::new(Point3::new(x, y, 0.0)))
                    .unwrap()
            })
            .collect();
        let mut uses = Vec::new();
        for (i, &(x, y)) in corners.iter().enumerate() {
            let j = (i + 1) % corners.len();
            let (qx, qy) = corners[j];
            let line = Line::new(Point3::new(x, y, 0.0), Vec3::new(qx - x, qy - y, 0.0)).unwrap();
            let shape = EdgeShape::Curve {
                curve: Curve::Line(line),
                interval: unit(),
            };
            let e = d.add_edge(EdgeGeom::new(shape, [vs[i], vs[j]])).unwrap();
            let pc = Line2::new(Point2::new(x, y), Vec2::new(qx - x, qy - y)).unwrap();
            let geom = UseGeom::Pcurve {
                curve: Curve2::Line(pc),
                interval: unit(),
            };
            uses.push(EdgeUse::new(e, Sense::Forward, geom));
        }
        let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let plane = Surface::Plane(Plane::new(frame));
        d.add_face(FaceRecord::new(
            plane,
            [shell, shell],
            vec![LoopRecord::new(uses)],
        ))
        .unwrap();
        d.finish_unoriented(&Document::default()).unwrap().0
    }

    fn verdict(corners: &[(f64, f64)]) -> BoxVerdict {
        let body = polygon(corners);
        let face = body.faces().next().unwrap();
        uv_boxes_apart(face, body.resolution().zone().mm())
    }

    #[test]
    fn a_loop_that_comes_back_across_itself_is_found() {
        // An L of six edges: simple, its pieces apart along it, though no one direction
        // runs round it all.
        let l = [
            (0.0, 0.0),
            (20.0, 0.0),
            (20.0, 20.0),
            (10.0, 20.0),
            (10.0, 10.0),
            (0.0, 10.0),
        ];
        assert_eq!(verdict(&l), BoxVerdict::Apart);
        // The same with its inner corner pulled down through the bottom edge: the edge down
        // at x = 10 crosses the bottom edge at (10, 0), a loop coming back across itself.
        let crossed = [
            (0.0, 0.0),
            (20.0, 0.0),
            (20.0, 20.0),
            (10.0, 20.0),
            (10.0, -10.0),
            (0.0, -10.0),
        ];
        assert_eq!(verdict(&crossed), BoxVerdict::NearItself);
        // A sharp spike (a wedge of about 11 degrees at (20, 10)) is never read as the loop
        // crossing itself: its sides meet only at their corner (at worst it is unchecked,
        // a wedge under the runs' reach).
        let spike = [
            (0.0, 0.0),
            (10.0, 0.0),
            (10.0, 9.0),
            (20.0, 10.0),
            (10.0, 11.0),
            (10.0, 20.0),
            (0.0, 20.0),
        ];
        assert_ne!(verdict(&spike), BoxVerdict::NearItself);
    }

    /// A square's loop and a hole of two circles of radius 0.07 through the vertex at the
    /// origin, the second's centre turned `a` from opposite the first's.
    fn two_circles(a: f64) -> Lobes {
        let side = [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)];
        let at = |i: usize| Point2::new(side[i % 4].0, side[i % 4].1);
        let square = (0..4).map(|i| (Segment::line(at(i), at(i + 1)), None));
        let o = Point2::new(0.0, 0.0);
        let (s, c) = fmath::sin_cos(a);
        let v = Some(VertexId::from_raw(0));
        let round = |x: f64, y: f64| {
            let centre = Point2::new(0.07 * x, 0.07 * y);
            vec![(Segment::arc(centre, o, o, Sense::Reversed), v)]
        };
        Lobes {
            lobes: vec![square.collect(), round(-1.0, 0.0), round(c, s)],
            from: vec![0, 1, 1],
        }
    }

    #[test]
    fn lobes_touching_at_a_vertex_hold_and_crossing_ones_are_refused() {
        use crate::error::{LocalError, LocalRefusal};
        use crate::replace::{ReplaceRefusal, touches_hold};
        let res = Document::default().resolution();
        let f = scx_brep::FaceId::from_raw(0);
        // Tangent there, and within the zone of it: the circles cross at the vertex and again
        // `2 r sin(a / 2)` on, `r (1 - cos(a / 2))` deep.
        for a in [0.0, 1e-3, -1e-3] {
            assert!(touches_hold(f, &two_circles(a), res).is_ok(), "turned {a}");
        }
        // 1e-4 deep and more.
        for a in [0.11, -0.11, 0.5, 2.0] {
            let got = touches_hold(f, &two_circles(a), res);
            assert!(
                matches!(
                    got,
                    Err(LocalError::Refused(LocalRefusal::Replace(
                        ReplaceRefusal::LoopCrossesItself { .. }
                    )))
                ),
                "turned {a}: {got:?}"
            );
        }
    }

    /// What `touches_hold` says of `lobes`, `None` where they hold.
    fn refused(lobes: &Lobes) -> Option<crate::replace::ReplaceRefusal> {
        use crate::error::{LocalError, LocalRefusal};
        let f = scx_brep::FaceId::from_raw(0);
        match crate::replace::touches_hold(f, lobes, Document::default().resolution()) {
            Ok(()) => None,
            Err(LocalError::Refused(LocalRefusal::Replace(r))) => Some(r),
            Err(e) => panic!("{e:?}"),
        }
    }

    #[test]
    fn wrong_loops_on_a_face_whose_loops_touch_are_refused() {
        use crate::replace::ReplaceRefusal as R;
        let circle = |x: f64, y: f64, radius: f64| {
            let centre = Point2::new(x, y);
            let sense = Sense::Reversed;
            vec![(
                Segment::Circle {
                    centre,
                    radius,
                    sense,
                },
                None,
            )]
        };
        // The touching circles, and one more hole: `(where, whether it is refused)`.
        for (what, hole, crosses) in [
            ("clear of both", circle(0.5, 0.5, 0.07), false),
            ("across a lobe", circle(0.1, 0.07, 0.05), true),
            ("in a lobe", circle(0.07, 0.0, 0.02), true),
            ("round both lobes", circle(0.0, 0.0, 0.5), true),
            ("outside the outer loop", circle(3.0, 0.0, 0.07), true),
            ("across the outer loop", circle(1.0, 0.0, 0.07), true),
            (
                "a hair inside a lobe",
                circle(0.14 + 0.0699, 0.0, 0.07),
                true,
            ),
        ] {
            let mut lobes = two_circles(0.0);
            lobes.lobes.push(hole);
            lobes.from.push(2);
            let got = refused(&lobes);
            let ok = match got {
                None => !crosses,
                Some(R::LoopsCross { .. }) => crosses,
                Some(_) => false,
            };
            assert!(ok, "{what}: {got:?}");
        }
        // Two loops, not one, that cross at their shared vertex.
        let mut two = two_circles(0.5);
        two.from = vec![0, 1, 2];
        assert!(matches!(refused(&two), Some(R::LoopsCross { .. })));
        // A lobe beyond the outer loop, and one the size of the cut: nothing to judge it by.
        let mut out = two_circles(0.0);
        out.lobes[0] = out.lobes[0]
            .iter()
            .map(|&(s, v)| match s {
                Segment::Line { start, end } => {
                    let by = Vec2::new(3.0, 0.0);
                    (Segment::line(start + by, end + by), v)
                }
                _ => (s, v),
            })
            .collect();
        assert!(matches!(refused(&out), Some(R::LoopsCross { .. })));
        let mut tiny = two_circles(0.0);
        let (o, v) = (Point2::new(0.0, 0.0), tiny.lobes[2][0].1);
        let centre = Point2::new(2e-5, 0.0);
        tiny.lobes[2] = vec![(Segment::arc(centre, o, o, Sense::Reversed), v)];
        assert!(matches!(refused(&tiny), Some(R::LoopsUnchecked { .. })));
    }
}
