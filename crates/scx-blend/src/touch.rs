// Written for solidcorex. Apache-2.0.
//! Rails of two blends that meet at a point on a support they share (row `LP1-NG7`; the
//! pin's `split_touching_rails`, tangency-labs/solidcraft#23835).
//!
//! Two rounds whose bands only touch leave the support between their rails pinched to a
//! point: the support's boundary there is one loop that passes through the touch twice, so
//! the point is a vertex of both rails. Each rail is split where another blend's rail on the
//! same support meets it ([`meetings`]), and the support's two loops through the vertex
//! become one ([`crate::insert`]). A meeting within one vertex's reach of a rail's end is at
//! that end: that rail is not split, and the other is split at that end. A meeting at an end
//! of both rails (a corner's, a join's) splits neither.
//!
//! **Rails that run together** (row `PF833`; tangency-labs/solidcraft#19502): two straight
//! rails of one line, or two arcs of one circle, may lie on each other over a stretch, as a full
//! round's do. An end of one inside the other, further than the reach from both its ends, splits
//! the other there ([`runs_along`]): from there one edge can be both rails. Closed form. Rails
//! along one B-spline or another conic are not split (row `PF959`, the pin's
//! `fillet_brep_pieces_along`).
//!
//! | pin (`session/touching_rails.rs`) | here |
//! |---|---|
//! | `split_touching_rails`: each rail split at `curve_contacts` with another blend's rail on its face | [`meetings`], the splits written with the rails ([`crate::insert`]) |
//! | `foot`: an end of one rail dropped on the other | the meeting's own parameter on the other rail: one search answers both |
//! | `rail_side`, `insert_rail_pieces_after`: the pseudo-B-rep's rail lists | none: a rail's pieces are its slot's, in spine order |
//!
//! Two rails that **cross** are not a touch: between their crossings each blend's band covers
//! the support the other keeps, and a body split there has faces that run through each other
//! (row `PF711`). [`Cross`] refuses them, before anything is written.
//!
//! **Proof.** Two straight rails one of which stays clear of the other's line, or on it, are
//! dropped, and two arcs of one circle. So is each other pair of rails on one support, of
//! different faces, proved apart, or to meet only at ends they share
//! ([`Curve::proved_places`]). What is searched below is a pair not so proved. A meeting found
//! is certified the only one where the proof gives one place inside, or, for a touch, where the
//! rails come within the reach on one stretch about it only, and have no other point in common
//! past the reach of it ([`Curve::meets_only_at`]). Else the result owes
//! [`RailMeetings`](scx_num::cert::Owed::RailMeetings) (row `PF853`), as it does where none is
//! found.
//!
//! **Search.** Such a pair is sampled at [`SAMPLES`] points each; a pair whose nearest samples
//! lie further apart than the two
//! sample spacings cannot meet, and one whose nearest samples are an end of both within the
//! reach (neighbours on a chain, a corner's rails) meets there and is not searched for a
//! touch. Otherwise the nearest pair is refined by golden-section
//! search, the distance to the other rail itself a golden-section minimum around its sample:
//! a meeting is a point where the two lie within the reach. One meeting per pair is taken, so
//! a touch inside two rails that also share an end is not found (row `PF785`).
//!
//! **Crossing.** A pair that comes within the reach is judged over its whole overlap, not at
//! the one meeting ([`crosses`]): the signed offset of one rail across the other, in the
//! support, at each sample near it, and at the least offset between samples. Rails that touch
//! keep one sign, to the reach that makes two points one vertex; rails that cross lie further
//! than it on both sides. Each is judged across the other: a rail that ends just past the
//! other shows it at its own end, where the other's nearest samples may lie either side of the
//! place and have no foot between. The sign is only compared with itself, so neither rail's kept side
//! is asked. Rails that never come within the reach share no vertex, and the room check
//! ([`crate::room`]) judges their blends. Rails that share an end do share a vertex: they are
//! judged too where they close up again past that end, or leave it nearly along each other.

use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::{Point3, Vec3};

use crate::{BlendFace, FaceRail};
use scx_brep::FaceId;
use scx_curve::proximity::{Overlap, Run};
use scx_curve::{Curve, CurveError, Inversion};
use scx_nurbs::Approach;
use scx_surface::Surface;

/// Points each rail is sampled at before the nearest pair is refined.
const SAMPLES: usize = 32;

/// Golden-section steps for each refinement: the bracket shrinks to 0.618^60 of a sample
/// spacing, below rounding.
const STEPS: usize = 60;

/// One rail of a meeting: its chain, face and rail (0 or 1), the parameter on its curve,
/// and the end (0 or 1) the meeting is at, if it is at one.
#[derive(Clone, Copy, Debug)]
pub(crate) struct RailAt {
    pub(crate) chain: usize,
    pub(crate) face: usize,
    pub(crate) rail: usize,
    pub(crate) t: f64,
    pub(crate) end: Option<usize>,
}

/// Two rails of different faces on one support meeting at `point`.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Meeting {
    pub(crate) a: RailAt,
    pub(crate) b: RailAt,
    pub(crate) point: Point3,
    /// How far each rail is from `point`.
    pub(crate) gap: f64,
    /// Whether it is proved the pair's only meeting.
    pub(crate) proved: bool,
    /// Whether the two run together from here ([`runs_along`]).
    pub(crate) along: bool,
}

/// What [`meetings`] found.
#[derive(Debug, Default)]
pub(crate) struct Met {
    pub(crate) at: Vec<Meeting>,
    /// The pairs of rails (chain, face, rail) found to meet nowhere inside, at samples only.
    pub(crate) open: Vec<[[usize; 3]; 2]>,
}

/// Two rails of different faces on one support that cross: their chains and faces, and where.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Cross {
    pub(crate) faces: [(usize, usize); 2],
    pub(crate) support: FaceId,
    pub(crate) point: Point3,
}

/// Why the rails' meetings are not answered.
#[derive(Debug)]
pub(crate) enum TouchError {
    Cross(Cross),
    Exhausted(Exhausted),
    Stopped,
}

struct Sampled<'a> {
    chain: usize,
    face: usize,
    rail: usize,
    on: &'a FaceRail,
    curve: &'a Curve,
    over: Extent1d,
    points: Vec<Point3>,
    /// The largest distance between two consecutive samples.
    spacing: f64,
}

fn param(over: Extent1d, k: usize) -> f64 {
    over.min() + over.length() * (k as f64) / ((SAMPLES - 1) as f64)
}

/// The minimum of `g` over `[lo, hi]` by golden-section search of `steps` steps: its argument
/// and value.
fn golden(lo: f64, hi: f64, steps: usize, g: impl Fn(f64) -> f64) -> (f64, f64) {
    const R: f64 = 0.618_033_988_749_894_9;
    let (mut a, mut b) = (lo, hi);
    let mut c = b - R * (b - a);
    let mut d = a + R * (b - a);
    let (mut gc, mut gd) = (g(c), g(d));
    for _ in 0..steps {
        if gc <= gd {
            b = d;
            d = c;
            gd = gc;
            c = b - R * (b - a);
            gc = g(c);
        } else {
            a = c;
            c = d;
            gc = gd;
            d = a + R * (b - a);
            gd = g(d);
        }
    }
    if gc <= gd { (c, gc) } else { (d, gd) }
}

impl<'a> Sampled<'a> {
    fn of([chain, face, rail]: [usize; 3], on: &'a FaceRail) -> Self {
        let over = on.over();
        let points: Vec<Point3> = (0..SAMPLES)
            .map(|k| on.curve().point(param(over, k)))
            .collect();
        let spacing = points
            .windows(2)
            .map(|w| match w {
                [p, q] => (*q - *p).length(),
                _ => 0.0,
            })
            .fold(0.0, f64::max);
        Self {
            chain,
            face,
            rail,
            on,
            curve: on.curve(),
            over,
            points,
            spacing,
        }
    }
}

/// The meetings of every pair of rails of different faces on one support, `reach` the
/// distance within which two points are one vertex and `surface` a support's surface.
///
/// # Errors
///
/// Two rails that cross, a spent budget and a set `stop`.
pub(crate) fn meetings<'s>(
    all: &[Vec<BlendFace>],
    surface: impl Fn(FaceId) -> Option<&'s Surface>,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Met, TouchError> {
    // the rails, unsampled: a blend with no two faces' rails on one support, or only straight
    // ones that lie apart, pays nothing past this list
    let mut found = Vec::new();
    for (chain, got) in all.iter().enumerate() {
        for (face, f) in got.iter().enumerate() {
            for (rail, r) in f.rails().iter().enumerate() {
                if !r.is_pole() {
                    found.push((r.face(), chain, face, rail, r));
                }
            }
        }
    }
    let mut out = Met::default();
    let mut pairs: Vec<(usize, usize)> = Vec::new();
    for (i, a) in found.iter().enumerate() {
        for (j, b) in found.iter().enumerate().skip(i + 1) {
            if a.0 != b.0 || (a.1, a.2) == (b.1, b.2) {
                continue;
            }
            let [x, y] = [a, b].map(|r| ([r.1, r.2, r.3], r.4));
            if lines_miss((a.4.curve(), a.4.over()), (b.4.curve(), b.4.over()), reach)
                || one_circle(a.4.curve(), b.4.curve(), reach)
            {
                runs_along(x, y, reach, &mut out.at);
                runs_along(y, x, reach, &mut out.at);
            } else if let Some(run) = run_together(a.4, b.4, reach, budget, stop)? {
                run_ends(x, y, &run, reach, &mut out.at);
            } else {
                pairs.push((i, j));
            }
        }
    }
    if pairs.is_empty() {
        return Ok(out);
    }
    // the pairs not proved to meet nowhere but at ends they share, each with whether it is
    // proved to meet once inside
    let mut near = Vec::new();
    for (i, j) in pairs {
        budget.charge(1).map_err(TouchError::Exhausted)?;
        let (Some(a), Some(b)) = (found.get(i), found.get(j)) else {
            continue;
        };
        let places =
            a.4.curve()
                .proved_places(a.4.over(), b.4.curve(), b.4.over(), reach, stop)
                .map_err(|_| TouchError::Stopped)?;
        let inside = places.map(|p| p.iter().filter(|x| !x.ends).count());
        if inside != Some(0) {
            near.push((i, j, inside == Some(1)));
        }
    }
    let mut sampled: Vec<Option<Sampled<'_>>> = Vec::new();
    sampled.resize_with(found.len(), || None);
    for &(i, j, _) in &near {
        for k in [i, j] {
            let (Some(slot), Some(&(_, chain, face, rail, r))) = (sampled.get_mut(k), found.get(k))
            else {
                continue;
            };
            if slot.is_some() {
                continue;
            }
            *slot = Some(Sampled::of([chain, face, rail], r));
        }
    }
    for (i, j, once) in near {
        let (Some(Some(a)), Some(Some(b))) = (sampled.get(i), sampled.get(j)) else {
            continue;
        };
        match judge(a, b, || surface(a.on.face()), reach) {
            Ok(Some(met)) => out.at.push(Meeting {
                proved: once || only_touch(a, b, met.point, reach, stop)?,
                ..met
            }),
            Ok(None) => out.open.push([a, b].map(|s| [s.chain, s.face, s.rail])),
            Err(point) => {
                return Err(TouchError::Cross(Cross {
                    faces: [(a.chain, a.face), (b.chain, b.face)],
                    support: a.on.face(),
                    point,
                }));
            }
        }
    }
    Ok(out)
}

/// Whether rails `a` and `b`, which touch at `point`, are proved to touch nowhere else: they
/// come within `reach` of each other only on one stretch about it, and have a point in common
/// only within `reach` of it, where it is the same vertex. Two rails of length `l` that part
/// as circles no flatter than `8 l` leave each other's reach within `4 sqrt(reach l)` of the
/// touch; the proof gives up on flatter ones, and on a rail with no bound.
fn only_touch(
    a: &Sampled<'_>,
    b: &Sampled<'_>,
    point: Point3,
    reach: f64,
    stop: &Stop,
) -> Result<bool, TouchError> {
    let (Some(x), Some(y)) = (a.on.bound(), b.on.bound()) else {
        return Ok(false);
    };
    let alone = |reach: f64, within: f64| {
        a.curve
            .meets_only_at(a.over, b.curve, b.over, reach, point, within, stop)
            .map_err(|_| TouchError::Stopped)
    };
    let long = a.spacing.max(b.spacing) * (SAMPLES - 1) as f64;
    Ok(alone(reach + x + y, 4.0 * (reach * long).sqrt())? && alone(x + y, reach)?)
}

/// Whether `a` and `b` are both round and lie on one circle, to `reach`: they run together or
/// on from each other, and either way meet at no one point. Closed form, as [`lines_miss`]: a
/// bound on the distance from any point of either circle to the other, its rounding added.
fn one_circle(a: &Curve, b: &Curve, reach: f64) -> bool {
    let (Curve::Circle(a), Curve::Circle(b)) = (a, b) else {
        return false;
    };
    let (f, g) = (a.frame(), b.frame());
    let (r, q) = (a.radius().mm(), b.radius().mm());
    let (o, c) = (f.origin(), g.origin());
    // move one circle's centre to the other's, turn it into the other's plane by the angle
    // between the axes (a half turn of it for axes the other way), then out to its radius. A
    // point moves by the radius times the angle at most, which is under twice the sine here
    let tilt = f.z().as_vec().cross(g.z().as_vec()).length();
    let size = r.max(q) + (o - Point3::ORIGIN).length() + (c - Point3::ORIGIN).length();
    (o - c).length() + (r - q).abs() + 2.0 * tilt * r.max(q) + gamma(32) * size <= reach
}

/// Where `a` and `b`, neither pair of lines nor of arcs [`lines_miss`] and [`one_circle`]
/// decide, run together over a stretch, proved within `reach` over the whole of it
/// ([`Curve::proved_overlap`]; the pin's `proved_together` over the pieces, B-splines and
/// conics, row `PF959`): one ends inside the other or they run on from each other, and meet
/// at no one point. A pair whose ends lie off each other costs the four drops only. A run
/// not proved, or one the curves cannot try, is left to the search below.
fn run_together(
    a: &FaceRail,
    b: &FaceRail,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Run>, TouchError> {
    match a
        .curve()
        .proved_overlap(&a.over(), b.curve(), &b.over(), reach, budget, stop)
    {
        Ok(Overlap::Proved(run)) => Ok((run.intervals[0].length() > 0.0).then_some(run)),
        Err(CurveError::Exhausted(e)) => Err(TouchError::Exhausted(e)),
        Err(CurveError::Stopped) => Err(TouchError::Stopped),
        Ok(_) | Err(_) => Ok(None),
    }
}

/// The ends of the run of `a` and `b` ([`run_together`]) where one rail ends inside the other,
/// by more than `reach` from either of its ends: each splits the other there, as
/// [`runs_along`] for one line or circle, the split's parameter the run's own.
fn run_ends(
    (on, a): ([usize; 3], &FaceRail),
    (of, b): ([usize; 3], &FaceRail),
    run: &Run,
    reach: f64,
    out: &mut Vec<Meeting>,
) {
    let [mine, theirs] = run.intervals;
    let (s0, s1) = if run.same_sense {
        (theirs.min(), theirs.max())
    } else {
        (theirs.max(), theirs.min())
    };
    let rail = |[chain, face, rail]: [usize; 3], t, end| RailAt {
        chain,
        face,
        rail,
        t,
        end,
    };
    // the end of `r` within `reach` of `p`, if any, and its parameter
    let end_at = |r: &FaceRail, p: Point3| {
        [r.over().min(), r.over().max()]
            .into_iter()
            .enumerate()
            .find(|&(_, t)| (r.curve().point(t) - p).length() <= reach)
    };
    for (t, s) in [(mine.min(), s0), (mine.max(), s1)] {
        let (p, q) = (a.curve().point(t), b.curve().point(s));
        let gap = (p - q).length();
        match (end_at(a, p), end_at(b, q)) {
            (None, Some((k, end))) => out.push(Meeting {
                a: rail(on, t, None),
                b: rail(of, end, Some(k)),
                point: q,
                gap,
                proved: true,
                along: true,
            }),
            (Some((k, end)), None) => out.push(Meeting {
                a: rail(of, s, None),
                b: rail(on, end, Some(k)),
                point: p,
                gap,
                proved: true,
                along: true,
            }),
            _ => {}
        }
    }
}

/// The ends of `b` inside `a`, two rails of one line or one circle: each splits `a`. An end
/// within `reach` of one of `a`'s is at that end and splits nothing. From an end inside by more,
/// `b` runs on along `a` whichever way it goes, so the two lie on each other there. Rails of
/// parallel lines or clear segments have no end within the reach, and two whole circles are a
/// ring's ([`crate::insert`]).
fn runs_along(
    (on, a): ([usize; 3], &FaceRail),
    (of, b): ([usize; 3], &FaceRail),
    reach: f64,
    out: &mut Vec<Meeting>,
) {
    let ends = |r: &FaceRail| [r.over().min(), r.over().max()].map(|t| r.curve().point(t));
    let (tips, caps) = (ends(a), ends(b));
    if [tips, caps]
        .iter()
        .all(|[p, q]| (*p - *q).length() <= reach)
    {
        return;
    }
    for (k, p) in caps.into_iter().enumerate() {
        if tips.iter().any(|q| (*q - p).length() <= reach) {
            continue;
        }
        let foot = match a.curve().invert(p, Some(&a.over())) {
            Ok(Inversion::Inside(foot)) if foot.distance <= reach => foot,
            _ => continue,
        };
        let rail = |[chain, face, rail]: [usize; 3], t, end| RailAt {
            chain,
            face,
            rail,
            t,
            end,
        };
        let t = if k == 0 {
            b.over().min()
        } else {
            b.over().max()
        };
        out.push(Meeting {
            a: rail(on, foot.at, None),
            b: rail(of, t, Some(k)),
            point: p,
            gap: foot.distance,
            proved: true,
            along: true,
        });
    }
}

/// Whether `a` and `b` are both straight and one lies wholly further than `reach` from the
/// other's line, or wholly within it: they are apart, or run together or on from each other,
/// and either way meet at no one point. Closed form, no sample (the pin's test that the
/// rails' control hulls are disjoint, for lines, however they are turned).
fn lines_miss(a: (&Curve, Extent1d), b: (&Curve, Extent1d), reach: f64) -> bool {
    let (Curve::Line(_), Curve::Line(_)) = (a.0, b.0) else {
        return false;
    };
    let ends = |(c, over): (&Curve, Extent1d)| [c.point(over.min()), c.point(over.max())];
    let (a, b) = (ends(a), ends(b));
    misses_line(a, b, reach) || misses_line(b, a, reach)
}

/// Whether the segment `s` lies wholly further than `reach` from the line through `l`'s
/// points, or wholly within `reach` of it.
fn misses_line(l: [Point3; 2], s: [Point3; 2], reach: f64) -> bool {
    let d = l[1] - l[0];
    let dd = d.dot(d);
    if dd <= reach * reach {
        return false;
    }
    // the segment seen along the line: the line is the origin
    let [p, q] = s.map(|p| {
        let w = p - l[0];
        w - d * (w.dot(d) / dd)
    });
    if p.length() <= reach && q.length() <= reach {
        return true;
    }
    let e = q - p;
    let ee = e.dot(e);
    let t = if ee > 0.0 {
        (-p.dot(e) / ee).clamp(0.0, 1.0)
    } else {
        0.0
    };
    (p + e * t).length() > reach
}

/// Where rails `a` and `b` touch, if they do, or the point they cross at. `on` is their
/// support, asked only for a pair that may cross.
fn judge<'s>(
    a: &Sampled<'_>,
    b: &Sampled<'_>,
    on: impl FnOnce() -> Option<&'s Surface>,
    reach: f64,
) -> Result<Option<Meeting>, Point3> {
    let near = Near::of(a, b);
    let (met, judged) = meet(a, b, &near, reach);
    if judged
        && let Some(on) = on()
        && let Some(p) =
            crosses(a, b, &near, on, reach).or_else(|| crosses(b, a, &Near::of(b, a), on, reach))
    {
        return Err(p);
    }
    Ok(met)
}

/// Each sample of one rail's nearest sample of another.
struct Near {
    /// Its distance and index, by the first rail's samples.
    to: Vec<(f64, usize)>,
    /// The first rail's nearest sample.
    at: usize,
}

impl Near {
    fn of(a: &Sampled<'_>, b: &Sampled<'_>) -> Self {
        let mut at = (f64::INFINITY, 0);
        let mut to = Vec::with_capacity(a.points.len());
        for (k, p) in a.points.iter().enumerate() {
            let mut best = (f64::INFINITY, 0);
            for (l, q) in b.points.iter().enumerate() {
                let d = (*q - *p).length();
                if d < best.0 {
                    best = (d, l);
                }
            }
            if best.0 < at.0 {
                at = (best.0, k);
            }
            to.push(best);
        }
        Self { to, at: at.1 }
    }
}

/// Whether two rails that share the end at `a`'s sample `k` may meet again inside: `a`'s
/// samples come nearer `b` again past that end, or the two leave it nearly along each other,
/// where they may cross before the next sample.
fn returns(a: &Sampled<'_>, b: &Sampled<'_>, near: &Near, k: usize, reach: f64) -> bool {
    /// The cosine within which two rails leave an end nearly along each other.
    const ALONG: f64 = 0.9;
    let mut d: Vec<f64> = near.to.iter().map(|x| x.0).collect();
    if k != 0 {
        d.reverse();
    }
    let window = a.spacing + b.spacing + reach;
    if d.windows(2)
        .any(|w| matches!(w, [p, q] if q < p && *q <= window))
    {
        return true;
    }
    let leaves = |s: &Sampled<'_>, k: usize| {
        let on = if k == 0 { 1 } else { SAMPLES - 2 };
        match (s.points.get(k), s.points.get(on)) {
            (Some(p), Some(q)) => *q - *p,
            _ => Vec3::ZERO,
        }
    };
    let l = near.to.get(k).map_or(0, |x| x.1);
    let (u, v) = (leaves(a, k), leaves(b, l));
    u.dot(v) > ALONG * u.length() * v.length()
}

/// `b`'s foot under `p`, from `b`'s parameter `from`, as the signed offset of `p` across `b`
/// in the support `on`. `None` where the foot is past `b`'s end, or nothing points across.
fn offset(b: &Sampled<'_>, on: &Surface, closed: bool, from: f64, p: Point3) -> Option<f64> {
    /// Newton steps for a foot: it starts within a sample of it.
    const NEWTON: usize = 12;
    let (lo, hi) = (b.over.min(), b.over.max());
    let mut u = from;
    let mut last = f64::INFINITY;
    for _ in 0..NEWTON {
        let jet = b.curve.jet::<2>(u, Approach::Above);
        let w = jet.point - p;
        let speed = jet.d[0].dot(jet.d[0]);
        let bend = speed + w.dot(jet.d[1]);
        let step = -w.dot(jet.d[0]) / if bend > 0.25 * speed { bend } else { speed };
        let mut next = u + step;
        if closed {
            if next < lo {
                next += hi - lo;
            } else if next > hi {
                next -= hi - lo;
            }
        }
        let next = next.clamp(lo, hi);
        // held at an end the foot lies past
        if next == u && step.abs() > 1e-9 * (hi - lo) {
            return None;
        }
        u = next;
        // done at rounding, where the steps stop closing
        if step.abs() <= 1e-14 * (hi - lo) || step.abs() >= last {
            break;
        }
        last = step.abs();
    }
    let jet = b.curve.jet::<1>(u, Approach::Above);
    let (uv, _) = crate::unroll::home(on, b.on.on_support().point(u));
    let n = on.normal(uv, [Approach::Above; 2])?;
    let across = jet.d[0].cross(Vec3::from(n));
    let long = across.length();
    (long > 0.0).then(|| (p - jet.point).dot(across) / long)
}

/// Where rails `a` and `b` cross on their support `on`: `a` lies further than `reach` from
/// `b` on both its sides, and passes over it between. Every stretch of `a` near `b` is
/// judged, at its samples and at its least offset between them.
fn crosses(
    a: &Sampled<'_>,
    b: &Sampled<'_>,
    near: &Near,
    on: &Surface,
    reach: f64,
) -> Option<Point3> {
    /// Golden-section steps for a least offset: the bracket closes to 1e-5 of a sample, and
    /// the offset, level there, to 1e-10 of its change over one.
    const LEAST: usize = 24;
    /// Bisection steps for the point crossed at, and for the last point with a foot.
    const HALVE: usize = 40;
    let window = a.spacing + b.spacing + reach;
    let closed = (b.curve.point(b.over.min()) - b.curve.point(b.over.max())).length() <= reach;
    let at = |t: f64, l: usize| offset(b, on, closed, param(b.over, l), a.curve.point(t));
    // each sample of `a` near `b`: its parameter, `b`'s nearest sample and the offset
    let sample = |k: usize| {
        let &(_, l) = near.to.get(k).filter(|x| x.0 <= window)?;
        let t = param(a.over, k);
        Some(at(t, l).map(|s| (t, l, s)))
    };
    // between a sample with a foot on `b` and one past its end, the last point with one:
    // where both rails end just past each other, only it shows the near side
    let last = |from: (f64, usize, f64), past: f64| {
        let (mut on, mut off) = (from, past);
        for _ in 0..HALVE {
            let t = 0.5 * (on.0 + off);
            match at(t, from.1) {
                Some(s) => on = (t, from.1, s),
                None => off = t,
            }
        }
        on
    };
    let mut samples: Vec<Option<(f64, usize, f64)>> = Vec::with_capacity(near.to.len());
    let mut before = None;
    for k in 0..near.to.len() {
        let here = sample(k);
        match (before, here) {
            (Some(Some(x)), Some(None)) => {
                samples.push(Some(last(x, param(a.over, k))));
            }
            (Some(None), Some(Some(x))) => {
                samples.push(Some(last(x, param(a.over, k - 1))));
            }
            _ => {}
        }
        samples.push(here.flatten());
        before = here;
    }
    // `a` passes over `b` between `t0` and `t1`, on either side of it
    let passes = |t0: (f64, f64), t1: (f64, f64), l: usize| {
        let (mut lo, mut hi) = (t0, t1);
        for _ in 0..HALVE {
            let mid = 0.5 * (lo.0 + hi.0);
            let s = at(mid, l)?;
            if (s > 0.0) == (lo.1 > 0.0) {
                lo = (mid, s);
            } else {
                hi = (mid, s);
            }
        }
        // a foot that jumps from one stretch of `b` to another is no crossing
        (lo.1.abs().min(hi.1.abs()) <= reach).then(|| a.curve.point(lo.0))
    };
    for stretch in samples.split(Option::is_none) {
        let s: Vec<(f64, usize, f64)> = stretch.iter().flatten().copied().collect();
        // further than the reach on both sides, at two samples
        let mut far: Option<(f64, usize, f64)> = None;
        for &x in s.iter().filter(|x| x.2.abs() > reach) {
            if let Some(f) = far
                && (f.2 > 0.0) != (x.2 > 0.0)
                && let Some(p) = passes((f.0, f.2), (x.0, x.2), x.1)
            {
                return Some(p);
            }
            far = Some(x);
        }
        let Some(side) = far.map(|f| f.2.signum()) else {
            continue;
        };
        // or at a sample and between two
        for (i, x) in s.iter().enumerate() {
            let before = i.checked_sub(1).and_then(|j| s.get(j));
            let after = s.get(i + 1);
            let here = side * x.2;
            let drop = |y: &&(f64, usize, f64)| side * y.2 < here;
            if before.as_ref().is_some_and(drop) || after.as_ref().is_some_and(drop) {
                continue;
            }
            // the least a parabola through the three has, less its own drop again
            if let (Some(p), Some(q)) = (before, after) {
                let (p, q) = (side * p.2, side * q.2);
                let bend = p - 2.0 * here + q;
                if here - 0.5 * bend > reach {
                    continue;
                }
            }
            let (lo, hi) = (before.map_or(x.0, |p| p.0), after.map_or(x.0, |q| q.0));
            let (t, least) = golden(lo, hi, LEAST, |t| {
                at(t, x.1).map_or(f64::INFINITY, |s| side * s)
            });
            if least < -reach
                && let Some(f) = [before, after]
                    .into_iter()
                    .flatten()
                    .find(|y| side * y.2 > reach)
                && let Some(p) = passes((f.0, f.2), (t, side * least), x.1)
            {
                return Some(p);
            }
        }
    }
    None
}

/// Where rails `a` and `b` meet, if they do at a point inside one of them, and whether they
/// come within the reach at all, to be judged for a crossing ([`crosses`]).
fn meet(a: &Sampled<'_>, b: &Sampled<'_>, near: &Near, reach: f64) -> (Option<Meeting>, bool) {
    let k = near.at;
    let Some(&(d0, l)) = near.to.get(k) else {
        return (None, false);
    };
    if d0 > a.spacing + b.spacing + reach {
        return (None, false);
    }
    // an end of both: a meeting there splits neither
    let at_end = |k: usize| k == 0 || k == SAMPLES - 1;
    if d0 <= reach && at_end(k) && at_end(l) {
        return (None, returns(a, b, near, k, reach));
    }
    let bracket = |s: &Sampled<'_>, k: usize| {
        let lo = param(s.over, k.saturating_sub(1));
        let hi = param(s.over, (k + 1).min(SAMPLES - 1));
        (lo, hi)
    };
    let (alo, ahi) = bracket(a, k);
    // a closed rail's nearest sample at its seam: the other side of the seam is near too
    let closed = (b.curve.point(b.over.min()) - b.curve.point(b.over.max())).length() <= reach;
    let across = match l {
        0 if closed => Some(bracket(b, SAMPLES - 1)),
        _ if closed && l == SAMPLES - 1 => Some(bracket(b, 0)),
        _ => None,
    };
    let near = bracket(b, l);
    let on_b = |p: Point3| {
        let dist = |u: f64| (b.curve.point(u) - p).length();
        let one = golden(near.0, near.1, STEPS, dist);
        match across {
            Some((lo, hi)) => {
                let two = golden(lo, hi, STEPS, dist);
                if two.1 < one.1 { two } else { one }
            }
            None => one,
        }
    };
    let (ta, d) = golden(alo, ahi, STEPS, |t| on_b(a.curve.point(t)).1);
    if d > reach {
        return (None, false);
    }
    let gap = |t: f64| on_b(a.curve.point(t)).1;
    // a stretch where the rails run together is not a point: a quarter sample on either
    // side they still lie within the reach
    let step = a.over.length() / ((SAMPLES - 1) as f64) / 4.0;
    let (lo, hi) = (ta - step, ta + step);
    if [lo, hi]
        .into_iter()
        .any(|t| a.over.contains_value(t, 0.0) && gap(t) <= reach)
    {
        return (None, true);
    }
    let pa = a.curve.point(ta);
    let (tb, _) = on_b(pa);
    let pb = b.curve.point(tb);
    let end = |s: &Sampled<'_>, p: Point3| {
        [s.over.min(), s.over.max()]
            .iter()
            .position(|&t| (s.curve.point(t) - p).length() <= reach)
    };
    let (ea, eb) = (end(a, pa), end(b, pb));
    if ea.is_some() && eb.is_some() {
        return (None, true);
    }
    let at = |s: &Sampled<'_>, t: f64, end: Option<usize>| RailAt {
        chain: s.chain,
        face: s.face,
        rail: s.rail,
        t,
        end,
    };
    let met = Meeting {
        a: at(a, ta, ea),
        b: at(b, tb, eb),
        point: pa + (pb - pa) * 0.5,
        gap: 0.5 * (pb - pa).length(),
        proved: false,
        along: false,
    };
    (Some(met), true)
}

#[cfg(test)]
mod tests {
    use super::{
        Extent1d, FaceId, FaceRail, Meeting, Point3, Sampled, Stop, Surface, Vec3, judge,
        misses_line, one_circle, only_touch, runs_along,
    };
    use scx_curve::{Circle, Curve, Curve2, Ellipse, Line, Line2};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::{Point2, Vec2};
    use scx_surface::Plane;

    const REACH: f64 = 4e-5;

    fn p(x: f64, y: f64) -> Point3 {
        Point3::new(x, y, 0.0)
    }

    /// `curve` over `[lo, hi]`, a rail on the plane `z = 0`.
    fn rail(curve: Curve, lo: f64, hi: f64) -> FaceRail {
        // a plane's normal is the same at every parameter, so any pcurve answers it
        let flat = Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
        FaceRail {
            face: FaceId::from_raw(0),
            curve,
            over: Extent1d::new(lo, hi).unwrap(),
            on_blend: flat.clone(),
            on_support: flat,
            closed_form: true,
            bound: None,
            pole: false,
        }
    }

    fn line(a: Point3, b: Point3) -> FaceRail {
        let along = Line::new(a, b - a).unwrap();
        rail(Curve::Line(along), 0.0, 1.0)
    }

    /// The circle of radius 10 about `(x, 0)`, from angle `lo` to `hi`.
    fn arc(x: f64, lo: f64, hi: f64) -> FaceRail {
        let frame = Frame::new(
            p(x, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        rail(
            Curve::Circle(Circle::new(frame, Length::from_mm(10.0), Sense::Forward).unwrap()),
            lo,
            hi,
        )
    }

    /// The judgement of the two, the same in either order.
    fn both(a: &FaceRail, b: &FaceRail) -> Result<Option<Meeting>, Point3> {
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let (s, t) = (Sampled::of([0; 3], a), Sampled::of([1, 0, 0], b));
        let one = judge(&s, &t, || Some(&plane), REACH);
        let two = judge(&t, &s, || Some(&plane), REACH);
        assert_eq!(one.is_err(), two.is_err(), "{one:?} {two:?}");
        one
    }

    /// Two circles meet at `(0, 8)` and `(0, -8)`; their arcs leave the first together.
    #[test]
    fn rails_that_share_an_end_cross_where_they_meet_again_inside() {
        let up = scx_num::fmath::asin(0.8);
        let left = |past: f64| arc(-6.0, -up - past, up);
        let right = |past: f64| {
            let pi = core::f64::consts::PI;
            arc(6.0, pi - up, pi + up + past)
        };
        // on past the second by 0.5, by five reaches, and by less than the reach
        for past in [0.05, 5.0 * REACH / 10.0] {
            let at = both(&left(past), &right(past)).unwrap_err();
            assert!((at - p(0.0, -8.0)).length() < REACH, "{past}: {at:?}");
        }
        for past in [0.5 * REACH / 10.0, 0.0, -0.001, -0.05] {
            assert!(both(&left(past), &right(past)).is_ok(), "{past}");
        }
    }

    /// A rail at a slant that ends past another: the other's points beyond the place have no
    /// foot on it, so only its own end shows the crossing.
    #[test]
    fn a_rail_that_ends_past_another_crosses_it() {
        let a = line(p(0.0, 0.0), p(10.0, 0.0));
        let to = |y: f64| line(p(0.1, 5.0), p(5.1 - y, y));
        for k in [1000.0, 20.0, 5.0, 1.5] {
            let at = both(&a, &to(-k * REACH)).unwrap_err();
            assert!((at - p(5.1, 0.0)).length() < 2.0 * REACH, "{k}: {at:?}");
        }
        // ending on it, or short of it by less than the reach, is a touch
        for k in [0.5, 0.0, -0.5] {
            assert!(both(&a, &to(k * REACH)).unwrap().is_some(), "{k}");
        }
        assert!(both(&a, &to(20.0 * REACH)).unwrap().is_none());
    }

    #[test]
    fn a_segment_misses_a_line_it_is_clear_of_or_runs_along() {
        let line = [p(0.0, 0.0), p(3.0, 4.0)];
        // parallel, 1 apart: clear of it, and running along it once the reach covers the gap
        let beside = [p(-0.8, 0.6), p(2.2, 4.6)];
        assert!(misses_line(line, beside, 0.999));
        assert!(misses_line(line, beside, 1.001));
        // at a slant, one end within the reach and the other not
        assert!(!misses_line(line, [p(-0.8, 0.6), p(0.0, 4.0)], 1.001));
        // crossing, and ending on the line
        assert!(!misses_line(line, [p(0.0, 4.0), p(3.0, 0.0)], 1e-6));
        assert!(!misses_line(line, [p(3.0, 4.0), p(9.0, 0.0)], 1e-6));
        // a line with no length says nothing
        assert!(!misses_line([p(0.0, 0.0); 2], beside, 1e-6));
    }

    /// Where `b`'s ends split `a`: each end's number and its parameter on `a`.
    fn splits(a: &FaceRail, b: &FaceRail) -> Vec<(usize, f64)> {
        let mut out = Vec::new();
        runs_along(([0; 3], a), ([1, 0, 0], b), REACH, &mut out);
        assert!(out.iter().all(|m| m.proved && m.along && m.a.end.is_none()));
        out.iter().map(|m| (m.b.end.unwrap(), m.a.t)).collect()
    }

    #[test]
    fn an_end_inside_a_rail_it_runs_along_splits_it() {
        let a = line(p(0.0, 0.0), p(10.0, 0.0));
        let ends = |x: f64, y: f64| splits(&a, &line(p(x, 0.0), p(y, 0.0)));
        assert_eq!(ends(4.0, 10.0), vec![(0, 0.4)]);
        assert_eq!(ends(4.0, 8.0), vec![(0, 0.4), (1, 0.8)]);
        // running on past `a`'s end, where `a`'s own end splits `b`
        assert_eq!(ends(4.0, 12.0), vec![(0, 0.4)]);
        assert_eq!(
            splits(&line(p(4.0, 0.0), p(12.0, 0.0)), &a),
            vec![(1, 0.75)]
        );
        // an end within the reach of `a`'s is that end, past it or short of it
        for k in [-0.9, 0.0, 0.9] {
            assert!(ends(k * REACH, 10.0).is_empty(), "{k}");
        }
        assert_eq!(ends(1.1 * REACH, 10.0).len(), 1);
        assert!(ends(-1.1 * REACH, 10.0).is_empty());
        // running on from `a`, clear of it, or beside it
        assert!(ends(10.0, 15.0).is_empty() && ends(11.0, 15.0).is_empty());
        let beside = |d: f64| splits(&a, &line(p(4.0, d), p(10.0, d)));
        assert_eq!(
            (beside(0.9 * REACH).len(), beside(1.1 * REACH).len()),
            (1, 0)
        );
    }

    #[test]
    fn an_end_inside_an_arc_it_runs_along_splits_it() {
        let a = arc(0.0, 0.5, 2.0);
        let ends = |x: f64, y: f64| splits(&a, &arc(0.0, x, y));
        let near = |got: Vec<(usize, f64)>, want: &[(usize, f64)]| {
            assert_eq!(got.len(), want.len(), "{got:?}");
            for (g, w) in got.iter().zip(want) {
                assert!(g.0 == w.0 && (g.1 - w.1).abs() < 1e-12, "{got:?}");
            }
        };
        near(ends(1.0, 2.0), &[(0, 1.0)]);
        near(ends(1.0, 1.5), &[(0, 1.0), (1, 1.5)]);
        // named a turn away
        let tau = core::f64::consts::TAU;
        near(ends(1.0 + tau, 2.0 + tau), &[(0, 1.0)]);
        // the reach as an angle
        let reach = REACH / 10.0;
        for k in [-0.9, 0.0, 0.9] {
            near(ends(0.5 + k * reach, 2.0), &[]);
        }
        near(ends(0.5 + 1.1 * reach, 2.0), &[(0, 0.5 + 1.1 * reach)]);
        near(ends(0.5 - 1.1 * reach, 2.0), &[]);
        // a whole circle takes both ends of an arc, and two whole circles are a ring's
        near(splits(&arc(0.0, 0.0, tau), &a), &[(0, 0.5), (1, 2.0)]);
        near(splits(&arc(0.0, 0.0, tau), &arc(0.0, 1.0, 1.0 + tau)), &[]);
    }

    /// Whether `a` and `b` are proved to touch at `at` only, the same in either order.
    fn alone(a: &FaceRail, b: &FaceRail, at: Point3) -> bool {
        let proved = |mut r: FaceRail| {
            r.bound = Some(0.0);
            r
        };
        let (a, b) = (proved(a.clone()), proved(b.clone()));
        let (s, t) = (Sampled::of([0; 3], &a), Sampled::of([1, 0, 0], &b));
        let one = only_touch(&s, &t, at, REACH, &Stop::new()).unwrap();
        let two = only_touch(&t, &s, at, REACH, &Stop::new()).unwrap();
        assert_eq!(one, two);
        one
    }

    /// The whole of both rails outside the touch is looked at, not only the stretch by it.
    #[test]
    fn a_second_touch_elsewhere_is_not_proved_away() {
        let frame = Frame::WORLD;
        let tau = core::f64::consts::TAU;
        // an ellipse round the circle of radius 10, touching it at (0, 10) and (0, -10)
        let round = |lo: f64, hi: f64| {
            let e = Ellipse::new(
                frame,
                Length::from_mm(20.0),
                Length::from_mm(10.0),
                Sense::Forward,
            );
            rail(Curve::Ellipse(e.unwrap()), lo, hi)
        };
        let (up, down) = (p(0.0, 10.0), p(0.0, -10.0));
        let inner = arc(0.0, -0.1, tau - 0.2);
        let outer = round(-0.1, tau - 0.2);
        // the search finds one of the two
        let met = both(&inner, &outer).unwrap().unwrap().point;
        assert!((met - up).length().min((met - down).length()) < REACH);
        for at in [up, down] {
            assert!(!alone(&inner, &outer, at), "{at:?}");
        }
        // with either stretch gone from one rail, the other touch is the only one
        let pi = core::f64::consts::PI;
        assert!(alone(&inner, &round(-0.1, pi + 0.1), up));
        assert!(alone(&inner, &round(pi - 0.1, tau - 0.2), down));
        assert!(!alone(&inner, &round(-0.1, pi + 0.1), down));
    }

    /// Two rails that dip through each other: one vertex while both crossings are in its reach.
    #[test]
    fn crossings_just_outside_the_vertex_are_not_proved_away() {
        let circle = arc(0.0, 0.3, 2.8);
        // the line that crosses the circle at x = -half and half
        let at = |half: f64| {
            let y = 10.0 - half * half / 20.0;
            line(p(-9.0, y), p(9.0, y))
        };
        let top = p(0.0, 10.0);
        assert!(alone(&circle, &at(0.0), top));
        assert!(alone(&circle, &at(0.9 * REACH), top));
        for k in [1.1, 2.0, 10.0, 1000.0] {
            assert!(!alone(&circle, &at(k * REACH), top), "{k}");
        }
    }

    /// The bound is a distance between the whole circles: just inside the reach passes, just
    /// outside does not, however they are apart.
    #[test]
    fn two_circles_are_one_only_within_the_reach() {
        let on = |o: Point3, z: Vec3, r: f64| {
            let f = Frame::new(o, z, Vec3::new(1.0, 0.0, 0.0)).unwrap();
            Curve::Circle(Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap())
        };
        let (o, z) = (p(30.0, -40.0), Vec3::new(0.0, 0.0, 1.0));
        let base = on(o, z, 10.0);
        // the reach as a tilt: the bound is twice what the circle's points move
        let tilt = REACH / 20.0;
        for (k, one) in [(0.0, true), (0.999, true), (1.001, false), (2.0, false)] {
            let d = k * REACH;
            let others = [
                on(o + Vec3::new(d, 0.0, 0.0), z, 10.0),
                on(o + z * d, z, 10.0),
                on(o, z, 10.0 + d),
                on(o + z * (0.5 * d), z, 10.0 - 0.5 * d),
                on(o, Vec3::new(0.0, k * tilt, 1.0), 10.0),
                // its axis the other way
                on(o + z * d, z * -1.0, 10.0),
            ];
            for (i, c) in others.iter().enumerate() {
                assert_eq!(one_circle(&base, c, REACH), one, "{k} {i}");
                assert_eq!(one_circle(c, &base, REACH), one, "{k} {i}");
            }
        }
        let l = Curve::Line(Line::new(o, z).unwrap());
        assert!(!one_circle(&base, &l, REACH));
    }
}
