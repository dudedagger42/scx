// Written for solidcorex. Apache-2.0.
//! [`find_profiles`]: the closed regions a drawing's lines and arcs bound (research 79 `SK3d`).
//!
//! The pin's `AS/profiles.rs` finds a sketch's profiles by the "first clockwise turn" rule
//! over a planar graph. Here the graph is [`boolean`](crate::boolean)'s arrangement of the
//! drawing against itself, so the cutting, the vertices and the loops are one mechanism:
//!
//! 1. **Join.** [`join`] chains pieces whose ends lie within the resolution, each join
//!    reported with its gap (DX9), so a drawing whose ends miss closes exactly.
//! 2. **Cut.** Every piece is cut at every crossing, touch and end of another piece
//!    ([`Atom`](crate::Atom), the arrangement's cuts), and pieces on one curve between the
//!    same two vertices (a line drawn twice, an arc drawn both ways) are one edge.
//! 3. **Prune.** An edge whose two sides are the same face (a bridge, which a dangling
//!    end is the commonest case of) bounds no area and is dropped.
//! 4. **Faces.** Each remaining edge is walked both ways; at a vertex the walk takes the
//!    first edge met turning clockwise from the way back, so every bounded face is a
//!    counter-clockwise loop and the outside of each connected piece is a clockwise one.
//! 5. **Regions.** A clockwise loop inside a counter-clockwise one of another piece is a
//!    hole of the innermost such loop; one inside none is the outside and is left out. A
//!    circle inside a rectangle therefore gives the rectangle with a hole, and the disc.
//!
//! Nothing but the resolution is a tolerance: crossings are certified and a meet the
//! certificate cannot settle is [`ProfilesError::Undecided`].
//!
//! An ellipse arc or a cubic is cut as chords (the pin's sampling: 24 to a cubic, 96 to an
//! ellipse's turn) and each run of chords on a found loop is put back as the exact curve
//! between where it meets its neighbours, found by Newton (the pin's "sample, cut, restore
//! exact"); the exact loops are checked again as a [`Region`]. The loops found are the
//! chords' loops: a curve within its chords' sagitta of another piece is judged by its
//! chords.

use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::units::Resolution;

use std::collections::{BTreeMap, BTreeSet};

use core::f64::consts::TAU;

use scx_num::vector2d::{Point2, Vec2};

use crate::boolean::{
    Geo, Kept, Pair, SAMPLED_NEAR, Sub, Touches, Unplaced, cut, dist, pieces, regions, trace,
};
use crate::{Atom, Join, JoinError, Region, RegionBooleanError, Segment, Which, join};

/// One closed region of a drawing, with the pieces that bound it.
#[derive(Debug, Clone)]
pub struct Profile {
    /// The region: its outer loop and the holes inside it.
    pub region: Region,
    /// The input pieces on the outer loop (any part of a piece counts), least first.
    pub outer_pieces: Vec<usize>,
    /// For each hole of the region, the input pieces on it, least first.
    pub hole_pieces: Vec<Vec<usize>>,
}

/// What [`find_profiles`] found.
#[derive(Debug, Clone)]
pub struct Profiles {
    /// The regions, ordered by the least piece on the outer loop, then by area.
    pub profiles: Vec<Profile>,
    /// Every join made before cutting, with the gap it closed.
    pub joins: Vec<Join>,
    /// `Some(Basis::Sampled { owed: Owed::ChordTouch })` where a crossing of a chord of an
    /// ellipse arc or a cubic with a line or arc was dropped, or two merged, as the chord
    /// only touching it at its end, from samples of the curve; `None` where no cut rests on
    /// samples.
    pub basis: Option<Basis>,
}

/// Why [`find_profiles`] has no answer.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum ProfilesError {
    /// A piece has a coordinate that is not finite.
    Join(JoinError),
    /// The arrangement has no answer ([`RegionBooleanError`] says why: an undecided meet,
    /// the budget, the stop, or a restored ellipse arc or cubic that makes no region).
    Arrangement(RegionBooleanError),
}

impl core::fmt::Display for ProfilesError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Join(e) => write!(f, "{e}"),
            Self::Arrangement(e) => write!(f, "{e}"),
        }
    }
}

impl core::error::Error for ProfilesError {}

impl From<RegionBooleanError> for ProfilesError {
    fn from(e: RegionBooleanError) -> Self {
        Self::Arrangement(e)
    }
}

/// The closed regions bounded by `pieces`, drawn as lines, arcs, circles, ellipse arcs
/// and cubics.
///
/// Pieces may cross, touch, overlap, be drawn twice or in either direction, and have ends
/// that miss by up to the resolution. Open pieces and dangling ends bound nothing and are
/// left out. The answer does not depend on the order or direction of the pieces except in
/// the order of the list. Work is a budget unit per pair of pieces crossed.
///
/// # Errors
///
/// - [`ProfilesError::Join`] for a piece that is not finite.
/// - [`ProfilesError::Arrangement`] where a meet is undecided, the budget or the stop ends
///   the work, a clockwise loop does not make a hole (it touches itself), or a loop with
///   an ellipse arc or a cubic put back exact is no region ([`RegionBooleanError::Pinched`]
///   where it touches itself, else [`RegionBooleanError::Undecided`]).
pub fn find_profiles(
    pieces_in: &[Segment],
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Profiles, ProfilesError> {
    let joined = join(pieces_in, res).map_err(ProfilesError::Join)?;
    // Each atom's face is its flat piece: an input line, arc or circle as joined, or one
    // chord of an ellipse arc or a cubic, which `origins` names.
    let mut origins: Vec<Origin> = Vec::new();
    let mut all: Vec<Atom> = Vec::new();
    for chain in &joined.chains {
        for (seg, m) in chain.segments.iter().zip(&chain.members) {
            if seg.is_general() {
                let n = chords(seg);
                let mut a = seg.start();
                for i in 1..=n {
                    let s1 = i as f64 / n as f64;
                    let b = at(seg, s1);
                    all.extend(Atom::split(Segment::line(a, b), Which::A, origins.len()));
                    origins.push(Origin::Chord {
                        piece: m.piece,
                        seg: *seg,
                        s0: (i - 1) as f64 / n as f64,
                        s1,
                    });
                    a = b;
                }
            } else {
                all.extend(Atom::split(*seg, Which::A, origins.len()));
                origins.push(Origin::Plain(m.piece));
            }
        }
    }
    let tol = res.zone().mm();
    let touch_at = |p: &Atom, q: &Atom| {
        chord_crossing_from_sampling(p, q, &origins, tol)
            .or_else(|| chord_crossing_from_sampling(q, p, &origins, tol))
    };
    let cuts = cut(&all, res, Touches::Decided, &touch_at, budget, stop)?;
    let groups = pieces(&all, &cuts, res.zone().mm());
    let edges = edges_of(&groups);
    let bridges = bridges(&edges);
    let mut kept: Vec<Kept> = Vec::new();
    for (e, edge) in edges.iter().enumerate() {
        if bridges.get(e).copied().unwrap_or(false) || edge.from.id == edge.to.id {
            continue;
        }
        kept.push(edge.clone());
        kept.push(Kept {
            from: edge.to,
            to: edge.from,
            geo: match edge.geo {
                Geo::Arc { c, r, ccw } => Geo::Arc { c, r, ccw: !ccw },
                line @ Geo::Line => line,
            },
            faces: edge.faces.clone(),
        });
    }
    let near = SAMPLED_NEAR * tol;
    let exact = |k: &Kept, at_end: bool| {
        let u = if at_end { k.to.at } else { k.from.at };
        if !cuts.touched.iter().any(|&t| dist(t, u) <= near) {
            return None;
        }
        k.faces
            .a
            .iter()
            .find_map(|&f| chord_heading(origins.get(f)?, u, at_end))
    };
    let loops = trace(&kept, Touches::Decided, &exact)?;
    let through = two_exits(&kept);
    let zone = res.zone().mm();
    let built = regions(
        &loops,
        &through,
        Unplaced::Drop,
        Touches::Decided,
        res,
        &|segs, faces| exact_loop(segs, faces, &origins, zone),
    )?;
    let mut profiles: Vec<Profile> = Vec::with_capacity(built.len());
    for b in built {
        let region = b.region;
        let of = |faces: &[usize]| {
            sorted(
                faces
                    .iter()
                    .filter_map(|&f| origins.get(f).map(Origin::piece))
                    .collect(),
            )
        };
        profiles.push(Profile {
            region,
            outer_pieces: of(&b.outer_faces.a),
            hole_pieces: b.hole_faces.iter().map(|h| of(&h.a)).collect(),
        });
    }
    profiles.sort_by(|p, q| {
        p.outer_pieces
            .first()
            .cmp(&q.outer_pieces.first())
            .then(p.region.area().total_cmp(&q.region.area()))
    });
    Ok(Profiles {
        profiles,
        joins: joined.joins,
        basis: (!cuts.touched.is_empty()).then_some(Basis::Sampled {
            owed: Owed::ChordTouch,
        }),
    })
}

/// Samples of the curve between a chord's ends that [`chord_crossing_from_sampling`] looks
/// at (the pin's `CHORD_SIDE_SAMPLES`, sketch `profiles.rs`).
const CHORD_SIDE_SAMPLES: usize = 16;

/// Whether `chord`, an atom of a chord of an ellipse arc or a cubic, crosses `other`, an
/// atom of an input line, arc or circle, only because it is straight: one end of the chord
/// lies on `other`'s carrier (within `tol`), the other end lies off it, and the curve between
/// the two ends never gets more than `tol` to the far side. The chord then cuts across a
/// bulge of `other` the curve only touches (a cubic tangent to an arc where both end). Gives
/// the chord's end on `other`: a crossing there is the touch, one further along the chord is
/// sampling. The pin's `chord_crossing_from_sampling` (sketch `profiles.rs`), on the exact
/// chord parameters where the pin finds them by the closest point; uncertified between the
/// samples ([`Owed::ChordTouch`]).
fn chord_crossing_from_sampling(
    chord: &Atom,
    other: &Atom,
    origins: &[Origin],
    tol: f64,
) -> Option<Point2> {
    let Some(&Origin::Chord { seg, s0, s1, .. }) = origins.get(chord.index()) else {
        return None;
    };
    if !matches!(origins.get(other.index()), Some(Origin::Plain(_))) {
        return None;
    }
    let (a, b) = chord.ends();
    let (sa, sb) = (other.side_of(a), other.side_of(b));
    let (on, s_off, t0, t1) = match (sa.abs() <= tol, sb.abs() <= tol) {
        (true, false) => (a, sb, s0, s1),
        (false, true) => (b, sa, s1, s0),
        _ => return None,
    };
    if !s_off.is_finite() {
        return None;
    }
    (1..CHORD_SIDE_SAMPLES)
        .all(|n| {
            let t = t0 + (t1 - t0) * n as f64 / CHORD_SIDE_SAMPLES as f64;
            let s = other.side_of(at(&seg, t));
            s.is_finite() && s * s_off.signum() >= -tol
        })
        .then_some(on)
}

/// The heading (tangent angle, signed curvature, as the arrangement's `heading`) of the
/// curve a chord stands for, leaving its end at `u` along the chord (`at_end` false) or
/// arriving there (`at_end` true): at a sampled touch the chord cuts across the curve it
/// touches, and the curve's own tangent and bend decide which side it lies on. The bend is
/// a central difference of the derivative (sampled, [`Owed::ChordTouch`]). `None` when `o`
/// is not a chord.
fn chord_heading(o: &Origin, u: Point2, at_end: bool) -> Option<(f64, f64)> {
    let &Origin::Chord { seg, s0, s1, .. } = o else {
        return None;
    };
    let (su, so) = if dist(at(&seg, s0), u) <= dist(at(&seg, s1), u) {
        (s0, s1)
    } else {
        (s1, s0)
    };
    // Travel runs with the parameter when it leaves `u` toward `so`, or arrives from it.
    let forward = (so > su) != at_end;
    let sign = if forward { 1.0 } else { -1.0 };
    let d = seg.derivative_at(su);
    let h = 1e-6;
    let (lo, hi) = ((su - h).max(0.0), (su + h).min(1.0));
    let (dl, dh) = (seg.derivative_at(lo), seg.derivative_at(hi));
    let dd = Vec2::new((dh.x - dl.x) / (hi - lo), (dh.y - dl.y) / (hi - lo));
    let len = d.length();
    if len.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) || !len.is_finite() {
        return None;
    }
    let bend = (d.x * dd.y - d.y * dd.x) / (len * len * len);
    Some((scx_num::fmath::atan2(sign * d.y, sign * d.x), sign * bend))
}

/// Chords a cubic is drawn with while the arrangement is cut, as the pin samples a span
/// (`curves.rs` `SPAN_SAMPLES`).
const CUBIC_CHORDS: usize = 24;

/// Chords a whole turn of an ellipse is drawn with (the pin's `ellipse_polyline`, four
/// spans of [`CUBIC_CHORDS`]); an arc takes its share, at least two.
const ELLIPSE_TURN_CHORDS: u32 = 96;

/// Where a flat piece of the arrangement came from.
#[derive(Debug, Clone, Copy)]
pub(crate) enum Origin {
    /// An input line, arc or circle, as joined.
    Plain(usize),
    /// The chord from `s0` to `s1` (the parameter of [`Segment::point_at`]) of `seg`, the
    /// input ellipse arc or cubic `piece` as joined.
    Chord {
        piece: usize,
        seg: Segment,
        s0: f64,
        s1: f64,
    },
}

impl Origin {
    const fn piece(&self) -> usize {
        match *self {
            Self::Plain(p) | Self::Chord { piece: p, .. } => p,
        }
    }
}

/// How many chords stand for the general segment `seg`.
pub(crate) fn chords(seg: &Segment) -> usize {
    match seg.ellipse_angles() {
        Some((_, sweep)) => {
            let need = f64::from(ELLIPSE_TURN_CHORDS) * sweep.abs() / TAU;
            (2..ELLIPSE_TURN_CHORDS)
                .find(|&n| f64::from(n) >= need)
                .unwrap_or(ELLIPSE_TURN_CHORDS) as usize
        }
        None => CUBIC_CHORDS,
    }
}

/// The point of `seg` at `s`, its own ends exactly at 0 and 1.
pub(crate) fn at(seg: &Segment, s: f64) -> Point2 {
    if s <= 0.0 {
        seg.start()
    } else if s >= 1.0 {
        seg.end()
    } else {
        seg.point_at(s)
    }
}

/// A stretch of a general input piece in a traced loop: from parameter `a` to `b`.
#[derive(Debug, Clone, Copy)]
struct Run {
    piece: usize,
    seg: Segment,
    a: f64,
    b: f64,
}

impl Run {
    /// Whether `next` carries on along the same piece from where this one ends.
    fn continues(&self, next: &Self) -> bool {
        self.piece == next.piece
            && (self.b - next.a).abs() <= PARAM_EPS
            && (self.b - self.a).signum() == (next.b - next.a).signum()
    }
}

/// Parameters this close are one: well below a chord's share of `[0, 1]`.
const PARAM_EPS: f64 = 1e-9;

/// One item of a loop being restored: a segment as traced, or a run of a general piece.
#[derive(Debug, Clone, Copy)]
enum Item {
    Plain(Segment),
    Run(Run),
}

/// One traced loop with each run of its chords put back as the exact ellipse arc or cubic
/// between where it meets its neighbours (the pin's "sample, cut, restore exact":
/// `restore_exact`, `refine_crossing`, `exact_between`); `faces` are the flat pieces on it.
/// [`Region::new`] checks the result.
fn exact_loop(segs: &[Segment], faces: &[usize], origins: &[Origin], zone: f64) -> Vec<Segment> {
    let chords: Vec<Origin> = faces
        .iter()
        .filter_map(|&f| origins.get(f).copied())
        .filter(|o| matches!(o, Origin::Chord { .. }))
        .collect();
    exact_loop_on(segs, &chords, zone)
}

/// [`exact_loop`] against `chords` (all `Origin::Chord`) that the loop may lie on, however
/// they were gathered: a region Boolean gives every chord of both operands.
pub(crate) fn exact_loop_on(segs: &[Segment], chords: &[Origin], zone: f64) -> Vec<Segment> {
    if chords.is_empty() {
        return segs.to_vec();
    }
    let tags: Vec<Option<Run>> = segs.iter().map(|s| on_chords(s, chords, zone)).collect();
    let n = segs.len();
    let joins = |i: usize| -> bool {
        let prev = tags.get((i + n - 1) % n).copied().flatten();
        let cur = tags.get(i).copied().flatten();
        matches!((prev, cur), (Some(p), Some(c)) if p.continues(&c))
    };
    // A loop all of one piece has no place to start a run; it is left as chords, which a
    // general piece (a cubic within a half turn, an ellipse arc short of a turn) never is.
    let Some(first) = (0..n).find(|&i| !joins(i)) else {
        return segs.to_vec();
    };
    let mut items: Vec<Item> = Vec::new();
    for k in 0..n {
        let i = (first + k) % n;
        let (Some(seg), tag) = (segs.get(i), tags.get(i).copied().flatten()) else {
            continue;
        };
        match (tag, items.last_mut()) {
            (Some(t), Some(Item::Run(r))) if r.continues(&t) => r.b = t.b,
            (Some(t), _) => items.push(Item::Run(t)),
            (None, _) => items.push(Item::Plain(*seg)),
        }
    }
    let m = items.len();
    if m > 1 {
        for i in 0..m {
            let j = (i + 1) % m;
            if let (Some(&x), Some(&y)) = (items.get(i), items.get(j)) {
                let (x, y) = meet(x, y);
                if let Some(slot) = items.get_mut(i) {
                    *slot = x;
                }
                if let Some(slot) = items.get_mut(j) {
                    *slot = y;
                }
            }
        }
    }
    let mut out = Vec::with_capacity(items.len());
    for it in &items {
        match *it {
            Item::Plain(s) => out.push(s),
            Item::Run(r) => halves(part(&r.seg, r.a, r.b), HALVINGS, &mut out),
        }
    }
    out
}

/// Times a restored cubic is halved at most to bring each part's tangent within an open
/// half turn.
const HALVINGS: u32 = 4;

/// `seg` into `out`, a cubic whose tangent turns a half turn or more (a span leaving
/// square to its chord at both ends, as a fitted spline's often does) halved until each
/// part turns less, as a [`Region`] takes it.
fn halves(seg: Segment, depth: u32, out: &mut Vec<Segment>) {
    match seg {
        Segment::Cubic { start, c1, c2, end }
            if depth > 0 && !crate::general::cubic_turns_less_than_half(&seg) =>
        {
            let (a, b) = split([start, c1, c2, end], 0.5);
            for [p0, p1, p2, p3] in [a, b] {
                halves(Segment::cubic(p0, p1, p2, p3), depth - 1, out);
            }
        }
        _ => out.push(seg),
    }
}

/// The run of a general piece a traced line lies on: its midpoint on one of `chords`
/// within `zone`, its ends on chords of the same piece; their parameters by the chords.
fn on_chords(s: &Segment, chords: &[Origin], zone: f64) -> Option<Run> {
    let Segment::Line { start, end } = *s else {
        return None;
    };
    let mid = Point2::new(0.5 * (start.x + end.x), 0.5 * (start.y + end.y));
    let (piece, seg, _) = nearest_on(chords, mid, None, zone)?;
    let (_, _, a) = nearest_on(chords, start, Some(piece), zone)?;
    let (_, _, b) = nearest_on(chords, end, Some(piece), zone)?;
    Some(Run {
        piece,
        seg,
        a: snap(a),
        b: snap(b),
    })
}

/// The chord (of `piece` if given) nearest `p` within `zone`: its piece, its curve and the
/// curve's parameter at `p` by the chord.
fn nearest_on(
    chords: &[Origin],
    p: Point2,
    piece: Option<usize>,
    zone: f64,
) -> Option<(usize, Segment, f64)> {
    let mut best: Option<(f64, usize, Segment, f64)> = None;
    for o in chords {
        let Origin::Chord {
            piece: pc,
            seg,
            s0,
            s1,
        } = *o
        else {
            continue;
        };
        if piece.is_some_and(|q| q != pc) {
            continue;
        }
        let (u, v) = (at(&seg, s0), at(&seg, s1));
        let d = v - u;
        let len2 = d.dot(d);
        let t = if len2 > 0.0 {
            ((p - u).dot(d) / len2).clamp(0.0, 1.0)
        } else {
            0.0
        };
        let q = u + d * t;
        let gap = dist(p, q);
        if gap <= zone && best.is_none_or(|(g, ..)| gap < g) {
            best = Some((gap, pc, seg, s0 + t * (s1 - s0)));
        }
    }
    best.map(|(_, pc, seg, s)| (pc, seg, s))
}

/// A parameter within [`PARAM_EPS`] of an end is that end.
fn snap(s: f64) -> f64 {
    if s.abs() <= PARAM_EPS {
        0.0
    } else if (s - 1.0).abs() <= PARAM_EPS {
        1.0
    } else {
        s
    }
}

/// Whether a run meets its neighbour at its piece's own end, which the join made exact.
fn at_end(s: f64) -> bool {
    s == 0.0 || s == 1.0
}

/// `x` ending where `y` starts, moved to where their exact curves meet: a run's parameter
/// to the crossing, a line's or an arc's end onto it.
fn meet(x: Item, y: Item) -> (Item, Item) {
    match (x, y) {
        (Item::Run(mut r), Item::Run(mut t)) => {
            if !(at_end(r.b) && at_end(t.a))
                && let Some((sb, ta)) = crossing(&r.seg, r.b, &t.seg, t.a)
            {
                r.b = sb;
                t.a = ta;
            }
            (Item::Run(r), Item::Run(t))
        }
        (Item::Run(mut r), Item::Plain(p)) => {
            if at_end(r.b) {
                return (x, y);
            }
            let s = on_carrier(&r.seg, r.b, &p).unwrap_or_else(|| nearest(&r.seg, p.start(), r.b));
            r.b = s;
            (Item::Run(r), Item::Plain(with_start(p, at(&r.seg, s))))
        }
        (Item::Plain(p), Item::Run(mut t)) => {
            if at_end(t.a) {
                return (x, y);
            }
            let s = on_carrier(&t.seg, t.a, &p).unwrap_or_else(|| nearest(&t.seg, p.end(), t.a));
            t.a = s;
            (Item::Plain(with_end(p, at(&t.seg, s))), Item::Run(t))
        }
        (Item::Plain(_), Item::Plain(_)) => (x, y),
    }
}

/// `p` with its start moved to `q`: a line's or an arc's (on its circle); anything else as it is.
fn with_start(p: Segment, q: Point2) -> Segment {
    match p {
        Segment::Line { end, .. } => Segment::line(q, end),
        Segment::Arc {
            centre, end, sense, ..
        } => Segment::arc(centre, q, end, sense),
        other => other,
    }
}

/// `p` with its end moved to `q`, as [`with_start`].
fn with_end(p: Segment, q: Point2) -> Segment {
    match p {
        Segment::Line { start, .. } => Segment::line(start, q),
        Segment::Arc {
            centre,
            start,
            sense,
            ..
        } => Segment::arc(centre, start, q, sense),
        other => other,
    }
}

fn cross(u: Vec2, v: Vec2) -> f64 {
    u.x * v.y - u.y * v.x
}

/// Newton steps a crossing takes at most.
const NEWTON_STEPS: usize = 50;

/// The parameter near `s` where `seg` meets the line or circle `p` lies on: Newton on the
/// signed distance.
/// `None` where it does not settle within `[0, 1]`.
fn on_carrier(seg: &Segment, mut s: f64, p: &Segment) -> Option<f64> {
    for _ in 0..NEWTON_STEPS {
        let (c, d) = (seg.point_at(s), seg.derivative_at(s));
        let (f, df) = match *p {
            Segment::Line { start, end } => {
                let u = end - start;
                let len = u.length();
                if len == 0.0 {
                    return None;
                }
                (cross(u, c - start) / len, cross(u, d) / len)
            }
            Segment::Arc {
                centre, start, end, ..
            } => {
                let r = 0.5 * (dist(centre, start) + dist(centre, end));
                let w = c - centre;
                let rw = w.length();
                if rw == 0.0 {
                    return None;
                }
                (rw - r, w.dot(d) / rw)
            }
            _ => return None,
        };
        if df == 0.0 || !df.is_finite() {
            return None;
        }
        let step = f / df;
        s -= step;
        if !s.is_finite() {
            return None;
        }
        if step.abs() <= 1e-15 || f.abs() <= 1e-13 {
            return (-PARAM_EPS..=1.0 + PARAM_EPS)
                .contains(&s)
                .then(|| snap(s.clamp(0.0, 1.0)));
        }
    }
    None
}

/// Where the general curves `a` (near its parameter `ta`) and `b` (near `tb`) cross:
/// Newton on both parameters (the pin's `refine_crossing`). `None` where it does not
/// settle within both curves.
fn crossing(a: &Segment, mut ta: f64, b: &Segment, mut tb: f64) -> Option<(f64, f64)> {
    for _ in 0..NEWTON_STEPS {
        let f = a.point_at(ta) - b.point_at(tb);
        if f.length() < 1e-11 {
            let inside = |t: f64| (-PARAM_EPS..=1.0 + PARAM_EPS).contains(&t);
            return (inside(ta) && inside(tb))
                .then(|| (snap(ta.clamp(0.0, 1.0)), snap(tb.clamp(0.0, 1.0))));
        }
        let da = a.derivative_at(ta);
        let db = b.derivative_at(tb) * -1.0;
        let det = cross(da, db);
        if det.abs() < 1e-14 * da.length().max(1e-300) * db.length().max(1e-300) {
            return None;
        }
        // Solve [da db] (dta, dtb) = -f.
        ta -= cross(f, db) / det;
        tb -= cross(da, f) / det;
        if !(ta.is_finite() && tb.is_finite()) {
            return None;
        }
    }
    None
}

/// The parameter of the point of `seg` nearest `p`, by Newton from `s` (the pin's
/// `local_param`), kept within the curve.
fn nearest(seg: &Segment, p: Point2, mut s: f64) -> f64 {
    for _ in 0..NEWTON_STEPS {
        let (q, d) = (seg.point_at(s), seg.derivative_at(s));
        let dd = d.dot(d);
        if dd < 1e-300 {
            break;
        }
        let step = (p - q).dot(d) / dd;
        s = (s + step).clamp(0.0, 1.0);
        if step.abs() < 1e-15 {
            break;
        }
    }
    snap(s)
}

/// The part of the general `seg` from parameter `a` to `b`, running from `a`'s end.
fn part(seg: &Segment, a: f64, b: f64) -> Segment {
    let (lo, hi) = if a <= b { (a, b) } else { (b, a) };
    let p = match *seg {
        Segment::Cubic { start, c1, c2, end } => {
            let [p0, p1, p2, p3] = cubic_part([start, c1, c2, end], lo, hi);
            Segment::cubic(p0, p1, p2, p3)
        }
        Segment::Ellipse {
            centre,
            major,
            ratio,
            sense,
            ..
        } => Segment::ellipse(centre, major, ratio, [at(seg, lo), at(seg, hi)], sense),
        other => other,
    };
    if a <= b { p } else { p.reversed() }
}

fn lerp(p: Point2, q: Point2, t: f64) -> Point2 {
    p + (q - p) * t
}

/// The Bézier `p` cut at `t` (de Casteljau): the part before, the part after.
fn split(p: [Point2; 4], t: f64) -> ([Point2; 4], [Point2; 4]) {
    let [p0, p1, p2, p3] = p;
    let (a, b, c) = (lerp(p0, p1, t), lerp(p1, p2, t), lerp(p2, p3, t));
    let (d, e) = (lerp(a, b, t), lerp(b, c, t));
    let f = lerp(d, e, t);
    ([p0, a, d, f], [f, e, c, p3])
}

/// The Bézier `p` between parameters `lo` and `hi`.
fn cubic_part(p: [Point2; 4], lo: f64, hi: f64) -> [Point2; 4] {
    let head = if hi < 1.0 { split(p, hi).0 } else { p };
    if lo <= 0.0 || hi <= 0.0 {
        head
    } else {
        split(head, lo / hi).1
    }
}

fn sorted(mut v: Vec<usize>) -> Vec<usize> {
    v.sort_unstable();
    v.dedup();
    v
}

/// The vertices where exactly two kept pieces leave: an edge passing through, where two
/// pieces of one curve are one segment.
fn two_exits(kept: &[Kept]) -> BTreeSet<usize> {
    let mut degree: BTreeMap<usize, usize> = BTreeMap::new();
    for k in kept {
        *degree.entry(k.from.id).or_default() += 1;
    }
    degree
        .into_iter()
        .filter(|&(_, d)| d == 2)
        .map(|(v, _)| v)
        .collect()
}

/// One edge for each group of coinciding pieces, from the first piece's start to its end,
/// carrying the input pieces of the group.
fn edges_of(groups: &[Vec<Sub>]) -> Vec<Kept> {
    groups
        .iter()
        .filter_map(|g| {
            let rep = g.first()?;
            let mut a: Vec<usize> = g.iter().map(|s| s.face).collect();
            a.sort_unstable();
            a.dedup();
            Some(Kept {
                from: rep.from,
                to: rep.to,
                geo: rep.geo,
                faces: Pair { a, b: Vec::new() },
            })
        })
        .collect()
}

/// Which edges are bridges: removing one disconnects its ends (an edge between two
/// vertices that no cycle passes through). Depth-first low-link search over edges, with
/// no recursion; parallel edges are cycles, not bridges.
fn bridges(edges: &[Kept]) -> Vec<bool> {
    let mut adj: BTreeMap<usize, Vec<(usize, usize)>> = BTreeMap::new();
    for (e, k) in edges.iter().enumerate() {
        if k.from.id == k.to.id {
            continue;
        }
        adj.entry(k.from.id).or_default().push((k.to.id, e));
        adj.entry(k.to.id).or_default().push((k.from.id, e));
    }
    let mut is_bridge = vec![false; edges.len()];
    let mut order: BTreeMap<usize, usize> = BTreeMap::new();
    let mut low: BTreeMap<usize, usize> = BTreeMap::new();
    for &root in adj.keys() {
        if order.contains_key(&root) {
            continue;
        }
        // Stack of (vertex, edge it was entered by, next neighbour to try).
        let mut stack: Vec<(usize, Option<usize>, usize)> = vec![(root, None, 0)];
        order.insert(root, order.len());
        low.insert(root, order.len() - 1);
        while let Some(&(v, via, next)) = stack.last() {
            let nbrs = adj.get(&v).map_or(&[][..], Vec::as_slice);
            if let Some(&(w, e)) = nbrs.get(next) {
                if let Some(top) = stack.last_mut() {
                    top.2 += 1;
                }
                if Some(e) == via {
                    continue;
                }
                if let Some(&ow) = order.get(&w) {
                    let lv = low.entry(v).or_insert(ow);
                    *lv = (*lv).min(ow);
                } else {
                    let n = order.len();
                    order.insert(w, n);
                    low.insert(w, n);
                    stack.push((w, Some(e), 0));
                }
            } else {
                stack.pop();
                if let (Some(&(parent, _, _)), Some(e)) = (stack.last(), via) {
                    let lv = low.get(&v).copied().unwrap_or(0);
                    let lp = low.entry(parent).or_insert(lv);
                    *lp = (*lp).min(lv);
                    if lv > order.get(&parent).copied().unwrap_or(0)
                        && let Some(b) = is_bridge.get_mut(e)
                    {
                        *b = true;
                    }
                }
            }
        }
    }
    is_bridge
}
