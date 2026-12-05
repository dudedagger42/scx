// Written for solidcorex. Apache-2.0.
//! [`placement`]: where one loop of lines and circular arcs lies against another, and
//! [`loop_nearest`]: how close it comes (research 88
//! PT27; the pin's `Loop2::placement`, written for the lip band of the app: does the band's far
//! edge stay inside the rim or reach past its other edge).
//!
//! The answer is held within a distance `tol` the caller derives from its model's tolerance:
//! [`Inside`](LoopPlacement::Inside) or [`Outside`](LoopPlacement::Outside) when the loops stay
//! farther apart than `tol` everywhere, [`Coincident`](LoopPlacement::Coincident) when every
//! piece of the first runs along the second, [`Crossing`](LoopPlacement::Crossing) when they
//! meet in places only.
//!
//! The nearest approach of two pieces is decided from their own geometry: zero where their
//! lines or circles cross at a point on both, else the least of the distances from the points
//! where a distance between a line and a circle, or two circles, can be least (each piece's
//! ends, and on an arc the points on the line from its centre to the other piece's centre or
//! its foot on the other line) to the other piece. A loop clear of the other is placed by the
//! winding number of the other about a point of it ([`crate::winding::winding`], which decides
//! an arc exactly, not by a chord). Loops that meet are along each other when the other's
//! pieces on the same line or circle cover every piece of this one, end to end.
//!
//! **Basis.** The classification is a decision, not a bound: `tol` is the caller's and the
//! piece distances are `f64` without enclosures. It records no accuracy on anything: a caller
//! that builds a body from it (the lip) has the body's own contract prove the result, so a
//! wrong class gives a refused body, never an unproved one. Nothing is owed.

use core::f64::consts::TAU;

use scx_num::fmath;
use scx_num::vector2d::{Point2, Vec2};

use crate::segment::Segment;
use crate::winding::winding;

/// Most pieces of the two loops together (the pin's `MAX_SEGMENTS`).
pub const MAX_PIECES: usize = 20_000;

/// Where a loop lies against another.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LoopPlacement {
    /// Farther than the distance from the other loop everywhere, and held by it.
    Inside,
    /// Farther than the distance from the other loop everywhere, and not held by it.
    Outside,
    /// Along the other loop: every point of each of its pieces within the distance of the
    /// other's pieces that run along it.
    Coincident,
    /// Within the distance of the other loop in places, but not along it everywhere.
    Crossing,
}

/// Why a placement is not decided.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum PlacementError {
    /// The distance is not positive and finite.
    Tolerance,
    /// A loop is empty, or the two have more than [`MAX_PIECES`] pieces between them.
    Size,
    /// A piece other than a line, an arc or a circle (the pin places lines and arcs only).
    NotLineOrArc,
    /// A distance did not evaluate to a number.
    Undecided,
    /// The winding of the other loop about a probe point is not decided (the probe is too
    /// near it for the zone).
    Hold,
}

impl core::fmt::Display for PlacementError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str(match self {
            Self::Tolerance => "the placement distance is not positive and finite",
            Self::Size => "a loop is empty or the loops have too many pieces",
            Self::NotLineOrArc => "a placement is decided for lines and circular arcs only",
            Self::Undecided => "a distance between two pieces is not a number",
            Self::Hold => "whether the other loop holds the probe point is not decided",
        })
    }
}

impl core::error::Error for PlacementError {}

/// A line or a circular arc, by its carrier and its stretch.
#[derive(Clone, Copy, Debug)]
enum Piece {
    Line {
        a: Point2,
        b: Point2,
    },
    /// About `c` of radius `r`, from the angle `from` through `sweep` (counter-clockwise when
    /// positive; `+-2 pi` a whole circle).
    Arc {
        c: Point2,
        r: f64,
        from: f64,
        sweep: f64,
    },
}

impl Piece {
    fn of(s: &Segment) -> Option<Self> {
        Some(match *s {
            Segment::Line { start, end } => Self::Line { a: start, b: end },
            Segment::Circle {
                centre,
                radius,
                sense,
            } => Self::Arc {
                c: centre,
                r: radius,
                from: 0.0,
                sweep: sense.sign() * TAU,
            },
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            } => {
                let (u, v) = (start - centre, end - centre);
                let from = angle_of(u);
                let mut turn = (angle_of(v) - from) * sense.sign();
                turn = turn.rem_euclid(TAU);
                Self::Arc {
                    c: centre,
                    r: 0.5 * (u.length() + v.length()),
                    from,
                    sweep: sense.sign() * turn,
                }
            }
            _ => return None,
        })
    }

    fn start(&self) -> Point2 {
        match *self {
            Self::Line { a, .. } => a,
            Self::Arc { c, r, from, .. } => at_angle(c, r, from),
        }
    }

    fn end(&self) -> Point2 {
        match *self {
            Self::Line { b, .. } => b,
            Self::Arc {
                c, r, from, sweep, ..
            } => at_angle(c, r, from + sweep),
        }
    }
}

fn at_angle(c: Point2, r: f64, a: f64) -> Point2 {
    {
        let (s, c2) = fmath::sin_cos(a);
        Point2::new(c.x + r * c2, c.y + r * s)
    }
}

fn angle_of(v: Vec2) -> f64 {
    fmath::atan2(v.y, v.x)
}

fn cross(a: Vec2, b: Vec2) -> f64 {
    a.x * b.y - a.y * b.x
}

fn unit(v: Vec2) -> Option<Vec2> {
    let l = v.length();
    (l > 0.0 && l.is_finite()).then(|| v * (1.0 / l))
}

/// The angle `ang` measured the way `sweep` turns, in `[0, 2 pi)`.
fn turned(ang: f64, sweep: f64) -> f64 {
    (ang * sweep.signum()).rem_euclid(TAU)
}

/// The two loops' pieces, checked as [`placement`] and [`loop_nearest`] take them.
fn pieces(
    lp: &[Segment],
    other: &[Segment],
    tol: f64,
) -> Result<(Vec<Piece>, Vec<Piece>), PlacementError> {
    if !(tol.is_finite() && tol > 0.0) {
        return Err(PlacementError::Tolerance);
    }
    if lp.is_empty() || other.is_empty() || lp.len().saturating_add(other.len()) > MAX_PIECES {
        return Err(PlacementError::Size);
    }
    let of = |l: &[Segment]| -> Result<Vec<Piece>, PlacementError> {
        l.iter()
            .map(Piece::of)
            .collect::<Option<_>>()
            .ok_or(PlacementError::NotLineOrArc)
    };
    Ok((of(lp)?, of(other)?))
}

/// The least distance between any piece of `mine` and any of `theirs`: zero where two cross
/// within `tol`.
fn least(mine: &[Piece], theirs: &[Piece], tol: f64) -> Result<f64, PlacementError> {
    let mut nearest = f64::INFINITY;
    for a in mine {
        for b in theirs {
            let d = distance(a, b, tol);
            if d.is_nan() {
                return Err(PlacementError::Undecided);
            }
            nearest = nearest.min(d);
        }
    }
    Ok(nearest)
}

/// How close the loop `lp` comes to `other` (both in one plane's coordinates): zero where
/// they cross within `tol`, else the least distance between their pieces, exact on lines and
/// arcs (the rule [`placement`] decides by; the pin's `Loop2::nearest`, which the app asks
/// for the web left between a slot and its tab).
///
/// # Errors
///
/// Those of [`placement`] before it places: a `tol` that is not positive and finite, an
/// empty loop, more than [`MAX_PIECES`] pieces, a piece that is not a line, an arc or a
/// circle, a distance that is not a number.
pub fn loop_nearest(lp: &[Segment], other: &[Segment], tol: f64) -> Result<f64, PlacementError> {
    let (mine, theirs) = pieces(lp, other, tol)?;
    least(&mine, &theirs, tol)
}

/// Where the loop `lp` lies against `other` (both in one plane's coordinates), two loops within
/// `tol` of each other counting as meeting.
///
/// # Errors
///
/// [`PlacementError`]: a `tol` that is not positive and finite, an empty loop, more than
/// [`MAX_PIECES`] pieces, a piece that is not a line, an arc or a circle, a distance that is
/// not a number, or a hold the winding does not decide.
pub fn placement(
    lp: &[Segment],
    other: &[Segment],
    tol: f64,
) -> Result<LoopPlacement, PlacementError> {
    let (mine, theirs) = pieces(lp, other, tol)?;
    if least(&mine, &theirs, tol)? <= tol {
        let along = mine.iter().all(|a| covered(a, &theirs, tol));
        return Ok(if along {
            LoopPlacement::Coincident
        } else {
            LoopPlacement::Crossing
        });
    }
    let probe = mine.first().map(Piece::start).ok_or(PlacementError::Size)?;
    let wound = winding(other, probe).ok_or(PlacementError::Hold)?;
    Ok(if wound != 0 {
        LoopPlacement::Inside
    } else {
        LoopPlacement::Outside
    })
}

/// How far `p` is from the piece, exactly: the foot on a line clamped to its ends; on an arc
/// the radial distance where `p` is within its angles (any point, at its centre), else the
/// distance to the nearer end.
fn point_distance(p: Point2, s: &Piece) -> f64 {
    match *s {
        Piece::Line { a, b } => {
            let d = b - a;
            let (along, l2) = ((p - a).dot(d), d.length_squared());
            if !(along > 0.0 && l2 > 0.0) {
                p.distance(a)
            } else if along >= l2 {
                p.distance(b)
            } else {
                p.distance(a + d * (along / l2))
            }
        }
        Piece::Arc { c, r, from, sweep } => {
            let v = p - c;
            if v.length_squared() == 0.0 || turned(angle_of(v) - from, sweep) <= sweep.abs() {
                (v.length() - r).abs()
            } else {
                p.distance(s.start()).min(p.distance(s.end()))
            }
        }
    }
}

/// Where the line through `p` and `q` crosses the circle about `c` of radius `r`.
fn line_circle(p: Point2, q: Point2, c: Point2, r: f64) -> Vec<Point2> {
    let d = q - p;
    let l2 = d.length_squared();
    if l2 <= 0.0 || l2.is_nan() {
        return Vec::new();
    }
    let foot = p + d * ((c - p).dot(d) / l2);
    let h2 = r * r - foot.distance_squared(c);
    if h2 < 0.0 {
        return Vec::new();
    }
    let along = d * (h2.sqrt() / l2.sqrt());
    vec![foot + along, foot - along]
}

/// The points where the lines or circles carrying `a` and `b` cross.
fn crossings(a: &Piece, b: &Piece) -> Vec<Point2> {
    match (*a, *b) {
        (Piece::Line { a: p0, b: p1 }, Piece::Line { a: q0, b: q1 }) => {
            let (d1, d2) = (p1 - p0, q1 - q0);
            let den = cross(d1, d2);
            if den == 0.0 {
                return Vec::new();
            }
            vec![p0 + d1 * (cross(q0 - p0, d2) / den)]
        }
        (Piece::Line { a: p, b: q }, Piece::Arc { c, r, .. })
        | (Piece::Arc { c, r, .. }, Piece::Line { a: p, b: q }) => line_circle(p, q, c, r),
        (Piece::Arc { c: c1, r: r1, .. }, Piece::Arc { c: c2, r: r2, .. }) => {
            let d = c1.distance(c2);
            let Some(u) = unit(c2 - c1) else {
                return Vec::new();
            };
            if d > r1 + r2 || d < (r1 - r2).abs() {
                return Vec::new();
            }
            let x = (d * d + r1 * r1 - r2 * r2) / (2.0 * d);
            let h = (r1 * r1 - x * x).max(0.0).sqrt();
            let (m, across) = (c1 + u * x, Vec2::new(-u.y, u.x));
            vec![m + across * h, m - across * h]
        }
    }
}

/// The points of `x` where its distance to `y` can be least: its ends and, on an arc, the two
/// points of its circle on the line from its centre towards `y`'s centre or its foot on `y`'s
/// line.
fn candidates(x: &Piece, y: &Piece) -> Vec<Point2> {
    let mut pts = vec![x.start(), x.end()];
    if let Piece::Arc { c, r, .. } = *x {
        let target = match *y {
            Piece::Arc { c: o, .. } => Some(o),
            Piece::Line { a, b } => {
                let d = b - a;
                let l2 = d.length_squared();
                (l2 > 0.0).then(|| a + d * ((c - a).dot(d) / l2))
            }
        };
        if let Some(u) = target.and_then(|t| unit(t - c)) {
            pts.push(c + u * r);
            pts.push(c - u * r);
        }
    }
    pts
}

/// How close the pieces `a` and `b` come: zero where they cross (a crossing of their carriers
/// within `tol` of both), else the least distance from a [`candidates`] point on one (within
/// `tol` of it, so on it) to the other.
fn distance(a: &Piece, b: &Piece, tol: f64) -> f64 {
    if crossings(a, b)
        .into_iter()
        .any(|x| point_distance(x, a) <= tol && point_distance(x, b) <= tol)
    {
        return 0.0;
    }
    let from = |x: &Piece, y: &Piece| -> f64 {
        candidates(x, y)
            .into_iter()
            .filter(|p| point_distance(*p, x) <= tol)
            .map(|p| point_distance(p, y))
            .fold(f64::INFINITY, f64::min)
    };
    from(a, b).min(from(b, a))
}

/// The stretch of `a` that `b` runs along, in `a`'s own measure from its start (length along a
/// line, angle turned on an arc) and possibly reaching past its ends: for two lines whose ends
/// are each within `tol` of the other's line, `b`'s ends projected on `a`; for two arcs whose
/// centres and radii together differ by at most `tol`, `b`'s angles seen from `a`'s centre.
/// `None` for any other pair.
fn span_on(a: &Piece, b: &Piece, tol: f64) -> Option<(f64, f64)> {
    match (*a, *b) {
        (Piece::Line { a: p, b: q }, Piece::Line { a: u, b: v }) => {
            let off = |x: Point2, s: Point2, d: Vec2| cross(d, x - s).abs();
            let (da, db) = (unit(q - p)?, unit(v - u)?);
            let near = off(u, p, da) <= tol
                && off(v, p, da) <= tol
                && off(p, u, db) <= tol
                && off(q, u, db) <= tol;
            near.then(|| {
                let (tu, tv) = ((u - p).dot(da), (v - p).dot(da));
                (tu.min(tv), tu.max(tv))
            })
        }
        (
            Piece::Arc {
                c: ca,
                r: ra,
                from: sa,
                sweep: wa,
            },
            Piece::Arc {
                c: cb,
                r: rb,
                sweep: wb,
                ..
            },
        ) => {
            let near = ca.distance(cb) + (ra - rb).abs() <= tol;
            if !near {
                return None;
            }
            let t0 = turned(angle_of(b.start() - ca) - sa, wa);
            Some(if wa.signum() == wb.signum() {
                (t0, t0 + wb.abs())
            } else {
                (t0 - wb.abs(), t0)
            })
        }
        _ => None,
    }
}

/// Whether `others` run along every point of `a`, to within `tol`: the stretches of `a` they
/// run along ([`span_on`]; on an arc each also a full turn either way, as angles wrap) leave no
/// gap wider than `tol` from its start to its end.
fn covered(a: &Piece, others: &[Piece], tol: f64) -> bool {
    let (len, slack, wraps) = match *a {
        Piece::Line { a: p, b: q } => (p.distance(q), tol, false),
        Piece::Arc { r, sweep, .. } if r > 0.0 => (sweep.abs(), tol / r, true),
        Piece::Arc { .. } => return false,
    };
    let mut spans: Vec<(f64, f64)> = Vec::new();
    for (lo, hi) in others.iter().filter_map(|b| span_on(a, b, tol)) {
        spans.push((lo, hi));
        if wraps {
            spans.push((lo - TAU, hi - TAU));
            spans.push((lo + TAU, hi + TAU));
        }
    }
    spans.sort_by(|x, y| x.0.total_cmp(&y.0));
    let mut reach = 0.0_f64;
    for (lo, hi) in spans {
        if lo > reach + slack {
            break;
        }
        reach = reach.max(hi);
    }
    reach >= len - slack
}

impl Segment {
    /// How far `p` is from the line or circular arc, exactly (the foot on a line clamped to its
    /// ends; on an arc the radial distance where `p` is within its angles, else the nearer
    /// end); `None` for another kind of segment or a distance that is not finite.
    #[must_use]
    pub fn distance_to(&self, p: Point2) -> Option<f64> {
        let d = point_distance(p, &Piece::of(self)?);
        d.is_finite().then_some(d)
    }
}
