// Written for solidcorex. Apache-2.0.
//! The places where two curves come near each other, proved to be all of them
//! ([`Curve::proved_places`], research 88 `PF853`).
//!
//! **The search.** A pair of pieces is set aside when one direction parts the hulls of their
//! control points ([`crate::proximity`]) by more than the reach. Otherwise the longer piece
//! is halved, until both are [`LEAF`] reaches long. Pieces left beside each other are one
//! place.
//!
//! **One meeting.** A chord between two points of a curve lies in the cone of its tangents
//! ([`Curve::tangent_cone`]). Two curves whose cones share no line therefore meet at most
//! once in a place. Where an end of both is there, the cones need only share no direction
//! away from it: two curves that run on smoothly from each other meet at that end alone.

use std::f64::consts::PI;

use scx_num::budget::{Stop, Stopped};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::{Point3, Vec3};

use crate::Curve;
use crate::proximity::{TangentCone, angle, hull_points};

/// How many reaches long a piece is when it is no longer halved.
pub(crate) const LEAF: f64 = 64.0;

/// The most pairs of pieces looked at: a crossing takes about a hundred, and curves that run
/// along each other would take one for every piece of the stretch.
const MAX_PAIRS: usize = 2048;

/// The angle, in radians, by which two cones must part. Two curves that cross at it and are
/// both moved by the reach still meet within 40 reaches.
const PART: f64 = 0.05;

/// One place where two curves come near each other ([`Curve::proved_places`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Place {
    /// Its part of each curve's interval.
    pub at: [Extent1d; 2],
    /// Whether an end of both intervals is there, within the reach of each other.
    pub ends: bool,
}

/// A piece of a curve with its hull.
struct Piece {
    over: (f64, f64),
    hull: Vec<Point3>,
    pad: f64,
    size: f64,
}

impl Piece {
    fn of(curve: &Curve, over: (f64, f64)) -> Option<Self> {
        let (hull, rounding) = hull_points(curve, over.0, over.1)?;
        let first = *hull.first()?;
        let size = hull
            .iter()
            .fold(0.0_f64, |m, p| m.max((*p - first).length()));
        let far = hull.iter().fold(0.0_f64, |m, p| m.max(p.to_vec().length()));
        let pad = 2.0 * rounding + gamma(8) * far;
        (size.is_finite() && pad.is_finite()).then_some(Self {
            over,
            hull,
            pad,
            size,
        })
    }

    fn ends(&self) -> Option<[Point3; 2]> {
        Some([*self.hull.first()?, *self.hull.last()?])
    }

    /// Whether this piece is proved to lie within `r` of `at`.
    fn inside(&self, at: Point3, r: f64) -> bool {
        self.hull
            .iter()
            .all(|p| ((*p - at).length() + self.pad) * (1.0 + gamma(8)) <= r)
    }

    /// Whether every point of this piece is proved further than `reach` from every point of
    /// `other`: they lie that far apart along one direction, whichever it is.
    fn apart(&self, other: &Self, reach: f64) -> bool {
        let (Some(a), Some(b)) = (self.ends(), other.ends()) else {
            return false;
        };
        let w = between(a, b);
        let len = w.length();
        if len.is_nan() || len <= reach {
            return false;
        }
        let n = w * (1.0 / len);
        // from a point of the piece, so that the products are of its own size
        let along = |p: &Point3| (*p - a[0]).dot(n);
        let near = self
            .hull
            .iter()
            .map(along)
            .fold(f64::NEG_INFINITY, f64::max);
        let far = other.hull.iter().map(along).fold(f64::INFINITY, f64::min);
        far - near > (reach + self.pad + other.pad) * (1.0 + gamma(8))
    }

    fn halves(&self, curve: &Curve) -> Option<[Self; 2]> {
        let (a, b) = self.over;
        let mid = 0.5 * (a + b);
        if !(a < mid && mid < b) {
            return None;
        }
        Some([Self::of(curve, (a, mid))?, Self::of(curve, (mid, b))?])
    }
}

/// A curve's pieces, the whole first, each with the index of its first half once it is halved:
/// a piece is halved once, however many pieces of the other curve it is held against.
pub(crate) struct Pieces<'a> {
    curve: &'a Curve,
    all: Vec<(Piece, Option<usize>)>,
}

impl<'a> Pieces<'a> {
    pub(crate) fn of(curve: &'a Curve, over: Extent1d) -> Option<Self> {
        let whole = Piece::of(curve, (over.min(), over.max()))?;
        Some(Self {
            curve,
            all: vec![(whole, None)],
        })
    }

    fn get(&self, i: usize) -> Option<&Piece> {
        self.all.get(i).map(|(p, _)| p)
    }

    fn halves(&mut self, i: usize) -> Option<[usize; 2]> {
        let (piece, halved) = self.all.get(i)?;
        if let Some(k) = *halved {
            return Some([k, k + 1]);
        }
        let halves = piece.halves(self.curve)?;
        let k = self.all.len();
        self.all.extend(halves.map(|h| (h, None)));
        self.all.get_mut(i)?.1 = Some(k);
        Some([k, k + 1])
    }
}

/// The pairs got by halving the longer of `a` and `b`.
fn split(x: &mut Pieces<'_>, y: &mut Pieces<'_>, [i, j]: [usize; 2]) -> Option<[[usize; 2]; 2]> {
    if x.get(i)?.size >= y.get(j)?.size {
        x.halves(i).map(|h| h.map(|h| [h, j]))
    } else {
        y.halves(j).map(|h| h.map(|h| [i, h]))
    }
}

/// The ranges of two pieces, one of each curve.
pub(crate) type Beside = [(f64, f64); 2];

/// The pairs of pieces, each [`LEAF`] reaches long at most, that are not proved further than
/// `reach` apart. `None` where a piece has no hull or cannot be halved, or `go`, asked for
/// each pair looked at, says no.
pub(crate) fn near<E>(
    x: &mut Pieces<'_>,
    y: &mut Pieces<'_>,
    reach: f64,
    mut go: impl FnMut() -> Result<bool, E>,
) -> Result<Option<Vec<Beside>>, E> {
    let mut left = Vec::new();
    let mut work = vec![[0, 0]];
    while let Some(pair) = work.pop() {
        if !go()? {
            return Ok(None);
        }
        let (Some(a), Some(b)) = (x.get(pair[0]), y.get(pair[1])) else {
            return Ok(None);
        };
        if a.apart(b, reach) {
            continue;
        }
        if a.size.max(b.size) <= LEAF * reach {
            left.push([a.over, b.over]);
            continue;
        }
        let Some(halves) = split(x, y, pair) else {
            return Ok(None);
        };
        work.extend(halves);
    }
    Ok(Some(left))
}

/// From the segment `a` to the segment `b` where they are nearest: the direction tried, so
/// it need not be exact.
fn between(a: [Point3; 2], b: [Point3; 2]) -> Vec3 {
    let foot = |p: Point3, [s, e]: [Point3; 2]| {
        let d = e - s;
        let dd = d.dot(d);
        let t = if dd > 0.0 {
            ((p - s).dot(d) / dd).clamp(0.0, 1.0)
        } else {
            0.0
        };
        s + d * t
    };
    let mut tries = vec![
        foot(a[0], b) - a[0],
        foot(a[1], b) - a[1],
        b[0] - foot(b[0], a),
        b[1] - foot(b[1], a),
    ];
    let (u, v, w) = (a[1] - a[0], b[1] - b[0], a[0] - b[0]);
    let (uu, uv, vv, uw, vw) = (u.dot(u), u.dot(v), v.dot(v), u.dot(w), v.dot(w));
    let det = uu * vv - uv * uv;
    if det > 0.0 {
        let (s, t) = ((uv * vw - vv * uw) / det, (uu * vw - uv * uw) / det);
        if (0.0..=1.0).contains(&s) && (0.0..=1.0).contains(&t) {
            tries.push((b[0] + v * t) - (a[0] + u * s));
        }
    }
    tries
        .into_iter()
        .min_by(|p, q| p.length().total_cmp(&q.length()))
        .unwrap_or(Vec3::ZERO)
}

/// Whether the cones' directions part, `turn` taking each to the one compared.
fn part(a: &TangentCone, b: &TangentCone, turn: f64) -> f64 {
    angle(a.axis, b.axis * turn) - a.half_angle - b.half_angle
}

impl Curve {
    /// Every place where this curve over `over` comes within `reach` of `other` over
    /// `other_over`, in this curve's order, and the two proved to meet at most once in each
    /// (module docs). No place where the curves are proved apart. `None` proves nothing: the
    /// curves touch, run along each other, cross at a small angle, or pass too near to tell.
    /// The two parts of a closed curve beside its seam are two places.
    ///
    /// # Errors
    ///
    /// [`Stopped`] when `stop` is set.
    pub fn proved_places(
        &self,
        over: Extent1d,
        other: &Self,
        other_over: Extent1d,
        reach: f64,
        stop: &Stop,
    ) -> Result<Option<Vec<Place>>, Stopped> {
        let (Some(mut x), Some(mut y)) = (Pieces::of(self, over), Pieces::of(other, other_over))
        else {
            return Ok(None);
        };
        if !(reach > 0.0 && reach.is_finite()) {
            return Ok(None);
        }
        let mut seen = 0;
        let left = near(&mut x, &mut y, reach, || {
            stop.check()?;
            seen += 1;
            Ok::<_, Stopped>(seen <= MAX_PAIRS)
        })?;
        let Some(left) = left else {
            return Ok(None);
        };
        let mut places = Vec::new();
        for [p, q] in joined(left) {
            let (Some(ca), Some(cb)) = (self.tangent_cone(p.0, p.1), other.tangent_cone(q.0, q.1))
            else {
                return Ok(None);
            };
            let (Some(pe), Some(qe)) = (Extent1d::new(p.0, p.1), Extent1d::new(q.0, q.1)) else {
                return Ok(None);
            };
            // an end of both there, each direction then taken away from it
            let end = |t: (f64, f64), e: Extent1d, k: usize| match k {
                0 => t.0 == e.min(),
                _ => t.1 == e.max(),
            };
            let shared = [(0, 0), (0, 1), (1, 0), (1, 1)]
                .into_iter()
                .find(|&(i, j)| {
                    end(p, over, i)
                        && end(q, other_over, j)
                        && matches!(
                            (ca.ends.get(i), cb.ends.get(j)),
                            (Some(x), Some(y)) if x.distance(*y) <= reach
                        )
                });
            let line = part(&ca, &cb, 1.0).min(part(&ca, &cb, -1.0));
            let parts = match shared {
                Some((i, j)) if i == j => part(&ca, &cb, 1.0),
                Some(_) => part(&ca, &cb, -1.0),
                None => line,
            };
            if !(PART..=PI).contains(&parts) {
                return Ok(None);
            }
            places.push(Place {
                at: [pe, qe],
                ends: shared.is_some(),
            });
        }
        places.sort_by(|x, y| x.at[0].min().total_cmp(&y.at[0].min()));
        Ok(Some(places))
    }
}

impl Curve {
    /// Whether every place where this curve over `over` comes within `reach` of `other` over
    /// `other_over` is proved to lie within `within` of `at`, on both curves. Two curves that
    /// touch have no places [`Curve::proved_places`] can tell apart, but they part as the
    /// square of the distance from the touch: with a `reach` well below `within` it is the
    /// only one.
    ///
    /// # Errors
    ///
    /// [`Stopped`] when `stop` is set.
    #[allow(clippy::too_many_arguments)]
    pub fn meets_only_at(
        &self,
        over: Extent1d,
        other: &Self,
        other_over: Extent1d,
        reach: f64,
        at: Point3,
        within: f64,
        stop: &Stop,
    ) -> Result<bool, Stopped> {
        let (Some(mut x), Some(mut y)) = (Pieces::of(self, over), Pieces::of(other, other_over))
        else {
            return Ok(false);
        };
        if !(reach >= 0.0 && reach.is_finite() && within > 0.0) {
            return Ok(false);
        }
        let mut work = vec![[0, 0]];
        let mut seen = 0;
        while let Some(pair) = work.pop() {
            stop.check()?;
            seen += 1;
            if seen > MAX_PAIRS {
                return Ok(false);
            }
            let (Some(a), Some(b)) = (x.get(pair[0]), y.get(pair[1])) else {
                return Ok(false);
            };
            if (a.inside(at, within) && b.inside(at, within)) || a.apart(b, reach) {
                continue;
            }
            if a.size.max(b.size) <= within / LEAF {
                return Ok(false);
            }
            let Some(halves) = split(&mut x, &mut y, pair) else {
                return Ok(false);
            };
            work.extend(halves);
        }
        Ok(true)
    }
}

/// How often a piece is halved to clear a plane, and the most pieces left at once
/// ([`Curve::plane_crossings`]).
const PLANE_HALVINGS: usize = 16;
const PLANE_PIECES: usize = 8;

impl Curve {
    /// The most times this curve over `over` is proved to cross the plane through `at` square
    /// to `n`: 0 where its hull is clear of the plane, 1 where the stretch that is not clear
    /// runs one way along `n`, every tangent nearer to `n`, or to its reverse, than square.
    /// `None` proves nothing.
    #[must_use]
    pub fn plane_crossings(&self, over: Extent1d, at: Point3, n: Vec3) -> Option<usize> {
        let clear = |x: &Piece| {
            let far = x
                .hull
                .iter()
                .fold(0.0_f64, |m, p| m.max((*p - at).length()));
            let pad = (x.pad + gamma(8) * (far + at.to_vec().length())) * n.length();
            let off = |p: &Point3| (*p - at).dot(n);
            x.hull.iter().all(|p| off(p) > pad) || x.hull.iter().all(|p| off(p) < -pad)
        };
        let mut left = vec![Piece::of(self, (over.min(), over.max()))?];
        for _ in 0..PLANE_HALVINGS {
            left.retain(|x| !clear(x));
            let (Some(first), Some(last)) = (left.first(), left.last()) else {
                return Some(0);
            };
            let one_way = self
                .tangent_cone(first.over.0, last.over.1)
                .is_some_and(|c| (angle(c.axis, n) - 0.5 * PI).abs() >= c.half_angle + PART);
            if one_way {
                return Some(1);
            }
            if left.len() > PLANE_PIECES {
                return None;
            }
            let mut next = Vec::with_capacity(2 * left.len());
            for x in &left {
                next.extend(x.halves(self)?);
            }
            left = next;
        }
        None
    }
}

/// The pairs of ranges, those that touch in both made one.
pub(crate) fn joined(pairs: Vec<Beside>) -> Vec<Beside> {
    let mut out: Vec<Beside> = Vec::new();
    for mut x in pairs {
        while let Some(i) = out
            .iter()
            .position(|y| x.iter().zip(y).all(|(p, q)| p.0 <= q.1 && q.0 <= p.1))
        {
            let y = out.swap_remove(i);
            for (p, q) in x.iter_mut().zip(y) {
                *p = (p.0.min(q.0), p.1.max(q.1));
            }
        }
        out.push(x);
    }
    out
}
