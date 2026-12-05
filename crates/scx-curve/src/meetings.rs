// Written for solidcorex. Apache-2.0.
//! Where two curves meet: the points and the stretches they share ([`Curve::meetings`]).
//!
//! It answers what the pin's `global_curve_intersect` answers, for a pair of curves of any
//! kinds:
//!
//! 1. **Proved places.** [`Curve::proved_places`] settles curves that only cross. The nearest
//!    approach in each place is the meeting.
//! 2. **Overlaps.** Two curves that run together start and stop doing so at an end or a break
//!    of one of them ([`Curve::hull_breaks`]): between breaks each is one analytic piece. Every
//!    end and break of either is dropped on the other. Between two neighbours that both land
//!    within the reach, [`SAMPLES`] points of this curve are dropped too. All of them within
//!    the reach, their feet in order, is an overlap.
//! 3. **Points.** What is left of this curve is halved against the other as the proved places
//!    are, under the caller's budget. Each place left is one meeting at the curves' nearest
//!    approach there.
//!
//! An overlap found is then tried with [`Curve::proved_along`] between its paired ends; one it
//! does not prove is sampled ([`Meetings::owed`]).
//!
//! Steps 2 and 3 are found, not proved, except where no overlap is found and in every place
//! left one curve is proved to come near the other in one run ([`Curve::one_run`], the
//! pin's WR-647 touch and conic certificates): each place then holds one meeting. Two ways
//! they can be wrong are known: an overlap could part by more than the reach between two
//! samples, and a run within the reach that no break of either curve bounds (a touch, or two
//! fits of one curve) is given as one point.

use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent1d::Extent1d;
use scx_nurbs::Approach;

use crate::places::{LEAF, Pieces, joined, near};
use crate::proximity::foot_on;
use crate::{Curve, CurveError, Degenerate, Part};

/// The points of a stretch between two breaks that are dropped on the other curve.
const SAMPLES: u32 = 9;

/// The points of a place from which its nearest approach is looked for.
const STARTS: u32 = 8;

/// The most steps to a nearest approach. One at a touch is reached by a third of what is left
/// at each step.
const STEPS: usize = 100;

/// One meeting of two curves ([`Curve::meetings`]). The first of each pair belongs to the
/// curve asked, the second to the other.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Meeting {
    /// The curves meet at one point.
    Point {
        /// The parameters. A meeting at an end of a range has that end's, to the bit.
        t: [f64; 2],
        /// The distance between the two points, at most the reach.
        gap: f64,
    },
    /// The curves run together.
    Overlap {
        /// The stretches, each from its least parameter to its greatest whichever way the
        /// curves run. One that runs to an end of a range has that end's parameter, to the
        /// bit.
        over: [Extent1d; 2],
        /// Whether the curves run opposite ways: the start of the first stretch is then beside
        /// the end of the second.
        reversed: bool,
        /// The greater distance between the curves at the stretch's two ends. It says nothing
        /// of the distance between them.
        gap_at_ends: f64,
    },
}

impl Meeting {
    fn start(&self) -> f64 {
        match self {
            Self::Point { t, .. } => t[0],
            Self::Overlap { over, .. } => over[0].min(),
        }
    }
}

/// Where two curves meet ([`Curve::meetings`]).
#[derive(Clone, Debug, PartialEq)]
pub struct Meetings {
    /// The meetings, in the order of the curve asked.
    pub meets: Vec<Meeting>,
    /// Whether these are proved to be all of them. `false` when the curves run together, or
    /// touch or cross at a small angle where neither is proved to come near the other in one
    /// run ([`Curve::one_run`]): they were then searched for.
    pub proved: bool,
    /// What an overlap owes, `None` when every overlap is proved to keep both curves within
    /// the reach of each other along a path pairing their points ([`Curve::proved_along`]).
    /// An overlap is found from samples (module docs); one the path does not prove is sampled
    /// and owes
    /// [`Owed::MeetingOverlapSampled`].
    pub owed: Option<Owed>,
}

/// A curve over its range.
struct Ranged<'a> {
    curve: &'a Curve,
    over: Extent1d,
    /// Whether its two ends are one point.
    closed: bool,
}

/// A parameter of each curve, and the distance between the two points.
#[derive(Clone, Copy, Debug)]
struct Pair {
    t: [f64; 2],
    gap: f64,
}

impl<'a> Ranged<'a> {
    fn new(curve: &'a Curve, over: Extent1d, reach: f64) -> Self {
        let (a, b) = (curve.point(over.min()), curve.point(over.max()));
        let closed = a.distance(b) <= reach && a.distance(curve.point(over.mid())) > reach;
        Self {
            curve,
            over,
            closed,
        }
    }

    /// The end of the range that `t` is within `reach` of along the curve.
    fn end_beside(&self, t: f64, reach: f64) -> Option<f64> {
        let p = self.curve.point(t);
        let end = if t - self.over.min() <= self.over.max() - t {
            self.over.min()
        } else {
            self.over.max()
        };
        [end, 0.5 * (end + t)]
            .into_iter()
            .all(|x| self.curve.point(x).distance(p) <= reach)
            .then_some(end)
    }

    /// The same point's other parameter, for an end of a closed range.
    fn across_seam(&self, t: f64) -> Option<f64> {
        let (a, b) = (self.over.min(), self.over.max());
        match () {
            () if !self.closed => None,
            () if t == a => Some(b),
            () if t == b => Some(a),
            () => None,
        }
    }

    /// `t` and the parameters of the same point.
    fn names(&self, t: f64) -> impl Iterator<Item = f64> {
        std::iter::once(t).chain(self.across_seam(t))
    }
}

struct Search<'a, 'b> {
    c: [Ranged<'a>; 2],
    reach: f64,
    budget: &'b mut Budget,
    stop: &'b Stop,
}

impl Search<'_, '_> {
    fn gap(&self, t: [f64; 2]) -> f64 {
        let [a, b] = &self.c;
        a.curve.point(t[0]).distance(b.curve.point(t[1]))
    }

    /// The nearest point of curve `on` over `over` to the other curve's at `t`.
    fn foot(&mut self, on: usize, over: &Extent1d, t: f64) -> Result<Option<Pair>, CurveError> {
        let [a, b] = &self.c;
        let (from, to) = if on == 1 { (a, b) } else { (b, a) };
        let p = from.curve.point(t);
        let foot = foot_on(to.curve, over, p, self.budget, self.stop)?;
        Ok(foot.map(|(s, gap)| Pair {
            t: if on == 1 { [t, s] } else { [s, t] },
            gap,
        }))
    }

    /// `x` moved to the ends of the ranges beside it, where they too are within the reach.
    fn snapped(&self, x: Pair) -> Pair {
        let ends = [0, 1].map(|i| {
            let (c, t) = (self.c.get(i)?, x.t.get(i)?);
            c.end_beside(*t, self.reach)
        });
        let [t, s] = x.t;
        let tries = [[ends[0], ends[1]], [ends[0], Some(s)], [Some(t), ends[1]]];
        for to in tries {
            if let [Some(t), Some(s)] = to {
                let gap = self.gap([t, s]);
                if gap <= self.reach {
                    return Pair { t: [t, s], gap };
                }
            }
        }
        x
    }

    /// The ends and breaks of both curves in this curve's order, each with its foot where that
    /// is within the reach.
    fn contacts(&mut self) -> Result<Vec<(f64, Option<Pair>)>, CurveError> {
        let [a, b] = [0, 1].map(|i| {
            self.c
                .get(i)
                .and_then(|c| c.curve.hull_breaks(c.over.min(), c.over.max()))
                .unwrap_or_default()
        });
        let (over, other) = (self.c[0].over, self.c[1].over);
        let mut out = Vec::new();
        for t in a {
            let near = self.foot(1, &other, t)?.filter(|x| x.gap <= self.reach);
            // the parameter stays: a break that has no foot parts the stretches beside it
            let near = near.map(|x| {
                let to = self.snapped(x);
                if to.t[0] == t { to } else { x }
            });
            out.push((t, near));
        }
        for s in b {
            if let Some(x) = self.foot(0, &over, s)?
                && x.gap <= self.reach
            {
                let x = self.snapped(x);
                out.push((x.t[0], Some(x)));
            }
        }
        out.sort_by(|x, y| x.0.total_cmp(&y.0));
        Ok(out)
    }

    /// `x` with each closed curve's seam by the name that starts its range.
    fn named(&self, x: Pair) -> Pair {
        let [a, b] = &self.c;
        let first = |c: &Ranged<'_>, t: f64| c.names(t).fold(t, f64::min);
        let t = [first(a, x.t[0]), first(b, x.t[1])];
        let gap = self.gap(t);
        if gap <= self.reach {
            Pair { t, gap }
        } else {
            x
        }
    }

    /// The stretch between two contacts, where the curves run together over all of it.
    fn stretch(&mut self, from: Pair, to: Pair) -> Result<Option<[Pair; 2]>, CurveError> {
        let other = self.c[1].over;
        let (t0, t1) = (from.t[0], to.t[0]);
        let p = self.c[0].curve.point(t0);
        let mut far = 0.0_f64;
        let mut feet = Vec::new();
        for i in 1..=SAMPLES {
            let t = t0 + (t1 - t0) * (f64::from(i) / f64::from(SAMPLES + 1));
            if !(t0 < t && t < t1) {
                return Ok(None);
            }
            far = far.max(self.c[0].curve.point(t).distance(p));
            match self.foot(1, &other, t)? {
                Some(x) if x.gap <= self.reach => feet.push(x.t[1]),
                _ => return Ok(None),
            }
        }
        // as short as a place: one point
        if far <= LEAF * self.reach {
            return Ok(None);
        }
        let (Some(&first), Some(&last)) = (feet.first(), feet.last()) else {
            return Ok(None);
        };
        // an end on the other curve's seam is on the side that the stretch is
        let beside = |x: Pair, s: f64| {
            let name = self.c[1]
                .names(x.t[1])
                .min_by(|p, q| (p - s).abs().total_cmp(&(q - s).abs()));
            let t = [x.t[0], name.unwrap_or(x.t[1])];
            Pair {
                t,
                gap: self.gap(t),
            }
        };
        let ends = [beside(from, first), beside(to, last)];
        let [s0, s1] = ends.map(|x| x.t[1]);
        let order: Vec<f64> = std::iter::once(s0).chain(feet).chain([s1]).collect();
        let runs = |up: bool| {
            order
                .iter()
                .zip(order.iter().skip(1))
                .all(|(p, q)| if up { p < q } else { p > q })
        };
        Ok((runs(true) || runs(false)).then_some(ends))
    }

    /// The overlaps, each as its two ends in this curve's order.
    fn overlaps(&mut self) -> Result<Vec<[Pair; 2]>, CurveError> {
        let contacts = self.contacts()?;
        let mut out: Vec<[Pair; 2]> = Vec::new();
        for (x, y) in contacts.iter().zip(contacts.iter().skip(1)) {
            let (Some(x), Some(y)) = (x.1, y.1) else {
                continue;
            };
            let Some([from, to]) = self.stretch(x, y)? else {
                continue;
            };
            let up = |x: &[Pair; 2]| x[0].t[1] < x[1].t[1];
            match out.last_mut() {
                // contacts closer than the reach are one, found from either curve
                Some(last) if up(last) == up(&[from, to]) && self.one_contact(last[1], from) => {
                    last[1] = to;
                }
                _ => out.push([from, to]),
            }
        }
        Ok(out)
    }

    /// Whether two pairs are one point of each curve, the stretch between them within the
    /// reach.
    fn one_contact(&self, x: Pair, y: Pair) -> bool {
        self.c.iter().zip(x.t).zip(y.t).all(|((c, t), s)| {
            let p = c.curve.point(t);
            [0.5, 1.0]
                .into_iter()
                .all(|f| c.curve.point(t + (s - t) * f).distance(p) <= self.reach)
        })
    }

    /// The parts of this curve's range outside the overlaps.
    fn outside(&self, overlaps: &[[Pair; 2]]) -> Vec<Extent1d> {
        let over = self.c[0].over;
        let mut out = Vec::new();
        let mut from = over.min();
        for [x, y] in overlaps {
            out.extend(Extent1d::new(from, x.t[0]));
            from = y.t[0];
        }
        out.extend(Extent1d::new(from, over.max()));
        // no part of no length, unless the range itself has none
        out.retain(|e| e.length() > 0.0 || over.length() == 0.0);
        out
    }

    /// The curves' nearest approach over a place.
    fn nearest(&mut self, at: [Extent1d; 2]) -> Result<Option<Pair>, CurveError> {
        let mut best: Option<Pair> = None;
        for i in 0..=STARTS {
            let f = f64::from(i) / f64::from(STARTS);
            let t = at[0].clamp_value(at[0].min() + at[0].length() * f);
            if let Some(x) = self.foot(1, &at[1], t)?
                && best.is_none_or(|b| x.gap < b.gap)
            {
                best = Some(x);
            }
        }
        Ok(best.map(|x| self.polished(x, at)))
    }

    /// `x` moved by damped Newton steps to the least distance between the curves over `at`.
    fn polished(&self, mut x: Pair, at: [Extent1d; 2]) -> Pair {
        let [a, b] = &self.c;
        let [ea, eb] = at;
        // a parameter that the step would take past its bound stays there
        let held =
            |t: f64, e: Extent1d, g: f64| (t == e.min() && g > 0.0) || (t == e.max() && g < 0.0);
        let mut damp = 0.0_f64;
        for _ in 0..STEPS {
            let [t, s] = x.t;
            let (p, q) = (
                a.curve.jet::<1>(t, Approach::Above),
                b.curve.jet::<1>(s, Approach::Above),
            );
            let ([u], [v]) = (p.d, q.d);
            let w = p.point - q.point;
            let (gu, gv) = (u.dot(w), -v.dot(w));
            let (uu, vv) = (u.dot(u) * (1.0 + damp), v.dot(v) * (1.0 + damp));
            let uv = -u.dot(v);
            let (dt, ds) = match (held(t, ea, gu), held(s, eb, gv)) {
                (true, true) => break,
                (true, false) => (0.0, gv / vv),
                (false, true) => (gu / uu, 0.0),
                (false, false) => {
                    let det = uu * vv - uv * uv;
                    ((vv * gu - uv * gv) / det, (uu * gv - uv * gu) / det)
                }
            };
            let to = [ea.clamp_value(t - dt), eb.clamp_value(s - ds)];
            let gap = self.gap(to);
            if to.iter().all(|t| t.is_finite()) && gap < x.gap {
                x = Pair { t: to, gap };
                damp = if damp < 1e-11 { 0.0 } else { damp * 0.1 };
            } else if damp > 1e6 || to == x.t {
                break;
            } else {
                damp = (damp * 10.0).max(1e-6);
            }
        }
        x
    }

    /// The ranges of both curves in which they come near each other over `part` of this one.
    fn places(&mut self, part: Extent1d) -> Result<Vec<[Extent1d; 2]>, CurveError> {
        let [a, b] = &self.c;
        let left = match (Pieces::of(a.curve, part), Pieces::of(b.curve, b.over)) {
            (Some(mut x), Some(mut y)) => near(&mut x, &mut y, self.reach, || {
                self.stop.check()?;
                self.budget.charge(1)?;
                Ok::<_, CurveError>(true)
            })?,
            _ => None,
        };
        let left = left.ok_or(CurveError::Unsupported(crate::Unsupported::NurbsInversion))?;
        Ok(joined(left)
            .into_iter()
            .filter_map(|[p, q]| Some([Extent1d::new(p.0, p.1)?, Extent1d::new(q.0, q.1)?]))
            .collect())
    }

    /// Whether `x` and `y` are one meeting: the same parameters, or the same points of a
    /// closed curve.
    fn same(&self, x: Pair, y: Pair) -> bool {
        let [a, b] = &self.c;
        a.names(x.t[0]).any(|t| {
            b.names(x.t[1]).any(|s| {
                self.one_contact(
                    Pair {
                        t: [t, s],
                        gap: 0.0,
                    },
                    y,
                )
            })
        })
    }
}

impl Curve {
    /// Every place where this curve over `over` comes within `reach` of `other` over
    /// `other_over`: the points and the stretches they share (module docs).
    ///
    /// - The empty list says that the curves are further apart than `reach`.
    /// - A point has a gap of at most `reach`: a place whose nearest approach is wider is not
    ///   given. Two approaches with no more than `reach` between
    ///   the curves all the way are one point.
    /// - An end of a range, of either curve, has its own parameter, to the bit, in a point or
    ///   an overlap there.
    /// - An overlap has some length in both curves. One that is no longer than a place is a
    ///   point.
    /// - A closed curve's two ends are one point, given once, by the parameter that starts the
    ///   range. An overlap across a seam is two overlaps that touch there.
    /// - The answer says whether it is proved ([`Meetings::proved`]).
    ///
    /// # Errors
    ///
    /// [`Degenerate::Radius`] for a `reach` not above zero, and [`CurveError::NotFinite`] for
    /// one not finite. [`CurveError::Exhausted`] or [`CurveError::Stopped`], leaving no partial
    /// answer. [`CurveError::Unsupported`] for a range that is not finite, and for a NURBS
    /// curve with a weight that is not positive.
    pub fn meetings(
        &self,
        over: Extent1d,
        other: &Self,
        other_over: Extent1d,
        reach: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Meetings, CurveError> {
        if !reach.is_finite() {
            return Err(CurveError::NotFinite(Part::Radius));
        }
        if reach <= 0.0 {
            return Err(CurveError::Degenerate(Degenerate::Radius { radius: reach }));
        }
        let proved = self.proved_places(over, other, other_over, reach, stop)?;
        let mut search = Search {
            c: [
                Ranged::new(self, over, reach),
                Ranged::new(other, other_over, reach),
            ],
            reach,
            budget,
            stop,
        };
        let (places, overlaps, mut sure) = if let Some(places) = proved {
            (places.into_iter().map(|p| p.at).collect(), vec![], true)
        } else {
            let overlaps = search.overlaps()?;
            let mut places = Vec::new();
            for part in search.outside(&overlaps) {
                places.extend(search.places(part)?);
            }
            // hulls that part everywhere prove that there is no meeting; without overlaps,
            // places where one curve is proved to come near the other in one run hold one
            // meeting each (`Curve::one_run`)
            let one_each = overlaps.is_empty()
                && places
                    .iter()
                    .all(|at| self.one_run(other, at[1]) || other.one_run(self, at[0]));
            (places, overlaps, one_each)
        };
        let mut points: Vec<Pair> = Vec::new();
        for at in places {
            // a place that runs on from an overlap is the overlap's end
            let holds = |x: &Pair| {
                let [a, b] = &search.c;
                a.names(x.t[0]).any(|t| at[0].contains_value(t, 0.0))
                    && b.names(x.t[1]).any(|s| at[1].contains_value(s, 0.0))
            };
            if overlaps.iter().flatten().any(holds) {
                continue;
            }
            let Some(x) = search.nearest(at)? else {
                sure = false;
                continue;
            };
            if x.gap > reach {
                // near, but not a meeting: the hulls did not show it
                sure = false;
                continue;
            }
            points.push(search.named(search.snapped(x)));
        }
        points.sort_by(|x, y| x.t[0].total_cmp(&y.t[0]).then(x.t[1].total_cmp(&y.t[1])));
        let mut kept: Vec<Pair> = Vec::new();
        for x in points {
            let known = kept.iter().any(|y| search.same(*y, x))
                || overlaps.iter().flatten().any(|y| search.same(*y, x));
            if !known {
                kept.push(x);
            }
        }
        let mut meets: Vec<Meeting> = kept
            .into_iter()
            .map(|x| Meeting::Point { t: x.t, gap: x.gap })
            .collect();
        let mut owed = None;
        for [x, y] in overlaps {
            let (low, high) = (x.t[1].min(y.t[1]), x.t[1].max(y.t[1]));
            if let (Some(a), Some(b)) = (Extent1d::new(x.t[0], y.t[0]), Extent1d::new(low, high)) {
                if owed.is_none()
                    && !self.proved_along(other, x.t, y.t, reach, search.budget, stop)?
                {
                    owed = Some(Owed::MeetingOverlapSampled);
                }
                meets.push(Meeting::Overlap {
                    over: [a, b],
                    reversed: y.t[1] < x.t[1],
                    gap_at_ends: x.gap.max(y.gap),
                });
            }
        }
        meets.sort_by(|x, y| x.start().total_cmp(&y.start()));
        Ok(Meetings {
            meets,
            proved: sure,
            owed,
        })
    }
}
