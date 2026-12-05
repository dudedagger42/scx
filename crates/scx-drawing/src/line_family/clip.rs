// Written for solidcorex. Apache-2.0.
//! One member line against a region: the boundary's crossings and contacts as certified
//! events along the line, and the spans between them that lie inside (the pin's
//! `line_family::clip`).
//!
//! The [`Region`] is already proved closed, simple, apart and nested, so even-odd crossings
//! along a line are the outer loop less the union of the holes. A boundary run along the
//! line is removed separately, and an isolated contact (a vertex or a tangent circle) splits
//! a span without changing parity.

use core::cmp::Ordering;

use scx_num::fmath;
use scx_num::predicates::orient2d;
use scx_num::vector2d::Point2;

use super::bound::{Bound, UNCERTAIN, difference, product};
use super::phase::Param;
use super::{Cap, HatchError, MAX_LENGTH, Tally};
use scx_planar::Region;
use scx_planar::Segment;
use scx_planar::{LoopId, SegmentRef};

type Result<T> = core::result::Result<T, HatchError>;

/// The region as the clip reads it.
#[derive(Debug)]
pub(crate) enum Prepared {
    /// Each loop's vertices, the outer loop first.
    Polygon(Vec<Vec<Point2>>),
    /// A disk, or an annulus with a concentric hole.
    Circular {
        outer: Circle,
        inner: Option<Circle>,
    },
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct Circle {
    centre: Point2,
    radius: f64,
}

fn seg_ref(in_loop: LoopId, segment: usize) -> SegmentRef {
    SegmentRef { in_loop, segment }
}

fn loops(region: &Region) -> impl Iterator<Item = (LoopId, &[Segment])> {
    core::iter::once((LoopId::Outer, region.outer().segments())).chain(
        region
            .holes()
            .iter()
            .enumerate()
            .map(|(i, h)| (LoopId::Hole(i), h.segments())),
    )
}

fn in_range(p: Point2) -> bool {
    p.x.abs() <= MAX_LENGTH && p.y.abs() <= MAX_LENGTH
}

impl Prepared {
    pub(crate) fn new(region: &Region, t: &mut Tally<'_>) -> Result<Self> {
        if let [Segment::Circle { .. }] = region.outer().segments() {
            return Self::circular(region, t);
        }
        let mut out = Vec::new();
        for (id, segs) in loops(region) {
            let n = segs.len();
            t.count(Cap::InputPieces, n)?;
            t.work(n)?;
            if n < 3 {
                return Err(HatchError::Boundary { at: seg_ref(id, 0) });
            }
            let mut points = Vec::with_capacity(n);
            for (i, s) in segs.iter().enumerate() {
                let Segment::Line { start, end } = *s else {
                    return Err(HatchError::Boundary { at: seg_ref(id, i) });
                };
                if !(in_range(start) && in_range(end)) {
                    return Err(HatchError::OutOfRange { at: seg_ref(id, i) });
                }
                points.push(start);
            }
            out.push(points);
        }
        Ok(Self::Polygon(out))
    }

    fn circular(region: &Region, t: &mut Tally<'_>) -> Result<Self> {
        t.work(1)?;
        for (id, segs) in loops(region) {
            t.count(Cap::InputPieces, segs.len())?;
            t.work(segs.len())?;
            if let LoopId::Hole(h @ 1..) = id {
                return Err(HatchError::Boundary {
                    at: seg_ref(LoopId::Hole(h), 0),
                });
            }
        }
        let outer = Circle::new(LoopId::Outer, region.outer().segments(), t)?;
        let inner = match region.holes().first() {
            Some(h) => Some(Circle::new(LoopId::Hole(0), h.segments(), t)?),
            None => None,
        };
        if let Some(inner) = inner {
            t.work(1)?;
            if inner.centre != outer.centre {
                return Err(HatchError::EccentricHole);
            }
            // The region proves the hole inside; a radius not below the outer one cannot
            // occur here.
            if inner.radius >= outer.radius {
                return Err(UNCERTAIN);
            }
        }
        Ok(Self::Circular { outer, inner })
    }

    /// An enclosure of the boundary's whole normal range.
    pub(crate) fn normal_bounds(&self, frame: &Frame, t: &mut Tally<'_>) -> Result<(f64, f64)> {
        match self {
            Self::Polygon(loops) => {
                let mut lo = f64::INFINITY;
                let mut hi = f64::NEG_INFINITY;
                for &p in loops.iter().flatten() {
                    t.work(1)?;
                    let (_, h) = frame.project(p)?;
                    lo = lo.min(h.lo);
                    hi = hi.max(h.hi);
                }
                let b = Bound::new(lo, hi)?;
                Ok((b.lo, b.hi))
            }
            Self::Circular { outer, .. } => {
                t.work(1)?;
                let (_, height) = frame.project(outer.centre)?;
                t.work(1)?;
                let radius = square_root(outer.scaled_radius_squared(frame)?, t)?;
                t.work(1)?;
                Ok((height.sub(radius)?.lo, height.add(radius)?.hi))
            }
        }
    }

    /// The member at the exact normal offset `offset`, classified through its enclosure.
    pub(crate) fn clip(&self, frame: &Frame, offset: Param, t: &mut Tally<'_>) -> Result<Clipped> {
        t.work(1)?;
        self.clip_bound(frame, Bound::parameter(offset)?, t)
    }

    #[cfg(test)]
    pub(crate) fn clip_at(&self, frame: &Frame, offset: f64, t: &mut Tally<'_>) -> Result<Clipped> {
        self.clip_bound(frame, Bound::point(offset)?, t)
    }

    fn clip_bound(&self, frame: &Frame, offset: Bound, t: &mut Tally<'_>) -> Result<Clipped> {
        let mut events = Vec::new();
        match self {
            Self::Polygon(loops) => polygon_events(loops, frame, offset, &mut events, t)?,
            Self::Circular { outer, inner } => {
                t.work(1)?;
                outer.events(frame, offset, 0, &mut events, t)?;
                if let Some(inner) = inner {
                    inner.events(frame, offset, 1, &mut events, t)?;
                }
            }
        }
        sweep(events, t)
    }
}

#[derive(Clone, Copy)]
struct Projected {
    point: Point2,
    t: Bound,
    h: Bound,
    sign: i8,
    key: usize,
}

fn polygon_events(
    loops: &[Vec<Point2>],
    frame: &Frame,
    offset: Bound,
    events: &mut Vec<Event>,
    t: &mut Tally<'_>,
) -> Result<()> {
    let mut base = 0usize;
    for points in loops {
        let mut projected = Vec::with_capacity(points.len());
        for (i, &p) in points.iter().enumerate() {
            t.work(1)?;
            let (along, height) = frame.project(p)?;
            let h = height.sub(offset)?;
            let sign = h.sign()?;
            let key = base.checked_add(i).ok_or(UNCERTAIN)?;
            if sign == 0 {
                event(
                    events,
                    Event::contact(along, Key::Vertex(key), 0, Site::Point(p)),
                    t,
                )?;
            }
            projected.push(Projected {
                point: p,
                t: along,
                h,
                sign,
                key,
            });
        }
        let n = projected.len();
        for (i, &a) in projected.iter().enumerate() {
            t.work(1)?;
            let b = *projected.get((i + 1) % n).ok_or(UNCERTAIN)?;
            if a.sign == 0 && b.sign == 0 {
                // An edge along the line: a boundary run from the nearer end to the farther.
                let (first, last) = if a.t.hi < b.t.lo {
                    (a, b)
                } else if b.t.hi < a.t.lo {
                    (b, a)
                } else {
                    return Err(UNCERTAIN);
                };
                event(
                    events,
                    Event::contact(first.t, Key::Vertex(first.key), 1, Site::Point(first.point)),
                    t,
                )?;
                event(
                    events,
                    Event::contact(last.t, Key::Vertex(last.key), -1, Site::Point(last.point)),
                    t,
                )?;
            } else if (a.sign > 0) != (b.sign > 0) {
                let (at, key, site) = if a.sign == 0 {
                    (a.t, Key::Vertex(a.key), Site::Point(a.point))
                } else if b.sign == 0 {
                    (b.t, Key::Vertex(b.key), Site::Point(b.point))
                } else {
                    let fraction = a.h.neg().div(b.h.sub(a.h)?)?;
                    let (below, above) = if a.sign < 0 {
                        (a.point, b.point)
                    } else {
                        (b.point, a.point)
                    };
                    (
                        a.t.add(b.t.sub(a.t)?.mul(fraction)?)?,
                        Key::Edge(a.key),
                        Site::Crossing { below, above },
                    )
                };
                event(
                    events,
                    Event {
                        at,
                        key,
                        toggle: true,
                        boundary: 0,
                        site,
                    },
                    t,
                )?;
            }
        }
        base = base.checked_add(points.len()).ok_or(UNCERTAIN)?;
    }
    Ok(())
}

impl Circle {
    fn new(id: LoopId, segs: &[Segment], t: &mut Tally<'_>) -> Result<Self> {
        t.work(1)?;
        let [Segment::Circle { centre, radius, .. }] = *segs else {
            return Err(HatchError::Boundary { at: seg_ref(id, 0) });
        };
        let r = Bound::point(radius)?;
        for c in [centre.x, centre.y] {
            t.work(1)?;
            let c = Bound::point(c)?;
            if c.sub(r)?.lo < -MAX_LENGTH || c.add(r)?.hi > MAX_LENGTH {
                return Err(HatchError::OutOfRange { at: seg_ref(id, 0) });
            }
        }
        Ok(Self { centre, radius })
    }

    /// `radius^2 / (u . u)`: the represented tangent need not be of unit length, and in its
    /// frame the circle is `(t - tc)^2 + (h - hc)^2` equal to this.
    fn scaled_radius_squared(self, frame: &Frame) -> Result<Bound> {
        product(self.radius, self.radius)?.div(frame.norm_squared)
    }

    fn events(
        self,
        frame: &Frame,
        offset: Bound,
        boundary: usize,
        events: &mut Vec<Event>,
        t: &mut Tally<'_>,
    ) -> Result<()> {
        t.work(1)?;
        let (centre, height) = frame.project(self.centre)?;
        t.work(1)?;
        let distance = offset.sub(height)?;
        let discriminant = self
            .scaled_radius_squared(frame)?
            .sub(distance.mul(distance)?)?;
        // A miss or a tangent is charged too; a discriminant straddling zero is undecided.
        t.work(1)?;
        match discriminant.sign()? {
            -1 => Ok(()),
            0 => event(
                events,
                Event::contact(centre, Key::Circle(boundary, 0), 0, Site::Enclosed),
                t,
            ),
            _ => {
                let reach = square_root(discriminant, t)?;
                t.work(2)?;
                let left = centre.sub(reach)?;
                let right = centre.add(reach)?;
                event(
                    events,
                    Event {
                        at: left,
                        key: Key::Circle(boundary, 0),
                        toggle: true,
                        boundary: 0,
                        site: Site::Enclosed,
                    },
                    t,
                )?;
                event(
                    events,
                    Event {
                        at: right,
                        key: Key::Circle(boundary, 1),
                        toggle: true,
                        boundary: 0,
                        site: Site::Enclosed,
                    },
                    t,
                )
            }
        }
    }
}

fn square_root(value: Bound, t: &mut Tally<'_>) -> Result<Bound> {
    t.work(1)?;
    if value.lo < 0.0 {
        return Err(UNCERTAIN);
    }
    Bound::new(root_end(value.lo, false, t)?, root_end(value.hi, true, t)?)
}

/// A root end whose square is proved on the right side of `value`, from `sqrt` and at most
/// three steps of one ulp.
fn root_end(value: f64, upper: bool, t: &mut Tally<'_>) -> Result<f64> {
    t.work(1)?;
    let mut root = value.sqrt();
    for _ in 0..4 {
        t.work(1)?;
        if !root.is_finite() || root < 0.0 {
            return Err(UNCERTAIN);
        }
        let squared = product(root, root)?;
        if (upper && squared.lo >= value) || (!upper && squared.hi <= value) {
            return Ok(root);
        }
        root = if upper {
            root.next_up()
        } else {
            root.next_down()
        };
    }
    Err(UNCERTAIN)
}

/// A family's frame: its origin and its unit tangent as represented.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Frame {
    origin: Point2,
    tangent: [f64; 2],
    norm_squared: Bound,
}

impl Frame {
    /// The frame through `origin` along `tangent` (any finite nonzero length), normalised
    /// once.
    pub(crate) fn new(origin: Point2, tangent: [f64; 2]) -> Result<Self> {
        let [c, s] = tangent;
        if !(c.is_finite() && s.is_finite()) {
            return Err(UNCERTAIN);
        }
        let scale = c.abs().max(s.abs());
        if !(scale.is_finite() && scale > 0.0) {
            return Err(UNCERTAIN);
        }
        // Scale before the length so neither subnormal nor large directions overflow; refuse
        // if normalising erases a nonzero component.
        let (x, y) = (c / scale, s / scale);
        let length = fmath::hypot(x, y);
        let (ux, uy) = (x / length, y / length);
        if !(ux.is_finite() && uy.is_finite()) || (c != 0.0 && ux == 0.0) || (s != 0.0 && uy == 0.0)
        {
            return Err(UNCERTAIN);
        }
        let norm_squared = product(ux, ux)?.add(product(uy, uy)?)?;
        if norm_squared.sign()? != 1 {
            return Err(UNCERTAIN);
        }
        Ok(Self {
            origin,
            tangent: [ux, uy],
            norm_squared,
        })
    }

    pub(crate) const fn tangent(&self) -> [f64; 2] {
        self.tangent
    }

    #[cfg(test)]
    pub(crate) const fn normal(&self) -> [f64; 2] {
        [-self.tangent[1], self.tangent[0]]
    }

    /// The rounded point at `offset` across and `t` along; not a certificate.
    pub(crate) fn point(&self, offset: f64, t: f64) -> Result<Point2> {
        if !offset.is_finite() || !t.is_finite() {
            return Err(UNCERTAIN);
        }
        let [ux, uy] = self.tangent;
        let (nx, ny) = (-uy, ux);
        let p = Point2::new(
            self.origin.x + nx * offset + ux * t,
            self.origin.y + ny * offset + uy * t,
        );
        if !(p.x.is_finite() && p.y.is_finite() && in_range(p)) {
            return Err(HatchError::OutputRange);
        }
        Ok(p)
    }

    /// Enclosures of `p`'s coordinates along and across the frame.
    fn project(&self, p: Point2) -> Result<(Bound, Bound)> {
        let x = difference(p.x, self.origin.x)?;
        let y = difference(p.y, self.origin.y)?;
        let [ux, uy] = self.tangent;
        let along = x
            .mul(Bound::point(ux)?)?
            .add(y.mul(Bound::point(uy)?)?)?
            .div(self.norm_squared)?;
        let across = x
            .mul(Bound::point(-uy)?)?
            .add(y.mul(Bound::point(ux)?)?)?
            .div(self.norm_squared)?;
        Ok((along, across))
    }
}

/// A rounded interior span of a member.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Span {
    pub(crate) start: f64,
    pub(crate) end: f64,
}

/// A member's interior spans in order, each with the enclosures of its two contacts.
#[derive(Debug)]
pub(crate) struct Clipped {
    spans: Vec<Span>,
    ends: Vec<(Bound, Bound)>,
}

impl Clipped {
    pub(crate) fn spans(&self) -> &[Span] {
        &self.spans
    }

    fn span_ends(&self, i: usize, t: &mut Tally<'_>) -> Result<(Bound, Bound)> {
        let &(start, end) = self.ends.get(i).ok_or(UNCERTAIN)?;
        t.work(3)?;
        if start.hi < end.lo {
            Ok((start, end))
        } else {
            Err(UNCERTAIN)
        }
    }

    /// Whether `t` is proved strictly inside a span; on a contact enclosure, `false` when
    /// the contact is exact, else undecided.
    #[cfg(test)]
    pub(crate) fn contains_strict(&self, at: f64, t: &mut Tally<'_>) -> Result<bool> {
        t.work(1)?;
        if !at.is_finite() {
            return Err(UNCERTAIN);
        }
        for &(start, end) in &self.ends {
            t.work(1)?;
            if at > start.hi && at < end.lo {
                return Ok(true);
            }
            for contact in [start, end] {
                if at >= contact.lo && at <= contact.hi {
                    if contact.lo == contact.hi {
                        return Ok(false);
                    }
                    return Err(UNCERTAIN);
                }
            }
        }
        Ok(false)
    }

    /// The cycle search window, from the contacts' enclosures, not the rounded span.
    pub(crate) fn window(&self, i: usize, t: &mut Tally<'_>) -> Result<(f64, f64)> {
        t.work(1)?;
        let (start, end) = self.span_ends(i, t)?;
        Ok((start.lo, end.hi))
    }

    /// The dot at exact parameter `at`, when it is proved strictly inside span `i`; `None`
    /// when proved outside or on its contacts.
    pub(crate) fn dot(&self, i: usize, at: Param, t: &mut Tally<'_>) -> Result<Option<f64>> {
        t.work(1)?;
        let b = Bound::parameter(at)?;
        let (start, end) = self.span_ends(i, t)?;
        t.work(2)?;
        if b.lo > start.hi && b.hi < end.lo {
            return Ok(Some(at.nearest()));
        }
        t.work(2)?;
        if b.hi <= start.lo || b.lo >= end.hi {
            Ok(None)
        } else {
            Err(UNCERTAIN)
        }
    }

    /// The exact positive dash `[a, b]` clipped to span `i`: each end the dash's own or the
    /// span's, decided by enclosure, never by the rounded values.
    pub(crate) fn dash(
        &self,
        i: usize,
        a: Param,
        b: Param,
        t: &mut Tally<'_>,
    ) -> Result<Option<Span>> {
        t.work(1)?;
        let ab = Bound::parameter(a)?;
        let bb = Bound::parameter(b)?;
        t.work(1)?;
        if ab.hi >= bb.lo {
            return Err(UNCERTAIN);
        }
        let (start, end) = self.span_ends(i, t)?;
        t.work(1)?;
        if bb.hi <= start.lo {
            return Ok(None);
        }
        t.work(1)?;
        if ab.lo >= end.hi {
            return Ok(None);
        }
        let span = *self.spans.get(i).ok_or(UNCERTAIN)?;
        t.work(1)?;
        let (left, from) = if ab.hi <= start.lo {
            (start, span.start)
        } else {
            t.work(1)?;
            if ab.lo >= start.hi {
                (ab, a.nearest())
            } else {
                return Err(UNCERTAIN);
            }
        };
        t.work(1)?;
        let (right, to) = if end.hi <= bb.lo {
            (end, span.end)
        } else {
            t.work(1)?;
            if bb.hi <= end.lo {
                (bb, b.nearest())
            } else {
                return Err(UNCERTAIN);
            }
        };
        t.work(1)?;
        if left.hi >= right.lo {
            t.work(1)?;
            if left.lo == left.hi && right.lo == right.hi && left.lo == right.lo {
                return Ok(None);
            }
            return Err(UNCERTAIN);
        }
        t.work(1)?;
        if !from.is_finite() || !to.is_finite() || from >= to {
            return Err(UNCERTAIN);
        }
        Ok(Some(Span {
            start: from,
            end: to,
        }))
    }
}

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Key {
    Vertex(usize),
    Edge(usize),
    Circle(usize, u8),
}

/// Where a contact of the boundary with the line lies, in the region's own represented
/// coordinates (the pin's `Site`). The line itself is not needed: each site is certified to
/// touch or cross it.
#[derive(Clone, Copy)]
enum Site {
    /// A boundary vertex on the line.
    Point(Point2),
    /// An edge crossing the line strictly, `below` on the negative normal side and `above`
    /// on the positive one.
    Crossing { below: Point2, above: Point2 },
    /// A contact that only its enclosure orders (a circle's).
    Enclosed,
}

#[derive(Clone, Copy)]
struct Event {
    at: Bound,
    key: Key,
    toggle: bool,
    boundary: i32,
    site: Site,
}

impl Event {
    const fn contact(at: Bound, key: Key, boundary: i32, site: Site) -> Self {
        Self {
            at,
            key,
            toggle: false,
            boundary,
            site,
        }
    }
}

/// The side of the directed line `below -> above` that a site's contact lies on: `1` left,
/// `-1` right, `0` on it. A crossing lies strictly inside its edge, so it shares the side of
/// an endpoint off that line; endpoints on opposite strict sides would mean two boundary
/// edges cross, which a [`Region`] excludes, so that is undecided.
fn side_of(site: Site, below: Point2, above: Point2) -> Result<i8> {
    let orient = |p: Point2| match orient2d(below, above, p) {
        Ordering::Greater => 1_i8,
        Ordering::Less => -1,
        Ordering::Equal => 0,
    };
    match site {
        Site::Point(p) => Ok(orient(p)),
        Site::Crossing { below: c, above: d } => {
            let (sc, sd) = (orient(c), orient(d));
            if sc == 0 || sc == sd {
                Ok(sd)
            } else if sd == 0 {
                Ok(sc)
            } else {
                Err(UNCERTAIN)
            }
        }
        Site::Enclosed => Err(UNCERTAIN),
    }
}

/// Whether `a`'s contact strictly precedes `b`'s along the frame tangent, decided from the
/// input coordinates alone: in the frame's right-handed (t, h) coordinates a contact on the
/// line left of an upward crossing edge comes before that crossing.
fn exactly_before(a: Event, b: Event) -> Result<bool> {
    let side = match (a.site, b.site) {
        (_, Site::Crossing { below, above }) => side_of(a.site, below, above)?,
        (Site::Crossing { below, above }, _) => -side_of(b.site, below, above)?,
        _ => return Err(UNCERTAIN),
    };
    match side {
        1 => Ok(true),
        -1 => Ok(false),
        // Another contact exactly at a crossing makes the boundary non-simple.
        _ => Err(UNCERTAIN),
    }
}

/// One key's repeated events coincide; disjoint enclosures order themselves; overlapping
/// ones are ordered by the exact predicate or refused (the pin's `precedes`, #23528).
fn precedes(a: Event, b: Event) -> Result<bool> {
    if a.key == b.key {
        Ok(false)
    } else if a.at.hi < b.at.lo {
        Ok(true)
    } else if b.at.hi < a.at.lo {
        Ok(false)
    } else {
        exactly_before(a, b)
    }
}

fn event(events: &mut Vec<Event>, e: Event, t: &mut Tally<'_>) -> Result<()> {
    t.count(Cap::Events, 1)?;
    t.work(1)?;
    events.push(e);
    Ok(())
}

/// Insertion sort by [`precedes`], charging every comparison.
fn sort(events: &mut [Event], t: &mut Tally<'_>) -> Result<()> {
    for i in 1..events.len() {
        let current = *events.get(i).ok_or(UNCERTAIN)?;
        let mut j = i;
        while j > 0 {
            t.work(1)?;
            let previous = *events.get(j - 1).ok_or(UNCERTAIN)?;
            if !precedes(current, previous)? {
                break;
            }
            *events.get_mut(j).ok_or(UNCERTAIN)? = previous;
            j -= 1;
        }
        *events.get_mut(j).ok_or(UNCERTAIN)? = current;
    }
    Ok(())
}

fn sweep(mut events: Vec<Event>, t: &mut Tally<'_>) -> Result<Clipped> {
    sort(&mut events, t)?;
    let mut spans = Vec::new();
    let mut ends = Vec::new();
    let mut events = events.into_iter().peekable();
    let mut previous: Option<Bound> = None;
    let mut parity = false;
    let mut boundary = 0i32;
    while let Some(first) = events.next() {
        t.work(1)?;
        if let Some(start) = previous {
            // `sort` ordered every adjacent pair; ink between two contacts also needs
            // enclosures that certify a positive length.
            if parity && boundary == 0 {
                if start.hi >= first.at.lo {
                    return Err(UNCERTAIN);
                }
                spans.push(Span {
                    start: start.middle()?,
                    end: first.at.middle()?,
                });
                ends.push((start, first.at));
            }
        }
        parity ^= first.toggle;
        boundary = boundary.checked_add(first.boundary).ok_or(UNCERTAIN)?;
        while events.peek().is_some_and(|next| next.key == first.key) {
            t.work(1)?;
            let next = events.next().ok_or(UNCERTAIN)?;
            if next.at != first.at {
                return Err(UNCERTAIN);
            }
            parity ^= next.toggle;
            boundary = boundary.checked_add(next.boundary).ok_or(UNCERTAIN)?;
        }
        if boundary < 0 {
            return Err(UNCERTAIN);
        }
        previous = Some(first.at);
    }
    if parity || boundary != 0 {
        return Err(UNCERTAIN);
    }
    Ok(Clipped { spans, ends })
}
