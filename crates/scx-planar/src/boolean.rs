// Written for solidcorex. Apache-2.0.
//! [`boolean`]: the Boolean of two sets of regions, by the arrangement of their boundaries
//! (lifted from scx-boolean's coplanar-sheet Boolean, research 75 §7 BO17, so that any
//! layer above `scx-planar` can overlay two profiles).
//!
//! 1. **Atoms.** Every loop segment becomes pieces of a quarter turn or less (a line is one,
//!    an arc or a circle several), each with its exact conic form for [`crossings`].
//! 2. **Cuts.** Every pair of atoms whose boxes meet is crossed; each meet, and the two ends
//!    of each shared stretch, cuts both atoms. Points within the resolution of each other
//!    are one vertex, and an operand's own ends are the vertices they sit at.
//! 3. **Sides.** The pieces between cuts are grouped where two lie on one curve. Each group
//!    knows, for each operand, the regions on its left and on its right: from the operand's
//!    own loops (a region's loops run with its inside on the left), or, where only the other
//!    operand has it, the regions that contain it.
//! 4. **Select.** The operation picks the groups with the result on one side only, directed
//!    so it is on the left; every other group is interior or outside and dropped.
//! 5. **Loops and regions.** The kept pieces are traced into loops (at a vertex where
//!    several leave, the first met turning clockwise from the way back, ties broken by
//!    curvature), consecutive pieces on one line or circle joined where nothing else meets,
//!    and each outer loop takes the holes inside it as a [`Region`].
//!
//! Nothing the operands do not already say is decided by a tolerance but the resolution
//! (vertex clustering); a tangent direction tie at a vertex falls to curvature.

use core::f64::consts::{FRAC_PI_2, PI, TAU};
use std::collections::{BTreeMap, BTreeSet, HashMap};

use scx_algo::box_tree::BoxTree;
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::hash::FixedState;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;

use crate::profiles::{Origin, at, chords, exact_loop_on};
use crate::{CrossError, Curve2 as Conic, Place, PlanarError, Region, Segment, Which, crossings};

/// Both operands, in order.
const BOTH: [Which; 2] = [Which::A, Which::B];

/// A Boolean operation on two sets of regions.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum RegionOp {
    /// What either covers.
    Union,
    /// What the first covers and the second does not.
    Subtract,
    /// What both cover.
    Intersect,
}

/// Why [`boolean`] has no answer.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum RegionBooleanError {
    /// The certified crossings or a point test cannot settle a meet within the resolution
    /// (two circles tangent within it, say), or the result's loops are no region (a hole
    /// touching its outer loop at a point).
    Undecided,
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The stop was raised.
    Stopped,
    /// The kept pieces do not close into loops: a defect of the arrangement.
    Defect,
    /// An operand has an ellipse arc or a cubic, which the arrangement does not take.
    GeneralCurve,
    /// Two curves, a line and a circle or two circles, come as close as the resolution to
    /// within rounding: whether they touch (the gap is within the resolution) is not
    /// certified.
    TouchAtResolution,
    /// A traced loop touches itself, or a hole its outer loop, at a point (a disc tangent
    /// inside a square's side leaves the square less the disc pinched at the touch): the
    /// outline is decided, but a region holds no such loop.
    Pinched,
}

impl core::fmt::Display for RegionBooleanError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Undecided => f.write_str("a meet or a point test is undecided"),
            Self::Exhausted(e) => write!(f, "{e}"),
            Self::Stopped => f.write_str("stopped"),
            Self::Defect => f.write_str("the kept pieces do not close into loops"),
            Self::GeneralCurve => f.write_str("an operand has an ellipse arc or a cubic"),
            Self::TouchAtResolution => {
                f.write_str("two curves are the resolution apart: whether they touch is undecided")
            }
            Self::Pinched => f.write_str("a loop touches itself at a point, which no region holds"),
        }
    }
}

impl core::error::Error for RegionBooleanError {}

/// One region of a [`boolean`]'s answer.
#[derive(Debug, Clone)]
pub struct RegionPiece {
    /// The region.
    pub region: Region,
    /// For each operand (`[a, b]`), the indices of its regions on the left of some piece of
    /// this region's boundary: those it lies in, or is bounded by.
    pub left: [Vec<usize>; 2],
    /// `None` where the region is exact; [`CHORDED`] where an ellipse arc or a cubic of an
    /// operand was cut as chords and put back exact.
    pub basis: Option<Basis>,
}

/// The basis of a result whose operands had an ellipse arc or a cubic ([`boolean_chorded`]).
pub const CHORDED: Basis = Basis::Sampled {
    owed: Owed::ChordArrangement,
};

/// The Boolean `op` of the regions `a` and `b`, as regions.
///
/// Regions of one operand may share boundary stretches or overlap: an operand covers their
/// union. An empty answer is an empty list. The answer's order follows the boundaries'
/// order, so it is deterministic. Work is a budget unit per pair of atoms crossed, as
/// [`crossings`] counts it.
///
/// # Errors
///
/// - [`RegionBooleanError::Undecided`] where the certified crossings or a point test cannot
///   settle a meet within `res`, or where the result's loops are no region.
/// - [`RegionBooleanError::Exhausted`] and [`RegionBooleanError::Stopped`] from the
///   budget and the stop.
/// - [`RegionBooleanError::Defect`] where the kept pieces do not close.
/// - [`RegionBooleanError::GeneralCurve`] where an operand has an ellipse arc or a cubic
///   ([`boolean_chorded`] takes them).
pub fn boolean(
    a: &[&Region],
    b: &[&Region],
    op: RegionOp,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<RegionPiece>, RegionBooleanError> {
    arrange_boolean(a, b, op, res, budget, stop, false)
}

/// [`boolean`] for operands that may have ellipse arcs and cubics.
///
/// Each such curve is cut as chords (24 to a cubic, 96 to an ellipse's turn, as the pin's
/// `find_profiles` and `ellipse_polyline` draw them), the arrangement runs on the chords, and
/// each stretch of a result's loop that lies on chords of one curve is put back as the exact
/// curve between where it meets its neighbours (Newton on the exact curves). The regions are
/// then exact curves checked by [`Region::new`], but the chords decided which crossings there
/// are: a crossing between two samples of a curve is not seen. Such a result's
/// [`RegionPiece::basis`] is [`CHORDED`], owing [`Owed::ChordArrangement`]; operands with
/// only lines and arcs give the exact answer of [`boolean`], basis `None`.
///
/// # Errors
///
/// As [`boolean`] but for `GeneralCurve`; [`RegionBooleanError::Undecided`] also where a
/// chorded operand is no region.
pub fn boolean_chorded(
    a: &[&Region],
    b: &[&Region],
    op: RegionOp,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<RegionPiece>, RegionBooleanError> {
    arrange_boolean(a, b, op, res, budget, stop, true)
}

fn arrange_boolean(
    a: &[&Region],
    b: &[&Region],
    op: RegionOp,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
    chord: bool,
) -> Result<Vec<RegionPiece>, RegionBooleanError> {
    let general = a.iter().chain(b).any(|r| {
        core::iter::once(r.outer())
            .chain(r.holes())
            .any(|l| l.segments().iter().any(Segment::is_general))
    });
    if general && !chord {
        return Err(RegionBooleanError::GeneralCurve);
    }
    let mut origins: Vec<Origin> = Vec::new();
    let chorded: Option<[Vec<Region>; 2]> = if general {
        let mut piece = 0;
        let mut one = |rs: &[&Region]| -> Result<Vec<Region>, RegionBooleanError> {
            rs.iter()
                .map(|r| chorded_region(r, res, &mut piece, &mut origins))
                .collect()
        };
        let (ca, cb) = (one(a)?, one(b)?);
        Some([ca, cb])
    } else {
        None
    };
    let sides = match &chorded {
        Some([ca, cb]) => Pair {
            a: ca.iter().collect(),
            b: cb.iter().collect(),
        },
        None => Pair {
            a: a.to_vec(),
            b: b.to_vec(),
        },
    };
    let atoms = atoms(&sides);
    let cuts = cut(&atoms, res, Touches::Crossings, &|_, _| None, budget, stop)?;
    let arrangement = arrange(&atoms, &cuts, &sides, res)?;
    let kept = select(&arrangement, op);
    let loops = trace(&kept, Touches::Crossings, &|_, _| None)?;
    Ok(
        // A pinch here is a meet within the resolution the crossings found: undecided, as
        // before profiles learnt touches.
        regions(
            &loops,
            &single_exits(&kept),
            Unplaced::Refuse,
            Touches::Crossings,
            res,
            &|segs, _| {
                if origins.is_empty() {
                    segs.to_vec()
                } else {
                    exact_loop_on(segs, &origins, res.zone().mm())
                }
            },
        )
        .map_err(|e| match e {
            RegionBooleanError::Pinched => RegionBooleanError::Undecided,
            other => other,
        })?
        .into_iter()
        .map(|b| RegionPiece {
            region: b.region,
            left: [b.faces.a, b.faces.b],
            basis: general.then_some(CHORDED),
        })
        .collect(),
    )
}

/// `r` with each ellipse arc and cubic drawn as chords, each chord recorded in `origins`
/// under the piece number of its curve (`piece` counts curves over both operands).
fn chorded_region(
    r: &Region,
    res: Resolution,
    piece: &mut usize,
    origins: &mut Vec<Origin>,
) -> Result<Region, RegionBooleanError> {
    let mut flat = |segs: &[Segment]| -> Vec<Segment> {
        let mut out = Vec::with_capacity(segs.len());
        for seg in segs {
            if seg.is_general() {
                let n = chords(seg);
                let mut from = seg.start();
                for i in 1..=n {
                    let s1 = i as f64 / n as f64;
                    let to = at(seg, s1);
                    out.push(Segment::line(from, to));
                    origins.push(Origin::Chord {
                        piece: *piece,
                        seg: *seg,
                        s0: (i - 1) as f64 / n as f64,
                        s1,
                    });
                    from = to;
                }
                *piece += 1;
            } else {
                out.push(*seg);
            }
        }
        out
    };
    let outer = flat(r.outer().segments());
    let holes = r.holes().iter().map(|h| flat(h.segments())).collect();
    Region::new(outer, holes, res).map_err(|_| RegionBooleanError::Undecided)
}

/// Whether `a` and `b` share area: their [`boolean_chorded`] intersection at `res` is not empty.
/// Regions that only touch, along a stretch of boundary or at a point, share none. The
/// pin's `regions_overlap` (LP3-C), which walked chords of the boundaries against a band
/// of `eps`, answered here by the certified arrangement: no band, and no undecided answer
/// for regions thinner than it.
///
/// # Errors
///
/// As [`boolean`]: [`RegionBooleanError::Undecided`] where a meet is not settled within
/// `res`, and the budget's and the stop's. With an ellipse arc or a cubic in either the
/// answer is read off chords of it ([`CHORDED`], owing [`Owed::ChordArrangement`]), which
/// this `bool` does not report: a caller that needs the basis calls [`boolean_chorded`].
pub fn regions_overlap(
    a: &Region,
    b: &Region,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, RegionBooleanError> {
    boolean_chorded(&[a], &[b], RegionOp::Intersect, res, budget, stop).map(|v| !v.is_empty())
}

impl Atom {
    /// `seg` as atoms of operand `which`, tagged with `index`; none for an ellipse arc or a
    /// cubic, which [`boolean`] refuses.
    #[must_use]
    pub fn split(seg: Segment, which: Which, index: usize) -> Vec<Self> {
        let mut out = Vec::new();
        split(seg, which, index, &mut out);
        out
    }

    /// The operand the atom came from.
    #[must_use]
    pub const fn which(&self) -> Which {
        self.side
    }

    /// The index it was tagged with.
    #[must_use]
    pub const fn index(&self) -> usize {
        self.face
    }

    /// Its exact conic form.
    #[must_use]
    pub const fn conic(&self) -> &Conic {
        &self.conic
    }

    /// Its box.
    #[must_use]
    pub const fn bbox(&self) -> Bbox {
        self.bbox
    }

    /// Its two ends, in its direction.
    pub(crate) const fn ends(&self) -> (Point2, Point2) {
        (self.a, self.b)
    }

    /// The side of its carrier `q` is on, as a distance: from its line (positive on the
    /// left; the distance from its start where it has no length), or from its circle less
    /// the radius (positive outside). The pin's `side_of` (sketch `profiles.rs`).
    pub(crate) fn side_of(&self, q: Point2) -> f64 {
        match self.geo {
            Geo::Line => {
                let (dx, dy) = (self.b.x - self.a.x, self.b.y - self.a.y);
                let len = (dx * dx + dy * dy).sqrt();
                if len > 0.0 {
                    (dx * (q.y - self.a.y) - dy * (q.x - self.a.x)) / len
                } else {
                    dist(q, self.a)
                }
            }
            Geo::Arc { c, r, .. } => dist(q, c) - r,
        }
    }

    /// The meet `at` of this atom and `q` moved onto both curves: the crossing nearest it,
    /// from the closed forms of two lines, a line and a circle, or two circles. A touch,
    /// which has no two roots, keeps `at`.
    #[must_use]
    pub fn polish(&self, q: &Self, at: Point2) -> Point2 {
        polish(self, q, at)
    }

    /// The meet `at` polished, then moved to an end of either atom where that end lies
    /// within `zone` of the other atom and so does the stretch between (its midpoint, to
    /// half of `zone`): at the resolution the two are one point, and the end is already a
    /// vertex. [`boolean`] places its meets so.
    #[must_use]
    pub fn settle(&self, q: &Self, at: Point2, zone: f64) -> Point2 {
        to_end(self, q, polish(self, q, at), zone)
    }

    /// The ends of either atom that lie within `zone` of the other, between its ends: where
    /// one curve ends on the other a rounding short of it, a place to cut both that the
    /// crossings need not find. [`boolean`] cuts at them too.
    #[must_use]
    pub fn ends_on(&self, q: &Self, zone: f64) -> Vec<Point2> {
        [(q, self.a), (q, self.b), (self, q.a), (self, q.b)]
            .into_iter()
            .filter(|&(atom, end)| lies_on(atom, end, zone))
            .map(|(_, end)| end)
            .collect()
    }
}

/// A value for each operand.
#[derive(Debug, Clone, Default)]
pub(crate) struct Pair<T> {
    pub(crate) a: T,
    pub(crate) b: T,
}

impl<T> Pair<T> {
    const fn get(&self, side: Which) -> &T {
        match side {
            Which::A => &self.a,
            Which::B => &self.b,
        }
    }

    const fn get_mut(&mut self, side: Which) -> &mut T {
        match side {
            Which::A => &mut self.a,
            Which::B => &mut self.b,
        }
    }
}

/// Adds the faces of `from` not yet in `into`.
pub(crate) fn merge_faces(into: &mut Pair<Vec<usize>>, from: &Pair<Vec<usize>>) {
    for side in BOTH {
        for &f in from.get(side) {
            let list = into.get_mut(side);
            if !list.contains(&f) {
                list.push(f);
            }
        }
    }
}

#[derive(Debug, Clone, Copy)]
pub(crate) enum Geo {
    Line,
    Arc { c: Point2, r: f64, ccw: bool },
}

/// A box by its corners.
#[derive(Debug, Clone, Copy)]
pub struct Bbox {
    /// The least corner.
    pub lo: Point2,
    /// The greatest corner.
    pub hi: Point2,
}

impl Bbox {
    fn of(points: &[Point2]) -> Self {
        let fold = |f: fn(f64, f64) -> f64, get: fn(&Point2) -> f64| {
            points.iter().map(get).reduce(f).unwrap_or(0.0)
        };
        Self {
            lo: Point2::new(fold(f64::min, |p| p.x), fold(f64::min, |p| p.y)),
            hi: Point2::new(fold(f64::max, |p| p.x), fold(f64::max, |p| p.y)),
        }
    }

    /// The least box holding both.
    pub(crate) fn join(&self, o: &Self) -> Self {
        Self {
            lo: Point2::new(self.lo.x.min(o.lo.x), self.lo.y.min(o.lo.y)),
            hi: Point2::new(self.hi.x.max(o.hi.x), self.hi.y.max(o.hi.y)),
        }
    }

    /// Whether `p` is more than `pad` outside the box along either axis.
    pub(crate) fn misses(&self, p: Point2, pad: f64) -> bool {
        p.x < self.lo.x - pad
            || p.x > self.hi.x + pad
            || p.y < self.lo.y - pad
            || p.y > self.hi.y + pad
    }

    /// Whether the boxes are more than `pad` apart along either axis.
    #[must_use]
    pub fn apart(&self, o: &Self, pad: f64) -> bool {
        self.lo.x > o.hi.x + pad
            || o.lo.x > self.hi.x + pad
            || self.lo.y > o.hi.y + pad
            || o.lo.y > self.hi.y + pad
    }
}

/// A piece of a quarter turn or less of one operand's loop segment, with its exact conic
/// form for [`crossings`] and its box: what the arrangement cuts and groups.
#[derive(Debug, Clone)]
pub struct Atom {
    side: Which,
    face: usize,
    geo: Geo,
    a: Point2,
    b: Point2,
    conic: Conic,
    bbox: Bbox,
}

pub(crate) fn dist(p: Point2, q: Point2) -> f64 {
    let (dx, dy) = (p.x - q.x, p.y - q.y);
    (dx * dx + dy * dy).sqrt()
}

fn angle(c: Point2, p: Point2) -> f64 {
    fmath::atan2(p.y - c.y, p.x - c.x)
}

/// The counter-clockwise turn from `a` to `b` about `c`, in `(0, 2 pi]`.
pub(crate) fn turn(c: Point2, a: Point2, b: Point2) -> f64 {
    let t = (angle(c, b) - angle(c, a)).rem_euclid(TAU);
    if t <= 0.0 { TAU } else { t }
}

fn on(c: Point2, r: f64, ang: f64) -> Point2 {
    Point2::new(c.x + r * fmath::cos(ang), c.y + r * fmath::sin(ang))
}

pub(crate) fn atoms(sides: &Pair<Vec<&Region>>) -> Vec<Atom> {
    let mut out = Vec::new();
    for side in BOTH {
        for (face, p) in sides.get(side).iter().enumerate() {
            let loops = core::iter::once(p.outer()).chain(p.holes());
            for l in loops {
                for s in l.segments() {
                    split(*s, side, face, &mut out);
                }
            }
        }
    }
    out
}

fn split(seg: Segment, side: Which, face: usize, out: &mut Vec<Atom>) {
    let piece = |geo: Geo, a: Point2, b: Point2, sweep: f64| {
        let (conic, bbox) = match geo {
            Geo::Line => (Conic::Line { start: a, end: b }, Bbox::of(&[a, b])),
            Geo::Arc { c, r, ccw } => {
                let (lo, hi) = if ccw { (a, b) } else { (b, a) };
                let h = 0.5 * sweep;
                let m = angle(c, lo) + h;
                let w = fmath::cos(h);
                let apex = on(c, r / w, m);
                (
                    Conic::Conic {
                        start: lo,
                        apex,
                        end: hi,
                        weight: w,
                    },
                    Bbox::of(&[lo, apex, hi]),
                )
            }
        };
        Atom {
            side,
            face,
            geo,
            a,
            b,
            conic,
            bbox,
        }
    };
    match seg {
        Segment::Line { start, end } => out.push(piece(Geo::Line, start, end, 0.0)),
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let ccw = sense == Sense::Forward;
            let r = 0.5 * (dist(centre, start) + dist(centre, end));
            let total = if ccw {
                turn(centre, start, end)
            } else {
                turn(centre, end, start)
            };
            let n = ((total / FRAC_PI_2) - 1e-9).ceil().max(1.0) as usize;
            let a0 = angle(centre, start);
            let dir = if ccw { 1.0 } else { -1.0 };
            let at = |k: usize| {
                if k == 0 {
                    start
                } else if k == n {
                    end
                } else {
                    on(centre, r, a0 + dir * total * k as f64 / n as f64)
                }
            };
            for k in 0..n {
                let geo = Geo::Arc { c: centre, r, ccw };
                out.push(piece(geo, at(k), at(k + 1), total / n as f64));
            }
        }
        Segment::Circle {
            centre,
            radius,
            sense,
        } => {
            let d = if sense == Sense::Forward { 1.0 } else { -1.0 };
            let q = [
                Point2::new(centre.x + radius, centre.y),
                Point2::new(centre.x, centre.y + d * radius),
                Point2::new(centre.x - radius, centre.y),
                Point2::new(centre.x, centre.y - d * radius),
            ];
            let geo = Geo::Arc {
                c: centre,
                r: radius,
                ccw: sense == Sense::Forward,
            };
            for (from, to) in q.iter().zip(q.iter().cycle().skip(1)) {
                out.push(piece(geo, *from, *to, FRAC_PI_2));
            }
        }
        // No atoms: [`boolean`] refuses an operand with one (`GeneralCurve`).
        Segment::Ellipse { .. } | Segment::Cubic { .. } => {}
    }
}

// ---------------------------------------------------------------------------------------
// Cuts.

/// Where each atom is cut, by atom: the points, from meets and shared stretches.
pub(crate) struct Cuts {
    pub(crate) at: BTreeMap<usize, Vec<Point2>>,
    /// The ends where a crossing was dropped or merged as sampling's (the `touch_at` test
    /// of [`cut`]): a chord there leaves along the curve it stands for, not along itself.
    pub(crate) touched: Vec<Point2>,
}

/// A conic's point at `t` (rational Bezier).
/// The point of a line or a rational quadratic at `t` in `[0, 1]`; the start for any other
/// curve.
#[must_use]
pub fn point_on(c: &Conic, t: f64) -> Point2 {
    match *c {
        Conic::Line { start, end } => Point2::new(
            start.x + (end.x - start.x) * t,
            start.y + (end.y - start.y) * t,
        ),
        Conic::Conic {
            start,
            apex,
            end,
            weight,
        } => {
            let (b0, b1, b2) = ((1.0 - t) * (1.0 - t), 2.0 * t * (1.0 - t) * weight, t * t);
            let w = b0 + b1 + b2;
            Point2::new(
                (b0 * start.x + b1 * apex.x + b2 * end.x) / w,
                (b0 * start.y + b1 * apex.y + b2 * end.y) / w,
            )
        }
        _ => start_of(c),
    }
}

fn start_of(c: &Conic) -> Point2 {
    match c {
        Conic::Line { start, .. } | Conic::Conic { start, .. } => *start,
        _ => Point2::new(0.0, 0.0),
    }
}

/// The meet `at` of two atoms moved onto both curves: the crossing nearest it, from the
/// closed forms of two lines, a line and a circle, or two circles. A touch, which has no
/// two roots, keeps the point the certified isolation gave.
fn polish(p: &Atom, q: &Atom, at: Point2) -> Point2 {
    let roots: Vec<Point2> = match (p.geo, q.geo) {
        (Geo::Line, Geo::Line) => {
            let (d, e) = (
                (p.b.x - p.a.x, p.b.y - p.a.y),
                (q.b.x - q.a.x, q.b.y - q.a.y),
            );
            let den = d.0 * e.1 - d.1 * e.0;
            if den == 0.0 {
                Vec::new()
            } else {
                let t = ((q.a.x - p.a.x) * e.1 - (q.a.y - p.a.y) * e.0) / den;
                vec![Point2::new(p.a.x + t * d.0, p.a.y + t * d.1)]
            }
        }
        (Geo::Line, Geo::Arc { c, r, .. }) => line_circle(p, c, r),
        (Geo::Arc { c, r, .. }, Geo::Line) => line_circle(q, c, r),
        (Geo::Arc { c: c1, r: r1, .. }, Geo::Arc { c: c2, r: r2, .. }) => {
            let (dx, dy) = (c2.x - c1.x, c2.y - c1.y);
            let d = (dx * dx + dy * dy).sqrt();
            let along = (d * d + r1 * r1 - r2 * r2) / (2.0 * d);
            let h2 = r1 * r1 - along * along;
            if d == 0.0 || h2 < 0.0 {
                Vec::new()
            } else {
                let h = h2.sqrt();
                let (ux, uy) = (dx / d, dy / d);
                let m = (c1.x + along * ux, c1.y + along * uy);
                vec![
                    Point2::new(m.0 - h * uy, m.1 + h * ux),
                    Point2::new(m.0 + h * uy, m.1 - h * ux),
                ]
            }
        }
    };
    roots
        .into_iter()
        .filter(|r| dist(*r, at) <= 1e-3)
        .min_by(|u, v| dist(*u, at).total_cmp(&dist(*v, at)))
        .unwrap_or(at)
}

/// Whether `e` lies within `zone` of atom `a`, between its ends. An atom's end there is a
/// vertex of the other: a curve that crosses a line a rounding before ending on it (an arc
/// tangent to it, `sqrt(2 r e)` away for an offset `e`) meets it at a point `2e-7` from its
/// end, and the stretch between is within the resolution of both. Cut at the end too, the
/// two atoms share that stretch as one piece, as a coincident one, rather than leave each
/// a sliver whose midpoint tests on the other.
fn lies_on(a: &Atom, e: Point2, zone: f64) -> bool {
    match a.geo {
        Geo::Line => {
            let t = param(a, e);
            let foot = Point2::new(a.a.x + t * (a.b.x - a.a.x), a.a.y + t * (a.b.y - a.a.y));
            (0.0..=1.0).contains(&t) && dist(foot, e) <= zone
        }
        Geo::Arc { c, r, .. } => (dist(c, e) - r).abs() <= zone && param(a, e) <= param(a, a.b),
    }
}

/// A meet moved to an end of either atom when the stretch between lies within the
/// resolution of the other atom: the end on it, and the stretch's midpoint within half of
/// `zone` (so a stretch of a line or an arc, its offset from the other near quadratic in
/// it, stays within `zone`). The two cuts are one point at the resolution, though further
/// apart than it; cut at both, they bound a hairline piece shared by the two atoms.
fn to_end(p: &Atom, q: &Atom, pt: Point2, zone: f64) -> Point2 {
    [(p, q, p.a), (p, q, p.b), (q, p, q.a), (q, p, q.b)]
        .into_iter()
        .filter(|&(own, other, e)| {
            lies_on(other, e, zone) && lies_on(other, mid(own.geo, pt, e), 0.5 * zone)
        })
        .map(|(_, _, e)| e)
        .min_by(|u, v| dist(*u, pt).total_cmp(&dist(*v, pt)))
        .unwrap_or(pt)
}

/// Where the line of atom `l` meets the circle about `c` of radius `r`.
fn line_circle(l: &Atom, c: Point2, r: f64) -> Vec<Point2> {
    let (dx, dy) = (l.b.x - l.a.x, l.b.y - l.a.y);
    let len2 = dx * dx + dy * dy;
    let t0 = ((c.x - l.a.x) * dx + (c.y - l.a.y) * dy) / len2;
    let foot = Point2::new(l.a.x + t0 * dx, l.a.y + t0 * dy);
    let off = dist(foot, c);
    let h2 = r * r - off * off;
    if h2 < 0.0 {
        return Vec::new();
    }
    let s = (h2 / len2).sqrt();
    vec![
        Point2::new(foot.x - s * dx, foot.y - s * dy),
        Point2::new(foot.x + s * dx, foot.y + s * dy),
    ]
}

/// How [`cut`] meets two curves tangent within the resolution.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Touches {
    /// As the certified crossings give them: a touch whose two roots the arithmetic cannot
    /// separate is undecided, and one a rounding outside is no meet.
    Crossings,
    /// As one point of both curves where the gap between them is certified within the
    /// resolution ([`touch`]).
    Decided,
}

/// Whether two atoms, a line and an arc or two arcs, touch within `zone`: the sliver
/// between their carriers (a line and a circle, two circles) is certified no thicker than
/// `zone`, so their crossings, if any, are closer to that one point than the curves are
/// apart anywhere else nearby. Decided in closed form with outward-rounded intervals: the
/// distance from the circle's centre to the line less the radius, or the centres' distance
/// less the radii's sum or difference. `Ok(None)` where they do not touch (certified apart
/// by more than `zone`, a pair of lines, or circles about centres within `2 zone`, which the
/// crossings take as an overlap); `Ok(Some(point))` the touch, on the line (its foot from
/// the centre) or on the line of centres (between the two circles), so that the curves'
/// tangents there agree to rounding.
///
/// # Errors
///
/// [`RegionBooleanError::TouchAtResolution`] where the gap is `zone` to within rounding.
fn touch(p: &Atom, q: &Atom, zone: f64) -> Result<Option<Point2>, RegionBooleanError> {
    use scx_num::interval::Ivl;
    let iv = Ivl::from;
    let abs = |x: Ivl| Ivl::new(x.mig(), x.mag());
    // Some(true) within the zone, Some(false) beyond it, None not certified.
    let within = |g: Ivl| {
        let g = abs(g);
        if g.hi <= zone {
            Some(true)
        } else if g.lo > zone {
            Some(false)
        } else {
            None
        }
    };
    match (p.geo, q.geo) {
        (Geo::Line, Geo::Arc { c, r, .. }) | (Geo::Arc { c, r, .. }, Geo::Line) => {
            let l = if matches!(p.geo, Geo::Line) { p } else { q };
            let (dx, dy) = (iv(l.b.x) - iv(l.a.x), iv(l.b.y) - iv(l.a.y));
            let (wx, wy) = (iv(c.x) - iv(l.a.x), iv(c.y) - iv(l.a.y));
            let len = (dx * dx + dy * dy).sqrt();
            let off = abs(dx * wy - dy * wx) / len;
            match within(off - iv(r)) {
                None => Err(RegionBooleanError::TouchAtResolution),
                Some(false) => Ok(None),
                Some(true) => {
                    let t = param(l, c);
                    Ok(Some(Point2::new(
                        l.a.x + t * (l.b.x - l.a.x),
                        l.a.y + t * (l.b.y - l.a.y),
                    )))
                }
            }
        }
        (Geo::Arc { c: c1, r: r1, .. }, Geo::Arc { c: c2, r: r2, .. }) => {
            let (ex, ey) = (iv(c2.x) - iv(c1.x), iv(c2.y) - iv(c1.y));
            let d = (ex * ex + ey * ey).sqrt();
            if d.lo <= 2.0 * zone {
                return Ok(None);
            }
            let outside = within(d - (iv(r1) + iv(r2)));
            let inside = within(d - abs(iv(r1) - iv(r2)));
            let along = match (outside, inside) {
                (None, _) | (_, None) => return Err(RegionBooleanError::TouchAtResolution),
                (Some(false), Some(false)) => return Ok(None),
                // The far side of the small circle from the large one's centre.
                (_, Some(true)) => {
                    if r1 >= r2 {
                        (r1, r2)
                    } else {
                        (-r1, -r2)
                    }
                }
                (Some(true), Some(false)) => (r1, -r2),
            };
            let n = dist(c1, c2);
            let (ux, uy) = ((c2.x - c1.x) / n, (c2.y - c1.y) / n);
            let (a, b) = (
                Point2::new(c1.x + along.0 * ux, c1.y + along.0 * uy),
                Point2::new(c2.x + along.1 * ux, c2.y + along.1 * uy),
            );
            Ok(Some(Point2::new(0.5 * (a.x + b.x), 0.5 * (a.y + b.y))))
        }
        (Geo::Line, Geo::Line) => Ok(None),
    }
}

/// How near, in resolutions, a crossing must be to the end a sampled chord touches at to be
/// kept (the pin's `tol * 100`, sketch `profiles.rs`).
pub(crate) const SAMPLED_NEAR: f64 = 100.0;

pub(crate) fn cut(
    atoms: &[Atom],
    res: Resolution,
    touches: Touches,
    touch_at: &dyn Fn(&Atom, &Atom) -> Option<Point2>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Cuts, RegionBooleanError> {
    let pairs = near_pairs(atoms, res.zone().mm());
    cut_pairs(atoms, &pairs, res, touches, touch_at, budget, stop)
}

/// [`cut`] at the given pairs of atoms only.
pub(crate) fn cut_pairs(
    atoms: &[Atom],
    pairs: &[(usize, usize)],
    res: Resolution,
    touches: Touches,
    touch_at: &dyn Fn(&Atom, &Atom) -> Option<Point2>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Cuts, RegionBooleanError> {
    let pad = res.zone().mm();
    let mut at: BTreeMap<usize, Vec<Point2>> = BTreeMap::new();
    let mut touched = Vec::new();
    for &(i, j) in pairs {
        let (Some(p), Some(q)) = (atoms.get(i), atoms.get(j)) else {
            continue;
        };
        let ends_on = |at: &mut BTreeMap<usize, Vec<Point2>>| {
            for (on, atom, end) in [(j, q, p.a), (j, q, p.b), (i, p, q.a), (i, p, q.b)] {
                if lies_on(atom, end, pad) {
                    at.entry(on).or_default().push(end);
                }
            }
        };
        if touches == Touches::Decided
            && let Some(pt) = touch(p, q, pad)?
        {
            // The crossings, if any, are within the sliver: the touch stands for them.
            if lies_on(p, pt, pad) && lies_on(q, pt, pad) {
                at.entry(i).or_default().push(pt);
                at.entry(j).or_default().push(pt);
            }
            ends_on(&mut at);
            continue;
        }
        let found = crossings(&p.conic, &q.conic, res, budget, stop).map_err(|e| match e {
            CrossError::Exhausted(x) => RegionBooleanError::Exhausted(x),
            CrossError::Stopped(_) => RegionBooleanError::Stopped,
            _ => RegionBooleanError::Undecided,
        })?;
        let mut meets: Vec<Point2> = found
            .meets
            .iter()
            .map(|m| to_end(p, q, polish(p, q, m.at), pad))
            .collect();
        if let Some(on) = touch_at(p, q) {
            // Crossings away from the end only sampling put there are none; two left next
            // to it are one touch.
            let near = SAMPLED_NEAR * pad;
            let found_n = meets.len();
            meets.retain(|m| dist(*m, on) <= near);
            if let [m, n] = meets[..]
                && dist(m, n) < near
            {
                meets = vec![Point2::new(0.5 * (m.x + n.x), 0.5 * (m.y + n.y))];
            }
            if meets.len() < found_n {
                touched.push(on);
            }
        }
        let ends = found
            .overlaps
            .iter()
            .flat_map(|o| o.a.map(|t| point_on(&p.conic, t)));
        for pt in meets.into_iter().chain(ends) {
            at.entry(i).or_default().push(pt);
            at.entry(j).or_default().push(pt);
        }
        ends_on(&mut at);
    }
    Ok(Cuts { at, touched })
}

/// The pairs `i < j` of atoms whose boxes are not `pad` apart (`Bbox::apart`), ascending:
/// the order the cuts are listed in, which numbers the vertices.
///
/// A box tree (`scx-algo`) finds them, as the pin's uniform grid did, instead of testing
/// every pair (a loop of n pieces was n^2 box tests). The tree's own test rounds otherwise,
/// so it is asked with `pad` grown by more than the rounding of any coordinate plus `pad`,
/// which can only add pairs, and each pair it gives is kept only if `apart` keeps it. Up to
/// `PAIR_SCAN_LIMIT` atoms, or with a box or pad that is not finite, every pair is tested,
/// as before.
pub(crate) fn near_pairs(atoms: &[Atom], pad: f64) -> Vec<(usize, usize)> {
    if atoms.len() <= PAIR_SCAN_LIMIT {
        return all_pairs(atoms.len())
            .filter(|&(i, j)| near(atoms, i, j, pad))
            .collect();
    }
    let reach = atoms
        .iter()
        .flat_map(|a| [a.bbox.lo.x, a.bbox.lo.y, a.bbox.hi.x, a.bbox.hi.y])
        .fold(pad.abs(), |m, v| m.max(v.abs()));
    let extents: Option<Vec<Extent2d>> = atoms
        .iter()
        .map(|a| Extent2d::from_bounds(a.bbox.lo.x, a.bbox.lo.y, a.bbox.hi.x, a.bbox.hi.y))
        .collect();
    let grown = pad + 8.0 * f64::EPSILON * (reach + f64::MIN_POSITIVE);
    let keep = |&(i, j): &(usize, usize)| near(atoms, i, j, pad);
    match extents {
        Some(e) if grown.is_finite() && reach.is_finite() => BoxTree::new(&e)
            .self_pairs(grown)
            .into_iter()
            .filter(keep)
            .collect(),
        _ => all_pairs(atoms.len()).filter(keep).collect(),
    }
}

/// Up to this many atoms testing every pair is cheaper than building the tree.
const PAIR_SCAN_LIMIT: usize = 64;

/// The pairs `i < j` below `n`, ascending.
fn all_pairs(n: usize) -> impl Iterator<Item = (usize, usize)> {
    (0..n).flat_map(move |i| (i + 1..n).map(move |j| (i, j)))
}

/// Whether atoms `i` and `j` have boxes not `pad` apart.
fn near(atoms: &[Atom], i: usize, j: usize, pad: f64) -> bool {
    match (atoms.get(i), atoms.get(j)) {
        (Some(p), Some(q)) => !p.bbox.apart(&q.bbox, pad),
        _ => false,
    }
}

// ---------------------------------------------------------------------------------------
// The arrangement: vertices, pieces between cuts, and groups of pieces on one curve.

/// A vertex of the arrangement: its number and where it is.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Vtx {
    pub(crate) id: usize,
    pub(crate) at: Point2,
}

/// The vertices so far: a point within `tol` of one is that vertex (the earliest), else a
/// new one. An operand's own ends come first, so they name the vertices they sit at.
///
/// Past `SCAN_LIMIT` vertices they are also filed in a grid of square cells `2 tol` wide, so
/// a point looks only at the nine cells round its own instead of every vertex so far (a loop
/// of n pieces was n^2 distance tests). The answer is the vertex the scan in order would
/// give: a vertex within `tol` (as `dist` rounds it) is less than half a cell away on each
/// axis, so it lies in one of the nine cells, and of those found there the lowest number is
/// taken. A coordinate past `GRID_REACH` cells or not finite, or a zone that is not a
/// positive finite width, leaves the grid: such vertices are listed apart and always tested,
/// and such a point tests every vertex, as the scan does.
pub(crate) struct Vertices {
    reps: Vec<Point2>,
    tol: f64,
    /// The vertices of each cell, filed once there are more than `SCAN_LIMIT` vertices.
    /// Only looked up, never walked, so a hash map (the fixed hash) holds them.
    grid: HashMap<(i64, i64), Vec<usize>, FixedState>,
    apart: Vec<usize>,
}

/// Up to this many vertices the scan in order is cheaper than the grid.
const SCAN_LIMIT: usize = 64;

/// The largest cell number on either axis the grid files. Below it the quotient `x / 2 tol`
/// is rounded by under `2^-3`, which keeps a vertex within `tol` in a neighbouring cell.
const GRID_REACH: f64 = 1_125_899_906_842_624.0; // 2^50

impl Vertices {
    pub(crate) fn new(tol: f64) -> Self {
        Self {
            reps: Vec::new(),
            tol,
            grid: HashMap::with_hasher(FixedState),
            apart: Vec::new(),
        }
    }

    /// The cell holding `p`, or `None` when `p` or the zone is outside the grid.
    fn cell(&self, p: Point2) -> Option<(i64, i64)> {
        let width = 2.0 * self.tol;
        if !(width.is_finite() && width > 0.0) {
            return None;
        }
        let (u, v) = ((p.x / width).floor(), (p.y / width).floor());
        // `as` is exact here: both are whole and within 2^50.
        (u.abs() <= GRID_REACH && v.abs() <= GRID_REACH).then_some((u as i64, v as i64))
    }

    /// Files vertex `id` at `p` in the grid, or apart.
    fn file(&mut self, id: usize, p: Point2) {
        match self.cell(p) {
            Some(key) => self.grid.entry(key).or_default().push(id),
            None => self.apart.push(id),
        }
    }

    /// The earliest vertex within `tol` of `p` once the grid is filed.
    fn near_filed(&self, p: Point2) -> Option<usize> {
        let tol = self.tol;
        let within = |id: &usize| self.reps.get(*id).is_some_and(|r| dist(*r, p) <= tol);
        let Some((u, v)) = self.cell(p) else {
            return (0..self.reps.len()).find(|id| within(id));
        };
        let mut best = self.apart.iter().copied().find(|id| within(id));
        for cu in u - 1..=u + 1 {
            for cv in v - 1..=v + 1 {
                let found = self
                    .grid
                    .get(&(cu, cv))
                    .and_then(|ids| ids.iter().copied().find(|id| within(id)));
                best = match (best, found) {
                    (Some(b), Some(f)) => Some(b.min(f)),
                    (b, f) => b.or(f),
                };
            }
        }
        best
    }

    /// The earliest vertex within `tol` of `p`.
    pub(crate) fn find(&self, p: Point2) -> Option<Vtx> {
        if self.reps.len() <= SCAN_LIMIT {
            self.reps
                .iter()
                .enumerate()
                .find(|(_, r)| dist(**r, p) <= self.tol)
                .map(|(id, at)| Vtx { id, at: *at })
        } else {
            self.near_filed(p)
                .and_then(|id| self.reps.get(id).map(|at| Vtx { id, at: *at }))
        }
    }

    /// The vertex at `p`: the earliest within `tol`, or a new one.
    pub(crate) fn of(&mut self, p: Point2) -> Vtx {
        if let Some(v) = self.find(p) {
            return v;
        }
        let id = self.reps.len();
        self.reps.push(p);
        if id == SCAN_LIMIT {
            for k in 0..=id {
                if let Some(&q) = self.reps.get(k) {
                    self.file(k, q);
                }
            }
        } else if id > SCAN_LIMIT {
            self.file(id, p);
        }
        Vtx { id, at: p }
    }
}

/// A piece of an atom between two vertices.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Sub {
    pub(crate) geo: Geo,
    pub(crate) side: Which,
    pub(crate) face: usize,
    pub(crate) from: Vtx,
    pub(crate) to: Vtx,
}

impl Sub {
    pub(crate) fn mid(&self) -> Point2 {
        mid(self.geo, self.from.at, self.to.at)
    }
}

/// Pieces on one curve between two vertices.
struct Group {
    from: Vtx,
    to: Vtx,
    geo: Geo,
    /// Per operand: the faces on the left and on the right of `from -> to`.
    left: Pair<Vec<usize>>,
    right: Pair<Vec<usize>>,
}

struct Arrangement {
    groups: Vec<Group>,
}

/// The place along an atom of a point on it, increasing along the atom.
fn param(a: &Atom, p: Point2) -> f64 {
    place_along(a.geo, a.a, a.b, p)
}

/// The place of `p` along the piece of `geo` from `a` to `b`, increasing along it: the
/// fraction of a line, or the angle turned from `a` about an arc's centre.
pub(crate) fn place_along(geo: Geo, a: Point2, b: Point2, p: Point2) -> f64 {
    match geo {
        Geo::Line => {
            let (dx, dy) = (b.x - a.x, b.y - a.y);
            ((p.x - a.x) * dx + (p.y - a.y) * dy) / (dx * dx + dy * dy)
        }
        Geo::Arc { c, ccw, .. } => {
            let d = angle(c, p) - angle(c, a);
            (if ccw { d } else { -d }).rem_euclid(TAU)
        }
    }
}

/// The middle of the piece of `geo` from `p` to `q`, an arc under a half turn.
fn mid(geo: Geo, p: Point2, q: Point2) -> Point2 {
    match geo {
        Geo::Line => Point2::new(0.5 * (p.x + q.x), 0.5 * (p.y + q.y)),
        Geo::Arc { c, r, .. } => {
            let (ux, uy) = (p.x + q.x - 2.0 * c.x, p.y + q.y - 2.0 * c.y);
            let n = (ux * ux + uy * uy).sqrt();
            Point2::new(c.x + r * ux / n, c.y + r * uy / n)
        }
    }
}

/// The pieces of the atoms between cuts, grouped where several lie on one curve between the
/// same two vertices: each group is the pieces that coincide.
pub(crate) fn pieces(atoms: &[Atom], cuts: &Cuts, zone: f64) -> Vec<Vec<Sub>> {
    let mut verts = Vertices::new(zone);
    let ends: Vec<(Vtx, Vtx)> = atoms
        .iter()
        .map(|a| (verts.of(a.a), verts.of(a.b)))
        .collect();
    let mut subs: Vec<Sub> = Vec::new();
    for (k, (a, &(start, end))) in atoms.iter().zip(&ends).enumerate() {
        let cuts_k = cuts.at.get(&k).map_or(&[][..], Vec::as_slice);
        let mut mids: Vec<(f64, Vtx)> = cuts_k
            .iter()
            .map(|&p| (param(a, p), verts.of(p)))
            .filter(|(_, v)| v.id != start.id && v.id != end.id)
            .collect();
        mids.sort_by(|p, q| p.0.total_cmp(&q.0).then(p.1.id.cmp(&q.1.id)));
        let mut chain = vec![start];
        for (_, v) in mids {
            if chain.last().is_some_and(|l| l.id != v.id) {
                chain.push(v);
            }
        }
        if chain.last().is_some_and(|l| l.id != end.id) {
            chain.push(end);
        }
        for w in chain.windows(2) {
            if let [from, to] = *w {
                subs.push(Sub {
                    geo: a.geo,
                    side: a.side,
                    face: a.face,
                    from,
                    to,
                });
            }
        }
    }
    // Group pieces on one curve: the same two vertices and the same midpoint.
    let mut by_ends: BTreeMap<(usize, usize), Vec<Vec<Sub>>> = BTreeMap::new();
    for sub in subs {
        let key = (sub.from.id.min(sub.to.id), sub.from.id.max(sub.to.id));
        let m = sub.mid();
        let list = by_ends.entry(key).or_default();
        match list
            .iter_mut()
            .find(|g| g.first().is_some_and(|r| dist(r.mid(), m) <= zone))
        {
            Some(g) => g.push(sub),
            None => list.push(vec![sub]),
        }
    }
    by_ends.into_values().flatten().collect()
}

fn arrange(
    atoms: &[Atom],
    cuts: &Cuts,
    sides: &Pair<Vec<&Region>>,
    res: Resolution,
) -> Result<Arrangement, RegionBooleanError> {
    let zone = res.zone().mm();
    // Each region's box, from its atoms': a point outside it is outside the region.
    let mut boxes: Pair<Vec<Option<Bbox>>> = Pair {
        a: vec![None; sides.a.len()],
        b: vec![None; sides.b.len()],
    };
    for a in atoms {
        if let Some(slot) = boxes.get_mut(a.side).get_mut(a.face) {
            *slot = Some(slot.map_or(a.bbox, |b| b.join(&a.bbox)));
        }
    }
    let groups_of = pieces(atoms, cuts, zone);
    let mut groups = Vec::new();
    for members in groups_of {
        let Some(rep) = members.first().copied() else {
            continue;
        };
        let mut g = Group {
            from: rep.from,
            to: rep.to,
            geo: rep.geo,
            left: Pair::default(),
            right: Pair::default(),
        };
        for sub in &members {
            let faces = if sub.from.id == g.from.id {
                g.left.get_mut(sub.side)
            } else {
                g.right.get_mut(sub.side)
            };
            if !faces.contains(&sub.face) {
                faces.push(sub.face);
            }
        }
        let m = rep.mid();
        // Every region whose boundary does not hold this piece is tested, those of a side
        // with members too: regions of one operand may overlap, and a piece of one region's
        // boundary inside another of the same operand is inside that operand.
        for side in BOTH {
            for (f, p) in sides.get(side).iter().enumerate() {
                if members.iter().any(|s| s.side == side && s.face == f) {
                    continue;
                }
                let far = boxes
                    .get(side)
                    .get(f)
                    .copied()
                    .flatten()
                    .is_some_and(|b| b.misses(m, zone));
                if far {
                    continue;
                }
                match p.classify(m) {
                    Ok(Place::Inside) => {
                        g.left.get_mut(side).push(f);
                        g.right.get_mut(side).push(f);
                    }
                    Ok(Place::Outside) => {}
                    _ => {
                        return Err(RegionBooleanError::Undecided);
                    }
                }
            }
        }
        groups.push(g);
    }
    Ok(Arrangement { groups })
}

// ---------------------------------------------------------------------------------------
// Selection and tracing.

/// A kept piece: from `from` to `to` with the result on its left.
#[derive(Clone)]
pub(crate) struct Kept {
    pub(crate) from: Vtx,
    pub(crate) to: Vtx,
    pub(crate) geo: Geo,
    /// The faces of each operand on its left.
    pub(crate) faces: Pair<Vec<usize>>,
}

fn keeps(op: RegionOp, a: bool, b: bool) -> bool {
    match op {
        RegionOp::Union => a || b,
        RegionOp::Subtract => a && !b,
        RegionOp::Intersect => a && b,
    }
}

fn select(arr: &Arrangement, op: RegionOp) -> Vec<Kept> {
    let mut out = Vec::new();
    for g in &arr.groups {
        let l = keeps(op, !g.left.a.is_empty(), !g.left.b.is_empty());
        let r = keeps(op, !g.right.a.is_empty(), !g.right.b.is_empty());
        if l == r {
            continue;
        }
        let geo = |flip: bool| match g.geo {
            Geo::Arc { c, r, ccw } if flip => Geo::Arc { c, r, ccw: !ccw },
            other => other,
        };
        out.push(if l {
            Kept {
                from: g.from,
                to: g.to,
                geo: geo(false),
                faces: g.left.clone(),
            }
        } else {
            Kept {
                from: g.to,
                to: g.from,
                geo: geo(true),
                faces: g.right.clone(),
            }
        });
    }
    out
}

/// A kept piece's tangent angle and signed curvature at its start (`at_end` false) or end.
fn heading(k: &Kept, at_end: bool) -> (f64, f64) {
    let (p, q) = (k.from.at, k.to.at);
    match k.geo {
        Geo::Line => (fmath::atan2(q.y - p.y, q.x - p.x), 0.0),
        Geo::Arc { c, r, ccw } => {
            let u = if at_end { q } else { p };
            let (ux, uy) = (u.x - c.x, u.y - c.y);
            let t = if ccw { (-uy, ux) } else { (uy, -ux) };
            (fmath::atan2(t.1, t.0), if ccw { 1.0 / r } else { -1.0 / r })
        }
    }
}

/// A piece's exact heading at its start or end, where it has one.
pub(crate) type HeadingAt<'a> = dyn Fn(&Kept, bool) -> Option<(f64, f64)> + 'a;

/// A loop's segments with their exact curves restored.
pub(crate) type ExactLoop<'a> = dyn Fn(&[Segment], &[usize]) -> Vec<Segment> + 'a;

/// The traced loops: each a list of kept pieces, in order. `exact` gives a piece's heading
/// at its start or end (as [`heading`]) where its own geometry does not stand for the curve
/// (a chord at a sampled touch); `None` takes [`heading`].
pub(crate) fn trace<'k>(
    kept: &'k [Kept],
    touches: Touches,
    exact: &HeadingAt<'_>,
) -> Result<Vec<Vec<&'k Kept>>, RegionBooleanError> {
    let heading = |k: &Kept, at_end: bool| exact(k, at_end).unwrap_or_else(|| heading(k, at_end));
    let defect = || RegionBooleanError::Defect;
    let mut out_of: BTreeMap<usize, Vec<(usize, &Kept)>> = BTreeMap::new();
    for (i, k) in kept.iter().enumerate() {
        out_of.entry(k.from.id).or_default().push((i, k));
    }
    let mut used: BTreeSet<usize> = BTreeSet::new();
    let mut loops = Vec::new();
    for (start, first) in kept.iter().enumerate() {
        if used.contains(&start) {
            continue;
        }
        let mut lp = vec![first];
        used.insert(start);
        let mut last = first;
        loop {
            let (tangent, bend) = heading(last, true);
            let back = tangent + PI;
            // The way back's own curvature: the incoming piece reversed.
            let bend_back = -bend;
            let cands = out_of.get(&last.to.id).ok_or_else(defect)?;
            let mut best: Option<(usize, &Kept, f64, f64)> = None;
            for &(c, k) in cands {
                if used.contains(&c) && c != start {
                    continue;
                }
                let (theta, kappa) = heading(k, false);
                let mut cw = (back - theta).rem_euclid(TAU);
                if !(1e-9..=TAU - 1e-9).contains(&cw) {
                    // Leaving along the way back: a piece bending right of the way back's
                    // own bend (a circle the incoming line touches, met from inside the
                    // turn) is the first met turning clockwise; one bending left, or the way
                    // back itself, the last.
                    let slack = 1e-12 * (1.0 + bend_back.abs());
                    cw = if touches == Touches::Decided && kappa < bend_back - slack {
                        0.0
                    } else {
                        TAU
                    };
                }
                let better = match best {
                    None => true,
                    Some((_, _, bcw, bk)) => {
                        cw < bcw - 1e-9 || ((cw - bcw).abs() <= 1e-9 && kappa > bk)
                    }
                };
                if better {
                    best = Some((c, k, cw, kappa));
                }
            }
            let (next, k, _, _) = best.ok_or_else(defect)?;
            if next == start {
                break;
            }
            used.insert(next);
            lp.push(k);
            last = k;
        }
        loops.push(lp);
    }
    Ok(loops)
}

// ---------------------------------------------------------------------------------------
// Regions.

/// A result region with the faces of each operand on its boundary's left.
pub(crate) struct Built {
    pub(crate) region: Region,
    pub(crate) faces: Pair<Vec<usize>>,
    /// The faces on the left of the outer loop, and of each hole (in the region's order).
    pub(crate) outer_faces: Pair<Vec<usize>>,
    pub(crate) hole_faces: Vec<Pair<Vec<usize>>>,
}

fn same_curve(a: Geo, b: Geo, pa: (Point2, Point2), pb: (Point2, Point2), zone: f64) -> bool {
    match (a, b) {
        (Geo::Line, Geo::Line) => {
            // pb continues pa: all three points on one line, the same way.
            let (dx, dy) = (pa.1.x - pa.0.x, pa.1.y - pa.0.y);
            let (ex, ey) = (pb.1.x - pb.0.x, pb.1.y - pb.0.y);
            let n = (dx * dx + dy * dy).sqrt();
            let off = |p: Point2| ((p.x - pa.0.x) * dy - (p.y - pa.0.y) * dx).abs() / n;
            dx * ex + dy * ey > 0.0 && off(pb.1) <= zone
        }
        (
            Geo::Arc {
                c: c1,
                r: r1,
                ccw: w1,
            },
            Geo::Arc {
                c: c2,
                r: r2,
                ccw: w2,
            },
        ) => w1 == w2 && dist(c1, c2) <= zone && (r1 - r2).abs() <= zone,
        _ => false,
    }
}

pub(crate) fn segment_of(geo: Geo, p: Point2, q: Point2) -> Segment {
    match geo {
        Geo::Line => Segment::line(p, q),
        Geo::Arc { c, ccw, .. } => {
            Segment::arc(c, p, q, if ccw { Sense::Forward } else { Sense::Reversed })
        }
    }
}

/// The signed area a traced loop encloses, the circular segments included.
fn loop_area(segs: &[Segment]) -> f64 {
    let mut a = 0.0;
    for s in segs {
        match *s {
            Segment::Line { start, end } => a += 0.5 * (start.x * end.y - end.x * start.y),
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            } => {
                a += 0.5 * (start.x * end.y - end.x * start.y);
                let r = 0.5 * (dist(centre, start) + dist(centre, end));
                let (phi, sign) = if sense == Sense::Forward {
                    (turn(centre, start, end), 1.0)
                } else {
                    (turn(centre, end, start), -1.0)
                };
                a += sign * 0.5 * r * r * (phi - fmath::sin(phi));
            }
            Segment::Circle { radius, sense, .. } => {
                a += sense.sign() * PI * radius * radius;
            }
            Segment::Ellipse { .. } | Segment::Cubic { .. } => {
                a += crate::general::area_term(s, Point2::new(0.0, 0.0)).0;
            }
        }
    }
    a
}

fn probe(s: &Segment) -> Point2 {
    match *s {
        Segment::Line { start, end } => {
            Point2::new(0.5 * (start.x + end.x), 0.5 * (start.y + end.y))
        }
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let r = 0.5 * (dist(centre, start) + dist(centre, end));
            let phi = if sense == Sense::Forward {
                turn(centre, start, end)
            } else {
                turn(centre, end, start)
            };
            let a0 = angle(centre, start);
            on(centre, r, a0 + sense.sign() * 0.5 * phi)
        }
        Segment::Circle { centre, radius, .. } => Point2::new(centre.x + radius, centre.y),
        Segment::Ellipse { .. } | Segment::Cubic { .. } => crate::general::Param::of(s).at(0.5),
    }
}

/// A traced loop as segments, with the faces on its left.
pub(crate) struct Ring {
    pub(crate) segs: Vec<Segment>,
    pub(crate) faces: Pair<Vec<usize>>,
    pub(crate) area: f64,
}

pub(crate) fn ring(
    lp: &[&Kept],
    through: &BTreeSet<usize>,
    touches: Touches,
    zone: f64,
) -> Result<Ring, RegionBooleanError> {
    let defect = || RegionBooleanError::Defect;
    let n = lp.len();
    // Whether each piece continues the one before it (cyclically) as one curve.
    let joined: Vec<bool> = lp
        .iter()
        .zip(lp.iter().cycle().skip(n.saturating_sub(1)))
        .map(|(cur, prev)| {
            through.contains(&cur.from.id)
                && same_curve(
                    prev.geo,
                    cur.geo,
                    (prev.from.at, prev.to.at),
                    (cur.from.at, cur.to.at),
                    zone,
                )
        })
        .collect();
    let mut faces: Pair<Vec<usize>> = Pair::default();
    for k in lp {
        merge_faces(&mut faces, &k.faces);
    }
    // One curve all the way round: a whole circle. With decided touches (profiles), also one
    // broken only where it meets another curve at one point; the region boolean keeps such a
    // loop as before (a degenerate arc, so undecided).
    let Some(first) = joined
        .iter()
        .position(|j| !j)
        .filter(|_| touches == Touches::Crossings || joined.iter().filter(|j| !**j).count() > 1)
    else {
        let Some(Geo::Arc { c, r, ccw }) = lp.first().map(|k| k.geo) else {
            return Err(defect());
        };
        let sense = if ccw { Sense::Forward } else { Sense::Reversed };
        let segs = vec![Segment::circle(c, r, sense)];
        let area = loop_area(&segs);
        return Ok(Ring { segs, faces, area });
    };
    let mut runs: Vec<Vec<&Kept>> = Vec::new();
    for (k, &j) in lp.iter().zip(&joined).cycle().skip(first).take(n) {
        match runs.last_mut() {
            Some(run) if j => run.push(k),
            _ => runs.push(vec![k]),
        }
    }
    let mut segs = Vec::with_capacity(runs.len());
    for run in &runs {
        let (Some(head), Some(tail)) = (run.first(), run.last()) else {
            return Err(defect());
        };
        if touches == Touches::Decided && head.from.id == tail.to.id && run.len() > 1 {
            // A whole circle passed through once at a touch (a pinched loop): two arcs, so
            // that no segment closes on itself.
            let mid = run.get(run.len() / 2).ok_or_else(defect)?;
            segs.push(segment_of(head.geo, head.from.at, mid.from.at));
            segs.push(segment_of(head.geo, mid.from.at, tail.to.at));
        } else {
            segs.push(segment_of(head.geo, head.from.at, tail.to.at));
        }
    }
    let area = loop_area(&segs);
    Ok(Ring { segs, faces, area })
}

/// An outer loop, alone as a region, with the holes placed in it.
struct Placed<'a> {
    ring: &'a Ring,
    /// The ring with its exact curves put back.
    segs: Vec<Segment>,
    alone: Region,
    /// Whether `alone` is of `segs`, so a ring with no hole placed in it is built already.
    alone_exact: bool,
    /// The holes placed, each with its exact curves.
    holes: Vec<(&'a Ring, Vec<Segment>)>,
}

/// What becomes of a clockwise loop that lies in no counter-clockwise one.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Unplaced {
    /// The loops do not make regions: undecided.
    Refuse,
    /// It bounds the outside of the drawing, and is left out.
    Drop,
}

/// The vertices where exactly one kept piece leaves: where two pieces of one curve are one
/// segment.
pub(crate) fn single_exits(kept: &[Kept]) -> BTreeSet<usize> {
    let mut degree: BTreeMap<usize, usize> = BTreeMap::new();
    for k in kept {
        *degree.entry(k.from.id).or_default() += 1;
    }
    degree
        .into_iter()
        .filter(|&(_, d)| d == 1)
        .map(|(v, _)| v)
        .collect()
}

/// A region refused for touching itself is a pinch; any other refusal, undecided.
pub(crate) fn pinched_or_undecided(e: PlanarError) -> RegionBooleanError {
    match e {
        PlanarError::Touching { .. } => RegionBooleanError::Pinched,
        _ => RegionBooleanError::Undecided,
    }
}

/// The regions of the traced loops. `exact` puts back the curves a loop's flat pieces stand
/// for (given its segments and the faces of the first operand on it), before any loop is
/// made a region: chords at a sampled touch cross what the curve only touches.
pub(crate) fn regions(
    loops: &[Vec<&Kept>],
    through: &BTreeSet<usize>,
    unplaced: Unplaced,
    touches: Touches,
    res: Resolution,
    exact: &ExactLoop<'_>,
) -> Result<Vec<Built>, RegionBooleanError> {
    let undecided = || RegionBooleanError::Undecided;
    let zone = res.zone().mm();
    let rings = loops
        .iter()
        .map(|lp| ring(lp, through, touches, zone))
        .collect::<Result<Vec<_>, _>>()?;
    let (outers, holes): (Vec<&Ring>, Vec<&Ring>) = rings.iter().partition(|r| r.area > 0.0);
    let has_holes = !holes.is_empty();
    // Each outer loop alone, to place the holes in. Only a loop that becomes part of a region
    // is restored to its exact curves: an outer always, a hole where it is placed.
    let mut placed = outers
        .into_iter()
        .map(|ring| {
            let segs = exact(&ring.segs, &ring.faces.a);
            // With no hole to place, the exact ring is built once, here. With holes, the flat
            // ring places them as it always did (the exact one is built at the end), and the
            // exact one stands in where the flat one is undecided (a sampled touch).
            let exact_alone = |segs: &Vec<Segment>| {
                Region::new(segs.clone(), Vec::new(), res)
                    .map(|alone| (alone, true))
                    .map_err(pinched_or_undecided)
            };
            let built = if has_holes && segs != ring.segs {
                Region::new(ring.segs.clone(), Vec::new(), res)
                    .map(|alone| (alone, false))
                    .or_else(|_| exact_alone(&segs))
            } else {
                exact_alone(&segs)
            };
            built.map(|(alone, alone_exact)| Placed {
                ring,
                segs,
                alone,
                alone_exact,
                holes: Vec::new(),
            })
        })
        .collect::<Result<Vec<_>, _>>()?;
    for h in holes {
        let p = probe(h.segs.first().ok_or_else(undecided)?);
        let mut best: Option<(usize, f64)> = None;
        for (i, pl) in placed.iter().enumerate() {
            if pl.alone.classify(p).map_err(|_| undecided())? == Place::Inside
                && best.is_none_or(|(_, area)| pl.ring.area < area)
            {
                best = Some((i, pl.ring.area));
            }
        }
        match (best, unplaced) {
            (Some((i, _)), _) => placed
                .get_mut(i)
                .ok_or_else(undecided)?
                .holes
                .push((h, exact(&h.segs, &h.faces.a))),
            (None, Unplaced::Drop) => {}
            (None, Unplaced::Refuse) => return Err(undecided()),
        }
    }
    let mut out = Vec::new();
    for pl in placed {
        let mut faces = pl.ring.faces.clone();
        for (h, _) in &pl.holes {
            merge_faces(&mut faces, &h.faces);
        }
        let hole_faces = pl.holes.iter().map(|(h, _)| h.faces.clone()).collect();
        // With no hole placed, the exact ring alone is the region, already checked.
        let region = if pl.holes.is_empty() && pl.alone_exact {
            pl.alone
        } else {
            Region::new(
                pl.segs,
                pl.holes.into_iter().map(|(_, segs)| segs).collect(),
                res,
            )
            .map_err(pinched_or_undecided)?
        };
        out.push(Built {
            region,
            faces,
            outer_faces: pl.ring.faces.clone(),
            hole_faces,
        });
    }
    Ok(out)
}

// ---------------------------------------------------------------------------------------
// Directed loops.

/// For each loop of a region (the outer first, then the holes) and each of its segments,
/// the tags of the pieces it lies on.
pub(crate) type LoopTags = Vec<Vec<Vec<usize>>>;

/// The regions that directed pieces bound, each piece with its material on its left (an
/// offset's moved loops at an event, [`Offset::past`](crate::Offset::past)): the pieces are
/// cut where they meet, a stretch two pieces run along in opposite directions has material
/// on neither side and is dropped, and the rest is traced into regions as [`boolean`]
/// traces its answer, touches within the resolution decided ([`Touches::Decided`]). With
/// each region, for each of its loops (the outer first, then the holes in the region's
/// order) and each loop's segment, the tags of the pieces it lies on, least first.
pub(crate) fn directed_regions(
    tagged: &[(Segment, usize)],
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(Region, LoopTags)>, RegionBooleanError> {
    let zone = res.zone().mm();
    let atoms: Vec<Atom> = tagged
        .iter()
        .flat_map(|&(s, tag)| Atom::split(s, Which::A, tag))
        .collect();
    let cuts = cut(&atoms, res, Touches::Decided, &|_, _| None, budget, stop)?;
    // No operand region to test a point against: every piece is a member of its own group.
    let arrangement = arrange(&atoms, &cuts, &Pair::<Vec<&Region>>::default(), res)?;
    let kept = select(&arrangement, RegionOp::Union);
    let loops = trace(&kept, Touches::Decided, &|_, _| None)?;
    let built = regions(
        &loops,
        &single_exits(&kept),
        Unplaced::Refuse,
        Touches::Decided,
        res,
        &|segs, _| segs.to_vec(),
    )?;
    let mids: Vec<(Point2, &[usize])> = kept
        .iter()
        .map(|k| (mid(k.geo, k.from.at, k.to.at), k.faces.a.as_slice()))
        .collect();
    Ok(built
        .into_iter()
        .map(|b| {
            let tags = core::iter::once(b.region.outer())
                .chain(b.region.holes())
                .map(|l| {
                    l.segments()
                        .iter()
                        .map(|s| {
                            let mut t: Vec<usize> = mids
                                .iter()
                                .filter(|(m, _)| holds(s, *m, zone))
                                .flat_map(|(_, f)| f.iter().copied())
                                .collect();
                            t.sort_unstable();
                            t.dedup();
                            t
                        })
                        .collect()
                })
                .collect();
            (b.region, tags)
        })
        .collect())
}

/// Whether `p` lies on `seg` within `zone`, between its ends.
fn holds(seg: &Segment, p: Point2, zone: f64) -> bool {
    match *seg {
        Segment::Line { start, end } => {
            let t = place_along(Geo::Line, start, end, p);
            let foot = Point2::new(
                start.x + t * (end.x - start.x),
                start.y + t * (end.y - start.y),
            );
            (0.0..=1.0).contains(&t) && dist(foot, p) <= zone
        }
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let r = 0.5 * (dist(centre, start) + dist(centre, end));
            let geo = Geo::Arc {
                c: centre,
                r,
                ccw: sense == Sense::Forward,
            };
            (dist(centre, p) - r).abs() <= zone
                && place_along(geo, start, end, p) <= place_along(geo, start, end, end)
        }
        Segment::Circle { centre, radius, .. } => (dist(centre, p) - radius).abs() <= zone,
        Segment::Ellipse { .. } | Segment::Cubic { .. } => false,
    }
}
