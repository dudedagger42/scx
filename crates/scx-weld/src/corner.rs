// Written for solidcorex. Apache-2.0.
//! Beads that meet at a corner (row `PF530`, the pin's `corner_beads`): what each corner
//! needs, the blocks an inside corner below 90° cuts from its beads, and the piece an
//! outside corner's wrap-around turns.
//!
//! Each corner is read from its beads' ends ([`EndReading`]: the joint's point, the toes,
//! the supports' normals there and the end's section), pair by pair:
//! - two joints running on (leaving the corner along one line, opposite ways) share one
//!   square end: nothing is added;
//! - an inside corner (each bead's floor toe heading along the other's joint) at 90° or
//!   more: the beads are joined as they are;
//! - an inside corner below 90°: each bead runs into the other's wall and is cut there by a
//!   block ([`WallCut`]); its toes inside the block count as on their face;
//! - an outside corner: the first bead's end section turned about the floor's normal to
//!   the second's end (a wrap-around, [`wrap`]).
//!
//! Everything else is refused with its cause ([`CornerWhy`]).

use scx_brep::Brep;
use scx_brep::op::Cx;
use scx_make::{MakeError, Turn, block, revolve};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::EFF_ZERO_RAD;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{PlanarError, Region, Segment};

use crate::foot::{EndReading, FIT};

/// How far off a cut block's face a toe still lies in it, for a bead of `legs` mm: the
/// pin's `1e-9 (1 + max leg)` (a toe at the wall's own foot lies on the wall's plane to
/// rounding only).
pub(crate) fn slack(legs: [f64; 2]) -> f64 {
    1e-9 * (1.0 + legs[0].max(legs[1]))
}

/// A cut at an inside corner below 90°: the block behind a neighbour's wall that is taken
/// from a bead, the square of side `4 reach` in the wall's plane through `o` (unit normal
/// `n` into the wall), centred on `o` along `x` and `y`, swept `reach` along `n`. A toe
/// inside the block counts as on its face ([`WallCut::holds`]): just what the cut removes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct WallCut {
    o: Point3,
    n: Vec3,
    x: Vec3,
    y: Vec3,
    reach: f64,
}

impl WallCut {
    /// The block behind the plane through `o` with unit normal `n`, of size `reach`;
    /// `None` for a normal of no direction.
    fn new(o: Point3, n: Vec3, reach: f64) -> Option<Self> {
        let [x, y] = square_to(n)?;
        Some(Self { o, n, x, y, reach })
    }

    /// Whether `p` lies in the block, to `slack`.
    pub(crate) fn holds(&self, p: Point3, slack: f64) -> bool {
        let d = p - self.o;
        let (depth, side) = (d.dot(self.n), 2.0 * self.reach + slack);
        depth > -slack
            && depth <= self.reach + slack
            && d.dot(self.x).abs() <= side
            && d.dot(self.y).abs() <= side
    }

    /// The parameters of the line `o + d t` inside the block to `slack` (its slabs
    /// clipped in turn), `None` where it misses.
    pub(crate) fn span_of(&self, o: Point3, d: Vec3, slack: f64) -> Option<[f64; 2]> {
        let r = o - self.o;
        let side = 2.0 * self.reach + slack;
        let slabs = [
            (self.n, -slack, self.reach + slack),
            (self.x, -side, side),
            (self.y, -side, side),
        ];
        let (mut lo, mut hi) = (f64::NEG_INFINITY, f64::INFINITY);
        for (axis, a, b) in slabs {
            let (k, v) = (r.dot(axis), d.dot(axis));
            if v == 0.0 {
                if k < a || k > b {
                    return None;
                }
                continue;
            }
            let (t1, t2) = ((a - k) / v, (b - k) / v);
            lo = lo.max(t1.min(t2));
            hi = hi.min(t1.max(t2));
        }
        (lo <= hi).then_some([lo, hi])
    }

    /// The block as a body (the pin's `wall_block`).
    pub(crate) fn block(&self, cx: &mut Cx<'_>) -> Result<Brep, PieceFault> {
        let h = 2.0 * self.reach;
        let origin = self.o - self.x * h - self.y * h;
        let frame = Frame::new(origin, self.n, self.x).ok_or(PieceFault::Frame)?;
        let size = [2.0 * h, 2.0 * h, self.reach].map(Length::from_mm);
        Ok(block(&frame, size, cx).map_err(PieceFault::Make)?.body)
    }
}

/// Two unit vectors square to `dir` and to each other, `u × v` along `dir`.
fn square_to(dir: Vec3) -> Option<[Vec3; 2]> {
    let pick = if dir.x.abs() <= dir.y.abs() && dir.x.abs() <= dir.z.abs() {
        Vec3::new(1.0, 0.0, 0.0)
    } else if dir.y.abs() <= dir.z.abs() {
        Vec3::new(0.0, 1.0, 0.0)
    } else {
        Vec3::new(0.0, 0.0, 1.0)
    };
    let u = pick.cross(dir).normalized()?.as_vec();
    let v = dir.normalized()?.as_vec().cross(u);
    Some([u, v])
}

/// Why beads meeting at a corner are not built (the pin refuses each as
/// `BeadsMeetAtVertex`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum CornerWhy {
    /// The ends are linked through others within the weld's fit but are not all within it
    /// of each other.
    Spread,
    /// A closed joint has both its ends there, meeting others too.
    BothEnds,
    /// The beads run on named spans (the corner pieces join whole runs).
    Spans,
    /// A bead's end there is tapered or rounded (the corner pieces take square ends).
    ShapedEnd,
    /// A bead's legs are not two distances.
    Legs,
    /// Two joints leave the corner the same way: their beads overlap.
    Overlap,
    /// Two beads do not lie on exactly one common face (the floor).
    NoFloor,
    /// One bead turns inside and the other outside.
    Mixed,
    /// Below 90° inside, a wall is not a plane (each bead is cut in the other's plane).
    WallNotPlane,
    /// A wall is not square to the floor at the corner to the weld's fit (the cut's block
    /// and the wrap are sized for a square wall).
    WallNotSquare,
    /// Below 90° inside, a bead is no longer than its part behind the other's wall.
    TooShort,
    /// Outside, more than two beads meet.
    OutsideNotTwo,
    /// Outside, the floor is not a plane (its normal is the turning axis).
    FloorNotPlane,
    /// Outside, the two beads' legs differ on the floor or on the walls.
    LegsDiffer,
    /// Outside, the first bead's end turned onto the second's misses it by more than the
    /// weld's fit.
    TurnedGap,
}

impl CornerWhy {
    /// A stable name for the cause.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Spread => "spread",
            Self::BothEnds => "both_ends",
            Self::Spans => "spans",
            Self::ShapedEnd => "shaped_end",
            Self::Legs => "legs",
            Self::Overlap => "overlap",
            Self::NoFloor => "no_floor",
            Self::Mixed => "mixed",
            Self::WallNotPlane => "wall_not_plane",
            Self::WallNotSquare => "wall_not_square",
            Self::TooShort => "too_short",
            Self::OutsideNotTwo => "outside_not_two",
            Self::FloorNotPlane => "floor_not_plane",
            Self::LegsDiffer => "legs_differ",
            Self::TurnedGap => "turned_gap",
        }
    }
}

/// A bead's end at a corner: its joint's index, its parts (one per support), its legs and
/// its reading.
pub(crate) struct CornerEnd {
    pub joint: usize,
    pub parts: [usize; 2],
    pub legs: [f64; 2],
    pub end: EndReading,
}

impl CornerEnd {
    /// Whether side `i`'s face is a plane (false past the two sides).
    fn planar(&self, i: usize) -> bool {
        self.end.planar.get(i).copied().unwrap_or(false)
    }

    /// Side `i`'s leg.
    fn leg(&self, i: usize) -> Option<f64> {
        self.legs.get(i).copied()
    }

    /// Its supports' faces, each with its part.
    fn faces(&self) -> [(usize, scx_brep::FaceId); 2] {
        [
            (self.parts[0], self.end.faces[0]),
            (self.parts[1], self.end.faces[1]),
        ]
    }

    /// The unit direction from the root to the toe on support `i`.
    fn toward(&self, i: usize) -> Option<Vec3> {
        let foot = self.end.feet.get(i)?;
        Some((*foot - self.end.root).normalized()?.as_vec())
    }

    /// How far the toe on support `w` stands off the normal of support `j` (the floor)
    /// through the root: `leg sin δ` for a wall `δ` off square to the floor, read from the
    /// toe's place.
    fn off_square(&self, j: usize, w: usize) -> Option<f64> {
        let axis = *self.end.root_normals.get(j)?;
        let rise = *self.end.feet.get(w)? - self.end.root;
        Some((rise - axis * rise.dot(axis)).length())
    }

    /// The end's profile from the floor's toe (support `floor`) to the wall's.
    fn profile(&self, floor: usize) -> Profile {
        let mut points: Vec<Point3> = Vec::with_capacity(self.end.rows.len());
        let mut weights = Vec::with_capacity(self.end.rows.len());
        for r in &self.end.rows {
            let w = r[3];
            points.push(Point3::new(r[0] / w, r[1] / w, r[2] / w));
            weights.push(w);
        }
        if floor != 0 {
            points.reverse();
            weights.reverse();
        }
        Profile {
            root: self.end.root,
            points,
            weights,
        }
    }
}

/// The outside corner's piece: end `end` of the corner's ends (its floor support `floor`)
/// turned by `angle` about the line through its root along `axis`.
pub(crate) struct Wrap {
    pub end: usize,
    pub floor: usize,
    pub axis: Vec3,
    pub angle: f64,
}

/// What a corner adds: the cuts on each end's bead (by end index) and the wraps.
pub(crate) struct CornerPlan {
    pub cuts: Vec<(usize, WallCut)>,
    pub wraps: Vec<Wrap>,
}

/// The corner at `at` of `ends` with the signed sagitta `sagitta`, read pair by pair (the
/// module docs; the pin's `corner_beads`).
pub(crate) fn plan(at: Point3, ends: &[CornerEnd], sagitta: f64) -> Result<CornerPlan, CornerWhy> {
    let mut out = CornerPlan {
        cuts: Vec::new(),
        wraps: Vec::new(),
    };
    for a in 0..ends.len() {
        for b in (a + 1)..ends.len() {
            let (Some(ea), Some(eb)) = (ends.get(a), ends.get(b)) else {
                continue;
            };
            pair(at, ends.len(), [(a, ea), (b, eb)], sagitta, &mut out)?;
        }
    }
    Ok(out)
}

/// One pair of a corner's ends.
fn pair(
    vertex: Point3,
    count: usize,
    [(a, ea), (b, eb)]: [(usize, &CornerEnd); 2],
    sagitta: f64,
    out: &mut CornerPlan,
) -> Result<(), CornerWhy> {
    let (away_a, away_b) = (ea.end.away, eb.end.away);
    // two edges running on smoothly share one square end: joined as they are; leaving the
    // corner the same way they overlap
    let sine = away_a.cross(away_b).length();
    if sine <= EFF_ZERO_RAD {
        return if away_a.dot(away_b) < 0.0 {
            Ok(())
        } else {
            Err(CornerWhy::Overlap)
        };
    }
    // the face both beads lie on (the floor), and each bead's other face (its wall)
    let fa = ea.faces();
    let common: Vec<_> = eb.faces().into_iter().filter(|f| fa.contains(f)).collect();
    let [face] = common[..] else {
        return Err(CornerWhy::NoFloor);
    };
    let side_on = |e: &CornerEnd| e.faces().iter().position(|&f| f == face);
    let (Some(ja), Some(jb)) = (side_on(ea), side_on(eb)) else {
        return Err(CornerWhy::NoFloor);
    };
    let (wa, wb) = (1 - ja, 1 - jb);
    let dirs = (ea.toward(ja), eb.toward(jb), ea.toward(wa), eb.toward(wb));
    let (Some(ua), Some(ub), Some(wa_dir), Some(wb_dir)) = dirs else {
        return Err(CornerWhy::NoFloor);
    };
    let off = |e: &CornerEnd, j: usize, w: usize| e.off_square(j, w).unwrap_or(f64::INFINITY);
    // inside or outside by signs: on the floor `away_b` leaves the corner at `sine` off
    // `away_a`'s line, so `away_b · ua` is that sine to the feet's accuracy
    let inside_ab = away_b.dot(ua) > 0.0;
    let inside_ba = away_a.dot(ub) > 0.0;
    if inside_ab != inside_ba {
        return Err(CornerWhy::Mixed);
    }
    if inside_ab {
        // below 90° each bead runs into the other's wall: cut it there (90° to rounding
        // is the plain join, the same body)
        if away_a.dot(away_b) > EFF_ZERO_RAD {
            if !(ea.planar(wa) && eb.planar(wb)) {
                return Err(CornerWhy::WallNotPlane);
            }
            if off(ea, ja, wa) + off(eb, jb, wb) > FIT {
                return Err(CornerWhy::WallNotSquare);
            }
            // each bead's part behind the other's wall runs at most `lead / sine` along it
            for (me, e, wall, w, u) in [(a, ea, eb, wb_dir, ub), (b, eb, ea, wa_dir, ua)] {
                let lead = e.legs[0].max(e.legs[1]) + sagitta.abs();
                if lead / sine >= e.end.length {
                    return Err(CornerWhy::TooShort);
                }
                let mut n = wall
                    .end
                    .away
                    .cross(w)
                    .normalized()
                    .ok_or(CornerWhy::WallNotSquare)?
                    .as_vec();
                if n.dot(u) > 0.0 {
                    n = -n;
                }
                let cut = WallCut::new(vertex, n, 4.0 * lead / sine).ok_or(CornerWhy::NoFloor)?;
                out.cuts.push((me, cut));
            }
        }
        return Ok(());
    }
    // an outside corner: two beads of the same legs, a planar floor
    if count != 2 {
        return Err(CornerWhy::OutsideNotTwo);
    }
    if !(ea.planar(ja) && eb.planar(jb)) {
        return Err(CornerWhy::FloorNotPlane);
    }
    if ea.leg(ja) != eb.leg(jb) || ea.leg(wa) != eb.leg(wb) {
        return Err(CornerWhy::LegsDiffer);
    }
    // the floor's normal, exact for a plane, is the turning axis, turning `ua` to `ub`
    let Some(&normal) = ea.end.root_normals.get(ja) else {
        return Err(CornerWhy::NoFloor);
    };
    let axis = if ua.cross(ub).dot(normal) >= 0.0 {
        normal
    } else {
        -normal
    };
    if off(ea, ja, wa) + off(eb, jb, wb) > FIT {
        return Err(CornerWhy::WallNotSquare);
    }
    // the first end's profile turned to the second's meets it within the weld's fit, the
    // gap bounded over the whole profile
    let angle = fmath::acos(ua.dot(ub).clamp(-1.0, 1.0));
    let turned = ea.profile(ja).turned(ea.end.root, axis, angle);
    let receiving = eb.profile(jb);
    if !turned_gap(&turned, &receiving).is_some_and(|g| g <= FIT) {
        return Err(CornerWhy::TurnedGap);
    }
    out.wraps.push(Wrap {
        end: a,
        floor: ja,
        axis,
        angle,
    });
    Ok(())
}

/// A bead's end profile at a corner: the root, and the section's control points from the
/// floor's toe to the wall's with their weights.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Profile {
    root: Point3,
    points: Vec<Point3>,
    weights: Vec<f64>,
}

impl Profile {
    /// The profile turned by `angle` (radians, positive about the unit `axis`) about the
    /// line through `at` along `axis`.
    fn turned(&self, at: Point3, axis: Vec3, angle: f64) -> Self {
        let (sin, cos) = fmath::sin_cos(angle);
        let turn = |p: Point3| {
            let v = p - at;
            at + v * cos + axis.cross(v) * sin + axis * (axis.dot(v) * (1.0 - cos))
        };
        Self {
            root: turn(self.root),
            points: self.points.iter().map(|&p| turn(p)).collect(),
            weights: self.weights.clone(),
        }
    }

    /// Point `i`'s weight: 1 where none is stored or it is not positive.
    fn weight(&self, i: usize) -> f64 {
        self.weights
            .get(i)
            .copied()
            .filter(|w| *w > 0.0)
            .unwrap_or(1.0)
    }
}

/// A bound on the distance between the profiles `a` and `b` over the whole of each (the
/// pin's `turned_gap`): the roots apart, the rungs (lines from the root to the end points,
/// apart by no more than their ends), and the sections. Two rational curves on one basis,
/// `P = Σ l_i C_i`, differ by at most `max |C_i - C'_i| + Σ |l_i - l'_i| max |C'_i - O|`
/// for any point `O`, and `Σ |l_i - l'_i| <= (M - m) / m` where the weights' ratios
/// `w'_i / w_i` lie in `[m, M]`; `O` is `b`'s root. Rounding is added (`1e-12` of the
/// profile's size, the pin's). `None` where they are not on one basis.
fn turned_gap(a: &Profile, b: &Profile) -> Option<f64> {
    if a.points.len() != b.points.len() || a.points.is_empty() {
        return None;
    }
    let (mut low, mut high) = (f64::INFINITY, 0.0_f64);
    let (mut apart, mut reach) = (0.0_f64, 0.0_f64);
    for (i, (&p, &q)) in a.points.iter().zip(&b.points).enumerate() {
        let ratio = b.weight(i) / a.weight(i);
        low = low.min(ratio);
        high = high.max(ratio);
        apart = apart.max(p.distance(q));
        reach = reach.max(q.distance(b.root));
    }
    let section = apart + (high - low) / low * reach;
    let size = b.root.x.abs().max(b.root.y.abs()).max(b.root.z.abs());
    let rounding = 1e-12 * (1.0 + size + reach);
    Some(a.root.distance(b.root).max(section) + rounding)
}

/// Why a corner's block or wrap is not made: its frame has no direction, its profile is
/// not a region, or the maker refused it.
#[derive(Debug)]
pub(crate) enum PieceFault {
    Frame,
    Profile(PlanarError),
    Make(MakeError),
}

/// The outside corner's piece (the pin's rotational sweep of the end's rungs and section):
/// the end's section, closed by its two rungs, turned about the floor's normal through
/// the root.
pub(crate) fn wrap(e: &CornerEnd, w: &Wrap, cx: &mut Cx<'_>) -> Result<Brep, PieceFault> {
    let root = e.end.root;
    let defect = || PieceFault::Frame;
    let floor_toe = *e.end.feet.get(w.floor).ok_or_else(defect)?;
    let out = floor_toe - root;
    let x = (out - w.axis * out.dot(w.axis))
        .normalized()
        .ok_or_else(defect)?
        .as_vec();
    let frame = Frame::new(root, x.cross(w.axis), x).ok_or_else(defect)?;
    let flat = |p: Point3| {
        let d = p - root;
        Point2::new(d.dot(x), d.dot(w.axis))
    };
    let profile = e.profile(w.floor);
    let (Some(&first), Some(&last)) = (profile.points.first(), profile.points.last()) else {
        return Err(defect());
    };
    let (p0, f, g) = (Point2::new(0.0, 0.0), flat(first), flat(last));
    let crown = match profile.points.len() {
        2 => Segment::Line { start: f, end: g },
        5 => {
            let apex = flat(*profile.points.get(2).ok_or_else(defect)?);
            let centre = circumcentre(f, apex, g).ok_or_else(defect)?;
            let turn = (apex.x - f.x) * (g.y - f.y) - (apex.y - f.y) * (g.x - f.x);
            Segment::Arc {
                centre,
                start: f,
                end: g,
                // start, apex, end counter-clockwise: a forward arc
                sense: if turn > 0.0 {
                    Sense::Forward
                } else {
                    Sense::Reversed
                },
            }
        }
        _ => return Err(defect()),
    };
    let outer = vec![
        Segment::Line { start: p0, end: f },
        crown,
        Segment::Line { start: g, end: p0 },
    ];
    let region =
        Region::new(outer, Vec::new(), cx.doc.resolution()).map_err(PieceFault::Profile)?;
    let turn = Turn::Partial {
        from: 0.0,
        to: w.angle,
    };
    Ok(revolve(&region, &frame, turn, cx)
        .map_err(PieceFault::Make)?
        .body)
}

/// The centre of the circle through `a`, `b` and `c`; `None` where they are in a line.
fn circumcentre(a: Point2, b: Point2, c: Point2) -> Option<Point2> {
    let d = 2.0 * (a.x * (b.y - c.y) + b.x * (c.y - a.y) + c.x * (a.y - b.y));
    if d == 0.0 || !d.is_finite() {
        return None;
    }
    let (a2, b2, c2) = (
        a.x * a.x + a.y * a.y,
        b.x * b.x + b.y * b.y,
        c.x * c.x + c.y * c.y,
    );
    let ux = (a2 * (b.y - c.y) + b2 * (c.y - a.y) + c2 * (a.y - b.y)) / d;
    let uy = (a2 * (c.x - b.x) + b2 * (a.x - c.x) + c2 * (b.x - a.x)) / d;
    Some(Point2::new(ux, uy))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]
    use super::{Profile, WallCut, turned_gap};
    use crate::foot::FIT;
    use scx_num::vector3d::{Point3, Vec3};

    fn profile(points: &[Point3], weights: &[f64]) -> Profile {
        Profile {
            root: Point3::new(0.0, 0.0, 0.0),
            points: points.to_vec(),
            weights: weights.to_vec(),
        }
    }

    /// Pin `a_profile_turned_onto_its_twin_meets_it`: a square wrap, the floor `z = 0`; the
    /// first bead's floor toe along `x` turned a quarter about `z` lands on the second's
    /// along `y`, the wall toe over the root stays, and an arc's middle point turns with
    /// them: the gap is rounding only. Other weights add their spread over the reach.
    #[test]
    fn a_profile_turned_onto_its_twin_meets_it() {
        let w = [1.0, 0.8, 1.0];
        let first = profile(
            &[
                Point3::new(5.0, 0.0, 0.0),
                Point3::new(3.0, 0.0, 3.0),
                Point3::new(0.0, 0.0, 5.0),
            ],
            &w,
        );
        let second = profile(
            &[
                Point3::new(0.0, 5.0, 0.0),
                Point3::new(0.0, 3.0, 3.0),
                Point3::new(0.0, 0.0, 5.0),
            ],
            &w,
        );
        let turned = first.turned(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            core::f64::consts::FRAC_PI_2,
        );
        let gap = turned_gap(&turned, &second);
        assert!(gap.is_some_and(|g| g < 1e-9), "{gap:?}");
        let heavier = profile(&second.points, &[1.0, 0.9, 1.0]);
        let gap = turned_gap(&turned, &heavier).unwrap_or(f64::INFINITY);
        let want = (0.9 / 0.8 - 1.0) * 5.0;
        assert!(gap >= want && gap < want + 1e-9, "{gap} {want}");
    }

    /// Pin `a_wall_foot_off_the_axis_and_low_is_caught_by_the_gap` (#18495): wall legs
    /// 0.01, the turned wall toe 0.0099 off the axis and so only 0.00141 above the root, the
    /// receiving one on the axis at 0.01. The offsets add to under the fit, but the toes are
    /// 0.0131 apart: refused by the gap.
    #[test]
    fn a_wall_foot_off_the_axis_and_low_is_caught_by_the_gap() {
        let low = (0.01_f64 * 0.01 - 0.0099 * 0.0099).sqrt();
        let turned = profile(
            &[Point3::new(0.01, 0.0, 0.0), Point3::new(-0.0099, 0.0, low)],
            &[],
        );
        let receiving = profile(
            &[Point3::new(0.01, 0.0, 0.0), Point3::new(0.0, 0.0, 0.01)],
            &[],
        );
        let gap = turned_gap(&turned, &receiving).unwrap_or(0.0);
        assert!(gap > FIT, "{gap}");
        assert!((gap - 0.0131).abs() < 1e-4, "{gap}");
    }

    /// A line through a block is clipped to its slabs; one beside it misses.
    #[test]
    fn a_line_through_a_block_is_clipped_to_it() {
        let cut = WallCut::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0), 1.0).unwrap();
        let [a, b] = cut
            .span_of(Point3::new(-5.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0), 0.0)
            .unwrap();
        assert_eq!([a, b], [5.0, 6.0]);
        assert!(cut.holds(Point3::new(0.5, 1.9, -1.9), 0.0));
        assert!(!cut.holds(Point3::new(-0.1, 0.0, 0.0), 0.0));
        assert!(
            cut.span_of(Point3::new(-5.0, 3.0, 0.0), Vec3::new(1.0, 0.0, 0.0), 0.0)
                .is_none()
        );
    }
}
