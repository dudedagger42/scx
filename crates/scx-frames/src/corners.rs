// Written for solidcorex. Apache-2.0.
//! A section's corners (research 86 §4, task FR5): how its outline turns at each joint, which
//! of its arcs are inside corners' fillets, and how far a line leaves the box round a section.
//! The measures a member's fit is decided on: an open section (an angle, a channel, a beam)
//! against a closed one (a tube, a bar), an inside fillet that squaring would cut into, the
//! far side of the members an end fits against.
//!
//! **The outline** is a [`Region`]'s outer loop, so it is closed, simple and counter-clockwise
//! already (the region reversed it if it was drawn clockwise). The material is then on the left
//! of travel, and a joint turning left is a convex corner of the material, one turning right an
//! inside corner. No winding sum is needed (the pin summed chord areas, which mis-signs an
//! outline made mostly of arcs).
//!
//! **A turn** ([`Turn`]) is the signed angle from the tangent a segment arrives with to the one
//! the next leaves with, `atan2(cross, dot)` in `(-pi, pi]`: positive convex, negative inside,
//! zero smooth. It is scale-free where the pin's `(b - a) x (d - c) * winding` grew with the
//! side lengths. Whether a negative turn *matters* is a geometric rule on the region's own
//! resolution, in place of the pin's `-1e-9`: it is an inside corner when the sideways
//! deviation it makes over the shorter adjacent side, `|angle| * reach`, exceeds the zone.
//! A kink of `1e-12` rad on a 100 mm side is the same place as straight; one of `1e-3` is not.
//!
//! **An inward arc** is an arc or ellipse arc turning against the loop (reversed sense): an
//! inside corner's fillet. The whole turning of the outline closes: the joint turns plus the
//! arcs' signed sweeps add up to a full turn, `2 pi` (the turning number of a simple closed
//! curve), which is the truth the tests check.
//!
//! **The box** ([`SectionBox`], [`Passage`]): the rectangle of a section extended without end
//! along its normal. A line's passage through it is the interval of the line's parameter inside
//! both slabs, closed form `(side - end) . n / (t . n)` per slab. A slab the line runs exactly
//! along never stops it (the pin treated `|t . n| <= 1e-9` so, and a line outside the slab
//! counted as inside); a line nearly along it just has a very far crossing, which is the
//! geometry.
//!
//! | Rust                        | The pin's (`solidcore-ops` `section_corners`, kernel `query::section_corners`) |
//! |-----------------------------|----------------------------------------------------------------|
//! | [`corners`], [`Corners`]    | `measure_corner_turns`, `CornerTurns`                           |
//! | [`Corners::inward_arcs`]    | `inward_arcs`, `inside_corner_arcs`                             |
//! | [`Corners::is_open`]        | `is_open` (its `INWARD` tolerance becomes the region's zone)    |
//! | [`Corners::sharpest`]       | `sharpest_turn` (an angle, not a length-scaled cross product)   |
//! | [`SectionBox`], [`SectionBox::passage`], [`Passage::exit`] | `exit_through_box`        |
//! | [`SectionBox::reach`]       | `reach_through_box`, `slab_exits`, `nearest`                    |
//! | [`RoundBar`], [`RoundBar::exit`] | `exit_through_round`                                       |
//! | [`reach_through_rounds`]    | `reach_through_rounds`                                          |
//!
//! **The reach** of a member's end ([`SectionBox::reach`], [`reach_through_rounds`]): the
//! farthest any point of its section runs on along the member before it leaves the box round
//! another's section, or the round bar about another's line, the pin's #23490. A point's exit
//! from a box is the nearer of its two slabs' far crossings, each affine in the point, so over
//! a rectangle it is greatest at a corner or where an edge crosses the line on which the two
//! are equal. A point's exit from a bar is the farther root of a quadratic, concave along an
//! edge, so it is greatest at an end of the edge, where its derivative is zero, or where the
//! line just touches the bar, each a root of a quadratic in the edge's parameter. As for the
//! passage, a slab or a bar the line runs exactly along never stops it, where the pin took
//! `1e-9` of the direction's square part as along: a line nearly along it has a far crossing,
//! which is the geometry.
//!
//! Not ported: the winding sum (the region is already counter-clockwise), the record types.

use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::units::Resolution;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, UnitVec3, Vec3, sqrt};
use scx_planar::{Region, Segment};

/// Why corners were not measured or a box not made: one typed cause.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum CornersError {
    /// The outline's segment `segment` is a cubic Bezier: its bend has no one sense, and the
    /// planar Boolean and offset refuse it too. Arcs and ellipse arcs are measured.
    General {
        /// The segment's index in the outer loop.
        segment: usize,
    },
    /// A number of the box or the line is not finite.
    NotFinite,
    /// The direction has no length (below what a direction needs).
    ZeroDirection,
    /// Side `side` (0: `a -> b`, 1: `a -> d`) of the box is no longer than the resolution.
    DegenerateBox {
        /// The side.
        side: usize,
    },
    /// The four corners are not a rectangle: the farthest corner is `deviation` from
    /// `b + d - a`, or the sides are `deviation` from square, more than the resolution.
    NotRectangle {
        /// The deviation (mm).
        deviation: f64,
    },
    /// A round bar the end lies in has a radius that is not finite and positive.
    Radius {
        /// The radius (mm).
        radius: f64,
    },
    /// The farthest reach asked is negative.
    Most {
        /// The reach (mm).
        most: f64,
    },
}

impl CornersError {
    /// The kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::General { .. } => ErrorKind::Unsupported,
            _ => ErrorKind::Refused,
        }
    }

    /// The stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::General { .. } => "general",
            Self::NotFinite => "not_finite",
            Self::ZeroDirection => "zero_direction",
            Self::DegenerateBox { .. } => "degenerate_box",
            Self::NotRectangle { .. } => "not_rectangle",
            Self::Radius { .. } => "radius",
            Self::Most { .. } => "most",
        }
    }
}

impl core::fmt::Display for CornersError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::General { segment } => {
                write!(
                    f,
                    "outline segment {segment} is a cubic, which has no one bend"
                )
            }
            Self::NotFinite => write!(f, "a number is not finite"),
            Self::ZeroDirection => write!(f, "the direction has no length"),
            Self::DegenerateBox { side } => {
                write!(f, "side {side} of the box is no longer than the resolution")
            }
            Self::NotRectangle { deviation } => {
                write!(f, "the corners are {deviation} from a rectangle")
            }
            Self::Radius { radius } => {
                write!(
                    f,
                    "a round bar's radius {radius} is not finite and positive"
                )
            }
            Self::Most { most } => write!(f, "the farthest reach {most} is negative"),
        }
    }
}

impl core::error::Error for CornersError {}

/// How the outline turns at one joint.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Turn {
    /// The index of the segment that leaves the joint (the one before it arrives).
    pub joint: usize,
    /// Where the joint is.
    pub at: Point2,
    /// The signed turn from the arriving tangent to the leaving one (radians, `(-pi, pi]`):
    /// positive convex, negative inside, zero smooth.
    pub angle: f64,
    /// The sideways deviation the turn makes over the shorter adjacent side, `|angle|` times
    /// the shorter chord (mm). The turn is a corner, not a smooth joint, when this exceeds the
    /// resolution's zone.
    pub reach: f64,
    /// A negative turn with `reach` above the zone: an inside corner with no fillet.
    pub inside: bool,
}

/// How a section's outline turns: every joint's [`Turn`], and which segments are inward arcs.
#[derive(Debug, Clone, PartialEq)]
pub struct Corners {
    turns: Vec<Turn>,
    inward: Vec<bool>,
    arc_sweeps: f64,
}

/// Measure how `region`'s outer loop turns at its corners. A joint of a whole circle (its one
/// segment closes on itself) is smooth and has no turn.
///
/// # Errors
///
/// [`CornersError::General`] for a cubic segment.
pub fn corners(region: &Region) -> Result<Corners, CornersError> {
    let segs = region.outer().segments();
    let zone = region.resolution().zone().mm();
    if let Some(i) = segs.iter().position(|s| matches!(s, Segment::Cubic { .. })) {
        return Err(CornersError::General { segment: i });
    }
    let inward = segs
        .iter()
        .map(|s| bend_sense(s) == Some(Sense::Reversed))
        .collect();
    let arc_sweeps = segs.iter().map(sweep).sum();
    let n = segs.len();
    let mut turns = Vec::new();
    if n > 1 {
        for (a, (next, b)) in segs.iter().zip(segs.iter().enumerate().cycle().skip(1)) {
            let (t0, t1) = (a.derivative_at(1.0), b.derivative_at(0.0));
            let angle = fmath::atan2(cross(t0, t1), t0.dot(t1));
            let reach = angle.abs() * chord(a).min(chord(b));
            turns.push(Turn {
                joint: next,
                at: b.start(),
                angle,
                reach,
                inside: angle < 0.0 && reach > zone,
            });
        }
    }
    Ok(Corners {
        turns,
        inward,
        arc_sweeps,
    })
}

fn cross(a: Vec2, b: Vec2) -> f64 {
    a.x * b.y - a.y * b.x
}

fn chord(s: &Segment) -> f64 {
    s.start().distance(s.end())
}

/// The sense an arc, circle or ellipse arc turns in.
fn bend_sense(s: &Segment) -> Option<Sense> {
    match *s {
        Segment::Arc { sense, .. }
        | Segment::Circle { sense, .. }
        | Segment::Ellipse { sense, .. } => Some(sense),
        _ => None,
    }
}

/// An arc's signed turning (counter-clockwise positive): the tangent's turn along it.
fn sweep(s: &Segment) -> f64 {
    match *s {
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let (u, v) = (
                Vec2::new(start.x - centre.x, start.y - centre.y),
                Vec2::new(end.x - centre.x, end.y - centre.y),
            );
            let mut a = fmath::atan2(cross(u, v), u.dot(v));
            match sense {
                Sense::Forward if a < 0.0 => a += core::f64::consts::TAU,
                Sense::Reversed if a > 0.0 => a -= core::f64::consts::TAU,
                _ => {}
            }
            a
        }
        Segment::Circle { sense, .. } => match sense {
            Sense::Forward => core::f64::consts::TAU,
            Sense::Reversed => -core::f64::consts::TAU,
        },
        _ => 0.0,
    }
}

impl Corners {
    /// Every joint's turn, in loop order (none for a lone circle).
    #[must_use]
    pub fn turns(&self) -> &[Turn] {
        &self.turns
    }

    /// For each outline segment, whether it is an inside corner's fillet: an arc turning against
    /// the loop (an angle's or a channel's root). Squaring it would cut into the material.
    #[must_use]
    pub fn inward_arcs(&self) -> &[bool] {
        &self.inward
    }

    /// The joints that are inside corners with no fillet, in loop order.
    pub fn inside_joints(&self) -> impl Iterator<Item = &Turn> {
        self.turns.iter().filter(|t| t.inside)
    }

    /// The turn most against the loop, if any joint turns against it at all (the pin's
    /// `sharpest_turn`, as an angle).
    #[must_use]
    pub fn sharpest(&self) -> Option<&Turn> {
        self.turns
            .iter()
            .filter(|t| t.angle < 0.0)
            .min_by(|a, b| a.angle.total_cmp(&b.angle))
    }

    /// Whether the section is open, like an angle, a channel or a beam: some arc is an inside
    /// fillet or some joint an inside corner. A tube's or a bar's never is.
    #[must_use]
    pub fn is_open(&self) -> bool {
        self.inward.iter().any(|a| *a) || self.turns.iter().any(|t| t.inside)
    }

    /// The outline's whole turning, joint turns plus the arcs' sweeps (radians). A simple
    /// closed counter-clockwise curve turns exactly once, `2 pi`; a straight-sided outline
    /// has no arc sweeps, and an ellipse arc's sweep is not summed (a conic's turning is not
    /// its centre angle), so the identity holds for lines and circular arcs.
    #[must_use]
    pub fn total_turning(&self) -> f64 {
        self.turns.iter().map(|t| t.angle).sum::<f64>() + self.arc_sweeps
    }
}

/// The rectangle round a section, extended without end along its normal: a box with two slabs.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SectionBox {
    origin: Point3,
    axes: [UnitVec3; 2],
    length: [f64; 2],
}

/// The part of a line inside a [`SectionBox`]: its parameter (distance, for a unit direction)
/// from `end` runs over `[enter, exit]`. A line along both slabs and inside them is inside
/// everywhere: `-inf` and `inf`. A line that misses the box has `enter > exit`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Passage {
    /// Where the line enters the box (`-inf` when it never does).
    pub enter: f64,
    /// Where the line leaves the box (`inf` when it never does).
    pub exit: f64,
}

impl Passage {
    /// Whether the line is inside the box anywhere (a touch counts).
    #[must_use]
    pub fn hits(&self) -> bool {
        self.enter <= self.exit
    }

    /// How far along the direction from `end` the line leaves the box: `None` when it never
    /// does (along both slabs) or misses the box (the pin's `exit_through_box`, which
    /// answers otherwise: `bug:ray-along-box-never-leaves`).
    #[must_use]
    pub fn exit(&self) -> Option<f64> {
        (self.hits() && self.exit.is_finite()).then_some(self.exit)
    }
}

impl SectionBox {
    /// The box through the rectangle `rect` (corners in order `a, b, c, d`, sides `a -> b` and
    /// `a -> d`) at resolution `res`.
    ///
    /// # Errors
    ///
    /// [`CornersError::NotFinite`], [`CornersError::DegenerateBox`] for a side no longer than the
    /// resolution, [`CornersError::NotRectangle`] when `c` is off `b + d - a` or the sides are
    /// off square by more than the resolution.
    pub fn new(rect: [Point3; 4], res: Resolution) -> Result<Self, CornersError> {
        if !rect.iter().all(|p| p.is_finite()) {
            return Err(CornersError::NotFinite);
        }
        let zone = res.zone().mm();
        let [a, b, c, d] = rect;
        let side = |i: usize, v: Vec3| {
            let len = v.length();
            if !(len > zone) {
                return Err(CornersError::DegenerateBox { side: i });
            }
            let n = v
                .normalized()
                .ok_or(CornersError::DegenerateBox { side: i })?;
            Ok((n, len))
        };
        let ((n0, l0), (n1, l1)) = (side(0, b - a)?, side(1, d - a)?);
        let (axes, length) = ([n0, n1], [l0, l1]);
        // The far corner and the squareness are both lengths: how far `c` is from the
        // parallelogram's, and the second side's component along the first.
        let off = (c - (a + (b - a) + (d - a))).length();
        let skew = (d - a).dot(n0.as_vec()).abs();
        let deviation = off.max(skew);
        if !(deviation <= zone) {
            return Err(CornersError::NotRectangle { deviation });
        }
        Ok(Self {
            origin: a,
            axes,
            length,
        })
    }

    /// The part of the line through `end` along `toward` inside the box.
    ///
    /// # Errors
    ///
    /// [`CornersError::NotFinite`] for a non-finite `end` or `toward`,
    /// [`CornersError::ZeroDirection`] for a `toward` with no length.
    pub fn passage(&self, end: Point3, toward: Vec3) -> Result<Passage, CornersError> {
        if !end.is_finite() || !toward.is_finite() {
            return Err(CornersError::NotFinite);
        }
        let t = toward.normalized().ok_or(CornersError::ZeroDirection)?;
        let from = end - self.origin;
        let mut enter = f64::NEG_INFINITY;
        let mut exit = f64::INFINITY;
        for (n, len) in self.axes.iter().zip(self.length) {
            let s = from.dot(n.as_vec());
            let rate = t.as_vec().dot(n.as_vec());
            if rate == 0.0 {
                if !(0.0..=len).contains(&s) {
                    return Ok(Passage {
                        enter: f64::INFINITY,
                        exit: f64::NEG_INFINITY,
                    });
                }
                continue;
            }
            let (p, q) = ((0.0 - s) / rate, (len - s) / rate);
            enter = enter.max(p.min(q));
            exit = exit.min(p.max(q));
        }
        Ok(Passage { enter, exit })
    }

    /// The far crossing of each slab by the line through `p` along unit `t`, `None` for a slab
    /// it runs exactly along: affine in `p` (the pin's `slab_exits`).
    fn slab_exits(&self, p: Point3, t: UnitVec3) -> [Option<f64>; 2] {
        let from = p - self.origin;
        let mut out = [None; 2];
        for ((o, n), len) in out.iter_mut().zip(&self.axes).zip(self.length) {
            let rate = t.as_vec().dot(n.as_vec());
            if rate != 0.0 {
                let s = from.dot(n.as_vec());
                *o = Some(((0.0 - s) / rate).max((len - s) / rate));
            }
        }
        out
    }

    /// The farthest any point of a member's end leaves the box along `toward`: over `end` and
    /// the rectangles `sections` (each one's corners in order, placed square to the line at
    /// `end`), a point's exit the nearer of its two slab crossings ([`Passage::exit`] for a
    /// point whose line meets the box). `None` where every point's line runs along both slabs
    /// (the pin's `reach_through_box`, #23490).
    ///
    /// # Errors
    ///
    /// [`CornersError::NotFinite`] for a non-finite `end`, `toward` or corner,
    /// [`CornersError::ZeroDirection`] for a `toward` with no length.
    pub fn reach(
        &self,
        end: Point3,
        toward: Vec3,
        sections: &[[Point3; 4]],
    ) -> Result<Option<f64>, CornersError> {
        if !(end.is_finite()
            && toward.is_finite()
            && sections.iter().flatten().all(|p| p.is_finite()))
        {
            return Err(CornersError::NotFinite);
        }
        let t = toward.normalized().ok_or(CornersError::ZeroDirection)?;
        let exit = |p: Point3| nearest(self.slab_exits(p, t));
        let mut reach = exit(end);
        let mut take = |s: Option<f64>| {
            if let Some(s) = s.filter(|s| s.is_finite()) {
                reach = Some(reach.map_or(s, |r: f64| r.max(s)));
            }
        };
        for section in sections {
            for (&p, &q) in section.iter().zip(section.iter().cycle().skip(1)) {
                take(exit(p));
                // Where the two slab crossings are equal along the edge `p + u (q - p)`.
                if let ([Some(p1), Some(p2)], [Some(q1), Some(q2)]) =
                    (self.slab_exits(p, t), self.slab_exits(q, t))
                {
                    let u = (p2 - p1) / ((q1 - p1) - (q2 - p2));
                    if u > 0.0 && u < 1.0 {
                        take(exit(p + (q - p) * u));
                    }
                }
            }
        }
        Ok(reach)
    }
}

/// The nearer of two slab crossings, `None` where the line runs along both.
fn nearest([x, y]: [Option<f64>; 2]) -> Option<f64> {
    match (x, y) {
        (Some(x), Some(y)) => Some(x.min(y)),
        (one, None) | (None, one) => one,
    }
}

/// A round bar: the cylinder of `radius` about the line through `a` and `b`, without end.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RoundBar {
    /// One end of the axis.
    pub a: Point3,
    /// The other end of the axis.
    pub b: Point3,
    /// The radius (mm).
    pub radius: f64,
}

impl RoundBar {
    /// How far along `toward` from `start` its line leaves the bar: the farther root `s` of
    /// `|((start + s t) - a)⊥| = radius`, `t` the unit `toward` and `⊥` the part square to the
    /// axis (the pin's `exit_through_round`). `None` where the line misses the bar, runs
    /// exactly along it, or the axis's ends are one point.
    ///
    /// # Errors
    ///
    /// [`CornersError::NotFinite`] for a non-finite `start`, `toward` or axis end,
    /// [`CornersError::ZeroDirection`] for a `toward` with no length, [`CornersError::Radius`]
    /// for a radius not finite and positive.
    pub fn exit(&self, start: Point3, toward: Vec3) -> Result<Option<f64>, CornersError> {
        if !(self.radius.is_finite() && self.radius > 0.0) {
            return Err(CornersError::Radius {
                radius: self.radius,
            });
        }
        if !(start.is_finite() && toward.is_finite() && self.a.is_finite() && self.b.is_finite()) {
            return Err(CornersError::NotFinite);
        }
        let t = toward.normalized().ok_or(CornersError::ZeroDirection)?;
        let Some(w) = (self.b - self.a).normalized() else {
            return Ok(None);
        };
        let square = |v: Vec3| v - w.as_vec() * v.dot(w.as_vec());
        let p = square(start - self.a);
        let c = square(t.as_vec());
        let aa = c.dot(c);
        if aa == 0.0 {
            return Ok(None);
        }
        let bb = 2.0 * p.dot(c);
        let cc = p.dot(p) - self.radius * self.radius;
        let disc = bb * bb - 4.0 * aa * cc;
        if disc < 0.0 {
            return Ok(None);
        }
        let s = (-bb + sqrt(disc)) / (2.0 * aa);
        Ok(s.is_finite().then_some(s))
    }
}

/// How far past `end` along `toward` a member's end is built to leave the round bars `rounds`
/// that `end` lies in: the farthest any point of its section runs on before it leaves such a
/// bar's far side, the section bounded by `sections` (each a rectangle's corners in order,
/// placed square to the line at `end`), and `end` itself. Bars `end` lies outside of are not
/// met. At least 0, at most `most` (the member's own length: a far side that far off is no
/// joint its end makes). The pin's `reach_through_rounds` (#23490).
///
/// Along an edge `p(u) = P + u E` a point's exit is concave in `u`: greatest at an end, where
/// its derivative is zero (`(m.k)^2 = beta^2 (|c|^2 r^2 - |m|^2)`), or where the line just
/// touches the bar (`|m|^2 = |c|^2 r^2`), with `m = c x q(u)`, `k = c x E⊥`, `beta = c.E⊥`, `c`
/// the direction's part square to the axis. Each is a root of a quadratic in `u`, taken with
/// its vertex too: a double root rounds its discriminant below 0 as often as above, and the
/// vertex is where it lies. Every candidate is a point of the edge, so an extra one never makes
/// the reach too far.
///
/// # Errors
///
/// [`CornersError::NotFinite`] for a non-finite `end`, `toward`, `most` or corner,
/// [`CornersError::Most`] for a negative `most`, [`CornersError::ZeroDirection`] for a
/// `toward` with no length, [`CornersError::Radius`] for a bad radius of a bar `end` lies in.
pub fn reach_through_rounds(
    end: Point3,
    toward: Vec3,
    sections: &[[Point3; 4]],
    rounds: &[RoundBar],
    most: f64,
) -> Result<f64, CornersError> {
    if !(end.is_finite()
        && toward.is_finite()
        && most.is_finite()
        && sections.iter().flatten().all(|p| p.is_finite()))
    {
        return Err(CornersError::NotFinite);
    }
    if most < 0.0 {
        return Err(CornersError::Most { most });
    }
    let t = toward.normalized().ok_or(CornersError::ZeroDirection)?;
    let mut reach = 0.0_f64;
    for bar in rounds {
        // The nearest point of the axis's segment to `end`: a bar the end isn't in is not met.
        let axis = bar.b - bar.a;
        let aa = axis.dot(axis);
        let along = if aa > 0.0 {
            ((end - bar.a).dot(axis) / aa).clamp(0.0, 1.0)
        } else {
            0.0
        };
        let off = end - (bar.a + axis * along);
        let gap = off.length();
        if gap.is_nan() || gap > bar.radius {
            continue;
        }
        if !(bar.radius.is_finite() && bar.radius > 0.0) {
            return Err(CornersError::Radius { radius: bar.radius });
        }
        let Some(w) = axis.normalized() else { continue };
        let square = |v: Vec3| v - w.as_vec() * v.dot(w.as_vec());
        let c = square(t.as_vec());
        let cc = c.dot(c);
        if cc == 0.0 {
            continue;
        }
        let rr = cc * bar.radius * bar.radius;
        // The exit of a point whose part square to the axis, from the axis, is `q`.
        let exit = |q: Vec3| {
            let m = c.cross(q);
            let d = rr - m.dot(m);
            (d >= 0.0)
                .then(|| (-c.dot(q) + sqrt(d)) / cc)
                .filter(|s| s.is_finite())
        };
        if let Some(s) = exit(square(end - bar.a)) {
            reach = reach.max(s);
        }
        for rect in sections {
            for (&p, &next) in rect.iter().zip(rect.iter().cycle().skip(1)) {
                let e = square(next - p);
                let q0 = square(p - bar.a);
                let (m0, k, beta) = (c.cross(q0), c.cross(e), c.dot(e));
                let (kk, mk, m0m0) = (k.dot(k), m0.dot(k), m0.dot(m0));
                let mut us = vec![0.0, 1.0];
                let mut roots = |qa: f64, qb: f64, qc: f64| {
                    // (the pin's guard against a vanishing leading coefficient)
                    if qa.abs() > 1e-300 {
                        us.push(-qb / (2.0 * qa));
                        let disc = qb * qb - 4.0 * qa * qc;
                        if disc >= 0.0 {
                            let r = sqrt(disc);
                            us.extend([(-qb - r) / (2.0 * qa), (-qb + r) / (2.0 * qa)]);
                        }
                    }
                };
                // Where the exit's derivative along the edge is zero.
                roots(
                    kk * (kk + beta * beta),
                    2.0 * mk * (kk + beta * beta),
                    mk * mk - beta * beta * (rr - m0m0),
                );
                // Where the line just touches the bar.
                roots(kk, 2.0 * mk, m0m0 - rr);
                for u in us.into_iter().filter(|u| (0.0..=1.0).contains(u)) {
                    if let Some(s) = exit(q0 + e * u) {
                        reach = reach.max(s);
                    }
                }
            }
        }
    }
    Ok(reach.max(0.0).min(most))
}
