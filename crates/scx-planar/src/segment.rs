// Written for solidcorex. Apache-2.0.
//! A profile's segment: a straight line, a circular or elliptical arc, or a cubic Bézier
//! between two given points, or a whole circle, which is a loop on its own.

use scx_num::frame::Sense;
use scx_num::vector2d::{Point2, Vec2};

/// A segment of a profile loop, from `start` to `end`.
///
/// The ends are data, not computed: closure and touching between segments are decided on
/// the points given, so a profile whose joints are exact stays exact (research 72 §14.6).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Segment {
    /// The straight segment.
    Line {
        /// First end.
        start: Point2,
        /// Second end.
        end: Point2,
    },
    /// The circular arc about `centre` from `start` to `end`: counter-clockwise for
    /// [`Sense::Forward`] (about the plane's z axis), clockwise for [`Sense::Reversed`]. The
    /// ends lie on one circle within the resolution. Equal ends are a degenerate arc, not
    /// a whole circle: that is [`Segment::Circle`].
    Arc {
        /// The circle's centre.
        centre: Point2,
        /// First end.
        start: Point2,
        /// Second end.
        end: Point2,
        /// The sense of travel about the centre.
        sense: Sense,
    },
    /// The whole circle about `centre` of `radius`, counter-clockwise for
    /// [`Sense::Forward`]: a loop on its own, with no ends. Its seam, where
    /// [`Segment::start`] and [`Segment::end`] put it, is the point `centre + (radius, 0)`.
    Circle {
        /// The centre.
        centre: Point2,
        /// The radius, above the resolution.
        radius: f64,
        /// The sense of travel about the centre.
        sense: Sense,
    },
    /// The arc of the ellipse `centre + major cos φ + ratio perp(major) sin φ` (`perp` the
    /// quarter turn counter-clockwise) from `start` to `end`: `φ` rising for
    /// [`Sense::Forward`] (counter-clockwise), falling for [`Sense::Reversed`]. The ends lie
    /// on the ellipse within the resolution; the segment stands for the ellipse between
    /// their parameters `φ = atan2(y / b, x / a)` in the ellipse's axes. Equal ends are a
    /// degenerate arc: a whole ellipse is two arcs.
    Ellipse {
        /// The ellipse's centre.
        centre: Point2,
        /// The semi-axis along `φ = 0`, its length `a`.
        major: Vec2,
        /// `b / a`, the other semi-axis's length over `major`'s (any positive ratio: above
        /// 1 the `major` axis is the shorter one).
        ratio: f64,
        /// First end.
        start: Point2,
        /// Second end.
        end: Point2,
        /// The sense of travel about the centre.
        sense: Sense,
    },
    /// The polynomial cubic Bézier `(1-s)^3 start + 3 (1-s)^2 s c1 + 3 (1-s) s^2 c2 + s^3 end`,
    /// `s` from 0 to 1: a non-rational NURBS span. Its tangent must keep within an open half
    /// turn (its control polygon's legs within one open half-plane of directions), so it
    /// never crosses itself.
    Cubic {
        /// First end.
        start: Point2,
        /// The control point after `start`.
        c1: Point2,
        /// The control point before `end`.
        c2: Point2,
        /// Second end.
        end: Point2,
    },
}

impl Segment {
    /// The straight segment from `start` to `end`.
    #[must_use]
    pub const fn line(start: Point2, end: Point2) -> Self {
        Self::Line { start, end }
    }

    /// The arc about `centre` from `start` to `end`, counter-clockwise when `sense` is
    /// [`Sense::Forward`].
    #[must_use]
    pub const fn arc(centre: Point2, start: Point2, end: Point2, sense: Sense) -> Self {
        Self::Arc {
            centre,
            start,
            end,
            sense,
        }
    }

    /// The whole circle about `centre` of `radius`, counter-clockwise when `sense` is
    /// [`Sense::Forward`].
    #[must_use]
    pub const fn circle(centre: Point2, radius: f64, sense: Sense) -> Self {
        Self::Circle {
            centre,
            radius,
            sense,
        }
    }

    /// The arc of the ellipse about `centre` with semi-axis `major` and the other semi-axis
    /// `ratio` times its length, from `start` to `end`, counter-clockwise when `sense` is
    /// [`Sense::Forward`].
    #[must_use]
    pub const fn ellipse(
        centre: Point2,
        major: Vec2,
        ratio: f64,
        [start, end]: [Point2; 2],
        sense: Sense,
    ) -> Self {
        Self::Ellipse {
            centre,
            major,
            ratio,
            start,
            end,
            sense,
        }
    }

    /// The cubic Bézier from `start` to `end` with inner control points `c1` and `c2`.
    #[must_use]
    pub const fn cubic(start: Point2, c1: Point2, c2: Point2, end: Point2) -> Self {
        Self::Cubic { start, c1, c2, end }
    }

    /// Whether it is an ellipse arc or a cubic: a segment the offset, the Boolean and the
    /// join do not take (they refuse it by name), and a taper builds as a drafted wall.
    #[must_use]
    pub const fn is_general(&self) -> bool {
        matches!(self, Self::Ellipse { .. } | Self::Cubic { .. })
    }

    /// The point at `s` in `[0, 1]` along it, the one parameter every kind shares: a line's
    /// fraction of its length, an arc's, a circle's or an ellipse arc's fraction of its
    /// sweep (an ellipse's parameter `φ` running from its start's to its end's), a cubic's
    /// Bernstein parameter.
    #[must_use]
    pub fn point_at(&self, s: f64) -> Point2 {
        crate::general::Param::of(self).at(s)
    }

    /// The derivative along it at `s` in `[0, 1]`, by the parameter of
    /// [`Segment::point_at`]: it points the way the segment runs.
    #[must_use]
    pub fn derivative_at(&self, s: f64) -> Vec2 {
        let d = crate::general::Param::of(self).deriv(crate::cert::Iv::exact(s));
        Vec2::new(d.x.0.mid(), d.y.0.mid())
    }

    /// An ellipse arc's parameter `φ` at its start and its signed sweep (positive
    /// counter-clockwise), the arc being `centre + A cos φ + B sin φ` with `A` its major
    /// axis and `B` that turned a quarter turn counter-clockwise and scaled by its ratio, as
    /// a region reads it ([`Segment::point_at`]); `None` for any other kind.
    #[must_use]
    pub fn ellipse_angles(&self) -> Option<(f64, f64)> {
        match *self {
            Self::Ellipse {
                centre,
                major,
                ratio,
                start,
                end,
                sense,
            } => {
                let p0 = crate::general::ellipse_phi(centre, major, ratio, start);
                let p1 = crate::general::ellipse_phi(centre, major, ratio, end);
                Some((p0, crate::general::sweep(p0, p1, sense)))
            }
            _ => None,
        }
    }

    /// Where it starts: a circle's seam.
    #[must_use]
    pub const fn start(&self) -> Point2 {
        match *self {
            Self::Line { start, .. }
            | Self::Arc { start, .. }
            | Self::Ellipse { start, .. }
            | Self::Cubic { start, .. } => start,
            Self::Circle { centre, radius, .. } => seam(centre, radius),
        }
    }

    /// Where it ends: a circle's seam, where it starts.
    #[must_use]
    pub const fn end(&self) -> Point2 {
        match *self {
            Self::Line { end, .. }
            | Self::Arc { end, .. }
            | Self::Ellipse { end, .. }
            | Self::Cubic { end, .. } => end,
            Self::Circle { centre, radius, .. } => seam(centre, radius),
        }
    }

    /// The same segment moved by `by`: every point, centre and control point shifted, the
    /// axes, radius and sense kept.
    #[must_use]
    pub fn translated(&self, by: Vec2) -> Self {
        match *self {
            Self::Line { start, end } => Self::line(start + by, end + by),
            Self::Arc {
                centre,
                start,
                end,
                sense,
            } => Self::arc(centre + by, start + by, end + by, sense),
            Self::Circle {
                centre,
                radius,
                sense,
            } => Self::circle(centre + by, radius, sense),
            Self::Ellipse {
                centre,
                major,
                ratio,
                start,
                end,
                sense,
            } => Self::ellipse(centre + by, major, ratio, [start + by, end + by], sense),
            Self::Cubic { start, c1, c2, end } => {
                Self::cubic(start + by, c1 + by, c2 + by, end + by)
            }
        }
    }

    /// A length the segment does not exceed: a line's, an arc's and a circle's own (the
    /// radius times the angle swept), an elliptical arc's longer semi-axis times its swept
    /// angle, a cubic's control polygon (the curve lies in the polygon's convex hull, so is
    /// no longer).
    #[must_use]
    pub fn length_bound(&self) -> f64 {
        match *self {
            Self::Line { start, end } => start.distance(end),
            Self::Arc {
                centre,
                start,
                end,
                sense,
            } => {
                let r = start.distance(centre).max(end.distance(centre));
                r * crate::winding::arc_sweep(centre, start, end, sense).abs()
            }
            Self::Circle { radius, .. } => core::f64::consts::TAU * radius,
            Self::Ellipse { major, ratio, .. } => {
                let sweep = self
                    .ellipse_angles()
                    .map_or(core::f64::consts::TAU, |(_, sweep)| sweep.abs());
                major.length() * ratio.max(1.0) * sweep
            }
            Self::Cubic { start, c1, c2, end } => {
                start.distance(c1) + c1.distance(c2) + c2.distance(end)
            }
        }
    }

    /// The same point set traversed the other way.
    #[must_use]
    pub fn reversed(&self) -> Self {
        match *self {
            Self::Line { start, end } => Self::line(end, start),
            Self::Arc {
                centre,
                start,
                end,
                sense,
            } => Self::arc(centre, end, start, sense.reversed()),
            Self::Circle {
                centre,
                radius,
                sense,
            } => Self::circle(centre, radius, sense.reversed()),
            Self::Ellipse {
                centre,
                major,
                ratio,
                start,
                end,
                sense,
            } => Self::ellipse(centre, major, ratio, [end, start], sense.reversed()),
            Self::Cubic { start, c1, c2, end } => Self::cubic(end, c2, c1, start),
        }
    }

    /// The same segment ending at `end` instead: a circle has no end to move.
    pub(crate) const fn with_end(self, end: Point2) -> Self {
        match self {
            Self::Line { start, .. } => Self::line(start, end),
            Self::Arc {
                centre,
                start,
                sense,
                ..
            } => Self::arc(centre, start, end, sense),
            Self::Ellipse {
                centre,
                major,
                ratio,
                start,
                sense,
                ..
            } => Self::ellipse(centre, major, ratio, [start, end], sense),
            Self::Cubic { start, c1, c2, .. } => Self::cubic(start, c1, c2, end),
            Self::Circle { .. } => self,
        }
    }

    /// Every coordinate it holds, a circle's radius and an ellipse's ratio among them.
    pub(crate) const fn coordinates(&self) -> [f64; 9] {
        match *self {
            Self::Line { start, end } => [start.x, start.y, end.x, end.y, 0.0, 0.0, 0.0, 0.0, 0.0],
            Self::Arc {
                centre, start, end, ..
            } => [
                start.x, start.y, end.x, end.y, centre.x, centre.y, 0.0, 0.0, 0.0,
            ],
            Self::Circle { centre, radius, .. } => {
                [centre.x, centre.y, radius, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
            }
            Self::Ellipse {
                centre,
                major,
                ratio,
                start,
                end,
                ..
            } => [
                start.x, start.y, end.x, end.y, centre.x, centre.y, major.x, major.y, ratio,
            ],
            Self::Cubic { start, c1, c2, end } => {
                [start.x, start.y, c1.x, c1.y, c2.x, c2.y, end.x, end.y, 0.0]
            }
        }
    }
}

/// A circle's seam: the point at angle 0.
const fn seam(centre: Point2, radius: f64) -> Point2 {
    Point2::new(centre.x + radius, centre.y)
}
