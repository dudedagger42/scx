// Written for solidcorex. Apache-2.0.
//! Why a tapered extrusion was not made (research 62 §10's kinds).

use core::fmt;

use scx_brep::TableFull;
use scx_curve::CurveError;
use scx_num::budget::Stopped;
use scx_num::error::ErrorKind;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::Point3;
use scx_planar::{PastError, SegmentRef};
use scx_surface::SurfaceError;

use scx_brep::PcurveWriteError;

/// Why no body was made.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum TaperError {
    /// The input is wrong.
    Refused(TaperRefusal),
    /// The input is valid but this build does not make it.
    Unsupported(TaperUnsupported),
    /// The constructor's own fault.
    Defect(TaperDefect),
    /// A table ran out of ids.
    Full(TableFull),
    /// The caller stopped the constructor.
    Stopped(Stopped),
}

/// What is wrong with the input.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum TaperRefusal {
    /// The angle is not finite, or `|angle| >= 90°`: the one range rule.
    AngleOutOfRange {
        /// The angle, radians.
        angle: f64,
    },
    /// The region was built at a resolution other than the document's.
    Resolution {
        /// The region's.
        region: Resolution,
        /// The document's.
        document: Resolution,
    },
    /// A height is not finite, or the two are not more than the resolution apart.
    Span {
        /// The start's height.
        start: f64,
        /// The end's height.
        end: f64,
        /// The resolution.
        floor: Length,
    },
    /// The drafted wall of an ellipse arc or a cubic folds below the span's end: its offset
    /// passes a radius of curvature on its side ([`scx_surface::DraftWall`]'s fold check).
    Folds {
        /// The segment.
        segment: SegmentRef,
        /// About the height above the span's start where it folds: the radius over the
        /// slope.
        at: Length,
        /// The radius of curvature where the fold was found.
        radius: Length,
    },
}

/// What this build does not make.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum TaperUnsupported {
    /// A segment other than a line, an arc or a circle where the line-and-arc build met
    /// it. Since research 78 `TA3b` a region with an ellipse arc or a cubic takes the
    /// drafted-wall build instead, so [`extrude`](crate::extrude) does not return it.
    GeneralCurve {
        /// The segment.
        segment: SegmentRef,
    },
    /// The SSI's analytic section has no closed form for a corner's seam (a conic too
    /// long for its precision); or, in a region with an ellipse arc or a cubic, a corner
    /// other than two lines meeting (or two lines whose corner opens under
    /// [`Corner::Round`](scx_planar::Corner::Round)).
    Seam {
        /// The segment ending at the corner, and the one starting there.
        between: [SegmentRef; 2],
    },
    /// In a region with an ellipse arc or a cubic, two walls (or two parts of one) not
    /// proved apart below the span's end ([`scx_planar::walls_apart`]), or a drafted wall
    /// whose fold check stopped undecided: they may meet, and this build has no event
    /// search for them.
    Undecided {
        /// The two segments (equal for one).
        between: [SegmentRef; 2],
    },
    /// The walls of a corner [`Corner::Extend`](scx_planar::Corner::Extend) continues
    /// part below the span's end: there they no longer meet, and the rule has nothing to
    /// fill the gap with.
    CornerParts {
        /// The height above the span's start.
        at: Length,
        /// Where, in space.
        point: Point3,
        /// The segment ending at the corner, and the one starting there (of the region
        /// given, where the corner opened above an event).
        between: [SegmentRef; 2],
    },
    /// In a region with an ellipse arc or a cubic, a wall's length or an arc's radius
    /// reaches 0 below the span's end: that build has no event search and does not go on
    /// past it (a region of lines and arcs goes on in stages).
    WallsMeet {
        /// The height above the span's start.
        at: Length,
        /// Where, in space.
        point: Point3,
        /// The two segments whose walls meet (equal for an arc whose cone closes).
        between: [SegmentRef; 2],
    },
    /// Walls meet below the span's end and the section at that height makes no regions to
    /// go on from ([`PastError`]): a hole touching the outer loop at a point, which no
    /// region holds, or a meet the arrangement cannot settle.
    Past {
        /// The event's height above the span's start.
        at: Length,
        /// Where the walls meet, in space.
        point: Point3,
        /// Why.
        why: PastError,
    },
}

/// The constructor's own fault.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum TaperDefect {
    /// A part of the build failed as a constructor's would ([`scx_make::Defect`]).
    Build(scx_make::Defect),
    /// The section of two walls holds no piece through both ends of their seam.
    SeamMissing {
        /// The segment ending at the corner, and the one starting there.
        between: [SegmentRef; 2],
    },
    /// The offset's plan and its joints disagree in count.
    Plan,
}

impl TaperError {
    /// The kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Refused(_) => ErrorKind::Refused,
            Self::Unsupported(_) => ErrorKind::Unsupported,
            Self::Defect(_) => ErrorKind::Defect,
            Self::Full(_) => ErrorKind::Exhausted,
            Self::Stopped(e) => e.kind(),
        }
    }

    /// A stable name for the cause.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Refused(r) => match r {
                TaperRefusal::AngleOutOfRange { .. } => "AngleOutOfRange",
                TaperRefusal::Resolution { .. } => "Resolution",
                TaperRefusal::Span { .. } => "Span",
                TaperRefusal::Folds { .. } => "Folds",
            },
            Self::Unsupported(u) => match u {
                TaperUnsupported::GeneralCurve { .. } => "GeneralCurve",
                TaperUnsupported::Seam { .. } => "Seam",
                TaperUnsupported::Undecided { .. } => "Undecided",
                TaperUnsupported::CornerParts { .. } => "CornerParts",
                TaperUnsupported::WallsMeet { .. } => "WallsMeet",
                TaperUnsupported::Past { .. } => "Past",
            },
            Self::Defect(d) => match d {
                TaperDefect::Build(_) => "Build",
                TaperDefect::SeamMissing { .. } => "SeamMissing",
                TaperDefect::Plan => "Plan",
            },
            Self::Full(_) => "Full",
            Self::Stopped(e) => e.name(),
        }
    }
}

impl fmt::Display for TaperError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Unsupported(TaperUnsupported::WallsMeet { at, .. }) => write!(
                f,
                "two walls meet at height {} mm, past which a region with an ellipse arc or a cubic is not built",
                at.mm()
            ),
            Self::Unsupported(TaperUnsupported::CornerParts { at, .. }) => {
                write!(f, "the walls at a corner part at height {} mm", at.mm())
            }
            Self::Unsupported(TaperUnsupported::Past { at, why, .. }) => {
                write!(
                    f,
                    "walls meet at height {} mm and the section there makes no regions: {why}",
                    at.mm()
                )
            }
            Self::Refused(TaperRefusal::Folds { at, radius, .. }) => write!(
                f,
                "the drafted wall of a segment folds at about height {} mm (radius {} mm)",
                at.mm(),
                radius.mm()
            ),
            Self::Refused(TaperRefusal::AngleOutOfRange { angle }) => {
                write!(f, "taper angle {angle} rad is not within 90 degrees")
            }
            Self::Refused(TaperRefusal::Resolution { .. }) => {
                f.write_str("the region's resolution is not the document's")
            }
            Self::Refused(TaperRefusal::Span { start, end, floor }) => write!(
                f,
                "the heights {start} mm and {end} mm are not finite and more than the resolution {} mm apart",
                floor.mm()
            ),
            Self::Unsupported(TaperUnsupported::GeneralCurve { .. }) => {
                f.write_str("a wall segment of a general curve is not drafted here")
            }
            Self::Unsupported(TaperUnsupported::Seam { .. }) => {
                f.write_str("the seam of two walls has no closed form")
            }
            Self::Unsupported(TaperUnsupported::Undecided { .. }) => {
                f.write_str("where two walls meet could not be decided")
            }
            Self::Defect(TaperDefect::Build(d)) => write!(f, "a part of the build failed: {d}"),
            Self::Defect(TaperDefect::SeamMissing { .. }) => f.write_str(
                "the section of two walls holds no piece through both ends of their seam",
            ),
            Self::Defect(TaperDefect::Plan) => {
                f.write_str("the offset's plan and its joints disagree in count")
            }
            Self::Full(e) => write!(f, "{e}"),
            Self::Stopped(_) => write!(f, "the construction was stopped"),
        }
    }
}

impl core::error::Error for TaperError {}

impl From<scx_make::Defect> for TaperError {
    fn from(d: scx_make::Defect) -> Self {
        Self::Defect(TaperDefect::Build(d))
    }
}

impl From<Stopped> for TaperError {
    fn from(e: Stopped) -> Self {
        Self::Stopped(e)
    }
}

impl From<TableFull> for TaperError {
    fn from(e: TableFull) -> Self {
        Self::Full(e)
    }
}

impl From<PcurveWriteError> for TaperError {
    fn from(e: PcurveWriteError) -> Self {
        scx_make::Defect::Pcurve(e).into()
    }
}

impl From<CurveError> for TaperError {
    fn from(e: CurveError) -> Self {
        scx_make::Defect::Curve(e).into()
    }
}

impl From<SurfaceError> for TaperError {
    fn from(e: SurfaceError) -> Self {
        scx_make::Defect::Surface(e).into()
    }
}
