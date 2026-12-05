// Written for solidcorex. Apache-2.0.
//! The errors of making a body (research 62 shape; 72 S3): each has a `kind()` and a stable
//! `name()`, and its causes are typed.

use core::fmt;

use scx_brep::{Absent, FinishCause, PcurveWriteError, TableFull};
use scx_curve::CurveError;
use scx_num::budget::Stopped;
use scx_num::error::ErrorKind;
use scx_num::units::{Length, Resolution};
use scx_planar::{PlanarError, RegionBooleanError, SegmentRef};
use scx_surface::SurfaceError;

use crate::cavity::CavityFault;
use crate::frames::FrameError;
use crate::loft::LoftError;
use crate::nurbs_solid::NurbsSolidFault;
use crate::polyhedron::PolyhedronFault;
use crate::screw::ScrewFault;
use crate::spline_body::SplineBodyFault;
use crate::sweep::{LawFault, Needed};

/// Which size of a constructor is meant.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Dimension {
    /// The extent along the frame's x axis.
    X,
    /// The extent along the frame's y axis.
    Y,
    /// The extent along the frame's z axis.
    Z,
    /// A cylinder's or sphere's radius.
    Radius,
    /// A cylinder's or cone's height, along the frame's z axis.
    Height,
    /// A cone's radius on the frame's `z = 0`.
    BaseRadius,
    /// A cone's radius on `z = height`.
    TopRadius,
    /// A hollow cone's inner radius on `z = 0`.
    InnerBaseRadius,
    /// A hollow cone's inner radius on `z = height`.
    InnerTopRadius,
    /// A torus's major radius: the frame's origin to the tube's centre.
    Major,
    /// A torus's minor radius: the tube's.
    Minor,
}

impl Dimension {
    /// The stable name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::X => "x",
            Self::Y => "y",
            Self::Z => "z",
            Self::Radius => "radius",
            Self::Height => "height",
            Self::BaseRadius => "base_radius",
            Self::TopRadius => "top_radius",
            Self::InnerBaseRadius => "inner_base_radius",
            Self::InnerTopRadius => "inner_top_radius",
            Self::Major => "major",
            Self::Minor => "minor",
        }
    }
}

/// Why the input is refused: the caller can change it.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Refusal {
    /// A size is not finite, or is not above `floor`, the document's resolution. NaN is
    /// refused too.
    Size {
        /// Which size.
        dimension: Dimension,
        /// What was given (mm).
        value: f64,
        /// What it must exceed.
        floor: Length,
    },
    /// The profile is not a region: the planar layer's verdict, as it gave it.
    Profile(PlanarError),
    /// An extrusion's heights are not finite, or are not more than `floor`, the document's
    /// resolution, apart (mm).
    Span {
        /// The start height.
        start: f64,
        /// The end height.
        end: f64,
        /// What their distance must exceed.
        floor: Length,
    },
    /// The region was validated at a resolution other than the document's: its segments are
    /// proved apart, and its joints closed, at the wrong length.
    Resolution {
        /// The region's.
        region: Resolution,
        /// The document's.
        document: Resolution,
    },
    /// A hollow cone whose inner cone is not inside its outer one with a wall between: at
    /// some end the inner radius is above the outer, or is below it by no more than the
    /// resolution without being equal, or both ends are hinges (no volume).
    Annulus {
        /// The outer radii at the base and the top (mm).
        outer: [f64; 2],
        /// The inner radii (mm).
        inner: [f64; 2],
    },
    /// A cone whose radii are both zero: a segment, not a solid.
    ZeroRadii,
    /// A prism or sheet of no regions.
    NoRegions,
    /// A face's uv box that is empty, not finite, longer than a period of the surface, or
    /// past its domain (a sphere's `v` outside `[0, 1]`, a cone's beyond its apex).
    UvBox {
        /// The box's `u` ends.
        u: [f64; 2],
        /// The box's `v` ends.
        v: [f64; 2],
    },
    /// A spindle torus: the minor radius exceeds the major one by more than the resolution,
    /// so the tube crosses its own axis.
    SelfIntersecting {
        /// The major radius (mm).
        major: f64,
        /// The minor radius (mm).
        minor: f64,
    },
    /// A polyhedron's corners or rings are not a closed outward solid of flat faces.
    Polyhedron(PolyhedronFault),
    /// A surface is not the whole boundary of a closed NURBS solid.
    NurbsSolid(NurbsSolidFault),
    /// A cavity is refused: it has holes, or is not inside the block.
    Cavity(CavityFault),
    /// A sweep's laws or rails are out of range, or do not place the profile.
    Law(LawFault),
    /// A screw's motion is refused.
    Screw(ScrewFault),
    /// A revolve's profile reaches more than the resolution across the axis, so the body
    /// would pass through itself: `at` is the first segment that does.
    CrossesAxis {
        /// The segment.
        at: SegmentRef,
    },
    /// A partial turn's angles (radians) are not finite, not increasing, a whole turn or
    /// more apart, or do not take the profile's farthest point more than the resolution
    /// from the other cap either way round.
    Turn {
        /// The start angle.
        from: f64,
        /// The end angle.
        to: f64,
    },
    /// A sweep's path is not a path: the frames' verdict, as they gave it.
    Path(FrameError),
    /// A sweep's profile frame is not at the path's start along its tangent: its origin is
    /// `offset` mm from the start (more than the resolution), or its z axis is `tilt` from
    /// the start's unit tangent (more than [`G1_TANGENTS`](crate::G1_TANGENTS)).
    Placement {
        /// The origin's distance from the path's start (mm).
        offset: f64,
        /// The length of the z axis's difference from the tangent.
        tilt: f64,
    },
    /// A sweep's arc piece is too tight for the profile: the profile reaches `reach` mm
    /// towards the arc's axis from the path, more than the arc's `radius` by more than the
    /// corner band, so the swept profile would pass through the axis and itself; or it
    /// reaches the axis other than at outer-loop vertices between two lines.
    TightArc {
        /// The path piece.
        piece: usize,
        /// The arc's radius (mm).
        radius: f64,
        /// How far the profile reaches towards the axis (mm).
        reach: f64,
    },
    /// A sweep's line piece is too short for the mitres at its ends: some profile point's
    /// two mitres are not more than the resolution apart along it, so the walls would fold.
    MitresMeet {
        /// The path piece.
        piece: usize,
    },
    /// A sweep's path piece carries a profile vertex along an edge not provably longer than
    /// the resolution: the piece is about the resolution long (or an arc piece turns that
    /// vertex through about that much), so the body would have an edge no longer than its
    /// own accuracy. `length` is the edge's computed length; with its rounding bound it is
    /// not above the resolution (80 "SW1 as built").
    ShortPiece {
        /// The path piece.
        piece: usize,
        /// The edge's computed length (mm).
        length: f64,
    },
    /// A sweep's arc piece turns `angle` radians: a whole turn or more (or so near one that
    /// its end sections are within the resolution) on a path that is not that one turn, so
    /// the swept profile would meet itself.
    ArcTurn {
        /// The path piece.
        piece: usize,
        /// Its angle (radians).
        angle: f64,
    },
    /// A sweep's closed path carries the profile back turned: the transported profile is
    /// `off` mm from where it started (more than the resolution), so its ends do not meet
    /// without a twist law.
    ClosedTurned {
        /// The farthest a profile point comes back from itself (mm).
        off: f64,
    },
}

/// Valid input this build does not make yet, by name.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Unsupported {
    /// The planar layer could not decide the profile (its `Undecided`).
    Profile(PlanarError),
    /// A profile segment of a kind this constructor does not sweep yet.
    Segment(SegmentRef),
    /// Two regions of a sheet overlap, touch or cross: they would merge in the plane
    /// first, which [`sheet`](crate::sheet) does not do ([`prism`](crate::prism) unites
    /// them).
    RegionsMeet {
        /// The index of the first region.
        first: usize,
        /// The index of the second.
        second: usize,
    },
    /// Two pieces of a prism's regions united in the plane touch, at a point or along a
    /// stretch of boundary without sharing area (the pin's "planar material pieces touch at
    /// a boundary"): one solid each would share an edge or a vertex. Named by the least
    /// input region in each piece.
    RegionsTouch {
        /// An input region of the first piece.
        first: usize,
        /// An input region of the second.
        second: usize,
    },
    /// The planar union of a prism's regions was not decided ([`scx_planar::boolean_chorded`]'s
    /// cause, other than its stop and its defect).
    RegionUnion(RegionBooleanError),
    /// A face on a NURBS surface whose boundary meets itself (a seam of a closed surface), or
    /// that has an end of its domain no knot insertion reaches.
    NurbsFace,
    /// The construction needs a surface kind this build does not have yet (step 5's).
    NeedsKind {
        /// The kind.
        kind: Needed,
    },
    /// Guide rails along a path with a corner: the stations' planes at a mitre are not
    /// square to the path, so the rails' crossings there are not defined yet.
    RailsAtCorner,
    /// A revolve's arc whose circle crosses the axis outside the arc: its surface is a
    /// spindle torus, not made yet.
    SpindleTorus {
        /// The segment.
        at: SegmentRef,
    },
    /// A revolve's ellipse arc that touches the axis inside itself, or meets it at an end
    /// tangent to it: its surface has a cusp or a pinch there, not made.
    EllipseTouch {
        /// The segment.
        at: SegmentRef,
    },
    /// A sweep's helix piece: its walls are not of an analytic kind, and the procedural
    /// path sweep's net along a helix does not certify in reasonable time (three turns of a
    /// unit circle: over two minutes, the bound short of the tolerance).
    HelixPiece {
        /// The path piece.
        piece: usize,
    },
    /// A sweep's corner next to an arc piece: the mitre plane cuts the arc's walls (a cone,
    /// sphere or torus) in curves that are not conics, which are not made yet. Corner `j`
    /// is [`Stop::Corner`](crate::Stop::Corner)`(j)`; a closed path's closing corner is the
    /// one after the path's last.
    CornerOnArc {
        /// The corner.
        corner: usize,
    },
}

/// A fault of the constructor itself, detected: our bug.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum Defect {
    /// A curve of the body could not be made.
    Curve(CurveError),
    /// The draft holds no entity the constructor just made.
    Absent(Absent),
    /// An edge's parameter interval is empty.
    Interval,
    /// A face's plane has no frame: its normal and an edge direction do not span one.
    PlaneFrame,
    /// A surface of the body could not be made from sizes already validated.
    Surface(SurfaceError),
    /// The writer gave a face no exact pcurves.
    Pcurve(PcurveWriteError),
    /// A solid face was written to a draft that has no solid region (a sheet's).
    NoSolid,
    /// `Draft::finish` refused the draft the constructor built.
    Finish(FinishCause),
    /// A sweep's own stations were refused by the frames of a path already validated.
    Station(FrameError),
    /// The planar union of a prism's regions did not close its kept pieces into loops
    /// ([`RegionBooleanError::Defect`]).
    RegionUnion,
}

/// Why no body was made.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum MakeError {
    /// The input is wrong.
    Refused(Refusal),
    /// The input is valid but this build does not make it.
    Unsupported(Unsupported),
    /// The constructor's own fault.
    Defect(Defect),
    /// A table ran out of ids.
    Full(TableFull),
    /// The caller stopped the constructor.
    Stopped(Stopped),
    /// A loft was not made ([`loft`](crate::loft::loft)), with its own cause.
    Loft(LoftError),
    /// The faces and edges of a [`spline_body`](crate::spline_body) make no body: the
    /// caller's input, with its own cause.
    SplineBody(SplineBodyFault),
}

impl MakeError {
    /// The kind: [`ErrorKind::Refused`] for a refusal, [`ErrorKind::Unsupported`] for an
    /// unsupported input, [`ErrorKind::Defect`] for a defect, [`ErrorKind::Exhausted`] for a
    /// full table. A coil whose turns meet has its own ([`MeetingFault::kind`]).
    ///
    /// [`MeetingFault::kind`]: crate::MeetingFault::kind
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Refused(Refusal::Screw(ScrewFault::Meeting(e))) => e.kind(),
            Self::Refused(_) | Self::SplineBody(_) => ErrorKind::Refused,
            Self::Unsupported(_) => ErrorKind::Unsupported,
            Self::Defect(_) => ErrorKind::Defect,
            Self::Full(_) => ErrorKind::Exhausted,
            Self::Stopped(e) => e.kind(),
            Self::Loft(e) => e.kind(),
        }
    }

    /// The stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Refused(Refusal::Size { .. }) => "size",
            Self::Refused(Refusal::Profile(_)) => "profile",
            Self::Refused(Refusal::Span { .. }) => "span",
            Self::Refused(Refusal::Resolution { .. }) => "resolution",
            Self::Unsupported(Unsupported::Profile(_)) => "profile_undecided",
            Self::Unsupported(Unsupported::Segment(_)) => "segment_kind",
            Self::Refused(Refusal::Annulus { .. }) => "annulus",
            Self::Refused(Refusal::ZeroRadii) => "zero_radii",
            Self::Refused(Refusal::NoRegions) => "no_regions",
            Self::Unsupported(Unsupported::RegionsMeet { .. }) => "regions_meet",
            Self::Unsupported(Unsupported::RegionsTouch { .. }) => "regions_touch",
            Self::Unsupported(Unsupported::RegionUnion(_)) => "region_union",
            Self::Defect(Defect::RegionUnion) => "region_union_defect",
            Self::Refused(Refusal::SelfIntersecting { .. }) => "self_intersecting",
            Self::Refused(Refusal::UvBox { .. }) => "uv_box",
            Self::Unsupported(Unsupported::NurbsFace) => "nurbs_face",
            Self::Refused(Refusal::Polyhedron(_)) => "polyhedron",
            Self::Refused(Refusal::NurbsSolid(_)) => "nurbs_solid",
            Self::Refused(Refusal::Cavity(_)) => "cavity",
            Self::Refused(Refusal::Law(_)) => "sweep_law",
            Self::Refused(Refusal::Screw(_)) => "screw",
            Self::Unsupported(Unsupported::NeedsKind { .. }) => "needs_kind",
            Self::Unsupported(Unsupported::RailsAtCorner) => "rails_at_corner",
            Self::Refused(Refusal::CrossesAxis { .. }) => "crosses_axis",
            Self::Refused(Refusal::Turn { .. }) => "turn",
            Self::Unsupported(Unsupported::SpindleTorus { .. }) => "spindle_torus",
            Self::Unsupported(Unsupported::EllipseTouch { .. }) => "ellipse_touch",
            Self::Refused(Refusal::Path(_)) => "path",
            Self::Refused(Refusal::Placement { .. }) => "placement",
            Self::Refused(Refusal::TightArc { .. }) => "tight_arc",
            Self::Refused(Refusal::MitresMeet { .. }) => "mitres_meet",
            Self::Refused(Refusal::ShortPiece { .. }) => "short_piece",
            Self::Refused(Refusal::ArcTurn { .. }) => "arc_turn",
            Self::Refused(Refusal::ClosedTurned { .. }) => "closed_turned",
            Self::Unsupported(Unsupported::HelixPiece { .. }) => "helix_piece",
            Self::Unsupported(Unsupported::CornerOnArc { .. }) => "corner_on_arc",
            Self::Defect(Defect::Station(_)) => "station",
            Self::Defect(Defect::Surface(_)) => "surface",
            Self::Defect(Defect::Curve(_)) => "curve",
            Self::Defect(Defect::Absent(_)) => "absent",
            Self::Defect(Defect::Interval) => "interval",
            Self::Defect(Defect::PlaneFrame) => "plane_frame",
            Self::Defect(Defect::Pcurve(_)) => "pcurve",
            Self::Defect(Defect::Finish(_)) => "finish",
            Self::Defect(Defect::NoSolid) => "no_solid",
            Self::Full(_) => "table_full",
            Self::Stopped(e) => e.name(),
            Self::Loft(e) => e.name(),
            Self::SplineBody(_) => "spline_body",
        }
    }
}

impl fmt::Display for Defect {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        fmt::Display::fmt(&MakeError::Defect(self.clone()), f)
    }
}

impl fmt::Display for MakeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Refused(Refusal::Size {
                dimension,
                value,
                floor,
            }) => write!(
                f,
                "the {} size {value} mm is not finite and above the resolution {} mm",
                dimension.name(),
                floor.mm()
            ),
            Self::Refused(Refusal::Profile(e)) => write!(f, "the profile: {e}"),
            Self::Refused(Refusal::Span { start, end, floor }) => write!(
                f,
                "the heights {start} mm and {end} mm are not finite and more than the resolution {} mm apart",
                floor.mm()
            ),
            Self::Refused(Refusal::Resolution { region, document }) => write!(
                f,
                "the region's resolution {} mm is not the document's {} mm",
                region.zone().mm(),
                document.zone().mm()
            ),
            Self::Unsupported(Unsupported::Profile(e)) => {
                write!(f, "the profile is undecided: {e}")
            }
            Self::Unsupported(Unsupported::Segment(at)) => {
                write!(f, "{at} is of a kind not swept yet")
            }
            Self::Refused(Refusal::Annulus { outer, inner }) => write!(
                f,
                "the inner radii {}, {} mm are not inside the outer radii {}, {} mm with a wall between",
                inner[0], inner[1], outer[0], outer[1]
            ),
            Self::Refused(Refusal::ZeroRadii) => write!(f, "both radii of the cone are zero"),
            Self::Refused(Refusal::NoRegions) => write!(f, "no regions were given"),
            Self::Unsupported(Unsupported::RegionsMeet { first, second }) => write!(
                f,
                "regions {first} and {second} overlap, touch or cross: merging them is not done yet"
            ),
            Self::Unsupported(Unsupported::RegionsTouch { first, second }) => write!(
                f,
                "the pieces of regions {first} and {second} united touch at their boundaries"
            ),
            Self::Unsupported(Unsupported::RegionUnion(e)) => {
                write!(f, "the union of the regions is undecided: {e}")
            }
            Self::Defect(Defect::RegionUnion) => {
                write!(f, "the union of the regions did not close into loops")
            }
            Self::Refused(Refusal::SelfIntersecting { major, minor }) => write!(
                f,
                "the torus's minor radius {minor} mm exceeds its major radius {major} mm: the tube crosses its axis"
            ),
            Self::Refused(Refusal::UvBox { u, v }) => write!(
                f,
                "the uv box u {}..{}, v {}..{} is empty, longer than a period or past the surface's domain",
                u[0], u[1], v[0], v[1]
            ),
            Self::Unsupported(Unsupported::NurbsFace) => {
                write!(
                    f,
                    "a face on a NURBS surface whose boundary meets itself is not made yet"
                )
            }
            Self::Refused(Refusal::Polyhedron(e)) => write!(f, "the polyhedron: {e}"),
            Self::Refused(Refusal::NurbsSolid(e)) => write!(f, "the NURBS solid: {e}"),
            Self::Refused(Refusal::Cavity(e)) => write!(f, "the cavity: {e}"),
            Self::Refused(Refusal::Law(e)) => write!(f, "the sweep's laws: {e}"),
            Self::Refused(Refusal::Screw(e)) => write!(f, "the screw: {e}"),
            Self::Unsupported(Unsupported::NeedsKind { kind }) => {
                write!(
                    f,
                    "this needs the {} surface kind, not built yet",
                    kind.name()
                )
            }
            Self::Unsupported(Unsupported::RailsAtCorner) => {
                write!(
                    f,
                    "guide rails along a path with a corner are not followed yet"
                )
            }
            Self::Refused(Refusal::CrossesAxis { at }) => {
                write!(f, "{at} crosses the axis of the revolve")
            }
            Self::Refused(Refusal::Turn { from, to }) => write!(
                f,
                "the turn from {from} to {to} radians is not increasing, finite, less than a whole turn and more than the resolution from either cap to the other"
            ),
            Self::Unsupported(Unsupported::SpindleTorus { at }) => {
                write!(f, "{at} revolves to a spindle torus, which is not made yet")
            }
            Self::Unsupported(Unsupported::EllipseTouch { at }) => {
                write!(
                    f,
                    "{at} is an ellipse that touches the axis, which is not made"
                )
            }
            Self::Refused(Refusal::Path(e)) => write!(f, "the path: {e}"),
            Self::Refused(Refusal::Placement { offset, tilt }) => write!(
                f,
                "the profile's frame is {offset} mm from the path's start and its z axis {tilt} from the start's tangent"
            ),
            Self::Refused(Refusal::TightArc {
                piece,
                radius,
                reach,
            }) => write!(
                f,
                "path piece {piece}'s arc of radius {radius} mm is too tight: the profile reaches {reach} mm towards its axis"
            ),
            Self::Refused(Refusal::MitresMeet { piece }) => write!(
                f,
                "path piece {piece} is too short for the mitres at its ends: the walls would fold"
            ),
            Self::Refused(Refusal::ShortPiece { piece, length }) => write!(
                f,
                "path piece {piece} sweeps a profile vertex along an edge of {length} mm, not provably longer than the resolution"
            ),
            Self::Refused(Refusal::ArcTurn { piece, angle }) => write!(
                f,
                "path piece {piece}'s arc turns {angle} radians: the swept profile would meet itself"
            ),
            Self::Refused(Refusal::ClosedTurned { off }) => write!(
                f,
                "the closed path brings the profile back {off} mm from itself: its ends need a twist to meet"
            ),
            Self::Unsupported(Unsupported::HelixPiece { piece }) => write!(
                f,
                "path piece {piece} is a helix, whose swept walls are not made yet"
            ),
            Self::Unsupported(Unsupported::CornerOnArc { corner }) => write!(
                f,
                "corner {corner} is next to an arc piece, whose mitre is not made yet"
            ),
            Self::Defect(Defect::Station(e)) => write!(f, "a sweep's station: {e}"),
            Self::Defect(Defect::Surface(e)) => write!(f, "a surface of the body: {e}"),
            Self::Defect(Defect::Curve(e)) => write!(f, "a curve of the body: {e}"),
            Self::Defect(Defect::Absent(e)) => e.fmt(f),
            Self::Defect(Defect::Interval) => write!(f, "an edge's interval is empty"),
            Self::Defect(Defect::PlaneFrame) => write!(f, "a face's plane has no frame"),
            Self::Defect(Defect::Pcurve(e)) => write!(f, "no exact pcurves: {e}"),
            Self::Defect(Defect::Finish(c)) => write!(f, "the draft is not a body: {c}"),
            Self::Defect(Defect::NoSolid) => write!(f, "a solid face was written to a sheet"),
            Self::Full(e) => e.fmt(f),
            Self::Stopped(_) => write!(f, "the construction was stopped"),
            Self::Loft(e) => e.fmt(f),
            Self::SplineBody(e) => write!(f, "the spline body: {e}"),
        }
    }
}

impl core::error::Error for MakeError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Defect(Defect::Curve(e)) => Some(e),
            Self::Defect(Defect::Absent(e)) => Some(e),
            Self::Defect(Defect::Pcurve(e)) => Some(e),
            Self::Defect(Defect::Surface(e)) => Some(e),
            Self::Defect(Defect::Finish(c)) => Some(c),
            Self::Refused(Refusal::Profile(e)) | Self::Unsupported(Unsupported::Profile(e)) => {
                Some(e)
            }
            Self::Refused(Refusal::Path(e)) | Self::Defect(Defect::Station(e)) => Some(e),
            Self::Full(e) => Some(e),
            Self::Stopped(e) => Some(e),
            Self::Loft(e) => Some(e),
            Self::SplineBody(e) => Some(e),
            Self::Refused(_)
            | Self::Unsupported(_)
            | Self::Defect(
                Defect::PlaneFrame | Defect::Interval | Defect::NoSolid | Defect::RegionUnion,
            ) => None,
        }
    }
}

impl From<Stopped> for MakeError {
    fn from(e: Stopped) -> Self {
        Self::Stopped(e)
    }
}

impl From<LoftError> for MakeError {
    fn from(e: LoftError) -> Self {
        Self::Loft(e)
    }
}

impl From<TableFull> for MakeError {
    fn from(e: TableFull) -> Self {
        Self::Full(e)
    }
}

impl From<PcurveWriteError> for MakeError {
    fn from(e: PcurveWriteError) -> Self {
        Self::Defect(Defect::Pcurve(e))
    }
}

impl From<CurveError> for MakeError {
    fn from(e: CurveError) -> Self {
        Self::Defect(Defect::Curve(e))
    }
}

impl From<SurfaceError> for MakeError {
    fn from(e: SurfaceError) -> Self {
        Self::Defect(Defect::Surface(e))
    }
}

/// A path the frames refused is the caller's to change.
impl From<FrameError> for MakeError {
    fn from(e: FrameError) -> Self {
        Self::Refused(Refusal::Path(e))
    }
}

/// A profile the planar layer refused is the caller's to change; one it could not decide is
/// a limit of this build.
impl From<PlanarError> for MakeError {
    fn from(e: PlanarError) -> Self {
        match e.kind() {
            ErrorKind::Unsupported => Self::Unsupported(Unsupported::Profile(e)),
            _ => Self::Refused(Refusal::Profile(e)),
        }
    }
}

/// `value` in mm if it is finite and above `floor`, else [`Refusal::Size`] naming
/// `dimension`. NaN is not above the floor, so it is refused too.
pub(crate) fn size(dimension: Dimension, value: Length, floor: Length) -> Result<f64, MakeError> {
    let mm = value.mm();
    if mm.is_finite() && mm > floor.mm() {
        Ok(mm)
    } else {
        Err(MakeError::Refused(Refusal::Size {
            dimension,
            value: mm,
            floor,
        }))
    }
}
