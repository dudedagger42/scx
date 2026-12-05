// Written for solidcorex. Apache-2.0.
//! The whole-body sweep: the solid a body fills as it moves (75 "MK8 as built").
//!
//! A body `B` moved by `t v`, `t` in `[0, 1]`, fills the Minkowski sum `B + [0, v]`. It is
//! built as a union of solids, each inside the sum, that together cover it:
//!
//! - **Planar route** (every face the motion does not slide along itself is planar): `B`
//!   and, for each leading face `f` (its outward normal has a positive part along `v`), the
//!   oblique prism `f + [0, v]`. A point `b + t v` outside `B` lies past the last point where
//!   the segment from `b` leaves `B`, and that point is on a leading face, so the prisms
//!   cover the rest. This holds for any shape, convex or not.
//! - **Quadric route** (the other faces lie on one sphere, cylinder or cone): `B`, `B + v`,
//!   the prisms of every planar face that is not along `v`, and the prisms of `B`'s section by
//!   the quadric's diametral plane conjugate to `v`. Every chord of `B` along `v` ends on a
//!   planar face or has both ends on the quadric, and then its midpoint is on that plane;
//!   either way some prism's base crosses it, and a point of the sum outside `B` and `B + v`
//!   is that crossing moved forward by less than `v`.
//!
//! The faces' leans come from HL5's [`sweep_rim`]; the union is BO12's balanced fold
//! [`boolean_all`].
//!
//! A turn about an axis ([`Motion::Turn`]) is built per slab of a body stacked along the
//! axis, from the regions its sections sweep in the plane (the `sweep_turn` module).

use core::fmt;
use std::borrow::Cow;

use scx_boolean::{BooleanError, BooleanOp, boolean_all, section};
use scx_brep::op::{Cx, Outcome};
use scx_brep::{
    Brep, Changes, Document, EdgeId, EdgeShape, Entity, Face, FaceId, FinishCause, TransformError,
    VertexId,
};
use scx_curve::Curve;
use scx_hlr::{HlrError, Lean, sweep_rim};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, RegionBooleanError, Segment};
use scx_stitch::{StitchError, join_lines};
use scx_surface::{Plane, Surface};

use crate::MakeError;
use crate::extrude::{Span, extrude};
use crate::sweep_general::{Steady, sweep_composed};
use crate::sweep_screw::sweep_screw;
use crate::sweep_turn::sweep_turn;

/// Two axes closer than this (the sine of the angle between them) are taken as one.
pub(crate) const PARALLEL: f64 = 1e-9;

/// How the body moves.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Motion {
    /// A straight move by the vector, in millimetres.
    Translate(Vec3),
    /// A turn by `angle` radians, right-handed about the line through `origin` along `axis`
    /// (any length); a negative angle turns the other way, and a whole turn or more sweeps
    /// what a whole turn does.
    Turn {
        /// A point of the axis.
        origin: Point3,
        /// The axis direction.
        axis: Vec3,
        /// The angle, in radians.
        angle: f64,
    },
    /// A screw: the turn of [`Motion::Turn`] with an advance of `pitch` millimetres along
    /// the axis per whole turn (negative: the advance runs against the axis). One whose
    /// whole advance is within the resolution is swept as the turn; any other is checked
    /// face by face and refused ([`SweepSolidUnsupported::Screw`]).
    Screw {
        /// A point of the axis.
        origin: Point3,
        /// The axis direction.
        axis: Vec3,
        /// The angle, in radians.
        angle: f64,
        /// The advance per whole turn, in millimetres.
        pitch: f64,
    },
    /// Two steady motions run together over the same `t` in `[0, 1]`: at `t` the body is
    /// moved by `first` at `t`, then by `then` at `t` (both fixed in the world). Where the
    /// two commute (slides, turns about one line, a slide along a turn's axis) this is one
    /// steady motion and is swept as that; any other is refused by what it needs (the
    /// `sweep_general` module docs).
    Composed {
        /// The factor applied to the body first.
        first: Steady,
        /// The factor applied after it.
        then: Steady,
    },
}

/// Which covering the sweep was built from (the module docs).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Route {
    /// The body and the prisms of its leading faces.
    Planar,
    /// The body at both ends, the prisms of its planar faces and of its diametral section.
    Quadric,
    /// A turn: per slab between the body's vertex heights along the axis, the extrusion of
    /// the region its section sweeps in the plane (the annuli of a whole turn when `whole`).
    Turn {
        /// The turn was taken as a whole one.
        whole: bool,
    },
    /// A body of revolution turned about a parallel axis or slid square to its own: the
    /// halves of its filled body behind and ahead of the motion's start plane and the band
    /// its meridian section sweeps (`sweep_revolved`; one revolve for a whole turn).
    Revolved,
    /// A path of pieces: the union of what each piece swept from its own start
    /// ([`sweep_solid_pieces`](crate::sweep_solid_pieces)).
    Pieces,
}

/// A swept body.
#[derive(Debug, Clone)]
pub struct Swept {
    /// The solid the body fills over the motion.
    pub body: Brep,
    /// The covering it was built from.
    pub route: Route,
    /// The number of solids united with the body.
    pub pieces: usize,
}

impl Outcome for Swept {
    fn body(&self) -> &Brep {
        &self.body
    }

    /// Made from nothing: every entity new ([`Changes::made`]).
    fn changes(&self) -> Cow<'_, Changes> {
        Cow::Owned(Changes::made(&self.body))
    }

    fn into_body(self) -> Brep {
        self.body
    }
}

/// Why the input is wrong.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum SweepSolidRefusal {
    /// The motion is not finite or not longer than the resolution.
    Motion {
        /// The vector given, in millimetres.
        vector: [f64; 3],
        /// The resolution it must exceed.
        floor: Length,
    },
    /// The turn's origin, axis or angle is not finite, the axis is zero, or the turn moves
    /// no point of the body by more than the resolution.
    Turn {
        /// The axis point given.
        origin: [f64; 3],
        /// The axis direction given.
        axis: [f64; 3],
        /// The angle given, in radians.
        angle: f64,
    },
    /// The turn falls short of a whole one by so little that the gap it leaves between the
    /// body's trailing side and its turned copy narrows below the resolution where the
    /// section comes nearest the axis: the swept solid has a feature finer than the
    /// resolution there.
    Pinch {
        /// The angle given, in radians (a positive turn after a negative one is flipped).
        angle: f64,
        /// The distance from the axis where the gap is narrowest, in millimetres.
        at: f64,
    },
    /// The screw's origin, axis, angle or pitch is not finite, the axis is zero, or the
    /// angle is zero.
    Screw {
        /// The axis point given.
        origin: [f64; 3],
        /// The axis direction given.
        axis: [f64; 3],
        /// The angle given, in radians.
        angle: f64,
        /// The pitch given, in millimetres per turn.
        pitch: f64,
    },
    /// A factor of a composed motion is not finite or has a zero axis, or a screw factor
    /// has no angle.
    Composed,
    /// A path with no pieces.
    NoPieces,
    /// The face bounds no material on one side (a sheet, or a face between two solids).
    NotSolid {
        /// The face.
        face: FaceId,
    },
    /// [`sweep_selected`](crate::sweep_selected) was given no face, edge or vertex. The whole
    /// body's sweep is [`sweep_solid`].
    NothingSelected,
    /// A selected face, edge or vertex is not one of the body's.
    NotInBody {
        /// The entity given.
        entity: Entity,
    },
    /// A selected planar face of a solid is slid into its own body: the slab it sweeps
    /// would lie inside the body, on the body's own faces (the pin's
    /// `FaceSweptIntoBody`, not upstream).
    IntoBody {
        /// The face.
        face: FaceId,
        /// How far the slide runs against the face's outward normal, in millimetres.
        depth: f64,
    },
    /// A selected face is slid or turned within the resolution of its own plane: it sweeps
    /// no volume (the pin's `FaceTurnedInItsPlane`, not upstream; a slide along the
    /// face is the same case).
    InItsPlane {
        /// The face.
        face: FaceId,
        /// A bound on how far the motion carries a point of the face out of its plane, in
        /// millimetres.
        drift: f64,
    },
    /// A selected edge between two planar faces of a solid is slid into the body or along
    /// one of its faces: the face it sweeps would lie in the body or on its face (the pin's
    /// `EdgeSweptOntoBody`, not upstream).
    OntoBody {
        /// The edge.
        edge: EdgeId,
        /// The larger of the slide's components along the two faces' outward normals, in
        /// millimetres.
        outward: f64,
    },
    /// A selected vertex lies on the turn's axis: it sweeps no edge.
    OnAxis {
        /// The vertex.
        vertex: VertexId,
    },
    /// A selected edge meets the turn's axis past its ends, or lies along it: it would turn
    /// about a point inside it (the pin's `RotOnCurve`).
    MeetsAxis {
        /// The edge.
        edge: EdgeId,
    },
}

/// What this build does not sweep yet.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum SweepSolidUnsupported {
    /// A face across the motion lies on a surface other than a plane, a sphere, a cylinder or
    /// a cone (a torus, a NURBS surface, an offset).
    Surface {
        /// The face.
        face: FaceId,
    },
    /// Two curved faces across the motion lie on different quadrics: no one plane holds the
    /// midpoints of every chord between them.
    Quadrics {
        /// The first face's.
        first: FaceId,
        /// The other one's.
        second: FaceId,
    },
    /// HL5 did not decide which way the face leans.
    Lean {
        /// The face.
        face: FaceId,
    },
    /// A planar face with a circular edge crosses the motion obliquely: its prism's wall
    /// is an elliptic cylinder, a NURBS face the Boolean does not take yet, so it is refused
    /// before any work.
    ObliqueArc {
        /// The face.
        face: FaceId,
        /// The circular edge.
        edge: EdgeId,
    },
    /// Under a turn, a face is neither a plane parallel or normal to the axis nor a
    /// cylinder parallel to it: it would sweep surfaces of revolution of skew lines
    /// (hyperboloids) or of curves no surface kind holds.
    Turned {
        /// The face.
        face: FaceId,
    },
    /// A body of revolution turned about a parallel axis that its section reaches or
    /// crosses: the band about the axis would fold over itself.
    AcrossAxis,
    /// A body of revolution whose meridian section is not one region bounded on the right
    /// by a chain rising from its lowest to its highest point (an overhang, a body in
    /// several pieces), so the filled body the route sweeps is not read from it.
    Profile,
    /// A body of revolution whose section leaves a gap (a torus's hole) wider than the
    /// motion carries it (the gap spans `2 asin(g / d)` about a turn's axis at distance `d`
    /// for a gap reaching `g` from the body's axis, `2 g` along a slide), so the motion
    /// leaves part of the gap unswept.
    Gap,
    /// A body of revolution turned short of a whole turn but far enough that its end comes
    /// back over its start: the pieces would overlap, which the stitch does not take.
    Wrap,
    /// A slide of a body with a torus face that is not a body of revolution about a line
    /// square to the slide (an oblique or axial slide): its tube envelope is a canal
    /// surface no face kind holds.
    TorusSlide {
        /// The torus face.
        face: FaceId,
    },
    /// Under a screw, the body's faces are polygons each leading or trailing as a whole, but
    /// the walls a screw sweeps are helicoids (procedural surfaces) and the Boolean does not
    /// take procedural faces yet.
    Screw,
    /// Under a screw, a face is not a plane bounded by one loop of straight edges.
    ScrewFace {
        /// The face.
        face: FaceId,
    },
    /// Under a screw, a planar face leads on part of it and trails on the rest: it would be
    /// split along the line where the screw runs along it, which is not done yet.
    ScrewSplit {
        /// The face.
        face: FaceId,
    },
    /// A ball (a body bounded by one sphere) under a composed motion that no steady one
    /// equals: it fills the tube about its centre's path, whose wall is a pipe surface about a
    /// curve that is neither a line nor a circle, which no face kind holds yet.
    Pipe {
        /// The sphere face.
        face: FaceId,
    },
    /// A composed motion that keeps every point in its plane (turns about parallel axes,
    /// slides square to them) and that no steady one equals: the section sweeps a region
    /// bounded by the trochoids of its corners and the envelopes of its sides, curves the
    /// plane region does not hold.
    Planar,
    /// A composed motion that tumbles the body in space (turns about skew axes, or a screw
    /// with a slide across it): its swept boundary is an envelope no route builds.
    Spatial,
    /// A planar face has an edge other than a line or a circle.
    Edge {
        /// The face.
        face: FaceId,
        /// The edge.
        edge: EdgeId,
    },
    /// [`sweep_selected`](crate::sweep_selected) under a screw or a composed motion: only a
    /// slide and a turn sweep a selection.
    SelectionMotion,
    /// Under a turn, a selected planar face whose plane does not hold the axis: it sweeps
    /// no revolve of its region, and no other route is built.
    OffMeridian {
        /// The face.
        face: FaceId,
    },
    /// A selected edge under a turn other than a line or a circular arc in a plane through
    /// the axis, or an arc whose circle turns to a spindle torus: its surface of revolution
    /// is not built yet.
    TurnedEdge {
        /// The edge.
        edge: EdgeId,
    },
    /// A selected edge slid other than as a line, or a circle along its axis: its ruled
    /// face is not built in the body yet.
    SlidEdge {
        /// The edge.
        edge: EdgeId,
    },
}

/// Why no swept body was made.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum SweepSolidError {
    /// The input is wrong.
    Refused(SweepSolidRefusal),
    /// The input is valid but this build does not sweep it.
    Unsupported(SweepSolidUnsupported),
    /// The faces' leans were not found.
    Rim(HlrError),
    /// A prism was not made.
    Make(MakeError),
    /// The union (or the section) refused.
    Boolean(BooleanError),
    /// The join of the union's split side edges refused.
    Join(StitchError),
    /// The plane union of a turn's swept regions refused.
    Planar(RegionBooleanError),
    /// A prism or the moved body was not mapped.
    Transform(TransformError),
    /// A mapped body did not finish.
    Finish(FinishCause),
    /// The constructor's own fault.
    Defect {
        /// Where.
        why: &'static str,
    },
}

impl SweepSolidError {
    /// The kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Refused(_) => ErrorKind::Refused,
            Self::Unsupported(_) | Self::Planar(RegionBooleanError::Undecided) => {
                ErrorKind::Unsupported
            }
            Self::Rim(e) => e.kind(),
            Self::Make(e) => e.kind(),
            Self::Boolean(e) => e.kind(),
            Self::Join(e) => e.kind(),
            Self::Planar(RegionBooleanError::Exhausted(_)) => ErrorKind::Exhausted,
            Self::Planar(RegionBooleanError::Stopped) => ErrorKind::Cancelled,
            Self::Planar(_) | Self::Transform(_) | Self::Finish(_) | Self::Defect { .. } => {
                ErrorKind::Defect
            }
        }
    }

    /// The stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Refused(SweepSolidRefusal::Motion { .. }) => "sweep_solid_motion",
            Self::Refused(SweepSolidRefusal::Turn { .. }) => "sweep_solid_turn",
            Self::Refused(SweepSolidRefusal::Pinch { .. }) => "sweep_solid_pinch",
            Self::Refused(SweepSolidRefusal::Screw { .. }) => "sweep_solid_screw_motion",
            Self::Refused(SweepSolidRefusal::Composed) => "sweep_solid_composed",
            Self::Refused(SweepSolidRefusal::NoPieces) => "sweep_solid_no_pieces",
            Self::Refused(SweepSolidRefusal::NotSolid { .. }) => "sweep_solid_not_solid",
            Self::Refused(SweepSolidRefusal::NothingSelected) => "sweep_selected_nothing",
            Self::Refused(SweepSolidRefusal::NotInBody { .. }) => "sweep_selected_not_in_body",
            Self::Refused(SweepSolidRefusal::IntoBody { .. }) => "sweep_selected_into_body",
            Self::Refused(SweepSolidRefusal::InItsPlane { .. }) => "sweep_selected_in_its_plane",
            Self::Refused(SweepSolidRefusal::OntoBody { .. }) => "sweep_selected_onto_body",
            Self::Refused(SweepSolidRefusal::OnAxis { .. }) => "sweep_selected_on_axis",
            Self::Refused(SweepSolidRefusal::MeetsAxis { .. }) => "sweep_selected_meets_axis",
            Self::Unsupported(SweepSolidUnsupported::SelectionMotion) => "sweep_selected_motion",
            Self::Unsupported(SweepSolidUnsupported::OffMeridian { .. }) => {
                "sweep_selected_off_meridian"
            }
            Self::Unsupported(SweepSolidUnsupported::TurnedEdge { .. }) => {
                "sweep_selected_turned_edge"
            }
            Self::Unsupported(SweepSolidUnsupported::SlidEdge { .. }) => "sweep_selected_slid_edge",
            Self::Unsupported(SweepSolidUnsupported::Surface { .. }) => "sweep_solid_surface",
            Self::Unsupported(SweepSolidUnsupported::Quadrics { .. }) => "sweep_solid_quadrics",
            Self::Unsupported(SweepSolidUnsupported::Lean { .. }) => "sweep_solid_lean",
            Self::Unsupported(SweepSolidUnsupported::ObliqueArc { .. }) => {
                "sweep_solid_oblique_arc"
            }
            Self::Unsupported(SweepSolidUnsupported::Edge { .. }) => "sweep_solid_edge",
            Self::Unsupported(SweepSolidUnsupported::Pipe { .. }) => "sweep_solid_pipe",
            Self::Unsupported(SweepSolidUnsupported::Planar) => "sweep_solid_planar_motion",
            Self::Unsupported(SweepSolidUnsupported::Spatial) => "sweep_solid_spatial_motion",
            Self::Unsupported(SweepSolidUnsupported::Turned { .. }) => "sweep_solid_turned",
            Self::Unsupported(SweepSolidUnsupported::AcrossAxis) => "sweep_solid_across_axis",
            Self::Unsupported(SweepSolidUnsupported::Profile) => "sweep_solid_profile",
            Self::Unsupported(SweepSolidUnsupported::Gap) => "sweep_solid_gap",
            Self::Unsupported(SweepSolidUnsupported::TorusSlide { .. }) => {
                "sweep_solid_torus_slide"
            }
            Self::Unsupported(SweepSolidUnsupported::Wrap) => "sweep_solid_wrap",
            Self::Unsupported(SweepSolidUnsupported::Screw) => "sweep_solid_screw",
            Self::Unsupported(SweepSolidUnsupported::ScrewFace { .. }) => "sweep_solid_screw_face",
            Self::Unsupported(SweepSolidUnsupported::ScrewSplit { .. }) => {
                "sweep_solid_screw_split"
            }
            Self::Planar(_) => "sweep_solid_planar",
            Self::Rim(e) => e.name(),
            Self::Make(e) => e.name(),
            Self::Boolean(e) => e.name(),
            Self::Join(e) => e.name(),
            Self::Transform(_) => "sweep_solid_transform",
            Self::Finish(_) => "sweep_solid_finish",
            Self::Defect { .. } => "sweep_solid_defect",
        }
    }
}

impl fmt::Display for SweepSolidError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Refused(SweepSolidRefusal::Motion { vector, floor }) => write!(
                f,
                "sweep_solid: the motion ({}, {}, {}) mm is not finite and longer than the resolution {} mm",
                vector[0],
                vector[1],
                vector[2],
                floor.mm()
            ),
            Self::Refused(SweepSolidRefusal::Turn {
                origin,
                axis,
                angle,
            }) => write!(
                f,
                "sweep_solid: the turn by {angle} about ({}, {}, {}) along ({}, {}, {}) is not finite, has no axis or moves nothing by more than the resolution",
                origin[0], origin[1], origin[2], axis[0], axis[1], axis[2]
            ),
            Self::Refused(SweepSolidRefusal::Pinch { angle, at }) => write!(
                f,
                "sweep_solid: the turn by {angle} leaves a gap narrower than the resolution {at} mm from the axis"
            ),
            Self::Refused(SweepSolidRefusal::Screw {
                origin,
                axis,
                angle,
                pitch,
            }) => write!(
                f,
                "sweep_solid: the screw by {angle} at pitch {pitch} about ({}, {}, {}) along ({}, {}, {}) is not finite, has no axis or no angle",
                origin[0], origin[1], origin[2], axis[0], axis[1], axis[2]
            ),
            Self::Refused(SweepSolidRefusal::Composed) => write!(
                f,
                "sweep_solid: a factor of the composed motion is not finite, has no axis, or is a screw with no angle"
            ),
            Self::Refused(SweepSolidRefusal::NoPieces) => {
                write!(f, "sweep_solid: the path has no pieces")
            }
            Self::Refused(SweepSolidRefusal::NotSolid { .. }) => {
                write!(f, "sweep_solid: a face bounds no material on one side")
            }
            Self::Unsupported(SweepSolidUnsupported::Surface { .. }) => write!(
                f,
                "sweep_solid: a face lies on a surface not swept yet (only planes and one quadric)"
            ),
            Self::Unsupported(SweepSolidUnsupported::Quadrics { .. }) => write!(
                f,
                "sweep_solid: two faces lie on different quadrics, not swept yet"
            ),
            Self::Unsupported(SweepSolidUnsupported::Lean { .. }) => {
                write!(f, "sweep_solid: the lean of a face is undecided")
            }
            Self::Unsupported(SweepSolidUnsupported::ObliqueArc { .. }) => write!(
                f,
                "sweep_solid: a circular edge of a face crosses the motion obliquely; its elliptic wall is not united yet"
            ),
            Self::Unsupported(SweepSolidUnsupported::Edge { .. }) => write!(
                f,
                "sweep_solid: an edge of a planar face is neither a line nor a circle"
            ),
            Self::Refused(SweepSolidRefusal::NothingSelected) => {
                write!(f, "sweep_selected: no face, edge or vertex is selected")
            }
            Self::Refused(SweepSolidRefusal::NotInBody { .. }) => {
                write!(f, "sweep_selected: a selected entity is not in the body")
            }
            Self::Refused(SweepSolidRefusal::IntoBody { depth, .. }) => write!(
                f,
                "sweep_selected: a selected face is slid {depth} mm into its own body"
            ),
            Self::Refused(SweepSolidRefusal::InItsPlane { drift, .. }) => write!(
                f,
                "sweep_selected: a selected face moves at most {drift} mm out of its own plane and sweeps no volume"
            ),
            Self::Refused(SweepSolidRefusal::OntoBody { outward, .. }) => write!(
                f,
                "sweep_selected: a selected edge is slid into the body or along its face (outward {outward} mm)"
            ),
            Self::Refused(SweepSolidRefusal::OnAxis { .. }) => write!(
                f,
                "sweep_selected: a selected vertex is on the turn's axis and sweeps no edge"
            ),
            Self::Refused(SweepSolidRefusal::MeetsAxis { .. }) => write!(
                f,
                "sweep_selected: a selected edge meets the turn's axis past its ends"
            ),
            Self::Unsupported(SweepSolidUnsupported::SelectionMotion) => write!(
                f,
                "sweep_selected: only a slide or a turn sweeps a selection"
            ),
            Self::Unsupported(SweepSolidUnsupported::OffMeridian { .. }) => write!(
                f,
                "sweep_selected: a selected face is turned about an axis outside its plane, not swept yet"
            ),
            Self::Unsupported(SweepSolidUnsupported::TurnedEdge { .. }) => write!(
                f,
                "sweep_selected: a selected edge is turned off a plane through the axis, or to a spindle torus, not built yet"
            ),
            Self::Unsupported(SweepSolidUnsupported::SlidEdge { .. }) => write!(
                f,
                "sweep_selected: a selected edge is slid other than as a line or a circle along its axis, not built yet"
            ),
            Self::Unsupported(SweepSolidUnsupported::Pipe { .. }) => write!(
                f,
                "sweep_solid: a ball face under a composed motion fills a tube about a curve no face kind holds yet"
            ),
            Self::Unsupported(SweepSolidUnsupported::Planar) => write!(
                f,
                "sweep_solid: a planar composed motion sweeps a region bounded by trochoids and envelopes, not built yet"
            ),
            Self::Unsupported(SweepSolidUnsupported::Spatial) => write!(
                f,
                "sweep_solid: a composed motion that tumbles the body in space sweeps an envelope no route builds yet"
            ),
            Self::Unsupported(SweepSolidUnsupported::Turned { .. }) => write!(
                f,
                "sweep_solid: a face is neither parallel nor normal to the turn's axis, not swept yet"
            ),
            Self::Unsupported(SweepSolidUnsupported::AcrossAxis) => write!(
                f,
                "sweep_solid: a body of revolution turned about an axis its section reaches, not swept"
            ),
            Self::Unsupported(SweepSolidUnsupported::Profile) => write!(
                f,
                "sweep_solid: a body of revolution whose section is not bounded by one rising chain, not swept yet"
            ),
            Self::Unsupported(SweepSolidUnsupported::Gap) => write!(
                f,
                "sweep_solid: a gap in the body's section is wider than the motion carries it, not swept yet"
            ),
            Self::Unsupported(SweepSolidUnsupported::Wrap) => write!(
                f,
                "sweep_solid: a body of revolution turned back over its start short of a whole turn, not swept yet"
            ),
            Self::Unsupported(SweepSolidUnsupported::TorusSlide { .. }) => write!(
                f,
                "sweep_solid: a face on a torus is slid other than square to a body of revolution's axis, not swept yet"
            ),
            Self::Unsupported(SweepSolidUnsupported::Screw) => {
                write!(
                    f,
                    "sweep_solid: a screw's helicoidal walls are procedural faces the Boolean does not take yet"
                )
            }
            Self::Unsupported(SweepSolidUnsupported::ScrewFace { .. }) => write!(
                f,
                "sweep_solid: under a screw, a face is not a plane bounded by one loop of straight edges"
            ),
            Self::Unsupported(SweepSolidUnsupported::ScrewSplit { .. }) => write!(
                f,
                "sweep_solid: under a screw, a face leads on part of it and trails on the rest; not split yet"
            ),
            Self::Planar(e) => write!(f, "sweep_solid: the plane union: {e}"),
            Self::Rim(e) => write!(f, "sweep_solid: the rim: {e}"),
            Self::Make(e) => write!(f, "sweep_solid: a prism: {e}"),
            Self::Boolean(e) => write!(f, "sweep_solid: the union: {e}"),
            Self::Join(e) => write!(f, "sweep_solid: the join of side edges: {e}"),
            Self::Transform(e) => write!(f, "sweep_solid: a map: {e}"),
            Self::Finish(e) => write!(f, "sweep_solid: a mapped body: {e}"),
            Self::Defect { why } => write!(f, "sweep_solid: internal defect: {why}"),
        }
    }
}

impl core::error::Error for SweepSolidError {}

impl From<MakeError> for SweepSolidError {
    fn from(e: MakeError) -> Self {
        Self::Make(e)
    }
}

impl From<BooleanError> for SweepSolidError {
    fn from(e: BooleanError) -> Self {
        Self::Boolean(e)
    }
}

/// The solid `body` fills as it moves by `motion`: the union of every position it passes
/// through, built by the covering of the module docs and united by [`boolean_all`].
///
/// # Errors
///
/// - [`SweepSolidRefusal::Motion`] for a vector not finite or not longer than the
///   resolution, and [`SweepSolidRefusal::NotSolid`] for a sheet or a face between solids.
/// - [`SweepSolidUnsupported`] for a face across the motion on a torus or a freeform
///   surface, curved faces on two quadrics, an undecided lean, or a planar face with an edge
///   that is neither a line nor a circle; under a screw, a face not a straight-edged polygon
///   ([`SweepSolidUnsupported::ScrewFace`]), one leading on part of it only
///   ([`SweepSolidUnsupported::ScrewSplit`]), and otherwise the helicoidal walls
///   ([`SweepSolidUnsupported::Screw`]), after [`SweepSolidRefusal::Screw`] for a screw not
///   finite or without an axis or angle.
/// - HL5's error ([`SweepSolidError::Rim`]), a prism's ([`SweepSolidError::Make`]), the
///   section's or the union's ([`SweepSolidError::Boolean`]), and a map's.
pub fn sweep_solid(
    body: &Brep,
    motion: &Motion,
    cx: &mut Cx<'_>,
) -> Result<Swept, SweepSolidError> {
    match *motion {
        Motion::Translate(v) => translate(body, v, cx),
        Motion::Turn {
            origin,
            axis,
            angle,
        } => sweep_turn(body, origin, axis, angle, cx),
        Motion::Screw {
            origin,
            axis,
            angle,
            pitch,
        } => sweep_screw(body, origin, axis, angle, pitch, cx),
        Motion::Composed { first, then } => sweep_composed(body, first, then, cx),
    }
}

/// [`sweep_solid`] for [`Motion::Translate`].
fn translate(body: &Brep, v: Vec3, cx: &mut Cx<'_>) -> Result<Swept, SweepSolidError> {
    let doc = *cx.doc;
    let floor = doc.resolution().zone();
    let dir = v
        .length_and_unit()
        .filter(|(len, _)| len.is_finite() && *len > floor.mm())
        .map(|(_, d)| d)
        .ok_or(SweepSolidError::Refused(SweepSolidRefusal::Motion {
            vector: [v.x, v.y, v.z],
            floor,
        }))?;
    // A torus is no quadric: a body with one goes the revolved route, which builds a body of
    // revolution slid square to its axis and refuses the rest.
    if let Some(face) = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Torus(_)))
    {
        return crate::sweep_revolved::slide(body, v, dir.as_vec(), face.id(), cx);
    }
    // A body of revolution with a cone slid along its axis goes the revolved route too: the
    // union of the body and its moved copy would meet two coaxial cones as near as the slide
    // is short (MR1y).
    if let Some(s) = crate::sweep_revolved::along(body, v, dir.as_vec(), cx)? {
        return Ok(s);
    }
    let rim = sweep_rim(body, dir, cx).map_err(SweepSolidError::Rim)?;
    if rim.faces.len() != body.faces().len() {
        return Err(SweepSolidError::Defect {
            why: "the rim has another number of faces than the body",
        });
    }
    // The planar faces across the motion, with whether each leads, and the one quadric.
    let mut planar: Vec<(Face<'_>, bool)> = Vec::new();
    let mut quadric: Option<(FaceId, Quadric)> = None;
    // The planar faces with a circular edge whose prism would be oblique.
    let mut planar_arcs: Vec<(FaceId, EdgeId)> = Vec::new();
    for (face, lean) in body.faces().zip(&rim.faces) {
        let id = face.id();
        if lean.face != id {
            return Err(SweepSolidError::Defect {
                why: "the rim's faces are not in the body's order",
            });
        }
        let leads = match lean.lean {
            // A face the motion slides along itself (HL5 judges the lean over the whole rim,
            // BO-tilt 81 §34) adds nothing to the sum.
            Lean::Along => continue,
            Lean::Leading => true,
            Lean::Trailing | Lean::Split => false,
            Lean::Sheet | Lean::Inside => {
                return Err(SweepSolidError::Refused(SweepSolidRefusal::NotSolid {
                    face: id,
                }));
            }
            _ => {
                return Err(SweepSolidError::Unsupported(SweepSolidUnsupported::Lean {
                    face: id,
                }));
            }
        };
        if let Surface::Plane(p) = face.surface() {
            if p.frame().z().as_vec().cross(dir.as_vec()).length() > PARALLEL
                && let Some(edge) = circle_edge(face)
            {
                planar_arcs.push((id, edge));
            }
            planar.push((face, leads));
            continue;
        }
        let q = Quadric::of(face.surface()).ok_or(SweepSolidError::Unsupported(
            SweepSolidUnsupported::Surface { face: id },
        ))?;
        match &quadric {
            None => quadric = Some((id, q)),
            Some((_, held)) if held.same(&q, floor.mm()) => {}
            Some((first, _)) => {
                return Err(SweepSolidError::Unsupported(
                    SweepSolidUnsupported::Quadrics {
                        first: *first,
                        second: id,
                    },
                ));
            }
        }
    }
    // The prisms the route builds: every planar face's on the quadric route, the leading
    // ones' on the planar route.
    let leading = |id: FaceId| planar.iter().any(|(f, leads)| f.id() == id && *leads);
    if let Some(&(face, edge)) = planar_arcs
        .iter()
        .find(|(id, _)| quadric.is_some() || leading(*id))
    {
        return Err(SweepSolidError::Unsupported(
            SweepSolidUnsupported::ObliqueArc { face, edge },
        ));
    }
    let mut pieces: Vec<Brep> = Vec::new();
    let route = if let Some((_, q)) = quadric {
        pieces.push(moved(body, &Affine::translation(v), doc)?);
        for (face, _) in &planar {
            pieces.extend(prism(*face, v, cx)?);
        }
        let plane = q.diametral(v).ok_or(SweepSolidError::Defect {
            why: "the quadric has no diametral plane across the motion",
        })?;
        let cut = section(body, &Surface::Plane(Plane::new(plane)), cx)?;
        for face in cut.body.faces() {
            pieces.extend(prism(face, v, cx)?);
        }
        Route::Quadric
    } else {
        for (face, leads) in &planar {
            if *leads {
                pieces.extend(prism(*face, v, cx)?);
            }
        }
        Route::Planar
    };
    let rest: Vec<&Brep> = pieces.iter().collect();
    let done = boolean_all(body, &rest, BooleanOp::Union, cx)?;
    let body = joined(done.body, cx)?;
    Ok(Swept {
        body,
        route,
        pieces: pieces.len(),
    })
}

/// `body` with each run of line edges that meet at vertices of degree 2, on one line within
/// the resolution, made one edge ([`join_lines`]): the union keeps a long side split where
/// the body met its leading face's prism, and the count of edges must not depend on where
/// the pieces happened to meet. A body with no such run is returned as it is.
pub(crate) fn joined(body: Brep, cx: &mut Cx<'_>) -> Result<Brep, SweepSolidError> {
    let merged = join_lines(&body, cx).map_err(SweepSolidError::Join)?;
    if merged.report.edges.is_empty() {
        return Ok(body);
    }
    Ok(merged.done.body)
}

/// A circular edge of `face`, if it has one.
fn circle_edge(face: Face<'_>) -> Option<EdgeId> {
    face.loops().flat_map(scx_brep::Loop::uses).find_map(|u| {
        let edge = u.edge();
        matches!(
            edge.shape(),
            EdgeShape::Curve {
                curve: Curve::Circle(_),
                ..
            }
        )
        .then(|| edge.id())
    })
}

/// `body` mapped by `a`.
pub(crate) fn moved(body: &Brep, a: &Affine, doc: Document) -> Result<Brep, SweepSolidError> {
    let mut draft = body.edit();
    draft
        .transform(a, &doc)
        .map_err(SweepSolidError::Transform)?;
    let (b, _) = draft
        .finish(&doc)
        .map_err(|e| SweepSolidError::Finish(e.cause))?;
    Ok(b)
}

/// The oblique prism `face + [0, v]` of a planar face: the face extruded along its normal
/// (turned to lean with `v`) to the height of `v` across it, then sheared so the extrusion
/// runs along `v`. `None` when `v` crosses the face's plane by no more than the resolution:
/// such a prism has no thickness to add.
pub(crate) fn prism(
    face: Face<'_>,
    v: Vec3,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, SweepSolidError> {
    let doc = *cx.doc;
    let Surface::Plane(plane) = face.surface() else {
        return Err(SweepSolidError::Defect {
            why: "a prism's base is not planar",
        });
    };
    let f = plane.frame();
    let n = f.z().as_vec();
    let across = n.dot(v);
    let (z, h) = if across < 0.0 {
        (-n, -across)
    } else {
        (n, across)
    };
    if h <= doc.resolution().zone().mm() {
        return Ok(None);
    }
    let frame = Frame::new(f.origin(), z, f.x().as_vec()).ok_or(SweepSolidError::Defect {
        why: "a face's frame has parallel axes",
    })?;
    let region = face_region(face, &frame, doc.resolution())?;
    let made = extrude(
        &region,
        &frame,
        Span::new(Length::from_mm(0.0), Length::from_mm(h)),
        cx,
    )?;
    // p -> p + ((p - o).z / h) w, which keeps the base and takes its height along z to v.
    let w = v - z * h;
    if w.length() <= doc.resolution().zone().mm() {
        return Ok(Some(made.body));
    }
    let o = f.origin();
    let oz = Vec3::new(o.x, o.y, o.z).dot(z);
    let shear = Affine::from_axes(
        Vec3::X + w * (z.x / h),
        Vec3::Y + w * (z.y / h),
        Vec3::Z + w * (z.z / h),
        Point3::new(0.0, 0.0, 0.0) - w * (oz / h),
    );
    moved(&made.body, &shear, doc).map(Some)
}

/// A planar face's region in `frame`'s `x, y` plane: its loops, outer first, of lines and
/// arcs (scx-boolean's planar reader, which is crate-private there).
pub(crate) fn face_region(
    face: Face<'_>,
    frame: &Frame,
    res: Resolution,
) -> Result<Region, SweepSolidError> {
    let id = face.id();
    let local = |p: Point3| {
        let d = p - frame.origin();
        Point2::new(d.dot(*frame.x()), d.dot(*frame.y()))
    };
    let mut loops: Vec<Vec<Segment>> = Vec::new();
    for lp in face.loops() {
        let mut segs = Vec::new();
        for u in lp.uses() {
            let edge = u.edge();
            let unsupported = SweepSolidError::Unsupported(SweepSolidUnsupported::Edge {
                face: id,
                edge: edge.id(),
            });
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                return Err(unsupported);
            };
            let (s, e) = (local(u.start().point()), local(u.end().point()));
            match curve {
                Curve::Line(_) => segs.push(Segment::line(s, e)),
                Curve::Circle(c) => {
                    let cf = c.frame();
                    // Counter-clockwise about the frame's z along the use.
                    let flips = [
                        c.sense() == Sense::Reversed,
                        u.sense() == Sense::Reversed,
                        cf.z().dot(*frame.z()) < 0.0,
                    ];
                    let ccw = flips.into_iter().filter(|&b| b).count() % 2 == 0;
                    let sense = if ccw { Sense::Forward } else { Sense::Reversed };
                    let centre = local(cf.origin());
                    let [e0, e1] = edge.ends();
                    let whole =
                        e0 == e1 && interval.max() - interval.min() > core::f64::consts::TAU - 1e-9;
                    segs.push(if whole {
                        Segment::circle(centre, c.radius().mm(), sense)
                    } else {
                        Segment::arc(centre, s, e, sense)
                    });
                }
                _ => return Err(unsupported),
            }
        }
        loops.push(segs);
    }
    let mut it = loops.into_iter();
    let outer = it.next().ok_or(SweepSolidError::Defect {
        why: "a planar face has no loop",
    })?;
    Region::new_collapsing(outer, it.collect(), res).map_err(|e| SweepSolidError::Make(e.into()))
}

/// A quadric face's surface, as its centre (or apex, or a point of its axis) and shape.
#[derive(Debug, Clone, Copy)]
enum Quadric {
    Sphere {
        centre: Point3,
        radius: f64,
    },
    Cylinder {
        at: Point3,
        axis: Vec3,
        radius: f64,
    },
    Cone {
        apex: Point3,
        axis: Vec3,
        slope: f64,
    },
}

impl Quadric {
    fn of(s: &Surface) -> Option<Self> {
        match s {
            Surface::Sphere(sp) => Some(Self::Sphere {
                centre: sp.frame().origin(),
                radius: sp.radius().mm(),
            }),
            Surface::Cylinder(c) => Some(Self::Cylinder {
                at: c.frame().origin(),
                axis: c.frame().z().as_vec(),
                radius: c.radius().mm(),
            }),
            Surface::Cone(c) => {
                let slope = fmath::tan(c.half_angle());
                let axis = c.frame().z().as_vec();
                Some(Self::Cone {
                    apex: c.frame().origin() + axis * (-c.radius().mm() / slope),
                    axis,
                    slope,
                })
            }
            _ => None,
        }
    }

    /// Whether `other` is the same point set, to `zone`.
    fn same(&self, other: &Self, zone: f64) -> bool {
        let parallel = |a: Vec3, b: Vec3| a.cross(b).length() <= PARALLEL;
        match (*self, *other) {
            (
                Self::Sphere { centre, radius },
                Self::Sphere {
                    centre: c2,
                    radius: r2,
                },
            ) => (centre - c2).length() <= zone && (radius - r2).abs() <= zone,
            (
                Self::Cylinder { at, axis, radius },
                Self::Cylinder {
                    at: a2,
                    axis: x2,
                    radius: r2,
                },
            ) => {
                parallel(axis, x2)
                    && (a2 - at).cross(axis).length() <= zone
                    && (radius - r2).abs() <= zone
            }
            (
                Self::Cone { apex, axis, slope },
                Self::Cone {
                    apex: p2,
                    axis: x2,
                    slope: s2,
                },
            ) => {
                parallel(axis, x2)
                    && (apex - p2).length() <= zone
                    && (slope.abs() - s2.abs()).abs() <= PARALLEL * slope.abs().max(1.0)
            }
            _ => false,
        }
    }

    /// The plane through the centre that holds the midpoint of every chord along `v`: with
    /// the quadric `(p - c)^T M (p - c) = const`, the midpoint `m` of a chord along `v` has
    /// `v^T M (m - c) = 0`, so the plane's normal is `M v`.
    fn diametral(&self, v: Vec3) -> Option<Frame> {
        let (at, normal, hint) = match *self {
            Self::Sphere { centre, .. } => (centre, v, Vec3::X),
            Self::Cylinder { at, axis, .. } => (at, v - axis * axis.dot(v), axis),
            Self::Cone { apex, axis, slope } => {
                (apex, v - axis * ((1.0 + slope * slope) * axis.dot(v)), axis)
            }
        };
        Frame::new(at, normal, hint)
            .or_else(|| Frame::new(at, normal, Vec3::Y))
            .or_else(|| Frame::new(at, normal, Vec3::Z))
    }
}
