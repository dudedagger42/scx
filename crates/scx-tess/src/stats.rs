// Written for solidcorex. Apache-2.0.
//! [`PlanStats`]: what a [`plan`](crate::plan) reports about its faces and edges, how each
//! face was meshed and what was left out.

use scx_brep::{EdgeId, FaceId};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs_surface::NurbsSurfaceError;

use crate::error::TessError;

/// How the faces of a [`plan`](crate::plan) were meshed, and what it left out.
///
/// The pin's stats also name faces filled leniently, faces and edges meshed past the chord
/// at a memory bound and edges kept at a finer angle: each a mesh that does not hold its
/// bound. Faces left short of a shape (whose triangles still hold the chord) are
/// named in [`PlanStats::unshaped`]. Here a face or edge that
/// cannot hold it is left out and named in [`PlanStats::unmeshed`] or
/// [`PlanStats::unsampled_edges`] with its typed cause; nothing is substituted.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct PlanStats {
    /// Planar faces, meshed by a constrained Delaunay triangulation of their boundary (the
    /// pin's `planar`).
    pub planar: usize,
    /// Cylinder, cone, sphere and torus faces, meshed on a lattice and refined to the chord
    /// by a closed-form bound (the pin's `delaunay`).
    pub curved: usize,
    /// NURBS and procedural faces, meshed on a lattice and refined to the chord by their
    /// nets' bounds (the pin's `structured`).
    pub grid: usize,
    /// Faces left out of the mesh whole (no triangles), so the rest of the body is still
    /// meshed, each with why: a kind with no bound, an edge of it that could not be sampled
    /// (that edge's cause), or the face's own refusal or defect.
    pub unmeshed: Vec<RefusedFace>,
    /// Edges that could not be sampled: left out (no polyline), so the rest is still
    /// meshed, each with why. Every face on one is in [`PlanStats::unmeshed`].
    pub unsampled_edges: Vec<RefusedEdge>,
    /// Under a smallest angle ([`crate::TessSpec::with_min_angle`]), each face meshed but
    /// left with a triangle sharper than it (not at a sharper corner of its boundary), with
    /// its sharpest: the shaping's rounds ran out, or the point it needed was on a pole or
    /// would have cut a boundary segment shorter than the resolution allows (the pin's
    /// `unshaped`). Its triangles still hold the chord.
    pub unshaped: Vec<Unshaped>,
    /// Each pole of a face whose net refused its limit normal (a pole of order above three,
    /// or one its enclosure cannot read: [`NurbsSurface::pole_normal`]): its triangles'
    /// corners there have the area-weighted mean of their normals instead, a display normal
    /// (the pin's `averaged_poles`). The mesh is the same either way.
    ///
    /// [`NurbsSurface::pole_normal`]: scx_nurbs_surface::NurbsSurface::pole_normal
    pub averaged_poles: Vec<AveragedPole>,
}

impl PlanStats {
    /// The faces meshed.
    #[must_use]
    pub const fn meshed(&self) -> usize {
        self.planar + self.curved + self.grid
    }
}

/// A face left out of a plan, and why.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RefusedFace {
    /// The face.
    pub face: FaceId,
    /// Why.
    pub reason: TessError,
}

/// An edge left out of a plan, and why.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RefusedEdge {
    /// The edge.
    pub edge: EdgeId,
    /// Why.
    pub reason: TessError,
}

/// A face a shaped plan left with a triangle sharper than the angle asked.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Unshaped {
    /// The face.
    pub face: FaceId,
    /// Its sharpest triangle's smallest angle in space, in radians.
    pub angle: f64,
}

/// A pole whose triangles' corners have the mean of their normals, because the face's net
/// refused its limit normal there ([`PlanStats::averaged_poles`]).
#[derive(Clone, Debug, PartialEq)]
pub struct AveragedPole {
    /// The face.
    pub face: FaceId,
    /// The pole's point.
    pub point: Point3,
    /// The `uv` of the face's triangle corners at it.
    pub uv: Vec<Point2>,
    /// Why the net has no limit normal there.
    pub reason: NurbsSurfaceError,
}
