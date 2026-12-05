// Written for solidcorex. Apache-2.0.
//! Tessellation of a body (research 72 §6): a mesh whose shared edges are sampled once, as a
//! pure function of the edge, so a closed body gives a closed mesh, with a proved chord
//! bound rather than a target.
//!
//! Step 4 builds it in parts: the spec, the mesh, the errors and the edge sampling
//! ([`sample_edge`], [`wireframe`]) (TS1); planar faces by a constrained Delaunay
//! triangulation ([`tessellate`], [`tessellate_faces`]) (TS2); cylinder, cone, sphere and
//! torus faces triangulated in their own `uv` and refined to the chord (TS3).
//!
//! The pin's display options (PT5): [`MeshTolerance`] makes the [`TessSpec`] of a display,
//! export or preview mesh for a body's [`extent`]; [`plan`] meshes every face it can and
//! names the rest in [`PlanStats`]; [`PreviewBudget`] bounds a preview's triangles; a mesh
//! is moved rigidly by [`Mesh::transformed`].
//!
//! Display guides ([`mesh_with_guides`], the pin's guided charts): a display mesh of a body
//! of spline rectangles whose triangle sides run along given paths, for a profile drawn on
//! a Forms skin.
//!
//! Display isoparm lines ([`isoparms`], the pin's `iso`): lines of constant `u` and `v` inside
//! each face's parameter box, cut by the display mesh's triangles in `(u, v)` and drawn on them.
//!
//! The planar constrained Delaunay triangulation under them is public as
//! [`cdt::triangulate`]: points and segments in, the triangles of the region the segments
//! bound out, with no point added (research 78 ME5, for the mesh caps of a cut).

mod boundary;
mod cap;
pub mod cdt;
mod curved;
mod edge;
mod error;
mod face;
mod grid;
mod guided;
mod iso;
mod mesh;
mod preview;
mod shape;
mod spec;
mod stats;
mod tolerance;
mod wire;

pub use edge::{EdgeSamples, sample_edge};
pub use error::{ChartFault, GuideFault, TessDefect, TessError, TessRefusal, TessUnsupported};
pub use face::{plan, tessellate, tessellate_faces};
pub use guided::{DisplayGuide, DisplayGuidePoint, GuidedMesh, mesh_with_guides};
pub use iso::{IsoLine, MAX_ISOPARMS, isoparms};
pub use mesh::{EdgePolyline, Mesh};
pub use preview::PreviewBudget;
pub use spec::{MAX_MESH_MIN_ANGLE, MESH_MIN_ANGLE, SizeField, TessSpec};
pub use stats::{AveragedPole, PlanStats, RefusedEdge, RefusedFace, Unshaped};
pub use tolerance::{DISPLAY_ANGLE, DISPLAY_ANGLE_FLOOR, MIN_DISPLAY_ANGLE, MeshTolerance, extent};
pub use wire::wireframe;
