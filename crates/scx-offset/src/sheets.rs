// Written for solidcorex. Apache-2.0.
//! The offset surface as a body (research 80 row OF7, the pin's `offset_surface`): faces of a
//! body copied out at a distance, each on its surface's offset ([`offset_surfaces`]), then
//! joined where their edges meet.
//!
//! Each asked face becomes a sheet of one face on its offset surface. Its edges are the
//! source's moved with it: the image of an edge is the offset surface at the edge's pcurve
//! carried by the surface step's [`UvMap`](scx_surface::UvMap), a point
//! `S(p(t)) + d n(p(t))`. For the kinds the surface step gives in closed form that image is
//! a line or a circle (a plane's edge is translated, a cylinder's ruling and rim and a
//! sphere's circle are scaled about the axis or the centre), so the sheet's edge is one of
//! those, built in closed form from the source edge and shown to be the image by the
//! structure of the pair (both on the axis, a ruling, a meridian), refused by name otherwise
//! (`certified_image`). The pcurves are
//! then the exact ones of [`Draft::exact_loops`](scx_brep::Draft::exact_loops) on the new
//! surface. The sheets are joined by [`scx_stitch::stitch`]: faces whose offsets meet along
//! an edge (neighbours moved to the same place) keep sharing it, across a sharp edge they
//! come apart, and a set of faces that closes up is a solid.
//!
//! A face whose offset is the [`Defined`](Route::Defined) or [`Identity`](Route::Identity)
//! route, and an edge whose image is neither a line nor a circle, are refused by name:
//! their edges need a curve-on-surface kind or a certified fit (research 77, `PK2`'s Open).

use std::borrow::Cow;
use std::collections::BTreeMap;

use core::fmt;

use scx_brep::op::{Cx, Done, Outcome};
use scx_brep::{
    Brep, Changes, Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, Entity, FaceId,
    FaceRecord, FinishCause, LoopRecord, Operand, Origin, PcurveWriteError, RegionId, ShellRecord,
    TableFull, UseGeom, VertexId, VertexRecord,
};
use scx_curve::{Circle, Curve, Curve2, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_stitch::{NoItems, SolidFault, StitchError, StitchRefusal, StitchReport, Want, stitch};

use scx_surface::{Surface, revolution_axis};

use crate::error::OffsetFacesError;
use crate::faces::{FaceOffset, offset_surfaces};
use crate::surface::Route;

/// How closely a curve must keep to the structure the image proof needs (parallel to the
/// axis, on it, through the apex, in a meridian plane), relative to its size (at least 1 mm).
const IMAGE: f64 = 1e-9;

/// One offset face in an [`OffsetSheets`].
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct SheetFace {
    /// The face's offset surface, with the distance, uv map and route that made it.
    pub offset: FaceOffset,
    /// The face in the result.
    pub face: FaceId,
}

/// Faces offset into a body ([`offset_sheets`]).
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct OffsetSheets {
    /// The body (sheets, or a solid when they close), its changes (sheet `i` is operand `i`)
    /// and the stitch's report.
    pub done: Done<NoItems>,
    /// Whether the faces close up into a solid: every edge has two faces and the body is
    /// oriented, its material inside.
    pub closed: bool,
    /// What the stitch joined.
    pub joined: StitchReport,
    /// Each asked face's offset and its face in the result, in the order asked.
    pub faces: Vec<SheetFace>,
}

impl Outcome for OffsetSheets {
    fn body(&self) -> &Brep {
        &self.done.body
    }

    fn changes(&self) -> Cow<'_, Changes> {
        Cow::Borrowed(&self.done.changes)
    }

    fn into_body(self) -> Brep {
        self.done.body
    }
}

/// Why an edge's image on the offset surface is no edge here.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum EdgeImage {
    /// The edge's curve is neither a line nor a circle.
    Kind {
        /// The curve's kind.
        kind: &'static str,
    },
    /// The offset of this kind of curve on this kind of surface is not a line or circle
    /// (closed form, [`offset_sheets`]'s table): a torus's Villarceau circle, a circle on a
    /// cylinder or cone not about its axis, a line on a sphere or torus.
    Off {
        /// The source face's surface kind.
        surface: &'static str,
        /// The edge's curve kind.
        curve: &'static str,
    },
    /// The edge has a curve but its use on the face is a point, so there is no pcurve to carry:
    /// the source body's record is broken.
    NoPcurve,
}

/// Why faces have no offset body ([`offset_sheets`]).
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum OffsetSheetsError {
    /// No face asked.
    NoFaces,
    /// The `aim` is not finite and above zero.
    NotAim {
        /// The value.
        aim: f64,
    },
    /// A face has no offset surface ([`offset_surfaces`]).
    Faces(OffsetFacesError),
    /// The face's offset is a [`Route::Defined`] or [`Route::Identity`] surface: its edges
    /// need a curve on the surface (research 77, `PK2`'s Open).
    NeedsEdgeCurves {
        /// The face.
        face: FaceId,
        /// The route that made its surface.
        route: Route,
    },
    /// An edge of the face has no line or circle image on the offset surface.
    Edge {
        /// The face.
        face: FaceId,
        /// The edge.
        edge: EdgeId,
        /// Why.
        why: EdgeImage,
    },
    /// The edges' exact pcurves on the offset surface could not be written: the image stands
    /// off the surface or the loop does not close.
    Pcurves {
        /// The face.
        face: FaceId,
        /// Why.
        cause: PcurveWriteError,
    },
    /// The stitch refused or could not finish.
    Stitch(Box<StitchError>),
    /// The sheet's draft did not finish, a table ran out of ids, or the stitch lost a face:
    /// the operation's own fault.
    Defect(Box<DefectCause>),
}

/// The operation's own failures ([`OffsetSheetsError::Defect`]).
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum DefectCause {
    /// A sheet's draft did not finish.
    Finish(FinishCause),
    /// A table ran out of ids.
    Full,
    /// A source record is missing an entity it names.
    Absent,
    /// A result face of the stitch could not be found for a sheet.
    FaceLost {
        /// The sheet's place in the asked order.
        sheet: usize,
    },
}

impl OffsetSheetsError {
    /// The cause's kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::NoFaces | Self::NotAim { .. } | Self::Pcurves { .. } => ErrorKind::Refused,
            Self::Faces(e) => e.kind(),
            Self::NeedsEdgeCurves { .. } | Self::Edge { .. } => ErrorKind::Unsupported,
            Self::Stitch(e) => stitch_kind(e),
            Self::Defect(_) => ErrorKind::Defect,
        }
    }

    /// The cause's stable name (62 D6).
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NoFaces => "offset_sheets_no_faces",
            Self::NotAim { .. } => "offset_sheets_not_aim",
            Self::Faces(_) => "offset_sheets_faces",
            Self::NeedsEdgeCurves { .. } => "offset_sheets_needs_edge_curves",
            Self::Edge { .. } => "offset_sheets_edge_image",
            Self::Pcurves { .. } => "offset_sheets_pcurves",
            Self::Stitch(_) => "offset_sheets_stitch",
            Self::Defect(_) => "offset_sheets_defect",
        }
    }
}

const fn stitch_kind(e: &StitchError) -> ErrorKind {
    match e {
        StitchError::Refused(_) => ErrorKind::Refused,
        StitchError::Unsupported(_) => ErrorKind::Unsupported,
        StitchError::Exhausted { .. } => ErrorKind::Exhausted,
        StitchError::Cancelled => ErrorKind::Cancelled,
        _ => ErrorKind::Defect,
    }
}

impl fmt::Display for DefectCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Finish(c) => write!(f, "a sheet's draft did not finish: {c}"),
            Self::Full => f.write_str("a table ran out of ids"),
            Self::Absent => f.write_str("a source record is missing an entity it names"),
            Self::FaceLost { .. } => f.write_str("a result face of the stitch is lost for a sheet"),
        }
    }
}

impl fmt::Display for OffsetSheetsError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NoFaces => f.write_str("no face to offset"),
            Self::NotAim { aim } => write!(f, "the aim {aim} is not finite and above zero"),
            Self::Faces(_) => f.write_str("a face has no offset surface"),
            Self::NeedsEdgeCurves { route, .. } => write!(
                f,
                "a face's offset is a {} surface, whose edges need a curve on the surface",
                route.name()
            ),
            Self::Edge { why, .. } => match why {
                EdgeImage::Kind { kind } => {
                    write!(f, "an edge of a face: a {kind} has no closed-form image")
                }
                EdgeImage::Off { surface, curve } => write!(
                    f,
                    "an edge of a face: the offset of a {curve} on a {surface} is not \
                     a line or circle"
                ),
                EdgeImage::NoPcurve => {
                    write!(f, "an edge of a face: no pcurve to carry")
                }
            },
            Self::Pcurves { .. } => {
                write!(f, "a face has no exact pcurves on the offset surface")
            }
            Self::Stitch(_) => f.write_str("the offset faces could not be stitched"),
            Self::Defect(c) => write!(f, "offset_sheets defect: {c}"),
        }
    }
}

impl std::error::Error for OffsetSheetsError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Faces(e) => Some(e),
            Self::Pcurves { cause, .. } => Some(cause),
            Self::Stitch(e) => Some(&**e),
            _ => None,
        }
    }
}

impl From<TableFull> for OffsetSheetsError {
    fn from(_: TableFull) -> Self {
        Self::Defect(Box::new(DefectCause::Full))
    }
}

fn absent() -> OffsetSheetsError {
    OffsetSheetsError::Defect(Box::new(DefectCause::Absent))
}

/// The faces `asks` of `body` copied out at their distances (away from the material, as
/// [`offset_surfaces`]) as one body: each on its offset surface, its edges moved with it, the
/// results joined and stitched where their edges lie within the document's coincidence.
///
/// Neighbours moved to the same place along their shared edge keep sharing it; across a
/// sharp edge they come apart (a block's two faces, moved by 1, have 8 edges and none
/// shared). A distance of zero copies the face. Faces that close up make a solid
/// ([`OffsetSheets::closed`]); otherwise the body is sheets. `body` is not changed.
///
/// `aim` is the fit tolerance [`offset_surfaces`] takes for the surfaces it has to fit, here
/// a revolution's meridian, held to the resolution's approximation at most: the sheet's edges
/// lie on its surface. It must be finite and above zero.
///
/// # Errors
///
/// - [`OffsetSheetsError::NoFaces`], [`OffsetSheetsError::NotAim`], before any work;
/// - [`OffsetSheetsError::Faces`] for a face with no offset surface, a repeated or absent
///   face, a collapse or fold (the first in the order asked);
/// - [`OffsetSheetsError::NeedsEdgeCurves`] and [`OffsetSheetsError::Edge`] (Unsupported)
///   for a face or edge this step does not carry yet;
/// - [`OffsetSheetsError::Pcurves`] where an image does not lie on its surface;
/// - [`OffsetSheetsError::Stitch`] for the stitch's refusals, budget and stop;
/// - [`OffsetSheetsError::Defect`] for the operation's own fault.
pub fn offset_sheets(
    body: &Brep,
    asks: &[(FaceId, Length)],
    aim: f64,
    cx: &mut Cx<'_>,
) -> Result<OffsetSheets, OffsetSheetsError> {
    if asks.is_empty() {
        return Err(OffsetSheetsError::NoFaces);
    }
    if !(aim.is_finite() && aim > 0.0) {
        return Err(OffsetSheetsError::NotAim { aim });
    }
    let mut budget = cx.budget();
    let aim = aim.min(body.resolution().approx().mm());
    let made =
        offset_surfaces(body, asks, aim, &mut budget, cx.stop).map_err(OffsetSheetsError::Faces)?;
    let mut sheets = Vec::with_capacity(made.len());
    let mut sheet_faces = Vec::with_capacity(made.len());
    for m in &made {
        let (sheet, face) = sheet_of(body, m, *cx.doc, &mut budget, cx.stop)?;
        sheets.push(sheet);
        sheet_faces.push(face);
    }
    let refs: Vec<&Brep> = sheets.iter().collect();
    let (stitched, closed) = match stitch(&refs, Want::Solid, cx) {
        Ok(s) => (s, true),
        Err(StitchError::Refused(StitchRefusal::NotSolid {
            why: SolidFault::Open,
            ..
        })) => (
            stitch(&refs, Want::Sheets, cx).map_err(|e| OffsetSheetsError::Stitch(Box::new(e)))?,
            false,
        ),
        Err(e) => return Err(OffsetSheetsError::Stitch(Box::new(e))),
    };
    let mut faces = Vec::with_capacity(made.len());
    for (i, (offset, &sheet_face)) in made.into_iter().zip(&sheet_faces).enumerate() {
        let face = result_face(&stitched.done.changes, i, sheet_face).ok_or_else(|| {
            OffsetSheetsError::Defect(Box::new(DefectCause::FaceLost { sheet: i }))
        })?;
        faces.push(SheetFace { offset, face });
    }
    Ok(OffsetSheets {
        done: stitched.done,
        closed,
        joined: stitched.report,
        faces,
    })
}

/// Sheet `i`'s face in the stitched body: sheet 0 is edited in place and keeps its ids; the
/// others' faces are new, with the sheet's face as their operand origin.
fn result_face(changes: &Changes, i: usize, sheet_face: FaceId) -> Option<FaceId> {
    if i == 0 {
        return Some(sheet_face);
    }
    let operand = Operand::from_raw(u32::try_from(i).ok()?);
    changes
        .faces
        .created
        .iter()
        .find(|(_, o)| o.contains(Origin::Operand(operand, Entity::Face(sheet_face))))
        .map(|&(f, _)| f)
}

/// The face `made` of `body` as a sheet of one face on its offset surface, its edges moved
/// with it; the sheet and the face's id in it.
fn sheet_of(
    body: &Brep,
    made: &FaceOffset,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Brep, FaceId), OffsetSheetsError> {
    let route = made.offset.route;
    if matches!(route, Route::Defined | Route::Identity) {
        return Err(OffsetSheetsError::NeedsEdgeCurves {
            face: made.face,
            route,
        });
    }
    let source = body.face(made.face).ok_or_else(absent)?;
    let rec = source.record();
    let mut sheet = Sheet {
        body,
        draft: Draft::new(),
        vertices: BTreeMap::new(),
        edges: BTreeMap::new(),
    };
    let shell = sheet.draft.add_shell(ShellRecord::new(RegionId::OUTSIDE))?;
    let mut loops: Vec<Vec<(EdgeId, Sense)>> = Vec::with_capacity(rec.loops.len());
    let mut copied: Vec<LoopRecord> = Vec::new();
    for lp in &rec.loops {
        let mut uses = Vec::with_capacity(lp.uses.len());
        let mut kept = Vec::with_capacity(lp.uses.len());
        for u in &lp.uses {
            let edge = match sheet.edges.get(&u.edge) {
                Some(&e) => e,
                None => sheet.edge_of(made, u)?,
            };
            uses.push((edge, u.sense));
            let mut moved = EdgeUse::new(edge, u.sense, u.geom.clone());
            moved.bound.clone_from(&u.bound);
            kept.push(moved);
        }
        loops.push(uses);
        copied.push(LoopRecord::new(kept));
    }
    let surface = made.offset.surface.clone();
    // A distance of zero keeps the surface, so the pcurves carry over as they are, whatever
    // the surface is; a moved one gets the exact pcurves of its new edges.
    let records = if route == Route::Unmoved {
        copied
    } else {
        let written = if route == Route::Revolved {
            // A fitted meridian's revolution: an edge on it is in no closed form.
            let fitted = sheet
                .draft
                .fitted_loops(&surface, &loops, &[], &doc, budget, stop);
            if let Ok((_, fits)) = &fitted
                && fits.iter().any(|f| f.raise.is_some())
            {
                return Err(OffsetSheetsError::NeedsEdgeCurves {
                    face: made.face,
                    route,
                });
            }
            fitted.map(|(records, _)| records)
        } else {
            sheet.draft.exact_loops(&surface, &loops, &doc)
        };
        written.map_err(|cause| OffsetSheetsError::Pcurves {
            face: made.face,
            cause,
        })?
    };
    let face = sheet
        .draft
        .add_face(FaceRecord::new(surface, [shell, shell], records))?;
    let (sheet, _) = sheet
        .draft
        .finish(&doc)
        .map_err(|u| OffsetSheetsError::Defect(Box::new(DefectCause::Finish(u.cause))))?;
    Ok((sheet, face))
}

/// A sheet being written: its draft and the source's vertices and edges as the draft has
/// them.
struct Sheet<'b> {
    body: &'b Brep,
    draft: Draft,
    vertices: BTreeMap<VertexId, VertexId>,
    edges: BTreeMap<EdgeId, EdgeId>,
}

impl Sheet<'_> {
    /// The vertex for source vertex `v`, made at `at` the first time.
    fn vertex(&mut self, v: VertexId, at: Point3) -> Result<VertexId, OffsetSheetsError> {
        if let Some(&w) = self.vertices.get(&v) {
            return Ok(w);
        }
        let w = self.draft.add_vertex(VertexRecord::new(at))?;
        self.vertices.insert(v, w);
        Ok(w)
    }

    /// The draft's edge for the source edge `use`d, moved with the surface: the source's
    /// own for a distance of zero, else its image.
    fn edge_of(&mut self, made: &FaceOffset, u: &EdgeUse) -> Result<EdgeId, OffsetSheetsError> {
        let geom = self.body.edge(u.edge).ok_or_else(absent)?.geometry();
        let fail = |why| OffsetSheetsError::Edge {
            face: made.face,
            edge: u.edge,
            why,
        };
        let moved = made.offset.route != Route::Unmoved;
        let image = |t: f64, pc: &Curve2| {
            let at = made.offset.map.apply(pc.point(t));
            made.offset.surface.point(at)
        };
        let new = match (&geom.shape, &u.geom) {
            (EdgeShape::Collapsed, use_geom) => {
                let p = match use_geom {
                    UseGeom::Point(p) => *p,
                    // A pole's edge runs along the surface's `u` at one `v`: one point in space.
                    UseGeom::Pcurve { curve, interval } => curve.point(interval.min()),
                };
                let at = if moved {
                    point_image(made, p)
                } else {
                    self.body
                        .vertex(geom.ends[0])
                        .ok_or_else(absent)?
                        .record()
                        .point
                };
                let v = self.vertex(geom.ends[0], at)?;
                EdgeGeom::new(EdgeShape::Collapsed, [v, v])
            }
            (EdgeShape::Curve { curve, interval }, use_geom) => {
                let (shape, ends) = if moved {
                    let UseGeom::Pcurve { curve: pc, .. } = use_geom else {
                        return Err(fail(EdgeImage::NoPcurve));
                    };
                    let surface = &self
                        .body
                        .face(made.face)
                        .ok_or_else(absent)?
                        .record()
                        .surface;
                    let moved_start = image(interval.min(), pc);
                    let (c, iv) =
                        certified_image(surface, curve, *interval, moved_start).map_err(fail)?;
                    let ends = [c.point(iv.min()), c.point(iv.max())];
                    (
                        EdgeShape::Curve {
                            curve: c,
                            interval: iv,
                        },
                        ends,
                    )
                } else {
                    let ends = [curve.point(interval.min()), curve.point(interval.max())];
                    (geom.shape.clone(), ends)
                };
                let (a, b) = (geom.ends[0], geom.ends[1]);
                let va = self.vertex(a, self.start_point(moved, a, ends[0])?)?;
                let vb = if a == b {
                    va
                } else {
                    self.vertex(b, self.start_point(moved, b, ends[1])?)?
                };
                EdgeGeom::new(shape, [va, vb])
            }
        };
        let id = self.draft.add_edge(new)?;
        self.edges.insert(u.edge, id);
        Ok(id)
    }

    /// Where a vertex goes: the image's end for a moved face, the source's own point else.
    fn start_point(
        &self,
        moved: bool,
        v: VertexId,
        image: Point3,
    ) -> Result<Point3, OffsetSheetsError> {
        if moved {
            return Ok(image);
        }
        Ok(self.body.vertex(v).ok_or_else(absent)?.record().point)
    }
}

/// The offset surface's point for the source's `uv`.
fn point_image(made: &FaceOffset, uv: Point2) -> Point3 {
    made.offset.surface.point(made.offset.map.apply(uv))
}

/// The image of a source edge's `curve` over `interval` on the offset surface, proved in
/// closed form: the offset moves a point `x` of the source `surface` to `x + d n(x)`, so for
/// the pairs below the image of a line or circle is again one, at the same parameter, and is
/// built from the source curve and the image `start'` of its start point (the surface step's
/// own, through the face's pcurve). Nothing is sampled.
///
/// | surface | curve | image |
/// |---|---|---|
/// | plane | line, circle | translated by `start' - start` |
/// | cylinder | ruling (parallel to the axis) | translated |
/// | cone | ruling (through the apex) | translated: the normal is constant along it |
/// | cylinder, cone, torus | circle about the axis | centre moved along the axis, radius changed, by the start's move in its meridian |
/// | sphere | any circle | scaled about the centre by `|start' - c| / |start - c|` |
/// | torus | meridian circle (the tube's) | scaled about its own centre |
/// | revolution ([`revolution_axis`]) | circle about the axis | as on a cylinder |
/// | revolution | circle in a plane through the axis (a meridian) | scaled about its own centre |
///
/// Every other pair is [`EdgeImage::Off`] (a torus's Villarceau circle, a circle on a
/// cylinder or cone that is not about the axis, a line on a sphere or torus): its image is
/// not a line or circle, or the pair is not an edge of the surface. The structural tests
/// (parallel, on the axis, in a meridian plane) hold to [`IMAGE`] of the curve's size, the
/// resolution the body's own validity check applies to the edge lying on its surface.
pub(crate) fn certified_image(
    surface: &Surface,
    curve: &Curve,
    interval: Extent1d,
    moved_start: Point3,
) -> Result<(Curve, Extent1d), EdgeImage> {
    let start = curve.point(interval.min());
    let delta = moved_start - start;
    let off = |s: &'static str, c: &'static str| EdgeImage::Off {
        surface: s,
        curve: c,
    };
    let sname = surface_name(surface);
    let image = match curve {
        Curve::Line(l) => {
            let ruling = match surface {
                Surface::Plane(_) => true,
                Surface::Cylinder(k) => parallel(l.direction(), *k.frame().z()),
                Surface::Cone(k) => {
                    let apex = k.frame().origin()
                        + *k.frame().z() * (k.sense().sign() * -k.radius().mm() / k.slope());
                    through(l.origin(), l.direction(), apex)
                }
                _ => false,
            };
            if !(ruling && delta.length().is_finite()) {
                return Err(off(sname, "line"));
            }
            Curve::Line(
                Line::new(l.origin() + delta, l.direction()).map_err(|_| off(sname, "line"))?,
            )
        }
        Curve::Circle(c) => circle_image(surface, c, start, moved_start)
            .ok_or_else(|| off(sname, "circle"))
            .map(Curve::Circle)?,
        Curve::Ellipse(_) => return Err(EdgeImage::Kind { kind: "ellipse" }),
        Curve::Parabola(_) => return Err(EdgeImage::Kind { kind: "parabola" }),
        Curve::Hyperbola(_) => return Err(EdgeImage::Kind { kind: "hyperbola" }),
        Curve::Nurbs(_) => {
            return Err(EdgeImage::Kind {
                kind: "nurbs curve",
            });
        }
        _ => return Err(EdgeImage::Kind { kind: "curve" }),
    };
    Ok((image, interval))
}

fn surface_name(s: &Surface) -> &'static str {
    match s {
        Surface::Plane(_) => "plane",
        Surface::Cylinder(_) => "cylinder",
        Surface::Cone(_) => "cone",
        Surface::Sphere(_) => "sphere",
        Surface::Torus(_) => "torus",
        _ => "surface",
    }
}

/// Whether `a` and `b` are parallel (or opposite) to [`IMAGE`].
fn parallel(a: Vec3, b: Vec3) -> bool {
    a.cross(b).length() <= IMAGE * a.length() * b.length()
}

/// Whether the line `origin + t dir` passes through `p`, to [`IMAGE`] of its distance.
fn through(origin: Point3, dir: Vec3, p: Point3) -> bool {
    let d = p - origin;
    d.length() <= IMAGE || d.cross(dir).length() <= IMAGE * d.length().max(1.0) * dir.length()
}

/// The circle `c`'s image, its frame and parameter kept (so each point moves to the image
/// of that point), where the surface's offset takes it to a circle: see [`certified_image`].
fn circle_image(surface: &Surface, c: &Circle, start: Point3, moved: Point3) -> Option<Circle> {
    let (f, r) = (c.frame(), c.radius().mm());
    let (centre, axis_c) = (f.origin(), *f.z());
    let scale = 1.0_f64
        .max(r)
        .max(centre.max_dimension())
        .max(start.max_dimension());
    let about = |s: Point3| {
        // Scaled about `s` by the ratio of the start's distances.
        let (a, b) = (start - s, moved - s);
        let k = b.length() / a.length();
        let same_way = a.dot(b) > 0.0 && a.cross(b).length() <= IMAGE * a.length() * b.length();
        (same_way && k.is_finite() && k > 0.0).then(|| (s + (centre - s) * k, r * k))
    };
    let about_axis = |o: Point3, z: Vec3| {
        // Coaxial: the plane is across the axis and the centre on it.
        let on_axis =
            parallel(axis_c, z) && (centre - o).cross(z).length() <= IMAGE * scale * z.length();
        if !on_axis {
            return None;
        }
        // The start moves in its meridian plane: along the radius and the axis.
        let z = z.normalized()?;
        let shift = z.as_vec() * (moved - start).dot(*z);
        let centre2 = centre + shift;
        let (e0, e1) = (start - centre, moved - centre2);
        let radial_ok = e1.dot(*z).abs() <= IMAGE * scale
            && e0.dot(e1) > 0.0
            && e0.cross(e1).length() <= IMAGE * e0.length() * e1.length();
        radial_ok.then(|| (centre2, e1.length()))
    };
    let (centre2, radius2) = match surface {
        Surface::Plane(_) => {
            // A translation.
            (centre + (moved - start), r)
        }
        Surface::Cylinder(k) => about_axis(k.frame().origin(), *k.frame().z())?,
        Surface::Cone(k) => about_axis(k.frame().origin(), *k.frame().z())?,
        Surface::Sphere(k) => about(k.frame().origin())?,
        Surface::Torus(k) => {
            let (o, z) = (k.frame().origin(), *k.frame().z());
            if let Some(x) = about_axis(o, z) {
                x
            } else {
                // The tube's circle: its centre is on the core circle (distance `R` from the
                // axis, in the equator), its plane holds the axis and the radius is the tube's.
                let d = centre - o;
                let perp = d - z * d.dot(z);
                let on_core = d.dot(z).abs() <= IMAGE * scale
                    && (perp.length() - k.major().mm()).abs() <= IMAGE * scale
                    && (r - k.minor().mm()).abs() <= IMAGE * scale;
                let holds_axis =
                    axis_c.dot(z).abs() <= IMAGE && axis_c.dot(perp).abs() <= IMAGE * perp.length();
                if !(on_core && holds_axis) {
                    return None;
                }
                about(centre)?
            }
        }
        _ => {
            let (o, z) = revolution_axis(surface)?;
            if let Some(x) = about_axis(o, z) {
                x
            } else {
                // A meridian: its plane holds the axis, and so the normals along it.
                let holds_axis = axis_c.dot(z).abs() <= IMAGE * z.length()
                    && (o - centre).dot(axis_c).abs() <= IMAGE * scale;
                if !holds_axis {
                    return None;
                }
                about(centre)?
            }
        }
    };
    if !(radius2.is_finite() && radius2 > 0.0) {
        return None;
    }
    let frame = Frame::new(centre2, axis_c, *f.x())?;
    Circle::new(frame, Length::from_mm(radius2), c.sense()).ok()
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::*;
    use scx_num::fmath;
    use scx_surface::{Sphere, Torus};

    fn mm(x: f64) -> Length {
        Length::from_mm(x)
    }

    fn circle(origin: Point3, z: Vec3, x: Vec3, r: f64) -> Curve {
        let f = Frame::new(origin, z, x).unwrap();
        Curve::Circle(Circle::new(f, mm(r), Sense::Forward).unwrap())
    }

    fn iv() -> Extent1d {
        Extent1d::new(0.0, core::f64::consts::TAU).unwrap()
    }

    /// A torus's tube circle at azimuth 0.7 grows into the tube's circle of radius `r + d`
    /// about the same centre: every point of the image is on the offset torus, from the
    /// closed form alone.
    #[test]
    fn a_torus_meridian_scales_about_its_centre() {
        let (big, r, d) = (5.0, 2.0, 0.5);
        let t = Surface::Torus(Torus::new(Frame::WORLD, mm(big), mm(r), Sense::Forward).unwrap());
        let (s, c) = fmath::sin_cos(0.7);
        let (radial, centre) = (Vec3::new(c, s, 0.0), Point3::new(big * c, big * s, 0.0));
        let tube = circle(centre, Vec3::new(-s, c, 0.0), radial, r);
        let moved = centre + radial * (r + d);
        let (img, _) = certified_image(&t, &tube, iv(), moved).unwrap();
        let Curve::Circle(k) = img else {
            panic!("a circle")
        };
        assert!((k.radius().mm() - (r + d)).abs() < 1e-12);
        assert!((k.frame().origin() - centre).length() < 1e-12);
        for i in 0..9 {
            let p = k.point(f64::from(i) * 0.7);
            let rho = fmath::hypot(p.x, p.y);
            assert!(((rho - big) * (rho - big) + p.z * p.z - (r + d) * (r + d)).abs() < 1e-11);
        }
    }

    /// A sphere's small circle scales about the centre: its image lies on the sphere of
    /// radius `R + d`, and the line (which no sphere holds) and a circle across a torus's
    /// tube that is neither a parallel nor a meridian are `Off`, by kind.
    #[test]
    fn a_sphere_circle_scales_and_the_rest_are_off_by_name() {
        let (rad, d) = (6.0, 1.5);
        let sph = Surface::Sphere(Sphere::new(Frame::WORLD, mm(rad), Sense::Forward).unwrap());
        let (h, z) = (2.0, Vec3::new(0.0, 0.0, 1.0));
        let ring = (rad * rad - h * h).sqrt();
        let small = circle(Point3::new(0.0, 0.0, h), z, Vec3::new(1.0, 0.0, 0.0), ring);
        let start = Point3::new(ring, 0.0, h);
        let k = (rad + d) / rad;
        let moved = Point3::new(start.x * k, 0.0, start.z * k);
        let (img, _) = certified_image(&sph, &small, iv(), moved).unwrap();
        let Curve::Circle(c) = img else {
            panic!("a circle")
        };
        for i in 0..9 {
            let p = c.point(f64::from(i) * 0.7);
            assert!((p.to_vec().length() - (rad + d)).abs() < 1e-11);
        }

        let line = Curve::Line(Line::new(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0)).unwrap());
        let unit = Extent1d::new(0.0, 1.0).unwrap();
        assert_eq!(
            certified_image(&sph, &line, unit, Point3::new(1.0, 0.0, 0.0)).unwrap_err(),
            EdgeImage::Off {
                surface: "sphere",
                curve: "line"
            }
        );
        let t = Surface::Torus(Torus::new(Frame::WORLD, mm(5.0), mm(2.0), Sense::Forward).unwrap());
        let slanted = circle(
            Point3::ORIGIN,
            Vec3::new(0.0, -0.3, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
            5.0,
        );
        assert_eq!(
            certified_image(&t, &slanted, iv(), Point3::new(5.5, 0.0, 0.0)).unwrap_err(),
            EdgeImage::Off {
                surface: "torus",
                curve: "circle"
            }
        );
    }
}
