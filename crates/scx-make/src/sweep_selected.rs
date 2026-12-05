// Written for solidcorex. Apache-2.0.
//! The sweep of a body's own faces, edges and vertices, each one dimension higher, kept in
//! the body (the pin's `non_manifold_sweep` and `non_manifold_rotational_sweep`,
//! `SmApiNonManifoldSweep` and `SmApiNonManifoldRotationalSweep`).
//!
//! Each selected entity sweeps a piece of its own, built exactly:
//!
//! - **A face** sweeps a solid. Under a slide it is the oblique prism of the face (the
//!   [`sweep_solid`](crate::sweep_solid) planar route's prism); under a turn it is the
//!   revolve of the face's region about the axis, which must lie in the face's plane.
//! - **An edge** sweeps a face between the edge and its moved copy, bounded by the edge
//!   itself, the paths of its ends and the moved copy. Under a slide it is a plane for a line
//!   and a cylinder for a circle slid along its axis; under a turn, for a line or a circular
//!   arc in a plane through the axis, the analytic surface of revolution (a plane, cylinder
//!   or cone, a sphere or torus). A whole turn's copy is the edge itself, its seam; an end
//!   on the axis is a pole.
//! - **A vertex** sweeps an edge: the segment of the slide, or the arc of the turn, from the
//!   vertex itself. Each vertex sweeps once: the edges at it share its path, and a selected
//!   face's edges and vertices sweep with the face (as the pin's topology sweep does).
//!
//! The body and the faces' solids are kept together as one cellular body
//! ([`merge`](scx_boolean::merge)): every cell in some operand is solid and the faces between
//! two cells all stay (the wall where a face's solid meets the body). The edges' faces and
//! the vertices' edges are then written onto that body, on the body's own edge or vertex
//! and in the shell of the outside round it, as the pin's topology sweep writes them
//! (without its merge: what they cross is not cut). The body's own entities keep their
//! identity in the changes; the pieces' are new.
//!
//! **Refused, as the pin refuses them** (not upstream): a planar face of a solid slid into
//! its body ([`SweepSolidRefusal::IntoBody`]), an edge between two planar faces of a solid
//! slid into the body or along one of them ([`SweepSolidRefusal::OntoBody`]), and a face
//! that stays in its own plane ([`SweepSolidRefusal::InItsPlane`]: the pin refuses it under
//! a turn and its sweep builds nothing under a slide). The pin sweeps the whole B-rep when
//! nothing is selected; here that is [`SweepSolidRefusal::NothingSelected`], the whole
//! body's sweep being [`sweep_solid`](crate::sweep_solid). An edge that meets the turn's
//! axis past its ends is refused, as the pin's `RotOnCurve`
//! ([`SweepSolidRefusal::MeetsAxis`]). An edge slid other than as a line or a circle along
//! its axis, an edge turned other than as a line or arc in a plane through the axis (or to a
//! spindle torus), and a face turned about an axis off its plane are not built yet, by name.

use core::f64::consts::TAU;
use scx_boolean::{Faces, Membership, NoItems, Rule, merge, order_fins};
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{
    Brep, Draft, Edge, EdgeGeom, EdgeId, EdgeShape, Entity, Face, FaceId, FaceRecord, FaceSide,
    Operand, ShellId, VertexId, VertexRecord,
};

use scx_curve::{Circle, Curve, Line};
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Cone, Cylinder, Plane, Sphere, Surface, Torus};

use crate::MakeError;
use crate::revolve::{Turn, revolve};
use crate::sweep_solid::{
    Motion, SweepSolidError, SweepSolidRefusal, SweepSolidUnsupported, face_region, prism,
};

/// What [`sweep_selected`] sweeps: ids of the body's faces, edges and vertices.
#[derive(Debug, Clone, Copy, Default)]
pub struct Selection<'a> {
    /// Faces, each swept into a solid.
    pub faces: &'a [FaceId],
    /// Edges, each swept into a face.
    pub edges: &'a [EdgeId],
    /// Vertices, each swept into an edge.
    pub vertices: &'a [VertexId],
}

/// The slide or turn a selection is swept by, checked.
#[derive(Debug, Clone, Copy)]
enum Move {
    Slide(Vec3),
    Turn {
        origin: Point3,
        /// Unit.
        axis: Vec3,
        angle: f64,
    },
}

/// Sweeps `selection` of `body` by `motion`, each entity one dimension higher, and keeps the
/// pieces in the body as cells of their own (module docs). The changes are against `body`.
///
/// # Errors
///
/// - [`SweepSolidRefusal::NothingSelected`] for an empty selection,
///   [`SweepSolidRefusal::NotInBody`] for an id not in `body`.
/// - [`SweepSolidRefusal::Motion`] for a slide not finite or not longer than the
///   resolution, [`SweepSolidRefusal::Turn`] for a turn not finite or with a zero axis.
/// - [`SweepSolidUnsupported::SelectionMotion`] for a screw or a composed motion.
/// - For a face: [`SweepSolidRefusal::IntoBody`], [`SweepSolidRefusal::InItsPlane`],
///   [`SweepSolidUnsupported::Surface`] for one not planar,
///   [`SweepSolidUnsupported::OffMeridian`] for one turned about an axis outside its
///   plane, [`SweepSolidUnsupported::Edge`] for an edge neither a line nor a circle, and
///   the prism's or the revolve's errors ([`SweepSolidError::Make`]).
/// - For an edge: [`SweepSolidRefusal::OntoBody`], [`SweepSolidRefusal::MeetsAxis`],
///   [`SweepSolidUnsupported::SlidEdge`] for one slid other than as a line or a circle along
///   its axis, [`SweepSolidUnsupported::TurnedEdge`] for one turned other than as a line or
///   an arc in a plane through the axis, its face's pcurves' errors
///   ([`SweepSolidError::Make`]), and [`SweepSolidError::Boolean`] where its face cannot be
///   ordered among the others at the edge (one that meets them there to second order).
/// - For a vertex: [`SweepSolidRefusal::OnAxis`].
/// - The merge's errors ([`SweepSolidError::Boolean`]), and [`SweepSolidError::Finish`]
///   when the body with the edges' faces and the vertices' edges written does not finish.
pub fn sweep_selected(
    body: &Brep,
    selection: &Selection<'_>,
    motion: &Motion,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, SweepSolidError> {
    cx.stop.check().map_err(MakeError::from)?;
    if selection.faces.is_empty() && selection.edges.is_empty() && selection.vertices.is_empty() {
        return Err(SweepSolidError::Refused(SweepSolidRefusal::NothingSelected));
    }
    let zone = cx.doc.resolution().zone();
    let step = checked(motion, zone)?;
    let missing = |entity| SweepSolidError::Refused(SweepSolidRefusal::NotInBody { entity });
    // Every check before any build: a refusal costs no piece.
    let mut faces = Vec::with_capacity(selection.faces.len());
    for &f in selection.faces {
        let face = body.face(f).ok_or_else(|| missing(Entity::Face(f)))?;
        check_face(face, step, zone.mm())?;
        faces.push(face);
    }
    // A selected face's edges and vertices sweep with it, in its solid (the pin sweeps each
    // once): selected again, they add nothing.
    let mut on_faces: (Vec<EdgeId>, Vec<VertexId>) = (Vec::new(), Vec::new());
    for face in &faces {
        for u in face.uses() {
            on_faces.0.push(u.edge().id());
            on_faces.1.push(u.start().id());
        }
    }
    let mut edges = Vec::with_capacity(selection.edges.len());
    for &e in selection.edges {
        body.edge(e).ok_or_else(|| missing(Entity::Edge(e)))?;
        if !on_faces.0.contains(&e) {
            edges.push((e, check_edge(body, e, step, zone.mm())?));
        }
    }
    let mut vertices = Vec::with_capacity(selection.vertices.len());
    for &v in selection.vertices {
        let p = body
            .vertex(v)
            .ok_or_else(|| missing(Entity::Vertex(v)))?
            .point();
        if let Move::Turn { origin, axis, .. } = step
            && off_axis(p, origin, axis) <= zone.mm()
        {
            return Err(SweepSolidError::Refused(SweepSolidRefusal::OnAxis {
                vertex: v,
            }));
        }
        if !on_faces.1.contains(&v) {
            vertices.push(v);
        }
    }
    // The faces' solids, kept with the body as cells.
    let merged = if faces.is_empty() {
        None
    } else {
        let mut pieces: Vec<Brep> = Vec::with_capacity(faces.len());
        for face in faces {
            cx.stop.check().map_err(MakeError::from)?;
            pieces.push(face_piece(face, step, cx)?);
        }
        let mut operands: Vec<&Brep> = Vec::with_capacity(1 + pieces.len());
        operands.push(body);
        operands.extend(pieces.iter());
        let cells = merge(&operands, cx).map_err(SweepSolidError::Boolean)?;
        let in_some = |m: Membership| m != Membership::NONE;
        let every = |_: Membership, _: Membership| true;
        let rule = Rule {
            solid: &in_some,
            faces: Faces::Where(&every),
        };
        Some(cells.select(&rule, cx).map_err(SweepSolidError::Boolean)?)
    };
    if edges.is_empty() && vertices.is_empty() {
        return merged.ok_or(SweepSolidError::Defect {
            why: "a selection of faces made no cells",
        });
    }
    // The edges' faces and the vertices' edges, written on the body (or on the cells, whose
    // changes keep the body's ids).
    let base = merged.as_ref().map_or(body, |d| &d.body);
    let mut draft = base.edit();
    let mut paths = Paths::new(step);
    for (e, sweep) in &edges {
        cx.stop.check().map_err(MakeError::from)?;
        attach_edge(base, &mut draft, &mut paths, *e, sweep, cx)?;
    }
    for &v in &vertices {
        attach_vertex(base, &mut draft, &mut paths, v, zone.mm())?;
    }
    let (out, written) = draft
        .finish(cx.doc)
        .map_err(|un| SweepSolidError::Finish(un.cause))?;
    Ok(match merged {
        Some(done) => {
            let changes = done.changes.then(written, &out, |o: Operand| o);
            Done::new(out, changes, done.report)
        }
        None => Done::new(out, written, Report::empty(0)),
    })
}

/// The motion as a slide or a turn, or why it is neither.
fn checked(motion: &Motion, zone: Length) -> Result<Move, SweepSolidError> {
    match *motion {
        Motion::Translate(v) => {
            if v.is_finite() && v.length() > zone.mm() {
                Ok(Move::Slide(v))
            } else {
                Err(SweepSolidError::Refused(SweepSolidRefusal::Motion {
                    vector: [v.x, v.y, v.z],
                    floor: zone,
                }))
            }
        }
        Motion::Turn {
            origin,
            axis,
            angle,
        } => {
            let refused = SweepSolidError::Refused(SweepSolidRefusal::Turn {
                origin: [origin.x, origin.y, origin.z],
                axis: [axis.x, axis.y, axis.z],
                angle,
            });
            if !(origin.is_finite() && angle.is_finite() && angle != 0.0) {
                return Err(refused);
            }
            let unit = axis.normalized().ok_or(refused)?;
            Ok(Move::Turn {
                origin,
                axis: unit.as_vec(),
                angle,
            })
        }
        _ => Err(SweepSolidError::Unsupported(
            SweepSolidUnsupported::SelectionMotion,
        )),
    }
}

/// `p`'s distance from the line through `origin` along the unit `axis`.
fn off_axis(p: Point3, origin: Point3, axis: Vec3) -> f64 {
    let d = p - origin;
    (d - axis * d.dot(axis)).length()
}

/// A planar face's plane normal, and its outward normal when it bounds a solid on one side
/// only.
fn normals(face: Face<'_>) -> Result<(Vec3, Option<Vec3>), SweepSolidError> {
    let Surface::Plane(plane) = face.surface() else {
        return Err(SweepSolidError::Unsupported(
            SweepSolidUnsupported::Surface { face: face.id() },
        ));
    };
    let n = plane.frame().z().as_vec();
    let solid = |side| face.shell(side).region().is_solid();
    let outward = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
        (false, true) => Some(n),
        (true, false) => Some(-n),
        _ => None,
    };
    Ok((n, outward))
}

/// The refusals of a face, before anything is built.
fn check_face(face: Face<'_>, step: Move, zone: f64) -> Result<(), SweepSolidError> {
    let (n, outward) = normals(face)?;
    let id = face.id();
    match step {
        Move::Slide(v) => {
            if let Some(out) = outward
                && v.dot(out) < -zone
            {
                return Err(SweepSolidError::Refused(SweepSolidRefusal::IntoBody {
                    face: id,
                    depth: -v.dot(out),
                }));
            }
            let drift = v.dot(n).abs();
            if drift <= zone {
                return Err(SweepSolidError::Refused(SweepSolidRefusal::InItsPlane {
                    face: id,
                    drift,
                }));
            }
        }
        Move::Turn { origin, axis, .. } => {
            let corners = face
                .bounding_box()
                .ok_or(SweepSolidError::Defect {
                    why: "a selected face has no box",
                })?
                .corners();
            // The farthest the face reaches from the axis: distance to a line is convex, so
            // a box's corners bound it over the box.
            let reach = corners
                .iter()
                .map(|&c| off_axis(c, origin, axis))
                .fold(0.0_f64, f64::max);
            // A turn moves a point at distance `r` by a vector square to the axis and at
            // most `2 r` long, whose part along `n` is at most `2 r |n x a|` (the pin's bound).
            let drift = 2.0 * reach * n.cross(axis).length();
            if drift <= zone {
                return Err(SweepSolidError::Refused(SweepSolidRefusal::InItsPlane {
                    face: id,
                    drift,
                }));
            }
            let Surface::Plane(plane) = face.surface() else {
                return Err(SweepSolidError::Defect {
                    why: "a checked face is not planar",
                });
            };
            let height = (origin - plane.frame().origin()).dot(n).abs();
            if height > zone || n.dot(axis).abs() * reach > zone {
                return Err(SweepSolidError::Unsupported(
                    SweepSolidUnsupported::OffMeridian { face: id },
                ));
            }
        }
    }
    Ok(())
}

/// A selected edge's sweep, checked: its curve and interval, and the surface it sweeps.
struct EdgeSweep {
    curve: Curve,
    interval: Extent1d,
    surface: Surface,
}

/// The refusals of an edge, before anything is built, and the surface it sweeps.
fn check_edge(body: &Brep, e: EdgeId, step: Move, zone: f64) -> Result<EdgeSweep, SweepSolidError> {
    let edge = body.edge(e).ok_or(SweepSolidError::Defect {
        why: "a checked edge is gone",
    })?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Err(SweepSolidError::Defect {
            why: "a selected edge is collapsed",
        });
    };
    let ends = [edge.start().point(), edge.end().point()];
    let surface = match step {
        Move::Slide(v) => {
            let surface = slid_surface(curve, ends, v, zone)?.ok_or(
                SweepSolidError::Unsupported(SweepSolidUnsupported::SlidEdge { edge: e }),
            )?;
            onto_body(body, edge, v, zone)?;
            surface
        }
        Move::Turn { origin, axis, .. } => {
            turned_surface(e, curve, *interval, ends, origin, axis, zone)?
        }
    };
    Ok(EdgeSweep {
        curve: curve.clone(),
        interval: *interval,
        surface,
    })
}

/// The surface a slid edge sweeps: a plane for a line, a cylinder for a circle slid along
/// its axis; `None` for any other.
fn slid_surface(
    curve: &Curve,
    [p, q]: [Point3; 2],
    v: Vec3,
    zone: f64,
) -> Result<Option<Surface>, SweepSolidError> {
    Ok(match curve {
        // `z = d x v`, `x = d`: the slide is square to neither, so the plane holds both.
        Curve::Line(_) => {
            let d = q - p;
            Frame::new(p, d.cross(v), d).map(|f| Surface::Plane(Plane::new(f)))
        }
        Curve::Circle(c) if v.cross(c.frame().z().as_vec()).length() <= zone => {
            Some(Surface::Cylinder(
                Cylinder::new(*c.frame(), c.radius(), Sense::Forward).map_err(MakeError::from)?,
            ))
        }
        _ => None,
    })
}

/// The pin's `EdgeSweptOntoBody`: an edge between two planar faces of a solid slid with no
/// part along either face's outward normal past the resolution.
fn onto_body(body: &Brep, edge: Edge<'_>, v: Vec3, zone: f64) -> Result<(), SweepSolidError> {
    let fins: Vec<_> = edge.fins().collect();
    let [a, b] = fins.as_slice() else {
        return Ok(());
    };
    let outward = |f: FaceId| -> Result<Option<Vec3>, SweepSolidError> {
        let face = body.face(f).ok_or(SweepSolidError::Defect {
            why: "a fin's face is gone",
        })?;
        match face.surface() {
            Surface::Plane(_) => Ok(normals(face)?.1),
            _ => Ok(None),
        }
    };
    if let (Some(n1), Some(n2)) = (outward(a.face)?, outward(b.face)?) {
        // Near the edge the body lies on the inner side of both planes where the edge is
        // convex, and of at least one where it is concave: a slide whose parts along both
        // outward normals are within the resolution moves the edge into the body or along a
        // face (the pin's rule; a concave edge slid out of one face is left to the merge).
        let out = v.dot(n1).max(v.dot(n2));
        if out <= zone {
            return Err(SweepSolidError::Refused(SweepSolidRefusal::OntoBody {
                edge: edge.id(),
                outward: out,
            }));
        }
    }
    Ok(())
}

/// The surface of revolution a turned edge sweeps, its axis the turn's: a plane, cylinder or
/// cone for a line, a sphere or torus for a circular arc, either in a plane through the axis
/// (the pin's analytic revolutions). Refused where the edge meets the axis past its ends
/// (the pin's `RotOnCurve`).
fn turned_surface(
    e: EdgeId,
    curve: &Curve,
    interval: Extent1d,
    [p, q]: [Point3; 2],
    origin: Point3,
    axis: Vec3,
    zone: f64,
) -> Result<Surface, SweepSolidError> {
    let meets = SweepSolidError::Refused(SweepSolidRefusal::MeetsAxis { edge: e });
    let off = SweepSolidError::Unsupported(SweepSolidUnsupported::TurnedEdge { edge: e });
    // The half-plane through the axis that holds the edge's farthest of its ends and middle.
    let middle = curve.point(0.5 * (interval.min() + interval.max()));
    let far = [p, middle, q]
        .into_iter()
        .max_by(|a, b| off_axis(*a, origin, axis).total_cmp(&off_axis(*b, origin, axis)))
        .unwrap_or(p);
    let reach = off_axis(far, origin, axis);
    if reach <= zone {
        return Err(meets);
    }
    let d = far - origin;
    let radial = (d - axis * d.dot(axis)) * (1.0 / reach);
    let across = axis.cross(radial);
    // Radius and height in that half-plane (a negative radius is past the axis).
    let rh = |x: Point3| {
        let d = x - origin;
        (d.dot(radial), d.dot(axis))
    };
    let (a, b) = (rh(p), rh(q));
    if a.0 < -zone || b.0 < -zone {
        return Err(meets);
    }
    let frame = |h: f64| {
        Frame::new(origin + axis * h, axis, radial).ok_or(SweepSolidError::Defect {
            why: "a meridian frame has parallel axes",
        })
    };
    let mm = Length::from_mm;
    Ok(match curve {
        Curve::Line(_) => {
            if (p - origin).dot(across).abs() > zone || (q - origin).dot(across).abs() > zone {
                return Err(off);
            }
            if (a.0 - b.0).abs() <= zone {
                Surface::Cylinder(
                    Cylinder::new(frame(a.1)?, mm(0.5 * (a.0 + b.0)), Sense::Forward)
                        .map_err(MakeError::from)?,
                )
            } else if (a.1 - b.1).abs() <= zone {
                Surface::Plane(Plane::new(frame(0.5 * (a.1 + b.1))?))
            } else {
                // From the wider end, the radius changing by `tan(half_angle)` per unit up.
                let (big, small) = if a.0 >= b.0 { (a, b) } else { (b, a) };
                let half_angle = fmath::atan((small.0 - big.0) / (small.1 - big.1));
                Surface::Cone(
                    Cone::new(frame(big.1)?, mm(big.0), half_angle, Sense::Forward)
                        .map_err(MakeError::from)?,
                )
            }
        }
        Curve::Circle(c) => {
            let f = c.frame();
            let z = f.z().as_vec();
            let r = c.radius().mm();
            let centre = f.origin();
            if (centre - origin).dot(across).abs() > zone
                || z.dot(axis).abs() * r > zone
                || z.dot(radial).abs() * r > zone
            {
                return Err(off);
            }
            let (rc, hc) = rh(centre);
            // The circle's point nearest the axis, `centre - r radial`, is at the angle `t`
            // with `cos t = -radial . x` and `sense sin t = -radial . y`.
            let t = fmath::atan2(
                -c.sense().sign() * radial.dot(f.y().as_vec()),
                -radial.dot(f.x().as_vec()),
            );
            if rc - r <= zone && inside(t, interval, zone / r) {
                return Err(meets);
            }
            if rc.abs() <= zone {
                Surface::Sphere(
                    Sphere::new(frame(hc)?, c.radius(), Sense::Forward).map_err(MakeError::from)?,
                )
            } else if (rc.abs() - r).abs() <= zone {
                Surface::Torus(
                    Torus::horn(frame(hc)?, c.radius(), Sense::Forward).map_err(MakeError::from)?,
                )
            } else if rc.abs() > r {
                Surface::Torus(
                    Torus::new(frame(hc)?, mm(rc.abs()), c.radius(), Sense::Forward)
                        .map_err(MakeError::from)?,
                )
            } else {
                return Err(off);
            }
        }
        _ => return Err(off),
    })
}

/// Whether the angle `t`, taken modulo a turn, lies in `interval` more than `margin` from
/// both its ends.
fn inside(t: f64, interval: Extent1d, margin: f64) -> bool {
    let lo = interval.min();
    let t = t - TAU * ((t - lo) / TAU).floor();
    t > lo + margin && t < interval.max() - margin
}

/// A face's solid.
fn face_piece(face: Face<'_>, step: Move, cx: &mut Cx<'_>) -> Result<Brep, SweepSolidError> {
    match step {
        Move::Slide(v) => prism(face, v, cx)?.ok_or(SweepSolidError::Defect {
            why: "a checked face's prism is flat",
        }),
        Move::Turn {
            origin,
            axis,
            angle,
        } => {
            let (n, _) = normals(face)?;
            // The region in the meridian plane: the frame's y the axis, its z the face's
            // normal, so its x runs out from the axis in the face's plane.
            let frame = Frame::new(origin, n, axis.cross(n)).ok_or(SweepSolidError::Defect {
                why: "a meridian frame has parallel axes",
            })?;
            let region = face_region(face, &frame, cx.doc.resolution())?;
            let turn = if angle.abs() >= TAU {
                Turn::Full
            } else if angle > 0.0 {
                Turn::Partial {
                    from: 0.0,
                    to: angle,
                }
            } else {
                Turn::Partial {
                    from: angle,
                    to: 0.0,
                }
            };
            Ok(revolve(&region, &frame, turn, cx)?.body)
        }
    }
}

/// The shell of the outside next to `face`, if either side of it is outside.
fn void_shell(face: Face<'_>) -> Option<ShellId> {
    [FaceSide::Front, FaceSide::Back]
        .into_iter()
        .map(|side| face.shell(side))
        .find(|sh| !sh.region().is_solid())
        .map(scx_brep::Shell::id)
}

/// The shell of the outside a new piece at the edge `e` of `body` joins.
fn shell_at_edge(body: &Brep, e: EdgeId) -> Result<ShellId, SweepSolidError> {
    let edge = body.edge(e).ok_or(SweepSolidError::Defect {
        why: "a selected edge is gone from the cells",
    })?;
    for fin in edge.fins() {
        if let Some(sh) = body.face(fin.face).and_then(void_shell) {
            return Ok(sh);
        }
    }
    // A wire edge: the shell that holds it.
    body.shells()
        .find(|sh| sh.record().wires.contains(&e))
        .map(scx_brep::Shell::id)
        .ok_or(SweepSolidError::Defect {
            why: "a selected edge has no outside beside it",
        })
}

/// The shell of the outside a new edge at the vertex `v` of `body` joins.
fn shell_at_vertex(body: &Brep, v: VertexId) -> Result<ShellId, SweepSolidError> {
    if let Some(e) = body.edges().find(|e| e.ends().contains(&v)) {
        return shell_at_edge(body, e.id());
    }
    body.shells()
        .find(|sh| sh.record().lone_vertices.contains(&v))
        .map(scx_brep::Shell::id)
        .ok_or(SweepSolidError::Defect {
            why: "a selected vertex has no shell",
        })
}

/// A straight edge from `a` to `b`, over `[0, 1]`.
fn segment(
    draft: &mut Draft,
    a: VertexId,
    p: Point3,
    b: VertexId,
    q: Point3,
) -> Result<EdgeId, SweepSolidError> {
    let line = Line::new(p, q - p).map_err(MakeError::from)?;
    let unit = Extent1d::new(0.0, 1.0).ok_or(SweepSolidError::Defect {
        why: "the unit interval",
    })?;
    Ok(draft
        .add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: Curve::Line(line),
                interval: unit,
            },
            [a, b],
        ))
        .map_err(MakeError::from)?)
}

/// The edge a vertex sweeps: a use of it from the vertex, and the vertex's moved place (the
/// vertex itself for a whole turn).
#[derive(Debug, Clone, Copy)]
struct Path {
    edge: EdgeId,
    sense: Sense,
    far: VertexId,
}

/// The vertices' sweeps, each written once: a vertex two selected edges share, or one
/// selected with its edge, sweeps one edge (the pin's topology sweep sweeps each vertex once).
struct Paths {
    step: Move,
    made: Vec<(VertexId, Option<Path>)>,
}

impl Paths {
    const fn new(step: Move) -> Self {
        Self {
            step,
            made: Vec::new(),
        }
    }

    /// Whether the motion is a whole turn or more: the moved edge is the edge itself.
    fn whole(&self) -> bool {
        matches!(self.step, Move::Turn { angle, .. } if angle.abs() >= TAU)
    }

    /// The path of the vertex `v` at `p`, written onto `draft` the first time (`None` for a
    /// vertex on the axis, which stays), and whether this call wrote it.
    fn of(
        &mut self,
        draft: &mut Draft,
        v: VertexId,
        p: Point3,
        zone: f64,
    ) -> Result<(Option<Path>, bool), SweepSolidError> {
        if let Some(&(_, path)) = self.made.iter().find(|(w, _)| *w == v) {
            return Ok((path, false));
        }
        let path = match self.step {
            Move::Slide(d) => {
                let far = draft
                    .add_vertex(VertexRecord::new(p + d))
                    .map_err(MakeError::from)?;
                Some(Path {
                    edge: segment(draft, v, p, far, p + d)?,
                    sense: Sense::Forward,
                    far,
                })
            }
            Move::Turn {
                origin,
                axis,
                angle,
            } => {
                if off_axis(p, origin, axis) <= zone {
                    None
                } else {
                    Some(arc(draft, v, p, origin, axis, angle)?)
                }
            }
        };
        self.made.push((v, path));
        Ok((path, true))
    }

    /// The motion as a map of space, for an edge's moved copy.
    fn affine(&self) -> Result<Affine, SweepSolidError> {
        Ok(match self.step {
            Move::Slide(v) => Affine::translation(v),
            Move::Turn {
                origin,
                axis,
                angle,
            } => Affine::rotation(origin, axis, angle).map_err(|_| SweepSolidError::Defect {
                why: "a checked turn has no map",
            })?,
        })
    }
}

/// The arc the vertex `v` at `p` (off the axis) turns along, from `v`: a whole circle on `v`
/// alone for a whole turn or more.
fn arc(
    draft: &mut Draft,
    v: VertexId,
    p: Point3,
    origin: Point3,
    axis: Vec3,
    angle: f64,
) -> Result<Path, SweepSolidError> {
    let centre = origin + axis * (p - origin).dot(axis);
    let out = p - centre;
    let frame = Frame::new(centre, axis, out).ok_or(SweepSolidError::Defect {
        why: "a vertex's turn frame has parallel axes",
    })?;
    let circle = Circle::new(frame, Length::from_mm(out.length()), Sense::Forward)
        .map_err(MakeError::from)?;
    let whole = angle.abs() >= TAU;
    let span = angle.clamp(-TAU, TAU);
    let interval = if whole {
        Extent1d::new(0.0, TAU)
    } else {
        Extent1d::new(span.min(0.0), span.max(0.0))
    }
    .ok_or(SweepSolidError::Defect {
        why: "a turned vertex's interval",
    })?;
    // The circle runs with a positive turn: the arc starts on the vertex for one and ends
    // there for a negative turn.
    let far = if whole {
        v
    } else {
        draft
            .add_vertex(VertexRecord::new(circle.point(span)))
            .map_err(MakeError::from)?
    };
    let (ends, sense) = if angle > 0.0 {
        ([v, far], Sense::Forward)
    } else {
        ([far, v], Sense::Reversed)
    };
    let edge = draft
        .add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: Curve::Circle(circle),
                interval,
            },
            ends,
        ))
        .map_err(MakeError::from)?;
    Ok(Path { edge, sense, far })
}

/// Writes the face the edge `e` of `body` sweeps onto `draft`, on the body's edge, in the
/// outside's shell at the edge: bounded by the edge, its end's path, its moved copy back and
/// its start's path back. A whole turn's moved copy is the edge itself, its seam; an end on
/// the axis has no path, a pole of the surface (a collapsed edge, but in a plane).
fn attach_edge(
    body: &Brep,
    draft: &mut Draft,
    paths: &mut Paths,
    e: EdgeId,
    sweep: &EdgeSweep,
    cx: &Cx<'_>,
) -> Result<(), SweepSolidError> {
    let doc = cx.doc;
    let zone = doc.resolution().zone().mm();
    let edge = body.edge(e).ok_or(SweepSolidError::Defect {
        why: "a selected edge is gone from the cells",
    })?;
    let [a, b] = edge.ends();
    let (p, q) = (edge.start().point(), edge.end().point());
    let (from_p, _) = paths.of(draft, a, p, zone)?;
    let from_q = if a == b {
        from_p
    } else {
        paths.of(draft, b, q, zone)?.0
    };
    let copy = if paths.whole() {
        e
    } else {
        let (moved, shift) = sweep
            .curve
            .transformed(&paths.affine()?)
            .map_err(MakeError::from)?;
        let far = shift
            .extent(sweep.interval)
            .ok_or(SweepSolidError::Defect {
                why: "a swept edge's interval overflows",
            })?;
        let ends = [from_p.map_or(a, |w| w.far), from_q.map_or(b, |w| w.far)];
        draft
            .add_edge(EdgeGeom::new(
                EdgeShape::Curve {
                    curve: moved,
                    interval: far,
                },
                ends,
            ))
            .map_err(MakeError::from)?
    };
    let plane = matches!(sweep.surface, Surface::Plane(_));
    let mut uses = vec![(e, Sense::Forward)];
    rim(draft, &mut uses, from_q, b, Sense::Forward, plane)?;
    uses.push((copy, Sense::Reversed));
    rim(draft, &mut uses, from_p, a, Sense::Reversed, plane)?;
    // The loop runs counter-clockwise seen from the surface's front when the front is
    // `t x w`: `t` the edge's direction and `w` the motion's at the edge's middle.
    let s = 0.5 * (sweep.interval.min() + sweep.interval.max());
    let x = sweep.curve.point(s);
    let t = sweep
        .curve
        .tangent_dir(s, Approach::Above)
        .ok_or(SweepSolidError::Defect {
            why: "a swept edge has no direction at its middle",
        })?
        .as_vec();
    let w = match paths.step {
        Move::Slide(v) => v,
        Move::Turn {
            origin,
            axis,
            angle,
        } => axis.cross(x - origin) * angle.signum(),
    };
    let uv = sweep
        .surface
        .invert(x, None, None, &mut Budget::unlimited(), cx.stop)
        .map_err(MakeError::from)?
        .into_foot()
        .at;
    let front = sweep
        .surface
        .normal(uv, [Approach::Above; 2])
        .ok_or(SweepSolidError::Defect {
            why: "a swept edge's surface has no normal at its middle",
        })?
        .as_vec();
    if front.dot(t.cross(w)) < 0.0 {
        uses.reverse();
        for u in &mut uses {
            u.1 = u.1.reversed();
        }
    }
    let shell = shell_at_edge(body, e)?;
    let records = draft
        .exact_loops(&sweep.surface, &[uses], doc)
        .map_err(MakeError::from)?;
    draft
        .add_face(FaceRecord::new(
            sweep.surface.clone(),
            [shell, shell],
            records,
        ))
        .map_err(MakeError::from)?;
    // A sheet ends at the edge and at its ends' paths, so its fins go in among the others
    // there by angle.
    order_fins(draft, e, true, zone).map_err(SweepSolidError::Boolean)?;
    for w in [from_p, from_q].into_iter().flatten() {
        order_fins(draft, w.edge, true, zone).map_err(SweepSolidError::Boolean)?;
    }
    Ok(())
}

/// Pushes the use of a face's loop at the vertex `v`: its path in `sense` (against the
/// path's own when `Reversed`), or for a vertex on the axis a collapsed edge of the face's
/// own, none for a plane, which passes through it.
fn rim(
    draft: &mut Draft,
    uses: &mut Vec<(EdgeId, Sense)>,
    path: Option<Path>,
    v: VertexId,
    sense: Sense,
    plane: bool,
) -> Result<(), SweepSolidError> {
    match path {
        Some(w) => uses.push((
            w.edge,
            if sense == Sense::Forward {
                w.sense
            } else {
                w.sense.reversed()
            },
        )),
        None if plane => {}
        None => {
            let pole = draft
                .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [v, v]))
                .map_err(MakeError::from)?;
            uses.push((pole, Sense::Forward));
        }
    }
    Ok(())
}

/// Writes the edge the vertex `v` of `body` sweeps onto `draft`, as a wire from the vertex
/// in the outside's shell at it, unless a selected edge's face already took it.
fn attach_vertex(
    body: &Brep,
    draft: &mut Draft,
    paths: &mut Paths,
    v: VertexId,
    zone: f64,
) -> Result<(), SweepSolidError> {
    let p = body
        .vertex(v)
        .ok_or(SweepSolidError::Defect {
            why: "a selected vertex is gone from the cells",
        })?
        .point();
    let (path, fresh) = paths.of(draft, v, p, zone)?;
    let path = path.ok_or(SweepSolidError::Defect {
        why: "a vertex on the axis passed its check",
    })?;
    if fresh {
        let shell = shell_at_vertex(body, v)?;
        draft
            .shell_mut(shell)
            .ok_or(SweepSolidError::Defect {
                why: "the outside's shell is gone",
            })?
            .wires
            .push(path.edge);
    }
    Ok(())
}
