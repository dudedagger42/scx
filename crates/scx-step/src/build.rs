// Written for solidcorex (docs/research/74-step6-idiom-prep.md §29).
//! The analytic build of one body: the file's entities read into the shared finishing step
//! ([`crate::assemble`]), then the import check.
//!
//! This module reads: each `VERTEX_POINT` is a vertex and each `EDGE_CURVE` an edge, given to
//! the [`Assembler`] the first time a face uses it, so entities the file shares are shared; each
//! face's surface is made and its bounds turned by `FACE_BOUND.orientation`
//! and any `ORIENTED_FACE`. The assembler does the rest (gaps, pcurves, seams, orientation; its
//! module lists the steps), and the body is checked under `Scope::Import`: a body with findings
//! is given with them.

use scx_brep::op::Cx;
use scx_brep::{Brep, Document, EdgeId, VertexId};
use scx_check::Scope;
use scx_num::frame::Sense;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::Point3;
use scx_p21::Exchange;
use scx_p21::part42::read::Reader;
use scx_stitch::open_edges;
use scx_surface::Surface;

use crate::assemble::{
    Assembled, Assembler, BoundSpec, Corner, EdgeSpec, FaceSpec, ShellSpec, allowance, along,
    reversed, sew,
};
use crate::geom::{self, NotMade};
use crate::import::{BuildError, Built, Import, Note, Recognition, Unbuilt, Waits};
use crate::skeleton::{boolean, get, reference, refs, wrong};
use crate::{ImportedBody, ReadOptions, ShellPlan, SolidOrSheet, StepError, read};

type Result<T> = core::result::Result<T, BuildError>;

fn made(entity: u64, n: NotMade) -> BuildError {
    n.at(entity)
}

/// The file's side of a build: the exchange, its reader, and the assembly it feeds.
struct Reading<'a> {
    ex: &'a Exchange,
    reader: Reader<'a>,
    asm: Assembler<'a>,
}

/// Builds `body` from `ex` in `cx`'s document. The body is built once; the product tree
/// places it.
///
/// # Errors
///
/// [`BuildError`]: a kind a later task reads ([`BuildError::Pending`]), an entity or
/// geometry the body cannot be made of, a gap the budget leaves undecided, a shell that
/// cannot be oriented, or records that do not finish.
pub fn build(ex: &Exchange, body: &ImportedBody, cx: &mut Cx<'_>) -> Result<Built> {
    let (body_out, parts) = run(ex, body, cx, None)?;
    finished(body, body_out, parts, None, cx)
}

/// [`build`], and where the file's own topology leaves the body open, closes it through
/// `scx-stitch` (SP4, [`ReadOptions::closing_gaps`], 74 §68).
///
/// The file is built as [`build`] builds it first: a body that closes is exactly that body,
/// and the stitch is not run. Where that build is refused for loops that do not close or
/// edges that do not pair ([`BuildError::Unfinished`], [`BuildError::NotOrientable`]: where
/// the pin joins the vertices it reads at one point, the cause its joining answers), and for
/// a sheet that has open edges, each face is built as a sheet of its own, on edges and vertices of
/// its own, with the vertices of one face within the body's allowance (the file's stated
/// uncertainty, never below the document's zone) made one. The sheets are then sewn by
/// [`sew_within`] at that allowance: vertices and edges of different faces within it are one,
/// each join certified, and a solid's result is oriented by the certified volume sign. What
/// stays open past the allowance is [`BuildError::Stitch`] for a solid, and stays open (named
/// in [`Built::stitch`]) for a sheet.
///
/// # Errors
///
/// As [`build`]; [`BuildError::Stitch`] where the stitch refuses or cannot close a solid.
pub fn build_closing_gaps(ex: &Exchange, body: &ImportedBody, cx: &mut Cx<'_>) -> Result<Built> {
    match build(ex, body, cx) {
        Err(BuildError::Unfinished(_) | BuildError::NotOrientable { .. }) => close(ex, body, cx),
        Ok(built) if body.kind == SolidOrSheet::Sheet && !open_edges(&built.body).is_empty() => {
            close(ex, body, cx)
        }
        r => r,
    }
}

/// The body as one sheet per face, sewn at its allowance.
fn close(ex: &Exchange, body: &ImportedBody, cx: &mut Cx<'_>) -> Result<Built> {
    let join = allowance_of(*cx.doc, body);
    // A shell of its own for each face: the faces do not meet yet, and a shell is connected.
    let sheets = ImportedBody {
        kind: SolidOrSheet::Sheet,
        shells: body
            .shells
            .iter()
            .flat_map(|s| {
                s.faces.iter().map(|f| ShellPlan {
                    entity: s.entity,
                    role: s.role,
                    closed: s.closed,
                    reversed: s.reversed,
                    faces: vec![f.clone()],
                })
            })
            .collect(),
        ..body.clone()
    };
    let (exploded, parts) = run(ex, &sheets, cx, Some(join))?;
    let (sewn, parts, report) = sew(&exploded, parts, body.kind, join, cx)?;
    finished(body, sewn, parts, Some(report), cx)
}

/// The built body of `parts`, after the import check.
fn finished(
    body: &ImportedBody,
    body_out: Brep,
    mut parts: Assembled,
    stitch: Option<scx_stitch::StitchReport>,
    cx: &mut Cx<'_>,
) -> Result<Built> {
    let findings = scx_check::check_proved(&body_out, &parts.proofs, cx, Scope::Import)
        .map_err(BuildError::Check)?;
    parts.raised.sort_by_key(|r| r.entity);
    Ok(Built {
        entity: body.entity,
        name: body.name.clone(),
        kind: body.kind,
        body: body_out,
        recognized: parts.recognized,
        raised: parts.raised,
        notes: parts.notes,
        findings,
        faces: parts.faces,
        edges: parts.edges,
        vertices: parts.vertices,
        stitch,
    })
}

/// The body's allowance as [`Assembler::allowance`].
fn allowance_of(doc: Document, body: &ImportedBody) -> f64 {
    allowance(doc, body.context.uncertainty)
}

/// Everything of the build but the check: the finished body and what it says. With `join`,
/// every face is made on edges and vertices of its own, its vertices within `join` of each
/// other one vertex (a sheet per face, for [`close`]).
fn run(
    ex: &Exchange,
    body: &ImportedBody,
    cx: &mut Cx<'_>,
    join: Option<f64>,
) -> Result<(Brep, Assembled)> {
    let shells = body
        .shells
        .iter()
        .map(|s| ShellSpec {
            entity: s.entity,
            role: s.role,
            reversed: s.reversed,
        })
        .collect();
    let mut b = Reading {
        ex,
        reader: Reader::new(ex, body.context.units),
        asm: Assembler::new(cx.doc, body.kind, body.context.uncertainty, shells, join),
    };
    // A surface may be stated as a quadric within the body's allowance (SP2b).
    let accuracy =
        Accuracy::new(Length::from_mm(b.asm.allowance())).ok_or(BuildError::Pending {
            entity: body.entity,
            waits: Waits::OtherSurface,
        })?;
    let mut recognition_budget = cx.budget();
    for (k, shell) in body.shells.iter().enumerate() {
        for plan in &shell.faces {
            let mut rec = geom::Recognize {
                accuracy,
                budget: &mut recognition_budget,
                stop: cx.stop,
            };
            let f = b.face(plan, k, &mut rec)?;
            b.asm.add_face(f);
        }
    }
    b.asm.finish(cx)
}

/// Reads `ex` and builds each body it lists, once. A body that cannot be built is
/// [`Unbuilt`] with its cause, and the rest are built; the report's
/// [`raised`](crate::ImportReport::raised) holds every built body's raises in entity order.
///
/// # Errors
///
/// [`StepError`] where the read refuses the file.
pub fn import(
    ex: &Exchange,
    opts: &ReadOptions,
    cx: &mut Cx<'_>,
) -> core::result::Result<Import, StepError> {
    let mut read = read(ex, opts)?;
    let mut built = Vec::new();
    let mut unbuilt = Vec::new();
    for body in &read.bodies {
        let made = if opts.close_gaps {
            build_closing_gaps(ex, body, cx)
        } else {
            build(ex, body, cx)
        };
        match made {
            Ok(b) => {
                let b = if opts.heal {
                    crate::heal::healed(b, cx)
                } else {
                    b
                };
                read.report.raised.extend(b.raised.iter().copied());
                built.push(b);
            }
            Err(why) => unbuilt.push(Unbuilt {
                entity: body.entity,
                why,
            }),
        }
    }
    read.report.raised.sort_by_key(|r| r.entity);
    Ok(Import {
        read,
        built,
        unbuilt,
    })
}

impl Reading<'_> {
    fn vertex(&mut self, id: u64) -> Result<Corner> {
        if let Some(v) = self.asm.vertex_of(id) {
            return Ok(v);
        }
        let e = get(self.ex, id)?;
        let p = e
            .record("VERTEX_POINT")
            .ok_or_else(|| wrong(e, id, "VERTEX_POINT"))?;
        let at = reference(id, p, 1)?;
        let q = self.reader.point(at).map_err(|x| x.within(id))?;
        self.asm.add_vertex(id, Point3::new(q[0], q[1], q[2]))
    }

    /// The edge of an `EDGE_CURVE`, and whether it runs the entity's way.
    fn edge(&mut self, id: u64, rec: &mut geom::Recognize<'_>) -> Result<(EdgeId, Sense)> {
        if let Some(e) = self.asm.edge_of(id) {
            return Ok(e);
        }
        let e = get(self.ex, id)?;
        let p = e
            .record("EDGE_CURVE")
            .ok_or_else(|| wrong(e, id, "EDGE_CURVE"))?;
        let (v1, v2, g) = (
            reference(id, p, 1)?,
            reference(id, p, 2)?,
            reference(id, p, 3)?,
        );
        let same = boolean(id, p, 4)?;
        let (start, end) = (self.vertex(v1)?, self.vertex(v2)?);
        let read = self.reader.curve(g).map_err(|x| x.within(id))?;
        let curve = geom::curve(&read).map_err(|n| made(g, n))?;
        self.asm.add_edge(
            EdgeSpec {
                entity: id,
                curve_entity: g,
                curve,
                start,
                end,
                same_sense: same,
            },
            rec.budget,
            rec.stop,
        )
    }

    /// The part of the spindle torus `read` that a face bounded by `loops` and `points` is
    /// on: the first of its boundary's points (each edge's middle, then its ends) that tells
    /// the parts apart; the last refusal (the surface's own, made alone) where none does.
    fn spindle(
        &self,
        read: &scx_p21::part42::geom::Surface,
        loops: &[BoundSpec],
        points: &[VertexId],
        mut refused: NotMade,
    ) -> core::result::Result<Surface, NotMade> {
        let sides = loops
            .iter()
            .flat_map(|l| l.uses.iter())
            .flat_map(|&(e, _)| self.asm.edge_points(e))
            .chain(points.iter().filter_map(|&v| self.asm.vertex_point(v)));
        for side in sides {
            match geom::spindle_at(read, side) {
                Some(Ok(s)) => return Ok(s),
                Some(Err(n)) => refused = n,
                None => break,
            }
        }
        Err(refused)
    }

    /// A face's surface and bounds, in the file's senses about the face's normal (turned
    /// where an `ORIENTED_FACE` reverses it).
    fn face(
        &mut self,
        plan: &crate::FacePlan,
        shell: usize,
        rec: &mut geom::Recognize<'_>,
    ) -> Result<FaceSpec> {
        let (id, surface) = (plan.entity, plan.surface);
        let e = get(self.ex, id)?;
        let p = e
            .record("ADVANCED_FACE")
            .or_else(|| e.record("FACE_SURFACE"))
            .ok_or_else(|| wrong(e, id, "a face with a surface"))?;
        let bounds = refs(id, p, 1)?;
        let read = self.reader.surface(surface).map_err(|x| x.within(id))?;
        let mut loops = Vec::with_capacity(bounds.len());
        let mut points = Vec::new();
        for bid in bounds {
            let be = get(self.ex, bid)?;
            let (bp, outer) = if let Some(bp) = be.record("FACE_OUTER_BOUND") {
                (bp, true)
            } else if let Some(bp) = be.record("FACE_BOUND") {
                (bp, false)
            } else {
                return Err(wrong(be, bid, "a face bound").within(id).into());
            };
            let lid = reference(bid, bp, 1)?;
            let orientation = boolean(bid, bp, 2)?;
            let le = get(self.ex, lid)?;
            if let Some(vp) = le.record("VERTEX_LOOP") {
                // A point bound: the seam pass takes it where it is a pole.
                let v = self.vertex(reference(lid, vp, 1)?)?;
                points.push(v.id());
                continue;
            }
            let lp = le
                .record("EDGE_LOOP")
                .ok_or_else(|| wrong(le, lid, "EDGE_LOOP"))?;
            let mut uses = Vec::new();
            let mut keys = Vec::new();
            for oid in refs(lid, lp, 1)? {
                let oe = get(self.ex, oid)?;
                // A SEAM_EDGE is an oriented_edge with the pcurve it runs along (ISO 10303-42);
                // its edge and orientation are where an ORIENTED_EDGE has them, and the pcurve
                // is not read (the edge's own curve is).
                let op = oe
                    .record("ORIENTED_EDGE")
                    .or_else(|| oe.record("SEAM_EDGE"))
                    .ok_or_else(|| wrong(oe, oid, "ORIENTED_EDGE"))?;
                let ec = reference(oid, op, 3)?;
                let forward = boolean(oid, op, 4)?;
                // The edge runs from the `EDGE_CURVE`'s second vertex to its first when it
                // runs against the entity.
                let (edge, way) = self.edge(ec, rec)?;
                uses.push((edge, along(forward == (way == Sense::Forward))));
                keys.push(ec);
            }
            if orientation == plan.reversed {
                // `FACE_BOUND.orientation`, turned again by an `ORIENTED_FACE` that
                // reverses the face (its bounds are `conditional_reverse`d).
                uses = reversed(&uses);
                keys.reverse();
            }
            for (&key, &(_, sense)) in keys.iter().zip(&uses) {
                self.asm.copy_use(key, sense);
            }
            loops.push(BoundSpec { uses, outer });
        }
        // The face's vertices, where a spline side close to one is made a pole at it.
        let corners: Vec<Point3> = loops
            .iter()
            .flat_map(|l| &l.uses)
            .flat_map(|&(e, _)| self.asm.edge_points(e).into_iter().skip(1))
            .chain(points.iter().filter_map(|&v| self.asm.vertex_point(v)))
            .collect();
        // A spindle torus is the part its face is on: made once the face's edges are read.
        let alone = match geom::cornered(&read, rec, &corners) {
            Err(n) if geom::sided(&read) => Err(n),
            m => Ok(m.map_err(|n| made(surface, n))?),
        };
        if let Ok((surf, Some(deviation))) = &alone {
            self.asm.note(Note::Recognized {
                face: id,
                deviation: deviation.mm(),
            });
            self.asm.recognized(Recognition {
                face: id,
                surface,
                built_on: surf.clone(),
                deviation: *deviation,
            });
        }
        let surf = match alone {
            Ok((surf, _)) => surf,
            Err(refused) => self
                .spindle(&read, &loops, &points, refused)
                .map_err(|n| made(surface, n))?,
        };
        Ok(FaceSpec {
            entity: id,
            shell,
            surface: surf,
            natural: plan.same_sense != plan.reversed,
            bounds: loops,
            points,
        })
    }
}
