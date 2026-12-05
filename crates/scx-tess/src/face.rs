// Written for solidcorex. Apache-2.0.
//! [`tessellate`]: a body's faces triangulated on its [`wireframe`](crate::wireframe)
//! (research 72 TS2, TS3).
//!
//! A planar face is a constrained Delaunay triangulation ([`crate::cdt`]) of its loops'
//! edge polylines in the plane's `uv`, with no point added. A cylinder, cone, sphere or
//! torus face is triangulated in its own `uv` with interior points, refined until every
//! triangle is within the chord ([`crate::curved`]). Either way every triangle side on the
//! boundary is a polyline segment, so two faces meeting at an edge use the same indices
//! and a closed body gives a closed mesh by construction. NURBS and procedural faces are
//! meshed through their nets with a proved bound ([`crate::grid`]).

use std::collections::BTreeMap;

use scx_brep::{Brep, EdgeShape, Face, FaceId, FaceSide};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Sense;
use scx_num::interval::round_up;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface, SurfaceKind};

use crate::boundary::{Cut, Reach, faulty, hopeful, mendable, repair};
use crate::cdt::{CdtError, triangulate};
pub(crate) use crate::curved::Written;
use crate::curved::{
    Corners, Held, Lines, Points, Rules, SLACK, Split, curved_face, folds, gather, refine,
};
use crate::error::{TessDefect, TessError, TessRefusal, TessUnsupported};
use crate::grid::{Grid, Grids};
use crate::guided::FaceGuides;
use crate::mesh::{EdgePolyline, Mesh};
use crate::spec::{Ask, TessSpec};
use crate::stats::{AveragedPole, PlanStats, RefusedFace, Unshaped};
use crate::wire::{wire, wire_for};

/// The mesh of every face of `body` under `spec`: [`wireframe`](crate::wireframe)'s points
/// and polylines, then each face's triangles in face id order.
///
/// # Errors
///
/// As [`tessellate_faces`] over every face.
pub fn tessellate(
    body: &Brep,
    spec: &TessSpec,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Mesh, TessError> {
    let faces: Vec<FaceId> = body.faces().map(Face::id).collect();
    tessellate_faces(body, spec, &faces, budget, stop)
}

/// The mesh of the listed faces of `body`: the whole [`wireframe`](crate::wireframe), then
/// the triangles of each listed face in face id order, whatever the list's order or repeats.
///
/// Each triangle is counter-clockwise seen from outside the solid (from the face's front
/// when neither or both sides are solid). A plane's normals are the plane's on that side; a
/// curved face's are the surface's at each corner: on a pole or apex its limit along the
/// triangle's way in (on a net to order three; past it the mean of its triangles' normals
/// there, named in [`PlanStats::averaged_poles`]), on a NURBS face's C0 knot line its
/// triangle's side's. One unit of `budget` per point inserted and per flip, on top of the
/// wireframe's; a curved face pays again for each refinement round's triangulation.
///
/// # Errors
///
/// [`TessRefusal::NoFace`] for an id that is not a live face; [`TessUnsupported::FaceKind`]
/// for a listed NURBS or procedural face with no bound (no net over it, second partials
/// that cannot be enclosed, or under an angle bound a pole's turn not proved or a C0 knot
/// line not kept as triangle sides); [`TessRefusal::FaceTooFine`] when a curved face would need more
/// points than a mesh indexes; [`TessDefect::Crossing`] when two of a face's polyline
/// segments cross: on a plane, two edges not proved apart, or still crossing after the most
/// rounds of points put between; on a curved face, two edges closer than their chords
/// allow; [`TessDefect::Duplicate`]
/// when two of a face's points coincide in `uv`, or a plane's triangle is flat to rounding;
/// [`TessDefect::Refinement`] when a curved
/// face still has a triangle outside its bound after the most rounds;
/// [`TessDefect::Folded`] when two triangles still fold back on each other after the most rounds
/// of mending; [`TessDefect::Doubled`] when two faces' triangles still share a chord off every edge after
/// one of them was meshed again with a point on it; otherwise as
/// [`wireframe`](crate::wireframe).
pub fn tessellate_faces(
    body: &Brep,
    spec: &TessSpec,
    faces: &[FaceId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Mesh, TessError> {
    let mut ids = faces.to_vec();
    ids.sort_unstable();
    ids.dedup();
    let grids = Grids::new(body);
    let mut jobs = Vec::with_capacity(ids.len());
    for &id in &ids {
        let face = body
            .face(id)
            .ok_or(TessError::Refused(TessRefusal::NoFace { face: id }))?;
        let work = work_of(face, spec, &grids).ok_or_else(|| unsupported(face))?;
        jobs.push((face, work));
    }
    let mut on = wire(body, spec, &grids, budget, stop)?;
    let points = on.0.positions.len();
    let first = match mesh_all(body, spec, &ids, &jobs, &mut on, budget, stop) {
        Err(e) if mendable(body, &e) => e,
        done => return done,
    };
    let on = if on.0.edges.is_empty() {
        // Shaping cut an edge of it, or a whole mesh was refused and went with it.
        wire(body, spec, &grids, budget, stop)?
    } else {
        // The wireframe, with the faces before the refused one on it.
        on.0.positions.truncate(points);
        on.0.triangles.clear();
        on.0.normals.clear();
        on.0.face_of.clear();
        on.0.chord_bound.clear();
        on
    };
    match mend_edges(body, spec, &ids, faulty(&first), on, stop)? {
        Some(mut on) => mesh_all(body, spec, &ids, &jobs, &mut on, budget, stop),
        None => Err(first),
    }
}

/// A wireframe and its sample parameters, as [`wire`] gives them.
type Wire = (Mesh, Vec<Vec<f64>>);

/// The mesh of the faces `ids` (their `jobs`) on the wireframe `on`.
fn mesh_all(
    body: &Brep,
    spec: &TessSpec,
    ids: &[FaceId],
    jobs: &[(Face<'_>, Work<'_>)],
    on: &mut Wire,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Mesh, TessError> {
    let mut scratch = FaceScratch::default();
    let mut run = rounds(body, spec, false, on, |mesh, lines, points| {
        for (face, work) in jobs {
            stop.check()?;
            mesh_face(
                mesh,
                lines,
                *face,
                work,
                &mut scratch,
                points,
                spec,
                budget,
                stop,
            )?;
        }
        Ok(())
    })?;
    if let Some(&face) = run.points.flat.first() {
        return Err(TessError::Defect(TessDefect::Duplicate { face }));
    }
    meet(body, spec, ids, jobs, &mut run, budget, stop)?;
    Ok(run.mesh)
}

/// The wireframe `on` with its polylines [`repair`]ed, `None` for nothing to mend.
#[cold]
fn mend_edges(
    body: &Brep,
    spec: &TessSpec,
    ids: &[FaceId],
    must: Option<FaceId>,
    mut on: Wire,
    stop: &Stop,
) -> Result<Option<Wire>, TessError> {
    let line_of = lines_of(body, &on.0);
    let put = |on: &mut Wire, cuts: &[Cut]| cut_edges(body, &mut on.0, &mut on.1, cuts);
    Ok(repair(
        body,
        Reach::of(spec),
        ids,
        must,
        &mut on,
        &line_of,
        put,
        stop,
    )?
    .then_some(on))
}

/// A display plan of `body` under `spec`: the mesh of every face that can be meshed, and
/// [`PlanStats`] naming how each was meshed and what was left out.
///
/// As [`tessellate`], but a face or edge that cannot be meshed is left out and named, not
/// the end of the run, so a viewport still draws the rest (the pin's `plan`): a face of a
/// kind with no bound, its edges then sampled for their other faces alone; an edge that
/// cannot be sampled, with no polyline in the mesh's `edges`, and its faces; a face whose
/// own triangulation fails, with no triangles. Nothing is substituted for what is left
/// out: every face and polyline in the mesh holds `spec` as [`tessellate`]'s do, and the
/// mesh of a body with nothing left out is [`tessellate`]'s, bit for bit.
///
/// # Errors
///
/// [`TessRefusal::Resolution`] for a body of another resolution than the spec's;
/// [`TessError::Exhausted`], [`TessError::Cancelled`]; [`TessDefect::Crack`] when the faces
/// meshed do not meet along an edge.
pub fn plan(
    body: &Brep,
    spec: &TessSpec,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Mesh, PlanStats), TessError> {
    plan_with(body, spec, &[], &[], budget, stop)
}

/// [`plan`] with `stations[e]` made samples of the edge of slot `e`, and each of `guides`
/// (sorted by face) held as triangle sides of its face, its points written to it (the pin's
/// `plan_with_stations`, [`crate::guided`]). A guided face meshed by another rule than the
/// grid's is refused.
pub(crate) fn plan_with(
    body: &Brep,
    spec: &TessSpec,
    stations: &[Vec<f64>],
    guides: &[FaceGuides],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Mesh, PlanStats), TessError> {
    let (mesh, stats, _) = plan_run(body, spec, stations, guides, false, budget, stop)?;
    Ok((mesh, stats))
}

/// [`plan_with`], and with `uv` the triangles the faces' meshing wrote, each with its corners'
/// `uv` ([`Written`]), for the display isoparm lines ([`crate::isoparms`]).
#[allow(clippy::too_many_arguments)]
pub(crate) fn plan_run(
    body: &Brep,
    spec: &TessSpec,
    stations: &[Vec<f64>],
    guides: &[FaceGuides],
    uv: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Mesh, PlanStats, Vec<Written>), TessError> {
    let mut stats = PlanStats::default();
    let mut keep = vec![false; body.face_slots()];
    let grids = Grids::new(body);
    let mut jobs = Vec::with_capacity(body.faces().len());
    for face in body.faces() {
        let guided = guides
            .binary_search_by_key(&face.id(), FaceGuides::face)
            .ok()
            .and_then(|k| guides.get(k));
        let work = match (work_of(face, spec, &grids), guided) {
            (Some(Work::Grid(grid, None)), Some(g)) => Some(Work::Grid(grid, Some(g))),
            (_, Some(_)) => None,
            (work, None) => work,
        };
        match work {
            Some(work) => {
                if let Some(k) = keep.get_mut(face.id().index()) {
                    *k = true;
                }
                jobs.push((face, work));
            }
            None => stats.unmeshed.push(RefusedFace {
                face: face.id(),
                reason: unsupported(face),
            }),
        }
    }
    let kept = |keep: &[bool], f: FaceId| keep.get(f.index()).copied().unwrap_or(false);
    let mut on = wire_for(
        body,
        spec,
        |f| kept(&keep, f),
        &grids,
        stations,
        Some(&mut stats.unsampled_edges),
        budget,
        stop,
    )?;
    for refused in &stats.unsampled_edges {
        let Some(edge) = body.edge(refused.edge) else {
            continue;
        };
        for u in edge.uses() {
            let f = u.face().id();
            if let Some(k) = keep.get_mut(f.index())
                && *k
            {
                *k = false;
                stats.unmeshed.push(RefusedFace {
                    face: f,
                    reason: refused.reason,
                });
            }
        }
    }
    let points = on.0.positions.len();
    let mut made = plan_all(body, spec, &jobs, &keep, uv, &mut on, budget, stop);
    // Any face refused for its edges' polylines, or a crack: mended, the whole is meshed once
    // more.
    let amiss = match &made {
        Ok((_, round, _)) => round.unmeshed.iter().any(|r| mendable(body, &r.reason)),
        Err(e) => mendable(body, e),
    };
    if amiss {
        let ids: Vec<FaceId> = jobs.iter().map(|(face, _)| face.id()).collect();
        let on = match &made {
            // The wireframe is the mesh's first points and its polylines: shaping alone cuts it.
            Ok((mesh, ..)) if spec.min_angle().is_none() => {
                let wire = Mesh {
                    positions: mesh.positions.iter().take(points).copied().collect(),
                    edges: mesh.edges.clone(),
                    ..Mesh::default()
                };
                (wire, core::mem::take(&mut on.1))
            }
            _ => wire_for(
                body,
                spec,
                |f| ids.binary_search(&f).is_ok(),
                &grids,
                stations,
                Some(&mut Vec::new()),
                budget,
                stop,
            )?,
        };
        let ids: Vec<FaceId> = ids.into_iter().filter(|f| kept(&keep, *f)).collect();
        let hope = match &made {
            Ok((_, round, _)) => {
                let refused = round.unmeshed.iter().filter(|r| mendable(body, &r.reason));
                let line_of = lines_of(body, &on.0);
                hopeful(
                    body,
                    Reach::of(spec),
                    refused.map(|r| r.face),
                    &on,
                    &line_of,
                    stop,
                )?
            }
            Err(_) => true,
        };
        if hope && let Some(mut on) = mend_edges(body, spec, &ids, None, on, stop)? {
            made = plan_all(body, spec, &jobs, &keep, uv, &mut on, budget, stop);
        }
    }
    let (mesh, round, written) = made?;
    stats.planar = round.planar;
    stats.curved = round.curved;
    stats.grid = round.grid;
    stats.unmeshed.extend(round.unmeshed);
    stats.unshaped = round.unshaped;
    stats.averaged_poles = round.averaged_poles;
    stats.unmeshed.sort_unstable_by_key(|r| r.face);
    Ok((mesh, stats, written))
}

/// The mesh of those of `jobs` that are kept and can be meshed on the wireframe `on`, and how
/// each was meshed or why not. Leaves the mesh's polylines' parameters in `on`.
fn plan_all(
    body: &Brep,
    spec: &TessSpec,
    jobs: &[(Face<'_>, Work<'_>)],
    keep: &[bool],
    uv: bool,
    on: &mut Wire,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Mesh, PlanStats, Vec<Written>), TessError> {
    let mut scratch = FaceScratch::default();
    let mut run = rounds(body, spec, uv, on, |mesh, lines, points| {
        let mut round = PlanStats::default();
        let mut ids = Vec::with_capacity(jobs.len());
        for (face, work) in jobs {
            if !keep.get(face.id().index()).copied().unwrap_or(false) {
                continue;
            }
            stop.check()?;
            let at = [
                mesh.positions.len(),
                mesh.triangles.len(),
                mesh.chord_bound.len(),
            ];
            match mesh_face(
                mesh,
                lines,
                *face,
                work,
                &mut scratch,
                points,
                spec,
                budget,
                stop,
            ) {
                Ok(()) => {
                    ids.push(face.id());
                    match work {
                        Work::Plane(_) => round.planar += 1,
                        Work::Curved(_) => round.curved += 1,
                        Work::Grid(..) => round.grid += 1,
                    }
                    if let Some(angle) = points.unshaped {
                        round.unshaped.push(Unshaped {
                            face: face.id(),
                            angle,
                        });
                    }
                    round
                        .averaged_poles
                        .extend(points.averaged.drain(..).map(|a| AveragedPole {
                            face: face.id(),
                            point: a.point,
                            uv: a.uv,
                            reason: a.reason,
                        }));
                }
                Err(e) if e.ends_run() => return Err(e),
                Err(reason) => {
                    // Back to the mesh before the face: its points and triangles go with it.
                    let [p, t, c] = at;
                    mesh.positions.truncate(p);
                    mesh.triangles.truncate(t);
                    mesh.normals.truncate(t);
                    mesh.face_of.truncate(t);
                    mesh.chord_bound.truncate(c);
                    round.unmeshed.push(RefusedFace {
                        face: face.id(),
                        reason,
                    });
                }
            }
        }
        Ok((ids, round))
    })?;
    let (mut ids, mut round) = core::mem::take(&mut run.out);
    for face in core::mem::take(&mut run.points.flat) {
        // Out of the finished mesh, as a face that failed is out of its round's.
        replace(&mut run.mesh, body.vertices().len(), face, |mesh| {
            mesh.chord_bound.push((face, Length::from_mm(0.0)));
            Ok(())
        })?;
        run.mesh.chord_bound.retain(|c| c.0 != face);
        ids.retain(|f| *f != face);
        round.unshaped.retain(|u| u.face != face);
        round.averaged_poles.retain(|a| a.face != face);
        round.planar -= 1;
        round.unmeshed.push(RefusedFace {
            face,
            reason: TessError::Defect(TessDefect::Duplicate { face }),
        });
    }
    meet(body, spec, &ids, jobs, &mut run, budget, stop)?;
    on.1 = run.params;
    Ok((
        run.mesh,
        round,
        run.points.written.take().unwrap_or_default(),
    ))
}

/// How `face` is triangulated under `spec`, or `None` for a kind with no bound.
fn work_of<'b>(face: Face<'b>, spec: &TessSpec, grids: &'b Grids) -> Option<Work<'b>> {
    let surface = face.surface();
    if let Surface::Plane(plane) = surface {
        Some(Work::Plane(plane))
    } else if let Some(rules) = Rules::of(surface, spec) {
        Some(Work::Curved(rules))
    } else {
        grids.of(face, spec).map(|g| Work::Grid(g, None))
    }
}

fn unsupported(face: Face<'_>) -> TessError {
    TessError::Unsupported(TessUnsupported::FaceKind {
        face: face.id(),
        kind: SurfaceKind::of(face.surface()),
    })
}

/// Each edge slot's place in `mesh.edges`, `usize::MAX` for none.
pub(crate) fn lines_of(body: &Brep, mesh: &Mesh) -> Vec<usize> {
    let mut line_of = vec![usize::MAX; body.edge_slots()];
    for (i, line) in mesh.edges.iter().enumerate() {
        if let Some(slot) = line_of.get_mut(line.edge.index()) {
            *slot = i;
        }
    }
    line_of
}

/// The most rounds of edge cuts shaping asks for ([`crate::shape`]) before what is left
/// sharper is named.
pub(crate) const CUT_ROUNDS: usize = 16;

/// A meshed body before its faces are checked to meet.
struct Run<T> {
    mesh: Mesh,
    /// The wireframe's sample parameters, as [`wire`] gives them, edge cuts included.
    params: Vec<Vec<f64>>,
    points: Points,
    /// What the faces' closure returned.
    out: T,
}

/// Meshes the faces by `run` onto the wireframe `on`, taken out of it,
/// and, while a shaped face asks for an edge cut and [`CUT_ROUNDS`] allow, cuts those edges
/// and runs again from the wireframe. Unshaped, one run on `wire` itself. An error leaves the
/// wireframe in `on`, unshaped with what was added to it, unless an edge of it was cut.
fn rounds<T>(
    body: &Brep,
    spec: &TessSpec,
    uv: bool,
    on: &mut Wire,
    mut run: impl FnMut(&mut Mesh, &Lines<'_>, &mut Points) -> Result<T, TessError>,
) -> Result<Run<T>, TessError> {
    let line_of = lines_of(body, &on.0);
    let mut points = Points::default();
    points.shape = spec.min_angle();
    points.vertices = body.vertices().len();
    points.written = uv.then(Vec::new);
    if points.shape.is_none() {
        let lines = Lines {
            line_of: &line_of,
            params: &on.1,
        };
        let out = run(&mut on.0, &lines, &mut points)?;
        let (mesh, params) = core::mem::take(on);
        return Ok(Run {
            mesh,
            params,
            points,
            out,
        });
    }
    let (mut wire, mut params) = core::mem::take(on);
    let mut cuts = 0;
    loop {
        let mut mesh = wire.clone();
        let lines = Lines {
            line_of: &line_of,
            params: &params,
        };
        points.beside.clear();
        points.flat.clear();
        if let Some(w) = points.written.as_mut() {
            w.clear();
        }
        let out = match run(&mut mesh, &lines, &mut points) {
            Ok(out) => out,
            Err(e) => {
                if cuts == 0 {
                    *on = (wire, params);
                }
                return Err(e);
            }
        };
        if points.splits.is_empty() || cuts >= CUT_ROUNDS {
            return Ok(Run {
                mesh,
                params,
                points,
                out,
            });
        }
        let halves = halves(&wire, &mut points.splits);
        cut_edges(body, &mut wire, &mut params, &halves)?;
        cuts += 1;
    }
}

/// The wireframe segments named in `splits` (emptied), each cut at its fraction: the first
/// asked of a segment, read the way its polyline runs.
fn halves(wire: &Mesh, splits: &mut Vec<Split>) -> Vec<Cut> {
    let key = |s: &Split| (s.ends[0].min(s.ends[1]), s.ends[0].max(s.ends[1]));
    splits.sort_by_key(key);
    splits.dedup_by_key(|s| key(s));
    let mut cuts = Vec::with_capacity(splits.len());
    for (line, l) in wire.edges.iter().enumerate() {
        for (segment, w) in l.points.windows(2).enumerate() {
            if let [p, q] = *w
                && let Ok(k) = splits.binary_search_by_key(&(p.min(q), p.max(q)), key)
                && let Some(split) = splits.get(k)
            {
                let at = if split.ends == [p, q] {
                    split.at
                } else {
                    1.0 - split.at
                };
                cuts.push(Cut {
                    line,
                    segment,
                    at,
                    vertex: None,
                });
            }
        }
    }
    splits.clear();
    cuts
}

/// Puts the points of `cuts` ([`Cut::order`]) into `wire`'s polylines, keeping its layout (the
/// vertices, then each edge's samples in order). A segment's parts keep the edge's chord bound:
/// every curve's bound grows with the step. A vertex put in adds its distance from the curve.
///
/// Two straight edges with one segment between the same points (one runs back along the other)
/// keep one: the first one's point is the other's too.
fn cut_edges(
    body: &Brep,
    wire: &mut Mesh,
    params: &mut [Vec<f64>],
    cuts: &[Cut],
) -> Result<(), TessError> {
    let vertices = body.vertices().len();
    let mut positions: Vec<Point3> = wire.positions.get(..vertices).unwrap_or_default().to_vec();
    // The new index of each sample, and of each straight segment's cut by its ends and place.
    let mut moved: Vec<Option<u32>> = vec![None; wire.positions.len()];
    let mut shared: BTreeMap<([u32; 2], u64), u32> = BTreeMap::new();
    // A node of one polyline put into another ([`crate::boundary`]'s pinch) keeps one index
    // for both.
    for cut in cuts {
        let Some((v, _)) = cut.vertex.filter(|v| v.0 as usize >= vertices) else {
            continue;
        };
        // A cut off every polyline is never made.
        let Some(edge) = wire.edges.get(cut.line).map(|l| l.edge) else {
            continue;
        };
        let lost = || TessError::Defect(TessDefect::Unindexed { edge });
        let slot = moved.get_mut(v as usize).ok_or_else(lost)?;
        if slot.is_none() {
            let p = *wire.positions.get(v as usize).ok_or_else(lost)?;
            *slot = Some(index(positions.len(), edge)?);
            positions.push(p);
        }
    }
    let mut cuts = cuts.iter().peekable();
    for (at, (line, inner)) in wire.edges.iter_mut().zip(params.iter_mut()).enumerate() {
        let edge = line.edge;
        let lost = || TessError::Defect(TessDefect::Unindexed { edge });
        let shape = body.edge(edge).map(scx_brep::Edge::shape);
        let Some(EdgeShape::Curve { curve, interval }) = shape else {
            continue;
        };
        if line.points.len() != inner.len() + 2 {
            return Err(lost());
        }
        let ts: Vec<f64> = core::iter::once(interval.min())
            .chain(inner.iter().copied())
            .chain(core::iter::once(interval.max()))
            .collect();
        let mut new_points = Vec::with_capacity(line.points.len());
        let mut new_inner = Vec::with_capacity(inner.len());
        let last = line.points.len() - 1;
        let mut off: f64 = 0.0;
        new_points.extend(line.points.first().copied());
        for k in 0..last {
            let (Some(&p), Some(&q), Some(&t), Some(&u)) = (
                line.points.get(k),
                line.points.get(k + 1),
                ts.get(k),
                ts.get(k + 1),
            ) else {
                return Err(lost());
            };
            while let Some(cut) = cuts.next_if(|c| (c.line, c.segment) == (at, k)) {
                let t = (1.0 - cut.at) * t + cut.at * u;
                let i = if let Some((vertex, d)) = cut.vertex {
                    off = off.max(d);
                    match moved.get(vertex as usize).copied().flatten() {
                        Some(i) => i,
                        None => vertex,
                    }
                } else {
                    let place = if p < q { cut.at } else { 1.0 - cut.at };
                    let key = ([p.min(q), p.max(q)], place.to_bits());
                    let straight = matches!(curve, Curve::Line(_));
                    match shared.get(&key) {
                        Some(&i) if straight => i,
                        _ => {
                            let i = index(positions.len(), edge)?;
                            positions.push(curve.point(t));
                            if straight {
                                shared.insert(key, i);
                            }
                            i
                        }
                    }
                };
                new_points.push(i);
                new_inner.push(t);
            }
            if k + 1 == last {
                new_points.push(q);
            } else {
                let i = if (q as usize) < vertices {
                    q
                } else {
                    let slot = moved.get_mut(q as usize).ok_or_else(lost)?;
                    if let Some(i) = *slot {
                        i
                    } else {
                        let i = index(positions.len(), edge)?;
                        positions.push(*wire.positions.get(q as usize).ok_or_else(lost)?);
                        *slot = Some(i);
                        i
                    }
                };
                new_points.push(i);
                new_inner.push(u);
            }
        }
        line.points = new_points;
        *inner = new_inner;
        if off > 0.0 {
            line.chord = Length::from_mm(round_up(line.chord.mm() + off));
        }
    }
    wire.positions = positions;
    Ok(())
}

/// The index of the point after `count`, refused past what a mesh indexes.
fn index(count: usize, edge: scx_brep::EdgeId) -> Result<u32, TessError> {
    u32::try_from(count).map_err(|_| {
        TessError::Refused(TessRefusal::TooFine {
            edge,
            needed: count as f64,
        })
    })
}

/// Whether `face`'s triangles are turned over: the solid is on its front alone.
pub(crate) fn flipped(face: Face<'_>) -> bool {
    let solid = |side| face.shell(side).region().is_solid();
    solid(FaceSide::Front) && !solid(FaceSide::Back)
}

/// Triangulates `face` onto `mesh` by `work`.
#[allow(clippy::too_many_arguments)]
fn mesh_face(
    mesh: &mut Mesh,
    lines: &Lines<'_>,
    face: Face<'_>,
    work: &Work<'_>,
    scratch: &mut FaceScratch,
    points: &mut Points,
    spec: &TessSpec,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), TessError> {
    match work {
        Work::Plane(plane) => {
            let from = mesh.triangles.len();
            if points.shape.is_some() || spec.size_field().is_some() {
                shaped_plane_face(
                    mesh,
                    lines.line_of,
                    face,
                    plane,
                    scratch,
                    points,
                    &spec.ask(),
                    spec.resolution().zone().mm(),
                    budget,
                    stop,
                )?;
            } else {
                plane_face(
                    mesh,
                    lines.line_of,
                    face,
                    plane,
                    scratch,
                    &mut points.written,
                    budget,
                )?;
            }
            if !flat(mesh, from, face.id())? {
                return Ok(());
            }
            if points.shape.is_some() {
                points.flat.push(face.id());
                return Ok(());
            }
            Err(TessError::Defect(TessDefect::Duplicate { face: face.id() }))
        }
        Work::Curved(rules) => curved_face(mesh, lines, face, rules, points, budget, stop),
        Work::Grid(grid, guides) => {
            grid_face(mesh, lines, face, grid, *guides, points, budget, stop)
        }
    }
}

/// The height of a planar face's triangle over its longest side, at the least: a flatter one is
/// three points of a line, rounded, and a side that short joins one point to itself. Far below what points within the resolution of each other
/// leave, which are a triangle with a normal of its own.
const LEAST_HEIGHT: f64 = 1e-9;

/// Whether a triangle of the planar `face`, `mesh`'s from `from`, is flat ([`LEAST_HEIGHT`]):
/// two of its edges touch where the body has no vertex for both, and the triangle between their
/// samples there, two at one point or one on the other edge, has no normal. Three points of one
/// straight edge leave none: the circle through them holds the rest of the face.
///
/// # Errors
///
/// [`TessDefect::Duplicate`] for two at one point: no cut of an edge takes them apart, so no
/// later round is run for it.
fn flat(mesh: &Mesh, from: usize, face: FaceId) -> Result<bool, TessError> {
    const LEAST: f64 = LEAST_HEIGHT * LEAST_HEIGHT;
    let lost = || TessError::Defect(TessDefect::Triangulation { face });
    let mut found = false;
    for &[a, b, c] in mesh.triangles.get(from..).unwrap_or_default() {
        let at = |i: u32| mesh.positions.get(i as usize).copied().ok_or_else(lost);
        let (a, b, c) = (at(a)?, at(b)?, at(c)?);
        let (ab, bc, ca) = (b - a, c - b, a - c);
        let n = ab.cross(bc);
        let sides = [ab.dot(ab), bc.dot(bc), ca.dot(ca)];
        let [x, y, z] = sides;
        // Twice the area is the height times the longest side, whose square is at most the sum:
        // the longest is looked for only where that does not settle it.
        let (area, sum) = (n.dot(n), x + y + z);
        if area <= LEAST * sum * sum {
            let longest = x.max(y).max(z);
            if area > LEAST * longest * longest {
                continue;
            }
            if sides.iter().any(|s| *s <= LEAST * longest) {
                return Err(TessError::Defect(TessDefect::Duplicate { face }));
            }
            found = true;
        }
    }
    Ok(found)
}

/// Checks that the meshed faces `ids` meet ([`cracks`]) and that no triangle folds back on
/// another face's ([`folded`]), and mends either once, by meshing one face again, so only its
/// own triangles change.
///
/// Where two faces each cut the same corner of the edge between them, both have the triangle on
/// that corner's three points, one on the other, and the chord across it is a side of four
/// triangles. One of the two, a curved one, gets a point of its surface at the chord's middle.
/// A chord still shared then is [`TessDefect::Doubled`]. A folded triangle's face gets the
/// normal it folds back on ([`Points::across`]); one still folded then is
/// [`TessDefect::Folded`].
fn meet<T>(
    body: &Brep,
    spec: &TessSpec,
    ids: &[FaceId],
    jobs: &[(Face<'_>, Work<'_>)],
    run: &mut Run<T>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), TessError> {
    let doubled = cracks(body, &run.mesh, ids)?;
    if !doubled.is_empty() {
        // The first curved one: a point in a plane would leave its two triangles where they were.
        let curved = |face: &FaceId| {
            let work = jobs.iter().find(|(f, _)| f.id() == *face);
            work.is_some_and(|(_, w)| !matches!(w, Work::Plane(_)))
        };
        let split = doubled.iter().filter_map(|&side| {
            let face = faces_on(&run.mesh, side).find(curved)?;
            Some(Again {
                face,
                side,
                across: None,
            })
        });
        let split = split.collect();
        mend(body, spec, split, jobs, run, budget, stop)?;
        meets(body, &run.mesh, ids)?;
    }
    // After the chords: two triangles on one chord fold on each other too.
    let folds = folded(&run.mesh, &run.points);
    if folds.is_empty() {
        return Ok(());
    }
    mend(body, spec, folds, jobs, run, budget, stop)?;
    meets(body, &run.mesh, ids)?;
    match folded(&run.mesh, &run.points).first() {
        None => Ok(()),
        Some(&Again { face, .. }) => Err(TessError::Defect(TessDefect::Folded { face })),
    }
}

/// Refuses a chord two of the meshed faces `ids` still share inside.
fn meets(body: &Brep, mesh: &Mesh, ids: &[FaceId]) -> Result<(), TessError> {
    let left = cracks(body, mesh, ids)?;
    match left.first().and_then(|c| faces_on(mesh, *c).next()) {
        None => Ok(()),
        Some(face) => Err(TessError::Defect(TessDefect::Doubled { face })),
    }
}

/// A face to mesh again for one triangle side.
struct Again {
    face: FaceId,
    side: [u32; 2],
    /// The normal of the triangle across the side that the face's own folds back on; `None` to
    /// split the side.
    across: Option<Vec3>,
}

/// The leaning triangles that fold back on another face's across an edge.
fn folded(mesh: &Mesh, points: &Points) -> Vec<Again> {
    const NONE: usize = usize::MAX;
    let mut found = Vec::new();
    if points.beside.is_empty() {
        return found;
    }
    // Each sample's first side of those kept by it, and each side's next of the same sample.
    let mut first = vec![NONE; mesh.positions.len()];
    let mut next = vec![NONE; points.beside.len()];
    for ((k, b), next) in points.beside.iter().enumerate().zip(&mut next) {
        if let Some(first) = points.sample(b.side).and_then(|i| first.get_mut(i)) {
            *next = core::mem::replace(first, k);
        }
    }
    let kept = |i: usize| first.get(i).copied().unwrap_or(NONE);
    for (&[a, b, c], face) in mesh.triangles.iter().zip(&mesh.face_of) {
        // The sample of a side is one of its ends: all NONE, and no side of the triangle is kept.
        if kept(a as usize) & kept(b as usize) & kept(c as usize) == NONE {
            continue;
        }
        for (p, q) in [(a, b), (b, c), (c, a)] {
            let side = [p.min(q), p.max(q)];
            let mut k = points.sample(side).map_or(NONE, kept);
            while let Some(lean) = points.beside.get(k) {
                k = next.get(k).copied().unwrap_or(NONE);
                let at = |i: u32| mesh.positions.get(i as usize).copied();
                if lean.side == side
                    && lean.face != *face
                    && let (Some(a), Some(b), Some(c)) = (at(a), at(b), at(c))
                {
                    let n = (b - a).cross(c - a);
                    if folds(n, lean.normal) {
                        found.push(Again {
                            face: lean.face,
                            side,
                            across: Some(n),
                        });
                    }
                }
            }
        }
    }
    found
}

/// The face of each triangle of `mesh` with the side `[a, b]`, in either direction.
fn faces_on(mesh: &Mesh, [a, b]: [u32; 2]) -> impl Iterator<Item = FaceId> + '_ {
    mesh.triangles
        .iter()
        .zip(&mesh.face_of)
        .filter(move |(t, _)| t.contains(&a) && t.contains(&b))
        .map(|(_, f)| *f)
}

/// Meshes the faces of `again` again, each once.
#[cold]
fn mend<T>(
    body: &Brep,
    spec: &TessSpec,
    mut again: Vec<Again>,
    jobs: &[(Face<'_>, Work<'_>)],
    run: &mut Run<T>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), TessError> {
    // The last face first: a face's place in the mesh moves only those after it.
    again.sort_by_key(|a| (a.face, a.side));
    let line_of = lines_of(body, &run.mesh);
    let lines = Lines {
        line_of: &line_of,
        params: &run.params,
    };
    let mut scratch = FaceScratch::default();
    for group in again.chunk_by(|a, b| a.face == b.face).rev() {
        let Some((face, work)) = group
            .first()
            .and_then(|a| jobs.iter().find(|(face, _)| face.id() == a.face))
        else {
            continue;
        };
        stop.check()?;
        run.points.splits.clear();
        run.points.apart.clear();
        run.points.across.clear();
        let flip = flipped(*face);
        for &Again { side, across, .. } in group {
            match across {
                None => run.points.apart.push(side),
                Some(n) => run.points.across.push((side, if flip { -n } else { n })),
            }
        }
        run.points.beside.retain(|b| b.face != face.id());
        replace(&mut run.mesh, body.vertices().len(), face.id(), |mesh| {
            mesh_face(
                mesh,
                &lines,
                *face,
                work,
                &mut scratch,
                &mut run.points,
                spec,
                budget,
                stop,
            )
        })?;
        run.points.apart.clear();
        run.points.across.clear();
    }
    Ok(())
}

/// Takes `face`'s triangles, inner points and chord bound out of `mesh`, runs `again` to mesh
/// it anew, and puts what it wrote in their place, so the mesh keeps its order. `vertices` is
/// the body's count of them, the mesh's first points.
fn replace(
    mesh: &mut Mesh,
    vertices: usize,
    face: FaceId,
    again: impl FnOnce(&mut Mesh) -> Result<(), TessError>,
) -> Result<(), TessError> {
    let lost = || TessError::Defect(TessDefect::Triangulation { face });
    // Its triangles are one run; its inner points too, the points no other face names past
    // the wireframe's.
    let from = mesh
        .face_of
        .iter()
        .position(|f| *f == face)
        .ok_or_else(lost)?;
    let count = mesh.face_of.iter().filter(|f| **f == face).count();
    let last_wire = mesh.edges.iter().flat_map(|l| &l.points).copied().max();
    let wire = last_wire.map_or(0, |m| m as usize + 1).max(vertices);
    let before = mesh.triangles.get(..from).ok_or_else(lost)?;
    let first = before.iter().flatten().map(|&i| i as usize + 1).max();
    let first = first.map_or(wire, |m| m.max(wire));
    let own = mesh.triangles.get(from..from + count).ok_or_else(lost)?;
    let end = own.iter().flatten().map(|&i| i as usize + 1).max();
    let end = end.map_or(first, |m| m.max(first));

    let points = mesh.positions.split_off(end);
    let triangles = mesh.triangles.split_off(from + count);
    let normals = mesh.normals.split_off(from + count);
    let face_of = mesh.face_of.split_off(from + count);
    mesh.positions.truncate(first);
    mesh.triangles.truncate(from);
    mesh.normals.truncate(from);
    mesh.face_of.truncate(from);
    again(mesh)?;

    let slot = mesh.chord_bound.iter().position(|c| c.0 == face);
    let new = mesh.chord_bound.pop().ok_or_else(lost)?;
    *slot
        .and_then(|k| mesh.chord_bound.get_mut(k))
        .ok_or_else(lost)? = new;
    let now = mesh.positions.len();
    let moved = |i: u32| {
        let i = i as usize;
        if i < end {
            Ok(i as u32)
        } else {
            u32::try_from(i - end + now).map_err(|_| {
                TessError::Refused(TessRefusal::FaceTooFine {
                    face,
                    needed: (i - end + now) as f64,
                })
            })
        }
    };
    mesh.positions.extend(points);
    for [a, b, c] in triangles {
        mesh.triangles.push([moved(a)?, moved(b)?, moved(c)?]);
    }
    mesh.normals.extend(normals);
    mesh.face_of.extend(face_of);
    Ok(())
}

/// The crack statement, checked: each segment of each edge's polyline is a triangle side
/// once on each of its listed faces, the two (an edge with two) the opposite way round. An
/// edge with more than two uses (non-manifold) is checked for their number, not direction.
///
/// Returns the chords that are a side more than once the same way round, each as its lower
/// index first: a side inside two faces (or twice inside one), not one on an edge.
fn cracks(body: &Brep, mesh: &Mesh, ids: &[FaceId]) -> Result<Vec<[u32; 2]>, TessError> {
    // A side as one number, its start the high half: sorted in half the time of a pair.
    let key = |a: u32, b: u32| u64::from(a) << 32 | u64::from(b);
    let mut sides: Vec<u64> = Vec::with_capacity(3 * mesh.triangles.len());
    for t in &mesh.triangles {
        let [a, b, c] = *t;
        sides.extend([key(a, b), key(b, c), key(c, a)]);
    }
    sides.sort_unstable();
    // `most` stands for any more.
    let count = |k: u64, most: usize| {
        let from = sides.partition_point(|s| *s < k);
        let here = sides.iter().skip(from).take(most);
        here.take_while(|s| **s == k).count()
    };
    for line in &mesh.edges {
        let Some(edge) = body.edge(line.edge) else {
            continue;
        };
        let uses = edge
            .uses()
            .filter(|u| ids.binary_search(&u.face().id()).is_ok())
            .count();
        if uses == 0 {
            continue;
        }
        for w in line.points.windows(2) {
            let (p, q) = match *w {
                [p, q] if p != q => (p, q),
                _ => continue,
            };
            let most = uses.max(2);
            let (f, r) = (count(key(p, q), most), count(key(q, p), most));
            let ok = match uses {
                2 => f == 1 && r == 1,
                1 => f + r == 1,
                _ => {
                    f + r == uses || {
                        let all = |p, q| count(key(p, q), usize::MAX);
                        shared_uses(body, mesh, ids, [p, q]) == Some(all(p, q) + all(q, p))
                    }
                }
            };
            if !ok {
                return Err(TessError::Defect(TessDefect::Crack { edge: line.edge }));
            }
        }
    }
    let mut doubled = Vec::new();
    for w in sides.windows(2) {
        if let [p, q] = w
            && p == q
        {
            let (a, b) = ((p >> 32) as u32, *p as u32);
            doubled.push([a.min(b), a.max(b)]);
        }
    }
    if !doubled.is_empty() {
        off_edges(mesh, &mut doubled);
    }
    Ok(doubled)
}

/// How many triangle sides the segment `pq` of several edges' polylines is, each one's faces
/// meeting along it: none of a face on two of them, which runs back along itself there. `None`
/// for a segment of one edge.
#[cold]
fn shared_uses(body: &Brep, mesh: &Mesh, ids: &[FaceId], [p, q]: [u32; 2]) -> Option<usize> {
    let on = |l: &&EdgePolyline| {
        let mut sides = l.points.windows(2);
        sides.any(|w| *w == [p, q] || *w == [q, p])
    };
    let mut lines = 0;
    let mut faces = Vec::new();
    for edge in mesh
        .edges
        .iter()
        .filter(on)
        .filter_map(|l| body.edge(l.edge))
    {
        lines += 1;
        let uses = edge.uses().map(|u| u.face().id());
        faces.extend(
            uses.filter(|f| ids.binary_search(f).is_ok())
                .map(|f| (f, edge.id())),
        );
    }
    faces.sort_unstable();
    let back = faces
        .windows(2)
        .filter(|w| matches!(w, [a, b] if a.0 == b.0 && a.1 != b.1));
    (lines > 1).then(|| faces.len().saturating_sub(2 * back.count()))
}

/// Sorts `chords`, each kept once, without those on an edge's polyline (an edge with more
/// than two uses).
#[cold]
fn off_edges(mesh: &Mesh, chords: &mut Vec<[u32; 2]>) {
    chords.sort_unstable();
    chords.dedup();
    let mut on_edge = vec![false; chords.len()];
    for line in &mesh.edges {
        for w in line.points.windows(2) {
            if let [p, q] = *w
                && let Ok(k) = chords.binary_search(&[p.min(q), p.max(q)])
                && let Some(on) = on_edge.get_mut(k)
            {
                *on = true;
            }
        }
    }
    let mut on_edge = on_edge.into_iter();
    chords.retain(|_| !on_edge.next().unwrap_or(false));
}

/// How one face is triangulated.
enum Work<'b> {
    Plane(&'b Plane),
    Curved(Rules),
    /// Under its grid, with the display guides it holds.
    Grid(&'b Grid, Option<&'b FaceGuides>),
}

/// Triangulates the NURBS (or procedural) `face` onto `mesh` under `grid`.
#[allow(clippy::too_many_arguments)]
fn grid_face(
    mesh: &mut Mesh,
    lines: &Lines<'_>,
    face: Face<'_>,
    grid: &Grid,
    guides: Option<&FaceGuides>,
    s: &mut Points,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), TessError> {
    let id = face.id();
    let surface = face.surface();
    let chord = gather(mesh, lines, face, s, &|a, b| grid.pole_steps(a, b))?;
    grid.lattice(surface, s)
        .map_err(|needed| TessError::Refused(TessRefusal::FaceTooFine { face: id, needed }))?;
    // A crease not kept as edges leaves both bounds unproved across it: the chord's Taylor
    // form needs the surface C1 along a triangle, the angle its normal continuous. After the
    // lattice, so the lattice's points on a crease become its stops.
    if grid.constrain(surface, s).is_err() {
        return Err(TessError::Unsupported(TessUnsupported::FaceKind {
            face: id,
            kind: SurfaceKind::of(surface),
        }));
    }
    let plain = |c: &Corners| grid.bound(surface, c);
    let sized = |c: &Corners| {
        if grid.ask().long_corners(c.at, SLACK) {
            None
        } else {
            grid.bound(surface, c)
        }
    };
    let bound: &dyn Fn(&Corners) -> Option<Held> =
        if grid.ask().is_set() { &sized } else { &plain };
    // Display guides: placed as constraints after the crease lines, so a crossing of one
    // splits both, then read back off the triangles.
    if let Some(g) = guides {
        g.place(mesh, lines, face, s, grid, budget)?;
    }
    let from = mesh.triangles.len();
    refine(
        mesh, face, s, grid.scale, chord, bound, grid.zone, None, budget, stop,
    )?;
    guides.map_or(Ok(()), |g| g.collect(mesh, from, face.id(), s))
}

/// Buffers reused from face to face.
#[derive(Default)]
struct FaceScratch {
    /// Each loop's ring of mesh indices, one after another.
    ring: Vec<u32>,
    /// Where each loop's ring starts in `ring`.
    starts: Vec<usize>,
    /// The face's distinct mesh indices, sorted: a local index is a place in it.
    locals: Vec<u32>,
    uv: Vec<Point2>,
    segments: Vec<[u32; 2]>,
}

/// Gathers the planar `face`'s boundary into `s`: its distinct mesh indices (`locals`),
/// their `uv` in the plane, and its segments between them. Returns the largest chord of its
/// edges' polylines.
fn plane_boundary(
    mesh: &Mesh,
    line_of: &[usize],
    face: Face<'_>,
    plane: &Plane,
    s: &mut FaceScratch,
) -> Result<Length, TessError> {
    let id = face.id();
    let defect = |d: TessDefect| TessError::Defect(d);
    s.ring.clear();
    s.starts.clear();
    let mut chord = Length::ZERO;
    for lp in face.loops() {
        s.starts.push(s.ring.len());
        for u in lp.uses() {
            let edge = u.edge().id();
            let line = line_of
                .get(edge.index())
                .and_then(|&i| mesh.edges.get(i))
                .ok_or_else(|| defect(TessDefect::Unindexed { edge }))?;
            chord = chord.max(line.chord);
            // Each use's points but its last, which is the next use's first.
            let pts = line.points.get(..line.points.len().saturating_sub(1));
            match u.sense() {
                Sense::Forward => s.ring.extend_from_slice(pts.unwrap_or_default()),
                Sense::Reversed => s.ring.extend(line.points.iter().skip(1).rev().copied()),
            }
        }
    }
    s.starts.push(s.ring.len());

    s.locals.clear();
    s.locals.extend_from_slice(&s.ring);
    s.locals.sort_unstable();
    s.locals.dedup();
    let frame = plane.frame();
    let (o, x, y) = (frame.origin(), frame.x().as_vec(), frame.y().as_vec());
    s.uv.clear();
    for &i in &s.locals {
        let d = *mesh
            .positions
            .get(i as usize)
            .ok_or_else(|| defect(TessDefect::Triangulation { face: id }))?
            - o;
        s.uv.push(Point2::new(d.dot(x), d.dot(y)));
    }
    let local = |i: u32| s.locals.binary_search(&i).map(|l| l as u32);
    s.segments.clear();
    for w in s.starts.windows(2) {
        let ring = match *w {
            [from, to] => s.ring.get(from..to).unwrap_or_default(),
            _ => &[],
        };
        // Each point to the next, the last back to the first.
        let next = ring.iter().cycle().skip(1);
        for (&a, &b) in ring.iter().zip(next) {
            if let (Ok(a), Ok(b)) = (local(a), local(b)) {
                s.segments.push([a, b]);
            }
        }
    }

    Ok(chord)
}

/// The planar `face` triangulated with inner points, shaped to `points.shape`
/// ([`crate::shape`]): its boundary as [`plane_face`]'s, a plane's triangles holding any chord.
#[allow(clippy::too_many_arguments)]
fn shaped_plane_face(
    mesh: &mut Mesh,
    line_of: &[usize],
    face: Face<'_>,
    plane: &Plane,
    s: &mut FaceScratch,
    points: &mut Points,
    ask: &Ask,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), TessError> {
    let chord = plane_boundary(mesh, line_of, face, plane, s)?;
    let lost = || TessError::Defect(TessDefect::Triangulation { face: face.id() });
    let at = s
        .locals
        .iter()
        .map(|&i| mesh.positions.get(i as usize).copied())
        .collect::<Option<Vec<Point3>>>()
        .ok_or_else(lost)?;
    points.load(&s.uv, &at, &s.locals, &s.segments);
    let plain = |_: &Corners| Some(Held::FLAT);
    let sized = |t: &Corners| {
        if ask.long_corners(t.at, SLACK) {
            None
        } else {
            Some(Held::FLAT)
        }
    };
    let bound: &dyn Fn(&Corners) -> Option<Held> = if ask.is_set() { &sized } else { &plain };
    refine(
        mesh,
        face,
        points,
        (1.0, 1.0),
        chord,
        // A plane holds any chord; a side longer than the size field asks at its middle
        // gets a point.
        bound,
        zone,
        None,
        budget,
        stop,
    )
}

fn plane_face(
    mesh: &mut Mesh,
    line_of: &[usize],
    face: Face<'_>,
    plane: &Plane,
    s: &mut FaceScratch,
    written: &mut Option<Vec<Written>>,
    budget: &mut Budget,
) -> Result<(), TessError> {
    let id = face.id();
    let defect = |d: TessDefect| TessError::Defect(d);
    let chord = plane_boundary(mesh, line_of, face, plane, s)?;

    let tris = triangulate(&s.uv, &s.segments, budget).map_err(|f| match f {
        CdtError::Duplicate { .. } => defect(TessDefect::Duplicate { face: id }),
        CdtError::Crossing => defect(TessDefect::Crossing { face: id }),
        // The mesher's own points and segments are finite and in range: as before the
        // entry was public, any of these is the triangulation's fault.
        CdtError::Lost
        | CdtError::Parity
        | CdtError::NotFinite { .. }
        | CdtError::TooLarge { .. }
        | CdtError::NoSuchPoint { .. } => defect(TessDefect::Triangulation { face: id }),
        CdtError::Exhausted(e) => e.into(),
    })?;

    let flip = flipped(face);
    let n: Vec3 = plane.normal(Point2::new(0.0, 0.0)).as_vec();
    let n = if flip { -n } else { n };
    mesh.triangles.reserve(tris.len());
    for tri in tris {
        let mut corners = [0; 3];
        for (m, l) in corners.iter_mut().zip(tri) {
            *m = *s
                .locals
                .get(l as usize)
                .ok_or_else(|| defect(TessDefect::Triangulation { face: id }))?;
        }
        let [a, b, c] = corners;
        mesh.triangles
            .push(if flip { [a, c, b] } else { [a, b, c] });
        mesh.normals.push([n; 3]);
        mesh.face_of.push(id);
        if let Some(w) = written.as_mut() {
            let local = tri.map(|l| s.uv.get(l as usize).copied());
            let [Some(p), Some(q), Some(r)] = local else {
                return Err(defect(TessDefect::Triangulation { face: id }));
            };
            let at = |i: u32| mesh.positions.get(i as usize).copied();
            let (Some(x), Some(y), Some(z)) = (at(a), at(b), at(c)) else {
                return Err(defect(TessDefect::Triangulation { face: id }));
            };
            w.push(if flip {
                Written::new(id, [x, z, y], [p, r, q], [false; 3])
            } else {
                Written::new(id, [x, y, z], [p, q, r], [false; 3])
            });
        }
    }
    mesh.chord_bound.push((id, chord));
    Ok(())
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use scx_num::budget::{Budget, Stop};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_testkit::bodies::made::block;

    use super::*;
    use crate::curved::Beside;

    /// A block's mesh passes the crack check; the same mesh with one triangle turned over
    /// is a crack on the edges along that triangle.
    #[test]
    fn a_triangle_turned_over_is_a_crack() {
        let doc = scx_brep::Document::default();
        let body = block(&Frame::WORLD, [Length::from_mm(10.0); 3], &doc)
            .unwrap()
            .body;
        let spec = TessSpec::new(Length::from_mm(0.1), doc.resolution()).unwrap();
        let mut mesh = tessellate(&body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let ids: Vec<FaceId> = body.faces().map(Face::id).collect();
        assert_eq!(cracks(&body, &mesh, &ids), Ok(Vec::new()));
        let [a, b, c] = mesh.triangles[0];
        mesh.triangles[0] = [a, c, b];
        assert!(matches!(
            cracks(&body, &mesh, &ids),
            Err(TessError::Defect(TessDefect::Crack { .. }))
        ));
    }

    /// A side on two faces of a block is a fold only for a normal opposite the other face's
    /// triangle there, and never against a face's own triangles.
    #[test]
    fn a_fold_across_an_edge_is_found_against_the_other_face_alone() {
        let doc = scx_brep::Document::default();
        let body = block(&Frame::WORLD, [Length::from_mm(10.0); 3], &doc)
            .unwrap()
            .body;
        let spec = TessSpec::new(Length::from_mm(0.1), doc.resolution()).unwrap();
        let mesh = tessellate(&body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let normal = |k: usize| {
            let [a, b, c] = mesh.triangles[k].map(|i| mesh.positions[i as usize]);
            (b - a).cross(c - a)
        };
        // The first triangle's side on an edge, and the other face's triangle there.
        let [a, b, c] = mesh.triangles[0];
        let (side, other) = [[a, b], [b, c], [c, a]]
            .into_iter()
            .find_map(|[p, q]| {
                let back = |t: &[u32; 3]| t.contains(&p) && t.contains(&q);
                let other = (1..mesh.triangles.len()).find(|&k| back(&mesh.triangles[k]))?;
                (mesh.face_of[other] != mesh.face_of[0]).then_some(([p.min(q), p.max(q)], other))
            })
            .unwrap();
        let found = |normal: Vec3, face: FaceId| {
            let mut points = Points::default();
            points.vertices = body.vertices().len();
            points.beside.push(Beside { side, normal, face });
            let found = folded(&mesh, &points);
            let found = found.iter().map(|f| (f.face, f.side, f.across));
            found.collect::<Vec<_>>()
        };
        let (mine, n) = (mesh.face_of[0], normal(other));
        assert_eq!(found(-n, mine), vec![(mine, side, Some(n))]);
        assert_eq!(found(normal(0), mine), vec![]);
        assert_eq!(found(-normal(0), mesh.face_of[0]), vec![]);
    }
}
