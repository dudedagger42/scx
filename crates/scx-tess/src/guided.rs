// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-tess/src/mesher/guided.rs` (pin 08ddd4cd09), which has no upstream.
// Changes: scx types (FaceId, EdgeId, Point2, Point3) and typed causes (GuideFault,
// ChartFault) for the pin's strings; a TessSpec for the pin's tolerance and size. The pin
// meshes the body, then subdivides each face's finished triangulation so the paths are
// sides (`cdt::constrain_existing`) and samples each new cell at four points (`qualify`),
// refusing one past the tolerance. Here the paths are placed as constraints of each face's
// own triangulation before it is refined ([`FaceGuides::place`]): each straight uv piece cut
// into steps as short as the grid asks of an edge's pcurve, crossings split at the pin's
// intersection, so every triangle round them is held to the grid's proved chord and angle
// bound rather than a sampled check, and none is refused for needing more points. The
// guides' nodes are those steps and crossings, not the pin's crossings with a finished mesh.
//! Display guides held as triangle sides (the pin's `mesh_with_guides`): a display mesh of a
//! body of spline rectangles whose triangle sides run along given paths on its faces, for a
//! profile drawn on a Forms skin.
//!
//! A path is a list of stations: a point inside a face's chart, or a parameter on one of its
//! edges. An edge station is made a sample of the edge ([`crate::wire`]), so every face of
//! the edge shares it as a node; inside, the path's pieces are constraints of the face's
//! triangulation, a crossing of two (or of a piece and a crease line) split at their
//! intersection. Every face must be the pin's chart: a NURBS surface's whole domain, bounded
//! by one loop of four straight pcurves corner to corner. Nothing authored is changed: no
//! face, edge or vertex is added to the body.

use core::cmp::Ordering;
use std::collections::{BTreeMap, HashSet};
use std::sync::Mutex;

use scx_brep::{Brep, EdgeId, EdgeShape, Face, FaceId, UseGeom};
use scx_curve::{Curve2, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Sense;
use scx_num::predicates::orient2d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::Surface;

use crate::curved::{Lines, Points, split_chains};
use crate::error::{ChartFault, GuideFault, TessDefect, TessError, TessRefusal, TessUnsupported};
use crate::face::plan_with;
use crate::grid::{self, Grid};
use crate::mesh::Mesh;
use crate::spec::TessSpec;

/// The most faces a guided mesh takes (the pin's `MAX_FACES`).
const MAX_FACES: usize = 64;
/// The most guides, and the most stations in all, it takes (the pin's `MAX_STATIONS`).
const MAX_STATIONS: usize = 20_000;
/// The most mesh points it makes (the pin's `MAX_PLAN_NODES`).
const MAX_PLAN_NODES: usize = 200_000;
/// The most piece-against-constraint tests placing a face's guides makes (the pin's
/// `constrain_existing` `MAX_WORK`).
const MAX_WORK: usize = 20_000_000;
/// Two pieces whose determinant is within this many ulps of its terms' size are too near
/// parallel for their crossing to be placed (the pin's `constrain_existing` guard).
const PARALLEL_ULPS: f64 = 64.0;
/// The most steps one guide piece is cut into: as many as an edge may have segments in a
/// mesh's `u32` indices ([`crate::edge`]'s `MAX_SEGMENTS`).
const MAX_STEPS: f64 = (u32::MAX / 4) as f64;

/// A station of a display path: a point inside its face's chart, or an existing edge's
/// parameter, so the faces either side share it. No authored topology.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum DisplayGuidePoint {
    /// A point strictly inside the face's chart, in its `uv`.
    Surface(Point2),
    /// A point on one of the face's edges.
    Edge {
        /// The edge.
        edge: EdgeId,
        /// Its parameter, in the edge's interval.
        parameter: f64,
    },
}

/// One continuous display path on one face. Pieces of a path on neighbouring faces meet at
/// the same edge station.
#[derive(Clone, Debug, PartialEq)]
pub struct DisplayGuide {
    /// The face.
    pub face: FaceId,
    /// The path's stations, in order.
    pub points: Vec<DisplayGuidePoint>,
}

/// A display mesh with its guides held as triangle sides.
#[derive(Clone, Debug, PartialEq)]
pub struct GuidedMesh {
    /// The mesh, whose triangle sides run along the guides.
    pub mesh: Mesh,
    /// Each guide's points, in the order given: its stations and every mesh node between,
    /// each consecutive two a triangle side.
    pub guides: Vec<Vec<Point3>>,
}

/// A station resolved against the body.
#[derive(Clone, Copy, Debug)]
enum Station {
    Uv(Point2),
    Edge {
        edge: EdgeId,
        at: f64,
        /// The edge's interval, its start vertex at the first.
        ends: [f64; 2],
    },
}

/// One face's guides, for [`crate::face::plan_with`]: placed as constraints when the face is
/// triangulated, read back off its triangles after.
pub(crate) struct FaceGuides {
    face: FaceId,
    /// Each guide on the face: its place in the list given, and its stations.
    paths: Vec<(usize, Vec<Station>)>,
    /// Each path's points, from the face's last triangulation: a face is meshed again in
    /// a later round, so set each time.
    out: Mutex<Vec<Vec<Point3>>>,
}

impl FaceGuides {
    /// The face.
    pub(crate) const fn face(&self) -> FaceId {
        self.face
    }

    /// Adds the face's guides to `s` (its boundary and crease lines gathered, under `grid`):
    /// each station a point (an edge station the wireframe's node), the straight `uv` piece
    /// between two cut evenly into steps as short as the grid asks of an edge's pcurve
    /// ([`grid::step`]: refinement adds no point on a constraint, so a longer side would never
    /// pass), and each step a constraint given twice, a slit, so it bounds nothing. A step
    /// crossing a constraint splits both at their intersection, the pin's: the nearest along
    /// the step first. One unit of `budget` per step-against-constraint test.
    pub(crate) fn place(
        &self,
        mesh: &Mesh,
        lines: &Lines<'_>,
        face: Face<'_>,
        s: &mut Points,
        grid: &Grid,
        budget: &mut Budget,
    ) -> Result<(), TessError> {
        let id = face.id();
        let lost = || TessError::Defect(TessDefect::GuideLost { face: id });
        let surface = face.surface();
        let mut chains: Vec<Vec<u32>> = Vec::with_capacity(self.paths.len());
        let mut pieces: Vec<[u32; 2]> = Vec::new();
        let mut work = 0usize;
        for (_, stations) in &self.paths {
            chains.push(Vec::with_capacity(stations.len()));
            for station in stations {
                let local = match *station {
                    Station::Uv(uv) => {
                        if let Some(k) = s.uv.iter().position(|p| *p == uv) {
                            k
                        } else {
                            s.push(uv, surface.point(uv), None, false);
                            s.uv.len() - 1
                        }
                    }
                    Station::Edge { edge, at, ends } => {
                        let node = node_of(mesh, lines, edge, at, ends).ok_or_else(lost)?;
                        s.mesh
                            .iter()
                            .position(|m| *m == Some(node))
                            .ok_or_else(lost)?
                    }
                };
                let end = point_index(id, local)?;
                let from = chains.last().and_then(|c| c.last()).copied();
                match from {
                    Some(from) => {
                        let steps = steps(grid, s, from, end, id)?;
                        let mut w = Walk {
                            s: &mut *s,
                            pieces: &mut pieces,
                            chains: &mut chains,
                            scale: grid.scale,
                            face: id,
                            surface,
                            work: &mut work,
                            budget: &mut *budget,
                        };
                        w.steps(from, end, steps)?;
                    }
                    None => {
                        if let Some(chain) = chains.last_mut() {
                            chain.push(end);
                        }
                    }
                }
            }
        }
        for piece in pieces {
            s.segments.push(piece);
            s.segments.push(piece);
        }
        s.guides = chains;
        Ok(())
    }

    /// Reads the guides placed in `s` off the face's triangles, `mesh.triangles[from..]`: each
    /// piece a run of triangle sides, through the points the triangulation found exactly on
    /// it.
    ///
    /// [`TessDefect::GuideLost`] here is a fault of this crate, not of the input: a placed
    /// piece is a segment given twice, so every triangulation keeps it as triangle sides
    /// ([`crate::cdt::triangulate`] cuts a segment only at a point exactly on it, which
    /// [`on_piece`] finds by the same predicate in the same `xy`); refinement adds centroids,
    /// inside triangles, and takes out no segment's end; and a point it takes out
    /// ([`Points::drop`]) or a side it cuts ([`crate::curved`]'s `split`) renumbers or cuts
    /// the chains in `s.guides` with the segments. A pole's triangles left out of the mesh
    /// leave its side to the pole's other `uv` points, one mesh node.
    pub(crate) fn collect(
        &self,
        mesh: &Mesh,
        from: usize,
        face: FaceId,
        s: &Points,
    ) -> Result<(), TessError> {
        let lost = || TessError::Defect(TessDefect::GuideLost { face });
        let own = mesh.triangles.get(from..).ok_or_else(lost)?;
        let mut sides = HashSet::with_capacity(own.len() * 3);
        for &[a, b, c] in own {
            for [p, q] in [[a, b], [b, c], [c, a]] {
                sides.insert([p.min(q), p.max(q)]);
            }
        }
        let node = |k: u32| s.mesh.get(k as usize).copied().flatten().ok_or_else(lost);
        let mut out = Vec::with_capacity(s.guides.len());
        for chain in &s.guides {
            let mut nodes: Vec<u32> = Vec::with_capacity(chain.len());
            if let Some(&first) = chain.first() {
                nodes.push(node(first)?);
            }
            for w in chain.windows(2) {
                let [a, b] = [w.first(), w.get(1)].map(Option::<&u32>::copied);
                let (Some(a), Some(b)) = (a, b) else {
                    return Err(lost());
                };
                let mut at = node(a)?;
                let next = node(b)?;
                let between = if sides.contains(&[at.min(next), at.max(next)]) {
                    Vec::new()
                } else {
                    on_piece(s, a, b).ok_or_else(lost)?
                };
                for k in between.into_iter().chain([b]) {
                    let m = node(k)?;
                    if !sides.contains(&[at.min(m), at.max(m)]) {
                        return Err(lost());
                    }
                    nodes.push(m);
                    at = m;
                }
            }
            let points = nodes
                .into_iter()
                .map(|m| {
                    mesh.positions
                        .get(m as usize)
                        .copied()
                        .filter(|p| p.x.is_finite() && p.y.is_finite() && p.z.is_finite())
                        .ok_or_else(lost)
                })
                .collect::<Result<Vec<_>, _>>()?;
            out.push(points);
        }
        *self.out.lock().map_err(|_| lost())? = out;
        Ok(())
    }
}

/// Point `k` of a face's points as a mesh index: past `u32`'s the face needs more points than
/// a mesh indexes, refused as [`crate::curved::refine`] refuses it.
fn point_index(face: FaceId, k: usize) -> Result<u32, TessError> {
    u32::try_from(k).map_err(|_| {
        TessError::Refused(TessRefusal::FaceTooFine {
            face,
            needed: k as f64,
        })
    })
}

/// How many even steps the straight `uv` piece from point `a` to point `b` of `s` is cut into
/// for `grid` ([`grid::step`] over the piece as a line on `[0, 1]`).
fn steps(grid: &Grid, s: &Points, a: u32, b: u32, face: FaceId) -> Result<u32, TessError> {
    let at = |k: u32| s.uv.get(k as usize).copied();
    let (Some(pa), Some(pb)) = (at(a), at(b)) else {
        return Err(TessError::Defect(TessDefect::GuideLost { face }));
    };
    let Ok(line) = Line2::new(pa, pb - pa) else {
        return Err(TessError::Unsupported(TessUnsupported::GuideArrangement {
            face,
        }));
    };
    let step = grid::step(grid, &Curve2::Line(line), 0.0, 1.0);
    let needed = if step >= 1.0 {
        1.0
    } else {
        (1.0 / step).ceil()
    };
    if !(needed.is_finite() && needed <= MAX_STEPS) {
        return Err(TessError::Refused(TessRefusal::FaceTooFine {
            face,
            needed,
        }));
    }
    // Checked: a whole number from 1 to `MAX_STEPS`.
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    Ok(needed as u32)
}

/// The wireframe node of `edge` at its parameter `at`: a vertex at an end of its interval
/// `ends`, else the sample there.
fn node_of(mesh: &Mesh, lines: &Lines<'_>, edge: EdgeId, at: f64, ends: [f64; 2]) -> Option<u32> {
    let li = lines.line_of.get(edge.index()).copied()?;
    let line = mesh.edges.get(li)?;
    let [lo, hi] = ends;
    if at == lo {
        line.points.first().copied()
    } else if at == hi {
        line.points.last().copied()
    } else {
        let inner = lines.params.get(li)?;
        let k = inner.binary_search_by(|p| p.total_cmp(&at)).ok()?;
        line.points.get(k + 1).copied()
    }
}

/// The points of `s` exactly on the piece from `a` to `b` in the triangulation's last `xy`,
/// strictly between them, in order along it: where the triangulation split it.
fn on_piece(s: &Points, a: u32, b: u32) -> Option<Vec<u32>> {
    let (pa, pb) = (*s.xy.get(a as usize)?, *s.xy.get(b as usize)?);
    let (dx, dy) = (pb.x - pa.x, pb.y - pa.y);
    let length = dx * dx + dy * dy;
    let mut found: Vec<(f64, u32)> = Vec::new();
    for (k, &p) in (0_u32..).zip(&s.xy) {
        if k == a || k == b || orient2d(pa, pb, p) != Ordering::Equal {
            continue;
        }
        let along = (p.x - pa.x) * dx + (p.y - pa.y) * dy;
        if along > 0.0 && along < length {
            found.push((along, k));
        }
    }
    found.sort_by(|x, y| x.0.total_cmp(&y.0));
    Some(found.into_iter().map(|(_, k)| k).collect())
}

/// One face's guide placement under way.
struct Walk<'w, 's> {
    s: &'w mut Points,
    pieces: &'w mut Vec<[u32; 2]>,
    chains: &'w mut Vec<Vec<u32>>,
    scale: (f64, f64),
    face: FaceId,
    surface: &'s Surface,
    work: &'w mut usize,
    budget: &'w mut Budget,
}

impl Walk<'_, '_> {
    fn arrangement(&self) -> TessError {
        TessError::Unsupported(TessUnsupported::GuideArrangement { face: self.face })
    }

    fn lost(&self) -> TessError {
        TessError::Defect(TessDefect::GuideLost { face: self.face })
    }

    fn uv(&self, k: u32) -> Result<Point2, TessError> {
        self.s
            .uv
            .get(k as usize)
            .copied()
            .ok_or_else(|| self.lost())
    }

    fn xy(&self, k: u32) -> Result<Point2, TessError> {
        let p = self.uv(k)?;
        Ok(Point2::new(p.x * self.scale.0, p.y * self.scale.1))
    }

    /// Lays the piece from point `from` to point `end` of the last chain as `n` even steps
    /// in `uv`, each through [`Walk::walk`].
    fn steps(&mut self, from: u32, end: u32, n: u32) -> Result<(), TessError> {
        let (ua, ub) = (self.uv(from)?, self.uv(end)?);
        let mut at = from;
        for k in 1..n {
            let f = f64::from(k) / f64::from(n);
            let p = Point2::new(ua.x + (ub.x - ua.x) * f, ua.y + (ub.y - ua.y) * f);
            let next = if let Some(i) = self.s.uv.iter().position(|q| *q == p) {
                point_index(self.face, i)?
            } else {
                let i = point_index(self.face, self.s.uv.len())?;
                self.s.push(p, self.surface.point(p), None, false);
                i
            };
            self.walk(at, next)?;
            at = next;
        }
        self.walk(at, end)
    }

    /// Lays the piece from point `at` to point `end` of the last chain, split where it
    /// crosses a constraint (the pin's `constrain_existing` walk).
    fn walk(&mut self, mut at: u32, end: u32) -> Result<(), TessError> {
        if at == end {
            return Err(self.arrangement());
        }
        loop {
            let (a, b) = (self.xy(at)?, self.xy(end)?);
            let (ua, ub) = (self.uv(at)?, self.uv(end)?);
            let count = self.s.segments.len() + self.pieces.len();
            *self.work = self.work.saturating_add(count);
            if *self.work > MAX_WORK {
                return Err(self.arrangement());
            }
            self.budget.charge(count as u64)?;
            let mut best: Option<(f64, [u32; 2])> = None;
            for &[x, y] in self.s.segments.iter().chain(self.pieces.iter()) {
                if x == at || x == end || y == at || y == end {
                    continue;
                }
                let (p, q) = (self.xy(x)?, self.xy(y)?);
                if !crosses(a, b, p, q) {
                    continue;
                }
                let (up, uq) = (self.uv(x)?, self.uv(y)?);
                let fraction = crossing(ua, ub, up, uq).ok_or_else(|| self.arrangement())?;
                if best.is_none_or(|(f, _)| fraction < f) {
                    best = Some((fraction, [x, y]));
                }
            }
            let Some((fraction, [x, y])) = best else {
                self.pieces.push([at, end]);
                self.chain_push(end)?;
                return Ok(());
            };
            let point = Point2::new(
                ua.x + fraction * (ub.x - ua.x),
                ua.y + fraction * (ub.y - ua.y),
            );
            if !(point.x.is_finite() && point.y.is_finite()) {
                return Err(self.arrangement());
            }
            let middle = if point == self.uv(x)? {
                x
            } else if point == self.uv(y)? {
                y
            } else if self.s.uv.contains(&point) {
                return Err(self.arrangement());
            } else {
                let m = point_index(self.face, self.s.uv.len())?;
                self.s.push(point, self.surface.point(point), None, false);
                self.split([x, y], m);
                m
            };
            if middle == at {
                return Err(self.arrangement());
            }
            self.pieces.push([at, middle]);
            self.chain_push(middle)?;
            at = middle;
        }
    }

    fn chain_push(&mut self, k: u32) -> Result<(), TessError> {
        let lost = self.lost();
        self.chains.last_mut().ok_or(lost)?.push(k);
        Ok(())
    }

    /// Splits every constraint and every chain's piece `[x, y]` (either way round) at `m`.
    fn split(&mut self, [x, y]: [u32; 2], m: u32) {
        for list in [&mut self.s.segments, &mut *self.pieces] {
            let mut added = Vec::new();
            for seg in list.iter_mut() {
                if *seg == [x, y] || *seg == [y, x] {
                    let [p, q] = *seg;
                    *seg = [p, m];
                    added.push([m, q]);
                }
            }
            list.extend(added);
        }
        split_chains(self.chains, [x, y], m);
    }
}

/// Whether the pieces `a b` and `p q` cross at a point inside both.
fn crosses(a: Point2, b: Point2, p: Point2, q: Point2) -> bool {
    let opposite = |s: Ordering, t: Ordering| {
        matches!(
            (s, t),
            (Ordering::Less, Ordering::Greater) | (Ordering::Greater, Ordering::Less)
        )
    };
    opposite(orient2d(a, b, p), orient2d(a, b, q)) && opposite(orient2d(p, q, a), orient2d(p, q, b))
}

/// Where along `a b` it crosses `p q`, as a fraction of it (the pin's), `None` for pieces too
/// near parallel ([`PARALLEL_ULPS`]).
fn crossing(a: Point2, b: Point2, p: Point2, q: Point2) -> Option<f64> {
    let (dx, dy, ex, ey) = (b.x - a.x, b.y - a.y, q.x - p.x, q.y - p.y);
    let determinant = dx * ey - dy * ex;
    if determinant.abs() <= PARALLEL_ULPS * f64::EPSILON * ((dx * ey).abs() + (dy * ex).abs()) {
        return None;
    }
    let fraction = ((p.x - a.x) * ey - (p.y - a.y) * ex) / determinant;
    fraction.is_finite().then_some(fraction)
}

/// `face`'s chart, `[[u0, u1], [v0, v1]]`: the whole domain of a NURBS surface, bounded by one
/// loop of four straight pcurves each from a corner of it to the next (the pin's
/// `rectangle`), so a station off the boundary is inside and one on it is an edge's.
fn rectangle(face: Face<'_>) -> Result<[[f64; 2]; 2], TessError> {
    let fault = |fault| {
        TessError::Unsupported(TessUnsupported::GuidedChart {
            face: face.id(),
            fault,
        })
    };
    let Surface::Nurbs(net) = face.surface() else {
        return Err(fault(ChartFault::NotSpline));
    };
    let domain = net.domain();
    let (u0, u1, v0, v1) = (
        domain.x_min(),
        domain.x_max(),
        domain.y_min(),
        domain.y_max(),
    );
    if ![u0, u1, v0, v1].iter().all(|x| x.is_finite()) || u1 <= u0 || v1 <= v0 {
        return Err(fault(ChartFault::Interval));
    }
    let mut loops = face.loops();
    let (Some(only), None) = (loops.next(), loops.next()) else {
        return Err(fault(ChartFault::Loop));
    };
    if only.uses().count() != 4 {
        return Err(fault(ChartFault::Loop));
    }
    let corners = [
        Point2::new(u0, v0),
        Point2::new(u1, v0),
        Point2::new(u1, v1),
        Point2::new(u0, v1),
    ];
    let mut used = Vec::with_capacity(4);
    let mut previous = None;
    let mut first = None;
    for u in only.uses() {
        let UseGeom::Pcurve { curve, interval } = u.geom() else {
            return Err(fault(ChartFault::NotStraight));
        };
        if !straight(curve) {
            return Err(fault(ChartFault::NotStraight));
        }
        let (lo, hi) = (interval.min(), interval.max());
        let (a, b) = match u.sense() {
            Sense::Forward => (lo, hi),
            Sense::Reversed => (hi, lo),
        };
        let (a, b) = (curve.point(a), curve.point(b));
        let corner = |p: Point2| {
            corners
                .iter()
                .position(|c| *c == p)
                .ok_or_else(|| fault(ChartFault::NotCorner))
        };
        let (ia, ib) = (corner(a)?, corner(b)?);
        let side = [ia.min(ib), ia.max(ib)];
        if ((ia + 1) % 4 != ib && (ib + 1) % 4 != ia)
            || previous.is_some_and(|p| p != a)
            || used.contains(&side)
        {
            return Err(fault(ChartFault::NotClosed));
        }
        used.push(side);
        first.get_or_insert(a);
        previous = Some(b);
    }
    if first != previous {
        return Err(fault(ChartFault::NotClosed));
    }
    Ok([[u0, u1], [v0, v1]])
}

/// Whether a pcurve is a straight segment: a line, or a clamped degree-1 NURBS of two points
/// (the pin's linear spline pcurve).
fn straight(curve: &Curve2) -> bool {
    match curve {
        Curve2::Line(_) => true,
        Curve2::Nurbs(c) => {
            c.degree() == 1 && c.points().len() == 2 && c.knot_vector().is_clamped()
        }
        _ => false,
    }
}

/// The display mesh of `body` under `spec` with each of `guides` held as triangle sides
/// (the pin's `mesh_with_guides`): every face meshed as [`crate::plan`] meshes it, each guide's
/// edge stations made samples of their edges, and each face's paths constraints of its
/// triangulation, refined to the grid's proved bound as any other triangles are.
///
/// One unit of `budget` per piece-against-constraint test beside [`crate::plan`]'s charges.
///
/// # Errors
///
/// - [`TessRefusal::Guide`]: more than 64 faces, or 20 000 guides or stations; a path of
///   fewer than two stations; a face that is not live; an edge station off its face's edges
///   or interval, or on an edge the face uses twice; a surface station not strictly inside
///   its chart; a spec that shapes to a smallest angle; more than 200 000 mesh points.
/// - [`TessUnsupported::GuidedChart`] for a face that is not a spline rectangle;
///   [`TessUnsupported::GuideArrangement`] for crossings not placed exactly.
/// - The reason of the first face or edge [`crate::plan`] leaves out: the pin refuses an
///   incomplete plan.
/// - [`TessError::Exhausted`], [`TessError::Cancelled`] and [`crate::plan`]'s defects;
///   [`TessDefect::GuideLost`] for a guide not held by the triangles.
pub fn mesh_with_guides(
    body: &Brep,
    spec: &TessSpec,
    guides: &[DisplayGuide],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<GuidedMesh, TessError> {
    let refuse =
        |guide: Option<usize>, fault| TessError::Refused(TessRefusal::Guide { guide, fault });
    if spec.min_angle().is_some() {
        return Err(refuse(None, GuideFault::Shaped));
    }
    let faces = body.faces().len();
    if faces == 0 || faces > MAX_FACES {
        return Err(refuse(None, GuideFault::TooMany { count: faces }));
    }
    if guides.len() > MAX_STATIONS {
        return Err(refuse(
            None,
            GuideFault::TooMany {
                count: guides.len(),
            },
        ));
    }
    let count = guides.iter().map(|g| g.points.len()).sum::<usize>();
    if count > MAX_STATIONS {
        return Err(refuse(None, GuideFault::TooMany { count }));
    }
    if let Some(k) = guides.iter().position(|g| g.points.len() < 2) {
        return Err(refuse(Some(k), GuideFault::Short));
    }
    let mut charts = BTreeMap::new();
    for face in body.faces() {
        charts.insert(face.id(), rectangle(face)?);
    }
    let mut stations = vec![Vec::new(); body.edge_slots()];
    let mut by_face: BTreeMap<FaceId, Vec<(usize, Vec<Station>)>> = BTreeMap::new();
    for (k, guide) in guides.iter().enumerate() {
        let (Some(face), Some(&[[u0, u1], [v0, v1]])) =
            (body.face(guide.face), charts.get(&guide.face))
        else {
            return Err(refuse(Some(k), GuideFault::NoFace));
        };
        let mut path = Vec::with_capacity(guide.points.len());
        for point in &guide.points {
            path.push(match *point {
                DisplayGuidePoint::Surface(uv) => {
                    let normal = [(uv.x - u0) / (u1 - u0), (uv.y - v0) / (v1 - v0)];
                    if normal
                        .iter()
                        .any(|x| !x.is_finite() || *x <= 0.0 || *x >= 1.0)
                    {
                        return Err(refuse(Some(k), GuideFault::Boundary));
                    }
                    Station::Uv(uv)
                }
                DisplayGuidePoint::Edge { edge, parameter } => {
                    let uses = face
                        .loops()
                        .flat_map(scx_brep::Loop::uses)
                        .filter(|u| u.edge().id() == edge)
                        .count();
                    match uses {
                        0 => return Err(refuse(Some(k), GuideFault::Edge)),
                        1 => {}
                        _ => return Err(refuse(Some(k), GuideFault::Ambiguous)),
                    }
                    let ends = body.edge(edge).and_then(|e| match e.shape() {
                        EdgeShape::Curve { interval, .. } => Some([interval.min(), interval.max()]),
                        EdgeShape::Collapsed => None,
                    });
                    let Some([lo, hi]) = ends.filter(|_| parameter.is_finite()) else {
                        return Err(refuse(Some(k), GuideFault::Edge));
                    };
                    if parameter < lo || parameter > hi {
                        return Err(refuse(Some(k), GuideFault::Edge));
                    }
                    if let Some(list) = stations.get_mut(edge.index()) {
                        list.push(parameter);
                    }
                    Station::Edge {
                        edge,
                        at: parameter,
                        ends: [lo, hi],
                    }
                }
            });
        }
        by_face.entry(guide.face).or_default().push((k, path));
    }
    let face_guides: Vec<FaceGuides> = by_face
        .into_iter()
        .map(|(face, paths)| FaceGuides {
            face,
            paths,
            out: Mutex::new(Vec::new()),
        })
        .collect();
    let (mesh, stats) = plan_with(body, spec, &stations, &face_guides, budget, stop)?;
    if let Some(refused) = stats.unsampled_edges.first() {
        return Err(refused.reason);
    }
    if let Some(refused) = stats.unmeshed.first() {
        return Err(refused.reason);
    }
    if mesh.positions.len() > MAX_PLAN_NODES {
        return Err(refuse(
            None,
            GuideFault::TooMany {
                count: mesh.positions.len(),
            },
        ));
    }
    let mut out = vec![Vec::new(); guides.len()];
    for fg in face_guides {
        let face = fg.face;
        let lost = || TessError::Defect(TessDefect::GuideLost { face });
        let paths = fg.out.into_inner().map_err(|_| lost())?;
        if paths.len() != fg.paths.len() {
            return Err(lost());
        }
        for ((k, _), points) in fg.paths.iter().zip(paths) {
            *out.get_mut(*k).ok_or_else(lost)? = points;
        }
    }
    Ok(GuidedMesh { mesh, guides: out })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

    use std::sync::Arc;

    use scx_brep::{Document, Edge};
    use scx_num::units::{Length, Resolution};
    use scx_num::vector3d::Vec3;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_testkit::bodies::{Kind, generate};
    use scx_testkit::mesh as oracle;

    use super::*;

    /// The bump's control heights across the top (nurbs.rs's `u` profile, a C1 quadratic).
    const KNOTS: [f64; 7] = [0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0];
    const BUMP: [f64; 4] = [0.0, 1.0, 0.6, 0.0];
    const H: f64 = 0.4;

    fn greville(lo: f64, hi: f64) -> Vec<f64> {
        (0..KNOTS.len() - 3)
            .map(|i| lo + 0.5 * (KNOTS[i + 1] + KNOTS[i + 2]) * (hi - lo))
            .collect()
    }

    /// The seed-0 block with every face a NURBS chart over its plane's `uv` box: the sides
    /// bilinear, the top a C1 quadratic bump that is flat along its rim. With `nurbs` false,
    /// the block as it is, of planes. Returns the body and its top face.
    fn block(nurbs: bool) -> (Brep, FaceId) {
        let doc = Document::default();
        let found = generate(Kind::Block, 0, 1).unwrap().draft;
        let found = found.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let top = found
            .faces()
            .find(|f| f.bounding_box().is_some_and(|b| b.z_min() > 0.5))
            .unwrap()
            .id();
        let ids: Vec<FaceId> = found.faces().map(Face::id).collect();
        let mut d = generate(Kind::Block, 0, 1).unwrap().draft;
        if nurbs {
            for id in ids {
                let rec = d.face_mut(id).unwrap();
                let Surface::Plane(plane) = rec.surface.clone() else {
                    panic!("the block's faces are planes");
                };
                let flat = Surface::Plane(plane);
                let at = |u: f64, v: f64| flat.point(Point2::new(u, v));
                // Each face's pcurves run round the unit square exactly (its `uv_box` is
                // padded by a rounding): the chart is that square.
                let (u0, u1, v0, v1) = (0.0, 1.0, 0.0, 1.0);
                let surface = if id == top {
                    let p0 = at(0.0, 0.0);
                    let n: Vec3 = (at(1.0, 0.0) - p0)
                        .cross(at(0.0, 1.0) - p0)
                        .normalized()
                        .unwrap()
                        .into();
                    let (xu, xv) = (greville(u0, u1), greville(v0, v1));
                    let mut pts = Vec::new();
                    for (i, &u) in xu.iter().enumerate() {
                        for (j, &v) in xv.iter().enumerate() {
                            let p = at(u, v) + n * (H * BUMP[i] * BUMP[j]);
                            pts.push([p.x, p.y, p.z]);
                        }
                    }
                    let scale = |lo: f64, hi: f64| {
                        KnotVector::new(2, KNOTS.iter().map(|t| lo + t * (hi - lo)).collect())
                            .unwrap()
                    };
                    let net = Net::new(xu.len(), xv.len(), pts).unwrap();
                    NurbsSurface::new(scale(u0, u1), scale(v0, v1), net, None).unwrap()
                } else {
                    let pts = [at(u0, v0), at(u0, v1), at(u1, v0), at(u1, v1)]
                        .map(|p| [p.x, p.y, p.z])
                        .to_vec();
                    let k = |lo: f64, hi: f64| KnotVector::new(1, vec![lo, lo, hi, hi]).unwrap();
                    NurbsSurface::new(k(u0, u1), k(v0, v1), Net::new(2, 2, pts).unwrap(), None)
                        .unwrap()
                };
                rec.surface = Surface::Nurbs(Arc::new(surface));
            }
        }
        (d.finish(&doc).map_err(|u| u.cause).unwrap().0, top)
    }

    fn spec() -> TessSpec {
        TessSpec::new(Length::from_mm(0.005), Resolution::default())
            .unwrap()
            .with_angle(crate::DISPLAY_ANGLE)
            .unwrap()
    }

    fn run(body: &Brep, guides: &[DisplayGuide]) -> Result<GuidedMesh, TessError> {
        mesh_with_guides(
            body,
            &spec(),
            guides,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    }

    /// The top's four edges, each with its interval.
    fn rim(body: &Brep, top: FaceId) -> Vec<(Edge<'_>, [f64; 2])> {
        body.face(top)
            .unwrap()
            .loops()
            .flat_map(scx_brep::Loop::uses)
            .map(|u| {
                let e = u.edge();
                let EdgeShape::Curve { interval, .. } = e.shape() else {
                    panic!("a curve");
                };
                (e, [interval.min(), interval.max()])
            })
            .collect()
    }

    /// The point `(x, y)` of the top's unit-square chart.
    fn mid_uv(_: &Brep, _: FaceId, x: f64, y: f64) -> Point2 {
        Point2::new(x, y)
    }

    fn index_of(mesh: &Mesh, p: Point3) -> u32 {
        u32::try_from(mesh.positions.iter().position(|q| *q == p).unwrap()).unwrap()
    }

    #[test]
    fn guides_run_along_triangle_sides_shared_across_the_rim() {
        let (body, top) = block(true);
        let rim = rim(&body, top);
        let (e0, [lo0, hi0]) = rim[0];
        let (e2, [lo2, hi2]) = rim[2];
        let t0 = lo0 + 0.37 * (hi0 - lo0);
        let t2 = lo2 + 0.61 * (hi2 - lo2);
        // One path from edge to opposite edge through the middle, one across it.
        let across = DisplayGuide {
            face: top,
            points: vec![
                DisplayGuidePoint::Edge {
                    edge: e0.id(),
                    parameter: t0,
                },
                DisplayGuidePoint::Surface(mid_uv(&body, top, 0.45, 0.52)),
                DisplayGuidePoint::Edge {
                    edge: e2.id(),
                    parameter: t2,
                },
            ],
        };
        let cross = DisplayGuide {
            face: top,
            points: vec![
                DisplayGuidePoint::Surface(mid_uv(&body, top, 0.1, 0.3)),
                DisplayGuidePoint::Surface(mid_uv(&body, top, 0.9, 0.7)),
            ],
        };
        let g = run(&body, &[across, cross]).unwrap();
        let m = oracle::Mesh {
            vertices: g.mesh.positions.iter().map(|q| [q.x, q.y, q.z]).collect(),
            triangles: g.mesh.triangles.clone(),
        };
        let v = oracle::violations(&m, oracle::Limits::default());
        assert!(v.is_empty(), "{v:?}");
        for (_, bound) in &g.mesh.chord_bound {
            assert!(bound.mm() <= 0.005 * (1.0 + 1e-9), "{bound:?}");
        }
        assert_eq!(g.guides.len(), 2);
        // Every consecutive two of a guide's points are a side of one of the top's triangles.
        let mut sides = HashSet::new();
        for (t, f) in g.mesh.triangles.iter().zip(&g.mesh.face_of) {
            if *f == top {
                for [p, q] in [[t[0], t[1]], [t[1], t[2]], [t[2], t[0]]] {
                    sides.insert([p.min(q), p.max(q)]);
                }
            }
        }
        for path in &g.guides {
            assert!(path.len() >= 2);
            for w in path.windows(2) {
                let (a, b) = (index_of(&g.mesh, w[0]), index_of(&g.mesh, w[1]));
                assert!(sides.contains(&[a.min(b), a.max(b)]), "{a} {b}");
            }
        }
        // The edge stations are the edges' curve points, and nodes of their polylines, so
        // the side faces share them.
        let station = |e: Edge<'_>, t: f64| {
            let EdgeShape::Curve { curve, .. } = e.shape() else {
                panic!("a curve");
            };
            curve.point(t)
        };
        let (first, last) = (g.guides[0][0], *g.guides[0].last().unwrap());
        assert_eq!(first, station(e0, t0));
        assert_eq!(last, station(e2, t2));
        for (e, p) in [(e0, first), (e2, last)] {
            let line = g.mesh.edges.iter().find(|l| l.edge == e.id()).unwrap();
            assert!(line.points.contains(&index_of(&g.mesh, p)));
        }
        // The two paths cross at one node of both.
        let crossing = g.guides[1]
            .iter()
            .filter(|p| g.guides[0].contains(p))
            .count();
        assert_eq!(crossing, 1);
    }

    #[test]
    fn no_guides_is_the_plain_plan() {
        let (body, _) = block(true);
        let g = run(&body, &[]).unwrap();
        let (mesh, stats) =
            crate::plan(&body, &spec(), &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert!(stats.unmeshed.is_empty());
        assert_eq!(g.mesh, mesh);
        assert!(g.guides.is_empty());
    }

    #[test]
    fn refusals_name_the_guide_and_fault() {
        let (body, top) = block(true);
        let rim = rim(&body, top);
        let inside = DisplayGuidePoint::Surface(mid_uv(&body, top, 0.5, 0.5));
        let fault = |r: Result<GuidedMesh, TessError>| match r {
            Err(TessError::Refused(TessRefusal::Guide { fault, .. })) => fault,
            other => panic!("{other:?}"),
        };
        // A path of one station.
        let short = DisplayGuide {
            face: top,
            points: vec![inside],
        };
        assert_eq!(fault(run(&body, &[short])), GuideFault::Short);
        // A surface station on the chart's boundary.
        let edge_uv = DisplayGuide {
            face: top,
            points: vec![
                inside,
                DisplayGuidePoint::Surface(mid_uv(&body, top, 0.0, 0.5)),
            ],
        };
        assert_eq!(fault(run(&body, &[edge_uv])), GuideFault::Boundary);
        // An edge the top does not use.
        let other = body
            .edges()
            .find(|e| rim.iter().all(|(r, _)| r.id() != e.id()))
            .unwrap();
        let off = DisplayGuide {
            face: top,
            points: vec![
                inside,
                DisplayGuidePoint::Edge {
                    edge: other.id(),
                    parameter: 0.0,
                },
            ],
        };
        assert_eq!(fault(run(&body, &[off])), GuideFault::Edge);
        // A parameter past the edge's interval, and one not finite.
        let (e, [_, hi]) = rim[1];
        for parameter in [hi + 1.0, f64::NAN] {
            let past = DisplayGuide {
                face: top,
                points: vec![
                    inside,
                    DisplayGuidePoint::Edge {
                        edge: e.id(),
                        parameter,
                    },
                ],
            };
            assert_eq!(fault(run(&body, &[past])), GuideFault::Edge);
        }
        // A shaping spec.
        let shaped = spec().with_min_angle(0.3).unwrap();
        let r = mesh_with_guides(&body, &shaped, &[], &mut Budget::unlimited(), &Stop::new());
        assert_eq!(fault(r), GuideFault::Shaped);
        // A body of planes is not a spline chart.
        let (planes, _) = block(false);
        let r = run(&planes, &[]);
        assert!(
            matches!(
                r,
                Err(TessError::Unsupported(TessUnsupported::GuidedChart {
                    fault: ChartFault::NotSpline,
                    ..
                }))
            ),
            "{r:?}"
        );
    }

    #[test]
    fn edge_stations_become_samples_of_their_edge() {
        let (body, top) = block(true);
        let (e, [lo, hi]) = rim(&body, top)[0];
        let spec = spec();
        let mut plain =
            crate::sample_edge(e, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let before = plain.params().to_vec();
        let t = lo + 0.123 * (hi - lo);
        crate::edge::insert_parameters(e, &mut plain, &[t, lo, hi, t]).unwrap();
        assert_eq!(
            plain.params().len(),
            before.len() + usize::from(!before.contains(&t))
        );
        assert!(plain.params().windows(2).all(|w| w[0] < w[1]));
        let k = plain.params().iter().position(|p| *p == t).unwrap();
        let EdgeShape::Curve { curve, .. } = e.shape() else {
            panic!("a curve");
        };
        assert_eq!(plain.points()[k], curve.point(t));
        assert!(crate::edge::insert_parameters(e, &mut plain, &[hi + 1.0]).is_err());
    }
}
