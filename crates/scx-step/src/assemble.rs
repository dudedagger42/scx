// Written for solidcorex. Apache-2.0.
//! The finishing step every boundary reader shares (86 §9 Q7, CD1): a body's shared topology
//! over geometry already made, each edge's and vertex's accuracy raised to its certified gap,
//! the exact pcurves, the orientation by parity and the certified volume sign. The STEP build
//! ([`build`](crate::build)) feeds it from a file's entities; `scx-cadir` feeds it from its
//! neutral model. Nothing here reads a file: every entity is named by the caller's key (a
//! file's entity number, or a model's index), and the caller turns keys back into its own names.
//!
//! The steps, in order:
//!
//! 1. **Records** ([`Assembler::add_vertex`], [`Assembler::add_edge`],
//!    [`Assembler::add_face`]). Each vertex and edge is made once, the first time the caller
//!    gives it: entities the source shares are shared, and nothing else is joined (two vertices
//!    at one point stay two). An edge runs its curve's way, from the vertex its `same_sense`
//!    puts first, over the parameters of the vertices' feet on the curve; on a closed curve the
//!    end is taken past the start, a whole turn when the vertices are one. A closed B-spline
//!    (no period, its ends within the allowance) is whole from one vertex, and a piece of it
//!    through its closing point runs forward to the domain's end or from its start. One vertex
//!    on a curve whose ends do not meet (a turn written as a spline that runs on past it) is
//!    the loop between the curve's two certified passes through it. On an open
//!    curve whose feet run against `same_sense`, the vertices are believed: the edge is turned
//!    and [`Note::TurnedEdge`] says so.
//! 2. **Gaps** (09 §6, R3). Each edge's curve against each face's surface that uses it,
//!    and each vertex against each edge end, is enclosed: within the zone it is `None`;
//!    beyond, the entity records the certified upper bound, and where that is past the
//!    source's stated uncertainty (or the zone when it states none) a [`Raise`] is recorded.
//!    A gap the budget leaves straddling is [`BuildError::Undecided`]: never a guess. A gap
//!    past the pin's largest tolerance (1 mm) is built and recorded, not refused: the body
//!    carries it as the entity's accuracy, and the import check names an entity that
//!    accuracy swallows.
//! 3. **Faces.** Loops are given relative to the surface's natural normal and written by
//!    the exact pcurve writer, with a collapsed edge where a loop passes a pole. A use the
//!    closed forms do not give is the certified uv line of a B-spline face's net where its
//!    curve lies along one, else fitted by the step-5 fitter ([`Note::Fitted`]), an edge off
//!    the face past the zone too; a fit that fails waits ([`Waits::PcurveFit`]). A face
//!    with an outer bound, or on a plane, whose loops prove to bound the region from inside
//!    is turned ([`Note::TurnedFace`]). Where no bound is marked outer, the loop that alone
//!    bounds a region is put first.
//! 4. **Orientation** (R4). Within each shell, two faces through an edge must use it in
//!    opposite senses about their normals; a walk from the shell's first face turns the
//!    faces that disagree (an odd cycle is [`BuildError::NotOrientable`]). A solid's shell
//!    then needs a positive certified volume sign for the region it bounds; a negative one
//!    turns the whole shell ([`Note::TurnedShell`]). Sheets take parity alone.
//!
//! The import check (`scx_check::check` under `Scope::Import`) is the caller's last step, after
//! [`sew`] where the body was assembled face by face.

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_brep::op::{Cx, Scratch};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, Entity, EntityChanges, FaceId, FaceRecord,
    FaceSide, Fin, FitCause, Given, OnSurface, Origin, PcurveWriteError, RegionId, ShellId,
    ShellRecord, Tracked, UseProof, VertexId, VertexRecord, Written,
};
use scx_curve::{Curve, Curve2, Line2};
use scx_mass::{Sign, volume_sign};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Cert, Claim, EdgeEnd, Method, Owed, Reads, Recorded};
use scx_num::consts::MAX_ACCURACY_RATIO;
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Point3;
use scx_nurbs::NurbsCurve;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_stitch::{StitchReport, Want, sew_within};
use scx_surface::{
    Aim, Bracket, GapError, PcurveError, Surface, pcurve_edge_gap, pcurve_of, vertex_curve_gap,
};

use crate::import::{BuildError, GeomCause, Note, Recognition, Waits};
use crate::{GapKind, Raise, ShellRole, SolidOrSheet, Uncertainty};
mod extend;
mod passes;
mod seam;
mod touching;

type Result<T> = core::result::Result<T, BuildError>;

/// `uses` run the other way: reversed in order, each sense turned.
pub(crate) fn reversed(uses: &[(EdgeId, Sense)]) -> Vec<(EdgeId, Sense)> {
    uses.iter().rev().map(|&(e, s)| (e, s.reversed())).collect()
}

/// [`Sense::Forward`] where `forward`.
pub(crate) fn along(forward: bool) -> Sense {
    if forward {
        Sense::Forward
    } else {
        Sense::Reversed
    }
}

/// The accuracy a gap, or a surface written as another kind, is allowed without a raise in
/// `doc`: the source's stated uncertainty, never below the document's zone.
pub fn allowance(doc: Document, uncertainty: Uncertainty) -> f64 {
    let zone = doc.resolution().zone().mm();
    match uncertainty {
        Uncertainty::Stated(u) => u.max(zone),
        Uncertainty::Absent => zone,
    }
}

/// A shell of the body being assembled.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ShellSpec {
    /// The caller's key for it (named by [`BuildError::NotOrientable`], [`BuildError::Flat`],
    /// [`BuildError::Mass`] and [`Note::TurnedShell`]).
    pub entity: u64,
    /// Its role in the body.
    pub role: ShellRole,
    /// Whether the source turns the whole shell (an oriented shell that reverses it).
    pub reversed: bool,
}

/// A vertex the assembler made, with its point. Only [`Assembler::add_vertex`] and
/// [`Assembler::vertex_of`] give one, so an edge always ends at a vertex of its own body.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Corner {
    id: VertexId,
    point: Point3,
}

impl Corner {
    /// The vertex.
    pub fn id(self) -> VertexId {
        self.id
    }

    /// Its point.
    pub fn point(self) -> Point3 {
        self.point
    }
}

/// An edge as the source gives it: a curve and its two vertices.
#[derive(Clone, Debug)]
pub struct EdgeSpec {
    /// The caller's key for the edge.
    pub entity: u64,
    /// The caller's key for its curve (named where the curve cannot be inverted).
    pub curve_entity: u64,
    /// The curve.
    pub curve: Curve,
    /// The vertex the source lists first.
    pub start: Corner,
    /// The vertex the source lists second.
    pub end: Corner,
    /// Whether the edge runs the curve's way from `start` to `end`.
    pub same_sense: bool,
}

/// One bound of a face: its uses in the face's senses about the face's normal.
#[derive(Clone, Debug, PartialEq)]
pub struct BoundSpec {
    /// The edges, each with whether the loop runs it forward.
    pub uses: Vec<(EdgeId, Sense)>,
    /// Whether the source marks it the outer bound.
    pub outer: bool,
}

/// A face as the source gives it.
#[derive(Clone, Debug)]
pub struct FaceSpec {
    /// The caller's key for the face.
    pub entity: u64,
    /// Its shell, by index in the [`ShellSpec`]s.
    pub shell: usize,
    /// Its surface.
    pub surface: Surface,
    /// Whether the face's normal is the surface's natural normal.
    pub natural: bool,
    /// Its edge bounds, in the source's order.
    pub bounds: Vec<BoundSpec>,
    /// Its point bounds (a vertex loop): each must be a pole of the surface, which the seam
    /// pass takes into the loop it adds there.
    pub points: Vec<VertexId>,
}

/// What an assembly says besides its body.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Assembled {
    /// The faces built on a quadric the source wrote as another kind, as the caller gave them.
    pub recognized: Vec<Recognition>,
    /// The accuracies raised to enclosed gaps, in the order found.
    pub raised: Vec<Raise>,
    /// What else the assembly changed in the source's data.
    pub notes: Vec<Note>,
    /// Each face key and its face, in the order given.
    pub faces: Vec<(u64, FaceId)>,
    /// Each edge key and its edge, in the order first given.
    pub edges: Vec<(u64, EdgeId)>,
    /// Each vertex key and its vertex, in the order first given.
    pub vertices: Vec<(u64, VertexId)>,
    /// What the pcurve writer proved of the uses it wrote ([`UseProof`]), for the body's
    /// check ([`scx_check::check_proved`]).
    pub proofs: Vec<UseProof>,
}

/// An edge as the build holds it.
struct EdgeIn {
    entity: u64,
    id: EdgeId,
    curve: Curve,
    interval: Extent1d,
    ends: [VertexId; 2],
    /// Whether it is (a piece of) the source's edge; a seam the build adds is not.
    file: bool,
    /// The proof owed where the build placed it by a sampled read (a seam placed from
    /// sampled pcurves): recorded on the edge by the gaps.
    owed: Option<Owed>,
}

/// A face as the build holds it.
struct FaceIn {
    entity: u64,
    /// Its shell, by index in the body's shells.
    shell: usize,
    surface: Surface,
    /// Whether the face's normal (as built) is the surface's natural normal.
    natural: bool,
    /// Whether the source marks an outer bound, or it is on a plane.
    bounded: bool,
    /// Whether a bound is marked outer.
    marked: bool,
    /// Its loops in the source's senses about the face's normal, the outer bound first, with
    /// a collapsed edge at each joint at a pole.
    loops: Vec<Vec<(EdgeId, Sense)>>,
    /// The vertices of its point bounds: each must be a pole of the surface, which the seam
    /// pass ([`seam`]) takes into the loop it adds there.
    points: Vec<VertexId>,
    id: Option<FaceId>,
}

/// One body's assembly: the caller adds its vertices, edges and faces in its own order, then
/// [`finish`](Assembler::finish)es it.
pub struct Assembler<'a> {
    doc: &'a Document,
    kind: SolidOrSheet,
    uncertainty: Uncertainty,
    shells: Vec<ShellSpec>,
    draft: Draft,
    vertices: Vec<(u64, VertexId, Point3)>,
    vertex_at: BTreeMap<u64, (VertexId, Point3)>,
    edges: Vec<EdgeIn>,
    edge_at: BTreeMap<u64, (EdgeId, bool)>,
    /// Each edge key read as a copy of an earlier one ([`add_edge`](Self::add_edge)), with
    /// the key it copies.
    copies: Vec<(u64, u64)>,
    /// Each use of a copy's key: the key, the face (its index in `faces`) and the use's sense
    /// about the face's normal.
    copy_uses: Vec<(u64, usize, Sense)>,
    /// The file's edges read so far by their two vertices, as indices in `edges`.
    by_ends: BTreeMap<[VertexId; 2], Vec<usize>>,
    faces: Vec<FaceIn>,
    recognized: Vec<Recognition>,
    notes: Vec<Note>,
    raised: Vec<Raise>,
    /// Face by face (74 §68): the distance within which a face's own vertices are one, and
    /// the vertices made for the face being read.
    join: Option<f64>,
    local: Vec<(VertexId, Point3)>,
    /// Each face's edges proved near its surface by the gaps, by index in `faces`.
    near: BTreeMap<usize, Vec<OnSurface>>,
    /// What the pcurve writer proved of the uses it wrote.
    proofs: Vec<UseProof>,
    /// The first edge past its patch ([`BuildError::PastPatch`]): the body's refusal once
    /// its records finish.
    held: Option<BuildError>,
}

/// What the fitting writer spends: the build's budget and the caller's stop.
struct Fit<'a> {
    budget: &'a mut Budget,
    stop: &'a Stop,
}

/// The shells of each plan shell: the shell on the side its faces point out to, and the one
/// on the other side.
struct ShellPair {
    out: ShellId,
    inside: ShellId,
    /// The shell whose volume sign must be positive (a solid's), or `None` for a sheet.
    signed: Option<ShellId>,
}

impl<'a> Assembler<'a> {
    /// An empty assembly of a `kind` body of `shells` in `doc`, whose source states
    /// `uncertainty`.
    ///
    /// With `join`, the body is assembled face by face (for [`sew`]): each face is made on
    /// edges and vertices of its own, and a face's vertices within `join` of each other are one
    /// vertex. Each [`add_face`](Self::add_face) closes the face whose vertices and edges were
    /// added before it.
    pub fn new(
        doc: &'a Document,
        kind: SolidOrSheet,
        uncertainty: Uncertainty,
        shells: Vec<ShellSpec>,
        join: Option<f64>,
    ) -> Self {
        Self {
            doc,
            kind,
            uncertainty,
            shells,
            draft: Draft::new(),
            vertices: Vec::new(),
            vertex_at: BTreeMap::new(),
            edges: Vec::new(),
            edge_at: BTreeMap::new(),
            copies: Vec::new(),
            by_ends: BTreeMap::new(),
            copy_uses: Vec::new(),
            faces: Vec::new(),
            recognized: Vec::new(),
            notes: Vec::new(),
            raised: Vec::new(),
            join,
            local: Vec::new(),
            near: BTreeMap::new(),
            proofs: Vec::new(),
            held: None,
        }
    }

    /// The accuracy a gap, or a surface written as another kind, is allowed without a raise:
    /// the source's stated uncertainty, never below the document's zone.
    pub fn allowance(&self) -> f64 {
        allowance(*self.doc, self.uncertainty)
    }

    /// The vertex already made for `key`.
    pub fn vertex_of(&self, key: u64) -> Option<Corner> {
        self.vertex_at
            .get(&key)
            .map(|&(id, point)| Corner { id, point })
    }

    /// The vertex for `key` at `point`, made now. Face by face, another vertex of this face
    /// within the join distance stands for it.
    ///
    /// # Errors
    ///
    /// [`BuildError::TableFull`] where the draft holds no more vertices.
    pub fn add_vertex(&mut self, key: u64, point: Point3) -> Result<Corner> {
        if let Some(c) = self.vertex_of(key) {
            return Ok(c);
        }
        if let Some(join) = self.join
            && let Some(&near) = self
                .local
                .iter()
                .find(|(_, p)| (*p - point).length() <= join)
        {
            // Closing gaps: this face's other vertex within the allowance stands for it.
            self.vertex_at.insert(key, near);
            return Ok(Corner {
                id: near.0,
                point: near.1,
            });
        }
        let v = self.draft.add_vertex(VertexRecord::new(point))?;
        self.vertices.push((key, v, point));
        self.vertex_at.insert(key, (v, point));
        self.local.push((v, point));
        Ok(Corner { id: v, point })
    }

    /// The edge already made for `key`, and whether it runs the source's way
    /// ([`Sense::Forward`]: from its first vertex to its second).
    pub fn edge_of(&self, key: u64) -> Option<(EdgeId, Sense)> {
        self.edge_at
            .get(&key)
            .map(|&(e, flipped)| (e, along(!flipped)))
    }

    /// Points of the edge: its curve's middle, then its ends.
    pub fn edge_points(&self, edge: EdgeId) -> Vec<Point3> {
        let Some(e) = self.edges.iter().find(|e| e.id == edge) else {
            return Vec::new();
        };
        let mut points = vec![e.curve.point(e.interval.mid())];
        points.extend(e.ends.iter().filter_map(|&v| self.vertex_point(v)));
        points
    }

    /// Where the vertex is.
    pub fn vertex_point(&self, vertex: VertexId) -> Option<Point3> {
        self.vertices
            .iter()
            .find(|&&(_, id, _)| id == vertex)
            .map(|&(_, _, p)| p)
    }

    /// The vertex's foot on its edge's curve: the analytic kinds' closed forms, a NURBS curve's
    /// certified search (charged to `budget`).
    fn foot(
        curve: &Curve,
        p: Point3,
        entity: u64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<f64> {
        curve
            .invert_within(p, None, budget, stop)
            .map(|i| i.foot().at)
            .map_err(|e| BuildError::Geometry {
                entity,
                cause: GeomCause::Curve(e),
            })
    }

    /// A closed edge (its one vertex `p` at both ends) on a curve over `whole` whose ends do
    /// not meet: a full turn written as a curve that runs on past it (a periodic curve
    /// unrolled, as a record keeps a turn whose seam moved), so the curve passes the vertex
    /// twice. The edge is the loop between those two passes, each at its nearest point to
    /// the vertex; the passes are the stretches of the curve proved within the allowance of
    /// the vertex ([`passes::passes`]). `[edge, curve]` are the entities named.
    ///
    /// # Errors
    ///
    /// [`BuildError::Degenerate`] where the curve passes the vertex once, or three times or
    /// more (which loop is the edge is not said), [`BuildError::Pending`] where the passes
    /// are not settled, [`BuildError::Geometry`] for the nearest-point search's refusal.
    fn loop_on_open_curve(
        &self,
        curve: &Curve,
        whole: Extent1d,
        p: Point3,
        [edge, entity]: [u64; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(f64, f64)> {
        let found =
            passes::passes(curve, whole, p, self.allowance(), budget, stop).map_err(|e| {
                BuildError::Geometry {
                    entity,
                    cause: GeomCause::Curve(e),
                }
            })?;
        match found.as_deref() {
            Some(&[x, y]) if x < y => Ok((x, y)),
            Some(_) => Err(BuildError::Degenerate { edge }),
            None => Err(BuildError::Pending {
                entity: edge,
                waits: Waits::BSplineCurve,
            }),
        }
    }

    /// The edge `spec` gives, made now (step 1), and whether it runs the source's way. The
    /// vertices' feet are charged to `budget`.
    ///
    /// # Errors
    ///
    /// [`BuildError::Geometry`] where a foot cannot be found, [`BuildError::Degenerate`] for
    /// an edge of no length, [`BuildError::TableFull`] where the draft is full.
    pub fn add_edge(
        &mut self,
        spec: EdgeSpec,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(EdgeId, Sense)> {
        if let Some(e) = self.edge_of(spec.entity) {
            return Ok(e);
        }
        let EdgeSpec {
            entity: id,
            curve_entity: g,
            mut curve,
            start,
            end,
            same_sense: same,
        } = spec;
        let (a, b) = ((start.id, start.point), (end.id, end.point));
        let (mut s, mut t) = if same { (a, b) } else { (b, a) };
        let mut flipped = !same;
        let mut t0 = Self::foot(&curve, s.1, g, budget, stop)?;
        let mut t1 = Self::foot(&curve, t.1, g, budget, stop)?;
        if let Some(period) = curve.domain().period() {
            t1 = if s.0 == t.0 {
                t0 + period
            } else {
                t0 + (t1 - t0).rem_euclid(period)
            };
        } else if s.0 == t.0 {
            // One vertex on a curve with no period: the edge is the whole of a curve whose
            // ends meet within the allowance (a closed B-spline), from its start to its end;
            // the vertex's gap to both ends is enclosed with the others. On a curve whose ends
            // do not meet it is the loop between the curve's two passes through the vertex.
            let ParamDomain::Bounded(whole) = curve.domain() else {
                return Err(BuildError::Degenerate { edge: id });
            };
            let closes =
                (curve.point(whole.max()) - curve.point(whole.min())).length() <= self.allowance();
            if closes {
                // A vertex off the curve's closing point (a thread's end loop as some writers
                // give it): the edge is the whole curve started at its vertex, the curve restarted
                // there (the pin's `open_or_closed`).
                let off = (s.1 - curve.point(whole.min())).length() > self.allowance()
                    && (s.1 - curve.point(whole.max())).length() > self.allowance();
                // A vertex at a knot (where the file's curve joins its pieces) starts the curve at
                // the knot, not a rounding beside it, whose span would be a rounding long: only a
                // knot whose point is the vertex within the allowance (the pin's rule).
                let eps = 1e-9 * whole.length();
                if let Curve::Nurbs(n) = &curve
                    && let Some(k) = n
                        .knots()
                        .iter()
                        .copied()
                        .filter(|&k| (k - t0).abs() <= eps)
                        .filter(|&k| (curve.point(k) - s.1).length() <= self.allowance())
                        .min_by(|x, y| (x - t0).abs().total_cmp(&(y - t0).abs()))
                {
                    t0 = k;
                }
                if off
                    && t0 - whole.min() > eps
                    && whole.max() - t0 > eps
                    && let Curve::Nurbs(n) = &curve
                    && let Some(r) = restarted(n, t0, self.allowance())
                {
                    let d = r.domain();
                    (t0, t1) = (d.min(), d.max());
                    curve = Curve::Nurbs(Arc::new(r));
                } else {
                    (t0, t1) = (whole.min(), whole.max());
                }
            } else {
                // One vertex on a curve that runs on past it (a turn written as a spline
                // that goes round more than once): the edge is the loop between the curve's
                // two passes through the vertex (the pin's `loop_on_open_curve`).
                (t0, t1) = self.loop_on_open_curve(&curve, whole, s.1, [id, g], budget, stop)?;
            }
        } else if let ParamDomain::Bounded(whole) = curve.domain()
            && t1 < t0
            && (curve.point(whole.max()) - curve.point(whole.min())).length() <= self.allowance()
        {
            // A piece of a closed curve with no period (a loft's section spline) through
            // its closing point: a vertex there stands at both ends of the domain, and the
            // piece runs forward from `t0` to the end or from the start to `t1`.
            let at_close = |p: Point3| (p - curve.point(whole.min())).length() <= self.allowance();
            let eps = 1e-9 * whole.length();
            let (start_at_end, end_at_start) = (whole.max() - t0 <= eps, t1 - whole.min() <= eps);
            let (start_near, end_near) =
                (start_at_end || at_close(s.1), end_at_start || at_close(t.1));
            // Two vertices at the closing point cut the curve into the few µm between them and
            // the rest of it, and the edge is the one of the two it runs through: the rest (a
            // rim written from a vertex a hair before the closing point round to another a
            // hair before that one) is the whole curve, both its vertices at the closing
            // point; the few µm across it are those few µm, on the curve restarted. Which, is
            // read from the certified lengths of the edge's two pieces either side of the
            // closing point, not from the parameter range a knot span of any length may take:
            // both at most twice the allowance is the few µm (the pin's `open_or_closed`). A
            // length the enclosures do not settle waits.
            let short = start_near && end_near && {
                let mut all = true;
                for (lo, hi) in [(t0, whole.max()), (whole.min(), t1)] {
                    let Some(piece) = Extent1d::new(lo, hi).filter(|_| hi - lo > eps) else {
                        continue;
                    };
                    match curve
                        .length_at_most(piece, 2.0 * self.allowance(), SEAM_PIECE_PIECES)
                        .map_err(|e| BuildError::Geometry {
                            entity: id,
                            cause: GeomCause::Curve(e),
                        })? {
                        Some(true) => {}
                        Some(false) => all = false,
                        None => {
                            return Err(BuildError::Pending {
                                entity: id,
                                waits: Waits::BSplineCurve,
                            });
                        }
                    }
                }
                all
            };
            // An end at the closing point's parameter stays there; one only near it goes
            // there unless the edge is the few µm across it.
            if start_at_end || (start_near && !short) {
                t0 = whole.min();
            }
            if end_at_start || (end_near && !short) {
                t1 = whole.max();
            }
            if t1 <= t0 {
                if let Curve::Nurbs(n) = &curve
                    && let Some(r) = restarted(n, t0, self.allowance())
                {
                    // Across the closing point, neither vertex at it or the few µm across
                    // it: the curve restarted at the edge's start, which runs on round to its
                    // end (the pin's `open_or_closed`). The restarted curve runs from `t0`,
                    // the piece before it shifted on by the domain's length.
                    t1 += whole.length();
                    curve = Curve::Nurbs(Arc::new(r));
                } else {
                    core::mem::swap(&mut s, &mut t);
                    core::mem::swap(&mut t0, &mut t1);
                    flipped = !flipped;
                    self.notes.push(Note::TurnedEdge { edge: id });
                }
            }
        } else if t1 < t0 {
            core::mem::swap(&mut s, &mut t);
            core::mem::swap(&mut t0, &mut t1);
            flipped = !flipped;
            self.notes.push(Note::TurnedEdge { edge: id });
        }
        // A control polygon that turns back on itself within the allowance is a wiggle of the
        // file's, taken out before anything is measured on the curve (the pin's
        // `unfolded_curve`). Its ends and knots stay, so the interval does too.
        if let Curve::Nurbs(n) = &curve
            && let Some(u) = crate::geom::unfold::curve(n, Length::from_mm(self.allowance()))
                .map_err(|n| n.at(g))?
        {
            curve = Curve::Nurbs(Arc::new(u));
        }
        let interval = Extent1d::new(t0, t1)
            .filter(|_| t1 > t0)
            .ok_or(BuildError::Degenerate { edge: id })?;
        let ends = [s.0, t.0];
        // A copy of an edge already read: the same curve over the same interval between the
        // same two vertices. A writer gives an edge of more than two uses (where a solid
        // touches itself along a line, or two solids meet along one) one `EDGE_CURVE` for each
        // wedge of material round it, so that each has two uses; the copies are the one edge
        // (PF1070). Only two wedges are joined (an edge of four uses), whose radial order
        // the wedges decide ([`Self::wedges`]). Face by face, each face's edges are its own
        // and the stitch joins them.
        if self.join.is_none()
            && let Some(first) = self
                .by_ends
                .get(&ends)
                .into_iter()
                .flatten()
                .filter_map(|&i| self.edges.get(i))
                .find(|e| e.file && e.ends == ends && e.interval == interval && e.curve == curve)
            && !self.copies.iter().any(|c| c.1 == first.entity)
        {
            let (eid, entity) = (first.id, first.entity);
            self.copies.push((id, entity));
            self.edge_at.insert(id, (eid, flipped));
            return Ok((eid, along(!flipped)));
        }
        let eid = self.draft.add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: curve.clone(),
                interval,
            },
            ends,
        ))?;
        if self.join.is_none() {
            self.by_ends.entry(ends).or_default().push(self.edges.len());
        }
        self.edges.push(EdgeIn {
            entity: id,
            id: eid,
            curve,
            interval,
            ends,
            file: true,
            owed: None,
        });
        self.edge_at.insert(id, (eid, flipped));
        Ok((eid, along(!flipped)))
    }

    /// Records a use of the edge `key` in the face read next, in `sense` about that face's
    /// normal, where `key` is a copy ([`add_edge`](Self::add_edge)): the use bounds the
    /// copy's wedge of material.
    pub fn copy_use(&mut self, key: u64, sense: Sense) {
        if self.copies.iter().any(|c| c.0 == key) {
            self.copy_uses.push((key, self.faces.len(), sense));
        }
    }

    /// The face `spec` gives: its outer bound first where the source marks one. Face by face,
    /// this closes the face: the next face's vertices and edges are its own.
    pub fn add_face(&mut self, spec: FaceSpec) {
        let FaceSpec {
            entity,
            shell,
            surface,
            natural,
            bounds,
            points,
        } = spec;
        let mut outer = None;
        let mut loops = Vec::with_capacity(bounds.len());
        for b in bounds {
            if b.outer && outer.is_none() {
                outer = Some(loops.len());
            }
            loops.push(b.uses);
        }
        if let Some(o) = outer {
            let first = loops.remove(o);
            loops.insert(0, first);
        }
        let bounded = outer.is_some() || matches!(surface, Surface::Plane(_));
        self.faces.push(FaceIn {
            entity,
            shell,
            surface,
            natural,
            bounded,
            marked: outer.is_some(),
            loops,
            points,
            id: None,
        });
        if self.join.is_some() {
            // A face of its own: nothing of the others' edges and vertices is shared.
            self.vertex_at.clear();
            self.edge_at.clear();
            self.local.clear();
        }
    }

    /// Records what the source's reading changed, in order with the assembly's own notes.
    pub fn note(&mut self, note: Note) {
        self.notes.push(note);
    }

    /// Records a face built on a quadric its source wrote as another kind.
    pub fn recognized(&mut self, recognition: Recognition) {
        self.recognized.push(recognition);
    }

    /// Steps 2 to 4: the finished body and what the assembly says. The gaps and the fitter are
    /// charged to a fresh budget of `cx`'s.
    ///
    /// # Errors
    ///
    /// [`BuildError`]: a gap the budget leaves undecided or cannot measure, a face whose loops
    /// cannot be placed, a shell that cannot be oriented or bounds no volume, a kind or shape a
    /// later task reads ([`BuildError::Pending`]), or records that do not finish.
    pub fn finish(mut self, cx: &mut Cx<'_>) -> Result<(Brep, Assembled)> {
        self.split_at_poles()?;
        let mut budget = cx.budget();
        self.seams(&mut budget, cx.stop)?;
        self.gaps(&mut budget, cx.stop)?;
        let shells = self.shells()?;
        self.write_faces(
            &shells,
            Fit {
                budget: &mut budget,
                stop: cx.stop,
            },
        )?;
        self.orient(&shells)?;
        self.wedges(&shells)?;
        let body = self.finish_draft(&shells, &mut budget, cx.stop)?;
        if let Some(e) = self.held.take() {
            return Err(e);
        }
        let parts = Assembled {
            recognized: self.recognized,
            raised: self.raised,
            notes: self.notes,
            faces: self
                .faces
                .iter()
                .filter_map(|f| f.id.map(|id| (f.entity, id)))
                .collect(),
            edges: self
                .edges
                .iter()
                .filter(|e| e.file)
                .flat_map(|e| {
                    let copies = self.copies.iter().filter(move |c| c.1 == e.entity);
                    core::iter::once((e.entity, e.id)).chain(copies.map(move |c| (c.0, e.id)))
                })
                .collect(),
            vertices: self.vertices.iter().map(|&(s, v, _)| (s, v)).collect(),
            proofs: self.proofs,
        };
        Ok((body, parts))
    }

    /// The gap's upper bound, or `None` within the zone.
    fn gap(
        zone: f64,
        entity: u64,
        kind: GapKind,
        mut run: impl FnMut(Aim) -> core::result::Result<Bracket, GapError>,
    ) -> Result<Option<f64>> {
        let fail = |e: GapError| match e {
            GapError::Undecided { reached, .. } => BuildError::Undecided {
                entity,
                gap: kind,
                reached,
            },
            cause => BuildError::Gap { entity, cause },
        };
        let first = run(Aim::Against(zone)).map_err(fail)?;
        if first.exceeds(zone) == Some(false) {
            return Ok(None);
        }
        let b = run(Aim::Width(0.5 * zone)).map_err(fail)?;
        Ok(Some(b.upper().max(first.lower())))
    }

    /// Records `upper` as `entity`'s accuracy, and the raise where it is past `allowance`.
    fn record(
        &mut self,
        entity: u64,
        kind: GapKind,
        upper: f64,
        allowance: f64,
        zone: f64,
        claim: Claim,
    ) -> Option<Arc<Recorded>> {
        if upper > allowance {
            self.raised.push(Raise {
                entity,
                gap: kind,
                before: allowance,
                after: upper,
            });
        }
        let ratio = upper / zone;
        if ratio > MAX_ACCURACY_RATIO {
            self.notes.push(Note::PastRatio { entity, ratio });
        }
        let bound = Length::from_mm(upper);
        Accuracy::new(bound).map(|acc| {
            Arc::new(Recorded {
                acc,
                basis: Basis::Certified(Cert {
                    claim,
                    bound,
                    method: Method::Interval,
                    reads: Reads::NONE,
                }),
            })
        })
    }

    /// Each edge against each face that uses it, each vertex against each edge end.
    fn gaps(&mut self, budget: &mut Budget, stop: &Stop) -> Result<()> {
        let zone = self.doc.resolution().zone().mm();
        let allowance = self.allowance();
        let mut on: BTreeMap<EdgeId, Vec<usize>> = BTreeMap::new();
        for (fi, f) in self.faces.iter().enumerate() {
            for &(e, _) in f.loops.iter().flatten() {
                let faces = on.entry(e).or_default();
                if !faces.contains(&fi) {
                    faces.push(fi);
                }
            }
        }
        let edges: Vec<(u64, EdgeId, Curve, Extent1d, Option<Owed>)> = self
            .edges
            .iter()
            .map(|e| (e.entity, e.id, e.curve.clone(), e.interval, e.owed))
            .collect();
        // Each edge's gap past the zone against each face that uses it.
        let mut found: Vec<Vec<(usize, Option<f64>)>> = Vec::with_capacity(edges.len());
        for (entity, id, curve, interval, _) in &edges {
            let mut per = Vec::new();
            let surfaces = on
                .get(id)
                .into_iter()
                .flatten()
                .filter_map(|&fi| self.faces.get(fi).map(|f| (fi, &f.surface)));
            for (fi, s) in surfaces {
                // The last search's proof: the closest bound found.
                let mut proved = None;
                let g = Self::gap(zone, *entity, GapKind::EdgeToFace, |aim| {
                    let (b, p) = OnSurface::prove(*id, curve, interval, s, aim, budget, stop)?;
                    if p.is_some() {
                        proved = p;
                    }
                    Ok(b)
                })?;
                if let Some(p) = proved {
                    self.near.entry(fi).or_default().push(p);
                }
                per.push((fi, g));
            }
            found.push(per);
        }
        // A spline face whose edges run off past its knot range: its patch continued to them
        // where that puts them on it ([`extend`]).
        let mut off: BTreeMap<usize, Vec<extend::Off>> = BTreeMap::new();
        for ((entity, id, curve, interval, _), per) in edges.iter().zip(&found) {
            for &(fi, g) in per {
                if let Some(g) = g
                    && matches!(
                        self.faces.get(fi).map(|f| &f.surface),
                        Some(Surface::Nurbs(_))
                    )
                {
                    off.entry(fi)
                        .or_default()
                        .push((*entity, *id, curve.clone(), *interval, g));
                }
            }
        }
        for (fi, list) in off {
            let continued = match self.continued_patch(fi, &list, budget, stop) {
                Err(e @ BuildError::PastPatch { .. }) => {
                    self.held.get_or_insert(e);
                    None
                }
                r => r?,
            };
            if let Some(s) = continued {
                if let Some(f) = self.faces.get_mut(fi) {
                    f.surface = s;
                }
                self.notes.push(Note::PatchContinued {
                    face: self.faces.get(fi).map_or(0, |f| f.entity),
                });
                for ((_, id, ..), per) in edges.iter().zip(found.iter_mut()) {
                    if list.iter().any(|o| o.1 == *id) {
                        for slot in per.iter_mut().filter(|x| x.0 == fi) {
                            slot.1 = None;
                        }
                    }
                }
            }
        }
        for ((entity, id, _, _, owed), per) in edges.into_iter().zip(found) {
            let worst = per
                .iter()
                .filter_map(|x| x.1)
                .fold(None, |w: Option<f64>, g| Some(w.map_or(g, |w| w.max(g))));
            let mut rec = worst.and_then(|g| {
                self.record(
                    entity,
                    GapKind::EdgeToFace,
                    g,
                    allowance,
                    zone,
                    Claim::CurveOnSurfaces,
                )
            });
            if let Some(owed) = owed {
                // The gap is certified, the placement is not: the edge owes the placement's
                // proof (within the zone, exact but for it).
                let acc = rec.as_ref().map_or(Accuracy::ZERO, |r| r.acc);
                rec = Some(Arc::new(Recorded {
                    acc,
                    basis: Basis::Sampled { owed },
                }));
            }
            if rec.is_some()
                && let Some(edge) = self.draft.edge_mut(id)
            {
                edge.accuracy = rec;
            }
        }
        // Each vertex's entity and point, and each edge end at it.
        let at: BTreeMap<VertexId, (u64, Point3)> =
            self.vertices.iter().map(|&(s, v, p)| (v, (s, p))).collect();
        let mut ends: Vec<(VertexId, u64, Point3, Curve, f64, EdgeEnd)> = Vec::new();
        for e in &self.edges {
            let [v0, v1] = e.ends;
            let both = [
                (v0, e.interval.min(), EdgeEnd::Start),
                (v1, e.interval.max(), EdgeEnd::End),
            ];
            for (v, t, end) in both {
                if let Some(&(entity, p)) = at.get(&v) {
                    ends.push((v, entity, p, e.curve.clone(), t, end));
                }
            }
        }
        // The widest gap past the zone at each vertex, with the end that has it.
        let mut worst: BTreeMap<VertexId, (u64, f64, EdgeEnd)> = BTreeMap::new();
        for (v, entity, p, curve, t, end) in ends {
            let g = Self::gap(zone, entity, GapKind::VertexToEdge, |_| {
                vertex_curve_gap(p, &curve, t)
            })?;
            if let Some(g) = g
                && worst.get(&v).is_none_or(|&(_, w, _)| g > w)
            {
                worst.insert(v, (entity, g, end));
            }
        }
        for (v, (entity, g, end)) in worst {
            let rec = self.record(
                entity,
                GapKind::VertexToEdge,
                g,
                allowance,
                zone,
                Claim::EndsAtVertex(end),
            );
            if let Some(vx) = self.draft.vertex_mut(v) {
                vx.accuracy = rec;
            }
        }
        Ok(())
    }

    /// The shells of the body's regions, one pair per plan shell.
    fn shells(&mut self) -> Result<Vec<ShellPair>> {
        let mut out = Vec::with_capacity(self.shells.len());
        match self.kind {
            SolidOrSheet::Solid => {
                let outside = self.draft.add_shell(ShellRecord::new(RegionId::OUTSIDE))?;
                let solid = self.draft.add_region(true)?;
                for plan in &self.shells {
                    out.push(if plan.role == ShellRole::Void {
                        let void = self.draft.add_region(false)?;
                        let v = self.draft.add_shell(ShellRecord::new(void))?;
                        let lining = self.draft.add_shell(ShellRecord::new(solid))?;
                        ShellPair {
                            out: v,
                            inside: lining,
                            signed: Some(v),
                        }
                    } else {
                        let m = self.draft.add_shell(ShellRecord::new(solid))?;
                        ShellPair {
                            out: outside,
                            inside: m,
                            signed: Some(m),
                        }
                    });
                }
            }
            SolidOrSheet::Sheet => {
                for _ in &self.shells {
                    let s = self.draft.add_shell(ShellRecord::new(RegionId::OUTSIDE))?;
                    out.push(ShellPair {
                        out: s,
                        inside: s,
                        signed: None,
                    });
                }
            }
        }
        Ok(out)
    }

    /// The loop records of `loops` (about the face's normal) about the surface's natural
    /// normal, adding a collapsed edge at each joint at a pole (and where the writer finds
    /// one the distance test missed).
    ///
    /// A use with no exact pcurve (a B-spline edge or face, or an analytic pair with no
    /// closed form) is fitted by the step-5 fitter ([`Draft::fitted_loops`]) to D10's aim;
    /// the edges it fitted are returned. A face whose uses are all exact does no fitting
    /// work: the exact writer runs first, and the fitter only where it refuses with
    /// `NeedsFit`.
    fn records(
        draft: &mut Draft,
        doc: Document,
        ends: &BTreeMap<EdgeId, [VertexId; 2]>,
        face: &mut FaceIn,
        near: &[OnSurface],
        fit: &mut Fit<'_>,
    ) -> Result<Written> {
        // A collapsed edge at every joint at a pole: the pole's segment in uv is where the
        // loop meets the pole's line, a whole turn when the uses either side leave it at
        // the same `u` (a face bounded by its seam alone), which no gap would show.
        for lp in 0..face.loops.len() {
            while let Some((at, v)) = Self::pole_joint(draft, doc, ends, face, lp) {
                let c = draft.add_edge(EdgeGeom::new(EdgeShape::Collapsed, [v, v]))?;
                if let Some(l) = face.loops.get_mut(lp) {
                    l.insert(at, (c, Sense::Forward));
                }
            }
        }
        let mut fitting = false;
        loop {
            let about: Vec<Vec<(EdgeId, Sense)>> = if face.natural {
                face.loops.clone()
            } else {
                face.loops.iter().map(|l| reversed(l)).collect()
            };
            let written = if fitting {
                let given = Self::givens(draft, doc, &face.surface, &about, fit);
                draft.fitted_loops_proved(
                    &face.surface,
                    &about,
                    &given,
                    near,
                    &doc,
                    fit.budget,
                    fit.stop,
                )
            } else {
                draft.exact_loops_proved(&face.surface, &about, near, &doc)
            };
            match written {
                Ok(r) => return Ok(r),
                Err(PcurveWriteError::NeedsFit { .. }) if !fitting => fitting = true,
                Err(PcurveWriteError::PoleNeedsEdge { lp, at }) => {
                    // The vertex between use `at - 1` and use `at` of the loop as written,
                    // which is the same joint of the file's loop.
                    let (lp_in, at_in) = if face.natural {
                        (lp, at)
                    } else {
                        let n = face.loops.get(lp).map_or(0, Vec::len);
                        (lp, (n - at) % n.max(1))
                    };
                    let uses = face.loops.get(lp_in).ok_or(BuildError::Pcurve {
                        face: face.entity,
                        cause: PcurveWriteError::PoleNeedsEdge { lp, at },
                    })?;
                    let &(e, s) =
                        uses.get(at_in % uses.len().max(1))
                            .ok_or(BuildError::Pcurve {
                                face: face.entity,
                                cause: PcurveWriteError::PoleNeedsEdge { lp, at },
                            })?;
                    let v = ends
                        .get(&e)
                        .map(|v| if s == Sense::Forward { v[0] } else { v[1] })
                        .ok_or(BuildError::Pcurve {
                            face: face.entity,
                            cause: PcurveWriteError::PoleNeedsEdge { lp, at },
                        })?;
                    let c = draft.add_edge(EdgeGeom::new(EdgeShape::Collapsed, [v, v]))?;
                    if let Some(l) = face.loops.get_mut(lp_in) {
                        l.insert(at_in, (c, Sense::Forward));
                    }
                }
                Err(cause) => {
                    return Err(match cause {
                        PcurveWriteError::Winds { .. } => BuildError::Pending {
                            entity: face.entity,
                            waits: Waits::Seamless,
                        },
                        PcurveWriteError::NeedsFit { .. } => BuildError::Pending {
                            entity: face.entity,
                            waits: Waits::PcurveFit,
                        },
                        // A fit that fails waits for the fitter, as the pin's fit refusal
                        // does; a stop stays the caller's.
                        PcurveWriteError::Fit { cause, .. } if cause != FitCause::Stopped => {
                            BuildError::Pending {
                                entity: face.entity,
                                waits: Waits::PcurveFit,
                            }
                        }
                        cause => BuildError::Pcurve {
                            face: face.entity,
                            cause,
                        },
                    });
                }
            }
        }
    }

    /// What the fitter is handed for `about`'s uses with no exact pcurve: on a B-spline
    /// face, the uv line a use's curve lies along where one is certified within the zone
    /// (an iso line of a loft's or a skin's net, whose edge shares the surface's parameter);
    /// the rest are fitted, an edge off the face past the zone too, as the pin fits it (its
    /// gap, past what the pin takes, was refused by the gaps).
    fn givens(
        draft: &Draft,
        doc: Document,
        surface: &Surface,
        about: &[Vec<(EdgeId, Sense)>],
        fit: &mut Fit<'_>,
    ) -> Vec<Given> {
        let res = doc.resolution();
        let zone = res.zone().mm();
        let mut out: Vec<Given> = Vec::new();
        for &(e, sense) in about.iter().flatten() {
            let Some(view) = draft.edge(e) else { continue };
            let Some(EdgeShape::Curve { curve, interval }) = view.shape() else {
                continue;
            };
            if out.iter().any(|g| g.edge == e && g.sense == sense) {
                continue;
            }
            // Only what the writer would fit; its other refusals stay its own.
            match pcurve_of(curve, surface, *interval, res) {
                Err(
                    PcurveError::NoClosedForm { .. }
                    | PcurveError::Inexact { .. }
                    | PcurveError::NotOnSurface { .. },
                ) => {}
                _ => continue,
            }
            if let Surface::Nurbs(_) = surface
                && let Some(pcurve) = uv_line(surface, curve, *interval, sense, zone, fit)
            {
                out.push(Given {
                    edge: e,
                    sense,
                    pcurve,
                    interval: *interval,
                    bound: None,
                });
            }
        }
        if let Surface::Nurbs(n) = surface {
            let segments = pole_segments(draft, n, about, &out);
            out.extend(segments);
        }
        out
    }

    /// The first joint of loop `lp` (index of the use after it, and its vertex) at a pole of
    /// the face's surface with no collapsed edge on either side.
    fn pole_joint(
        draft: &Draft,
        doc: Document,
        ends: &BTreeMap<EdgeId, [VertexId; 2]>,
        face: &FaceIn,
        lp: usize,
    ) -> Option<(usize, VertexId)> {
        let poles: Vec<Point3> = match &face.surface {
            Surface::Sphere(s) => s.poles().iter().map(|p| p.point).collect(),
            Surface::Cone(c) => vec![c.pole().point],
            Surface::Torus(t) => t.pole().map(|p| p.point).into_iter().collect(),
            Surface::Nurbs(n) => net_poles(n, doc.resolution().zone().mm()),
            _ => return None,
        };
        let uses = face.loops.get(lp)?;
        let collapsed = |e: EdgeId| !ends.contains_key(&e);
        let zone = doc.resolution().zone().mm();
        let n = uses.len();
        (0..n).find_map(|at| {
            let &(e, s) = uses.get(at)?;
            let &(before, _) = uses.get((at + n - 1) % n)?;
            if collapsed(e) || collapsed(before) {
                return None;
            }
            let [a, z] = *ends.get(&e)?;
            let v = if s == Sense::Forward { a } else { z };
            let vx = draft.vertex(v)?;
            let reach = zone + vx.accuracy().map_or(0.0, |r| r.acc.length().mm());
            poles
                .iter()
                .any(|&p| (vx.point() - p).length() <= reach)
                .then_some((at, v))
        })
    }

    /// Writes every face, turning one whose loops prove it inside out.
    fn write_faces(&mut self, shells: &[ShellPair], mut fit: Fit<'_>) -> Result<()> {
        let ends: BTreeMap<EdgeId, [VertexId; 2]> =
            self.edges.iter().map(|e| (e.id, e.ends)).collect();
        let entity: BTreeMap<EdgeId, u64> = self.edges.iter().map(|e| (e.id, e.entity)).collect();
        let allowance = self.allowance();
        for (fi, f) in self.faces.iter_mut().enumerate() {
            let pair = shells
                .get(f.shell)
                .ok_or(BuildError::NotOrientable { shell: 0 })?;
            let sides = [pair.out, pair.inside];
            let near = self.near.get(&fi).map_or(&[][..], Vec::as_slice);
            let Written {
                mut records,
                mut fitted,
                mut proofs,
            } = Self::records(&mut self.draft, *self.doc, &ends, f, near, &mut fit)?;
            if f.bounded
                && FaceRecord::new(f.surface.clone(), sides, records.clone()).is_bounded_region()
                    == Some(false)
            {
                f.natural = !f.natural;
                Written {
                    records,
                    fitted,
                    proofs,
                } = Self::records(&mut self.draft, *self.doc, &ends, f, near, &mut fit)?;
                self.notes.push(Note::TurnedFace { face: f.entity });
            }
            self.proofs.append(&mut proofs);
            for u in fitted {
                let edge = entity.get(&u.edge).copied().unwrap_or(0);
                self.notes.push(Note::Fitted {
                    face: f.entity,
                    edge,
                    bound: u.bound,
                    proved: u.proved,
                });
                // The step report's raise is past the file's allowance (as for the gaps);
                // the fitter's own (past D10's sum) is finer than that.
                if u.bound > allowance {
                    self.raised.push(Raise {
                        entity: edge,
                        gap: GapKind::PcurveToEdge,
                        before: allowance,
                        after: u.bound,
                    });
                }
            }
            let mut outer = f.marked.then_some(0);
            if !f.marked && records.len() > 1 {
                // No bound is marked outer: on a plane the outer loop is the one that alone
                // bounds a region.
                let found = records.iter().position(|r| {
                    FaceRecord::new(f.surface.clone(), sides, vec![r.clone()]).is_bounded_region()
                        == Some(true)
                });
                if let Some(o) = found.filter(|&o| o > 0) {
                    let first = records.remove(o);
                    records.insert(0, first);
                }
                outer = found.map(|_| 0);
            }
            // Loops that touch at one vertex are one loop through it (the pin's
            // `touching::join`).
            if touching::join_touching(&f.surface, sides, &ends, outer, &mut records) {
                self.notes.push(Note::LoopsJoined { face: f.entity });
            }
            f.id = Some(
                self.draft
                    .add_face(FaceRecord::new(f.surface.clone(), sides, records))?,
            );
        }
        Ok(())
    }

    /// Parity per shell, then each face's sides.
    fn orient(&mut self, shells: &[ShellPair]) -> Result<()> {
        // Each edge's uses: (face, forward about the face's normal).
        let mut uses: BTreeMap<EdgeId, Vec<(usize, bool)>> = BTreeMap::new();
        for (fi, f) in self.faces.iter().enumerate() {
            for &(e, s) in f.loops.iter().flatten() {
                uses.entry(e).or_default().push((fi, s == Sense::Forward));
            }
        }
        // An edge read with copies (an edge of more than two uses, [`add_edge`]) has two uses
        // for each copy; any other edge has two.
        let allowed = |e: &EdgeIn| 2 * (1 + self.copies.iter().filter(|c| c.1 == e.entity).count());
        if let Some(e) = self.edges.iter().find(|e| {
            uses.get(&e.id)
                .is_some_and(|u| u.len() > 2 && u.len() != allowed(e))
        }) {
            return Err(BuildError::Pending {
                entity: e.entity,
                waits: Waits::NonManifold,
            });
        }
        let shell_of: Vec<usize> = self.faces.iter().map(|f| f.shell).collect();
        let mut next: BTreeMap<usize, Vec<(usize, bool)>> = BTreeMap::new();
        // The pairs at an edge of more uses are not known from the edges: each wedge of
        // material keeps the senses the file gives it.
        for u in uses.values() {
            if let [(f, a), (g, b)] = u[..]
                && f != g
                && shell_of.get(f) == shell_of.get(g)
            {
                // Consistent when the two uses run opposite ways; otherwise one face turns.
                let turn = a == b;
                next.entry(f).or_default().push((g, turn));
                next.entry(g).or_default().push((f, turn));
            }
        }
        let mut turned: BTreeMap<usize, bool> = BTreeMap::new();
        for (start, &k) in shell_of.iter().enumerate() {
            if turned.contains_key(&start) {
                continue;
            }
            turned.insert(start, false);
            let mut queue = std::collections::VecDeque::from([start]);
            while let Some(f) = queue.pop_front() {
                let Some(&tf) = turned.get(&f) else { continue };
                for &(g, turn) in next.get(&f).into_iter().flatten() {
                    let want = tf != turn;
                    match turned.get(&g) {
                        None => {
                            turned.insert(g, want);
                            queue.push_back(g);
                        }
                        Some(&t) if t != want => {
                            return Err(BuildError::NotOrientable {
                                shell: self.shell_entity(k),
                            });
                        }
                        Some(_) => {}
                    }
                }
            }
        }
        for (fi, f) in self.faces.iter().enumerate() {
            let (Some(plan), Some(pair)) = (self.shells.get(f.shell), shells.get(f.shell)) else {
                continue;
            };
            let Some(&flip) = turned.get(&fi) else {
                continue;
            };
            let out_front = (f.natural != flip) != plan.reversed;
            let sides = if out_front {
                [pair.out, pair.inside]
            } else {
                [pair.inside, pair.out]
            };
            if let Some(r) = f.id.and_then(|id| self.draft.face_mut(id)) {
                r.sides = sides;
            }
        }
        Ok(())
    }

    /// The file entity of the plan's `k`th shell.
    fn shell_entity(&self, k: usize) -> u64 {
        self.shells.get(k).map_or(0, |s| s.entity)
    }

    /// Finishes the draft and turns each solid shell whose volume sign is negative.
    /// Puts the fins of each joined edge (an edge and its copy, [`add_edge`]) in radial order
    /// by its wedges: the two fins of each `EDGE_CURVE` bound one wedge of material, the
    /// first of them the one whose side after it (front for a forward use) is the solid's.
    /// This is the order whatever the faces' bends, where faces tangent along the edge leave
    /// the radial rule undecided.
    ///
    /// # Errors
    ///
    /// [`BuildError::Pending`] ([`Waits::NonManifold`]) where an edge of four uses does not
    /// have two for each `EDGE_CURVE`, one opening its wedge and one closing it.
    fn wedges(&mut self, shells: &[ShellPair]) -> Result<()> {
        for &(copy, first) in &self.copies {
            let refuse = BuildError::Pending {
                entity: first,
                waits: Waits::NonManifold,
            };
            let mut pieces = self.edges.iter().filter(|e| e.file && e.entity == first);
            let (Some(edge), None) = (pieces.next(), pieces.next()) else {
                return Err(refuse);
            };
            let eid = edge.id;
            let Some(fins) = self.draft.adjacency_mut(eid).map(|a| a.fins.clone()) else {
                return Err(refuse);
            };
            if fins.len() <= 2 {
                // An edge written twice, each copy used once: one edge of two uses.
                continue;
            }
            // Each fin: whether it is a use of the copy, and whether it opens a wedge.
            let mut sorted: [Vec<Fin>; 4] = Default::default();
            for fin in fins {
                let Some((fi, f)) = self
                    .faces
                    .iter()
                    .enumerate()
                    .find(|(_, f)| f.id == Some(fin.face))
                else {
                    return Err(refuse);
                };
                let about_face = if f.natural {
                    fin.sense
                } else {
                    fin.sense.reversed()
                };
                let of_copy = self
                    .copy_uses
                    .iter()
                    .any(|&(k, g, s)| k == copy && g == fi && s == about_face);
                let after = match fin.sense {
                    Sense::Forward => FaceSide::Front,
                    Sense::Reversed => FaceSide::Back,
                };
                let Some(side) = self.draft.face(fin.face).map(|g| g.record().side(after)) else {
                    return Err(refuse);
                };
                let opens = shells.get(f.shell).is_some_and(|pair| side == pair.inside);
                if let Some(slot) = sorted.get_mut(usize::from(of_copy) * 2 + usize::from(!opens)) {
                    slot.push(fin);
                }
            }
            if sorted.iter().any(|s| s.len() != 1) {
                return Err(refuse);
            }
            let order: Vec<Fin> = sorted.into_iter().flatten().collect();
            if let Some(adj) = self.draft.adjacency_mut(eid) {
                adj.fins = order;
            }
        }
        Ok(())
    }

    fn finish_draft(
        &mut self,
        shells: &[ShellPair],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Brep> {
        let draft = core::mem::take(&mut self.draft);
        // The file's shells may be inside out: the volume signs below decide, and the
        // second finish checks the result.
        let (body, _) = draft
            .finish_unoriented(self.doc)
            .map_err(|u| BuildError::Unfinished(u.cause))?;
        let mut turn = Vec::new();
        for (k, pair) in shells.iter().enumerate() {
            let Some(shell) = pair.signed else { continue };
            let entity = self.shell_entity(k);
            match volume_sign(&body, shell, &mut Scratch::new(), budget, stop) {
                Ok(Sign::Positive) => {}
                Ok(Sign::Negative) => turn.push(k),
                Ok(Sign::Zero) => return Err(BuildError::Flat { shell: entity }),
                Err(cause) => {
                    return Err(BuildError::Mass {
                        shell: entity,
                        cause,
                    });
                }
            }
        }
        if turn.is_empty() {
            return Ok(body);
        }
        let mut draft = body.into_draft();
        for &k in &turn {
            for f in self.faces.iter().filter(|f| f.shell == k) {
                if let Some(r) = f.id.and_then(|id| draft.face_mut(id)) {
                    r.sides = [r.side(FaceSide::Back), r.side(FaceSide::Front)];
                }
            }
            let shell = self.shell_entity(k);
            self.notes.push(Note::TurnedShell { shell });
        }
        // A joined edge's wedges were ordered by the sides as read ([`Self::wedges`]): with
        // its shell turned, the order runs the other way.
        let turned: Vec<FaceId> = self
            .faces
            .iter()
            .filter(|f| turn.contains(&f.shell))
            .filter_map(|f| f.id)
            .collect();
        for &(_, first) in &self.copies {
            for e in self.edges.iter().filter(|e| e.file && e.entity == first) {
                if let Some(adj) = draft.adjacency_mut(e.id)
                    && adj.fins.iter().any(|f| turned.contains(&f.face))
                {
                    adj.fins.reverse();
                }
            }
        }
        let (body, _) = draft
            .finish(self.doc)
            .map_err(|u| BuildError::Unfinished(u.cause))?;
        Ok(body)
    }
}

/// The points a NURBS surface's net collapses to on its sides, within `reach` (mm): a side
/// is the control line at a clamped end of the knots (the surface's boundary there), and it
/// is a pole when every one of its control points lies within `reach` of its first. A side
/// is taken only where the surface narrows to it: some control line parallel to it spans
/// more than `10 reach`, so a sliver is thin, not collapsed (the pin's `poles_within`, which
/// also snaps a side within its tolerance to one point; Owed: the read takes a near-pole
/// side as found, its vertex within the reach).
fn net_poles(n: &NurbsSurface<3>, reach: f64) -> Vec<Point3> {
    let net = n.points();
    let (rows, cols) = (net.nrows(), net.ncols());
    let pt = |i: usize, j: usize| net.get(i, j).map(|&[x, y, z]| Point3::new(x, y, z));
    // The control line `i` across direction `d` (`0`: row `i`, along v; `1`: column `i`).
    let line = |d: usize, i: usize| -> Vec<Point3> {
        if d == 0 {
            (0..cols).filter_map(|j| pt(i, j)).collect()
        } else {
            (0..rows).filter_map(|r| pt(r, i)).collect()
        }
    };
    let spread = |l: &[Point3]| -> f64 {
        l.first().map_or(0.0, |&a| {
            l.iter().map(|&p| (p - a).length()).fold(0.0, f64::max)
        })
    };
    let mut out = Vec::new();
    for (d, axis, count) in [(0, ParamAxis::U, rows), (1, ParamAxis::V, cols)] {
        if count < 2 || !n.knot_vector(axis).is_clamped() {
            continue;
        }
        let wide = (0..count).any(|i| spread(&line(d, i)) > 10.0 * reach);
        if !wide {
            continue;
        }
        for i in [0, count - 1] {
            let side = line(d, i);
            if spread(&side) <= reach
                && let Some(&p) = side.first()
            {
                out.push(p);
            }
        }
    }
    out
}

/// A pcurve for each collapsed use of `about` on a NURBS face whose neighbours' given
/// pcurves meet it at one side of the domain: the segment along that side from where the
/// use before ends to where the use after starts, over `[0, 1]`. A pole of a net has no
/// period to place it by (a sphere's or a cone's has), so the writer, given none, would
/// leave the loop open across the side.
fn pole_segments(
    draft: &Draft,
    n: &NurbsSurface<3>,
    about: &[Vec<(EdgeId, Sense)>],
    given: &[Given],
) -> Vec<Given> {
    let dom = n.domain();
    let sides = [
        [dom.x_interval().min(), dom.x_interval().max()],
        [dom.y_interval().min(), dom.y_interval().max()],
    ];
    let find = |e: EdgeId, s: Sense| given.iter().find(|g| g.edge == e && g.sense == s);
    // Where a given use starts (`at_end` false) or ends, in the use's direction.
    let tip = |g: &Given, at_end: bool| {
        let (lo, hi) = (
            g.pcurve.point(g.interval.min()),
            g.pcurve.point(g.interval.max()),
        );
        if (g.sense == Sense::Forward) == at_end {
            hi
        } else {
            lo
        }
    };
    let Some(unit) = Extent1d::new(0.0, 1.0) else {
        return Vec::new();
    };
    let mut out: Vec<Given> = Vec::new();
    for uses in about {
        let k = uses.len();
        for (at, &(e, sense)) in uses.iter().enumerate() {
            let collapsed = draft
                .edge(e)
                .is_some_and(|v| matches!(v.shape(), Some(EdgeShape::Collapsed)));
            if !collapsed || out.iter().any(|g| g.edge == e && g.sense == sense) {
                continue;
            }
            let (Some(&(pe, ps)), Some(&(ne, ns))) =
                (uses.get((at + k - 1) % k), uses.get((at + 1) % k))
            else {
                continue;
            };
            let (Some(before), Some(after)) = (find(pe, ps), find(ne, ns)) else {
                continue;
            };
            let (a, b) = (tip(before, true), tip(after, false));
            let on_side = sides.iter().enumerate().any(|(d, ends)| {
                let (ca, cb) = if d == 0 { (a.x, b.x) } else { (a.y, b.y) };
                ends.iter().any(|&end| ca == end && cb == end)
            });
            if !on_side {
                continue;
            }
            let Ok(line) = Line2::new(a, b - a) else {
                continue;
            };
            out.push(Given {
                edge: e,
                sense,
                pcurve: Curve2::Line(line),
                interval: unit,
                bound: None,
            });
        }
    }
    out
}

/// The uv line `curve` over `over` lies along on `surface`, certified within `zone` by
/// [`pcurve_edge_gap`], or `None`: the line through the feet of the curve's ends, affine in
/// the curve's parameter. An end on a side of a closed direction (where the opposite side
/// meets it within the zone) is tried on both sides; a line along such a side, used by a
/// seam, keeps the side the use's direction runs along in the natural, counter-clockwise
/// sense (up the `u` end, down the `u` start; along the `v` start, back along the `v` end).
/// The feet and three screening points cost a few evaluations; only lines that pass the
/// screen are certified.
fn uv_line(
    surface: &Surface,
    curve: &Curve,
    over: Extent1d,
    sense: Sense,
    zone: f64,
    fit: &mut Fit<'_>,
) -> Option<Curve2> {
    let (t0, t1) = (over.min(), over.max());
    let mut foot = |t: f64| {
        surface
            .invert(curve.point(t), None, None, fit.budget, fit.stop)
            .ok()
            .map(|i| i.into_foot().at)
    };
    let (a, b) = (foot(t0)?, foot(t1)?);
    let domain = surface.domain();
    // A period's sides are its base copy's ends, as a bounded direction's are its own.
    let bounded = |d: ParamDomain| match d {
        ParamDomain::Bounded(x) => Some(x),
        ParamDomain::Periodic { period, base, .. } => Extent1d::new(base, base + period),
        _ => None,
    };
    let (du, dv) = (bounded(domain.u), bounded(domain.v));
    // The sides an end may stand on in each direction: its own coordinate, and each side
    // of a bounded direction the surface meets the end's point on within the zone.
    let sides = |p: Point2| -> Vec<Point2> {
        let at = surface.point(p);
        let near = |q: Point2| (surface.point(q) - at).length() <= zone;
        let mut us = vec![p.x];
        if let Some(x) = du {
            us.extend(
                [x.min(), x.max()]
                    .into_iter()
                    .filter(|&u| near(Point2::new(u, p.y))),
            );
        }
        let mut vs = vec![p.y];
        if let Some(x) = dv {
            vs.extend(
                [x.min(), x.max()]
                    .into_iter()
                    .filter(|&v| near(Point2::new(p.x, v))),
            );
        }
        us.iter()
            .flat_map(|&u| vs.iter().map(move |&v| Point2::new(u, v)))
            .collect()
    };
    let screen = |pc: &Curve2| {
        [0.25, 0.5, 0.75].iter().all(|&s| {
            let t = t0 + (t1 - t0) * s;
            (surface.point(pc.point(t)) - curve.point(t)).length() <= zone
        })
    };
    let mut lines: Vec<(Curve2, Vec2)> = Vec::new();
    for pa in sides(a) {
        for pb in sides(b) {
            let d = (pb - pa) / (t1 - t0);
            let Ok(line) = Line2::new(pa - d * t0, d) else {
                continue;
            };
            let pc = Curve2::Line(line);
            // An end already on a side is listed twice: the same line once.
            let again = lines.iter().any(|(q, e)| *e == d && q.point(t0) == pa);
            if !again && screen(&pc) {
                lines.push((pc, d));
            }
        }
    }
    if lines.len() > 1 {
        // A seam's side: the use runs up the `u` end and along the `v` start.
        let along = |pc: &Curve2, d: Vec2| {
            let p = pc.point(t0);
            let d = if sense == Sense::Forward { d } else { -d };
            let u_ok = du.is_none_or(|x| {
                if d.x == 0.0 && p.x == x.max() {
                    d.y > 0.0
                } else if d.x == 0.0 && p.x == x.min() {
                    d.y < 0.0
                } else {
                    true
                }
            });
            let v_ok = dv.is_none_or(|x| {
                if d.y == 0.0 && p.y == x.min() {
                    d.x > 0.0
                } else if d.y == 0.0 && p.y == x.max() {
                    d.x < 0.0
                } else {
                    true
                }
            });
            u_ok && v_ok
        };
        let kept: Vec<_> = lines
            .iter()
            .filter(|(pc, d)| along(pc, *d))
            .cloned()
            .collect();
        if !kept.is_empty() {
            lines = kept;
        }
    }
    lines.into_iter().map(|(pc, _)| pc).find(|pc| {
        pcurve_edge_gap(
            surface,
            pc,
            curve,
            &over,
            Aim::Against(zone),
            fit.budget,
            fit.stop,
        )
        .is_ok_and(|g| g.exceeds(zone) == Some(false))
    })
}

/// The most pieces the length of a piece of a closed curve beside its closing point is
/// halved into to settle whether it is the few µm there (the pin's `SEAM_PIECE_PIECES`).
const SEAM_PIECE_PIECES: usize = 64;

/// The closed curve `n` started at `t`: its piece from `t` to its end, then its piece from its
/// start to `t`, joined at its closing point (whose ends are `gap` apart at most, and meet at
/// their middle). The same points, by the clamped form's split and join; `None` where either
/// refuses.
fn restarted(n: &NurbsCurve<3>, t: f64, gap: f64) -> Option<NurbsCurve<3>> {
    let (a, b) = n.clamped().ok()?.split(t).ok()?;
    b.joined(&a, gap).ok()
}

/// A body [`Assembler::finish`]ed face by face (with `join`), sewn by [`sew_within`] at `join`:
/// vertices and edges of different faces within it are one, each join certified, and a solid's
/// result is oriented by the certified volume sign (74 §68). The sewn body's faces are the
/// sheets' faces, kept under their keys or derived from them; each source edge and vertex is
/// listed with every entity of the sewn body that stands for one of its copies ([`through`]).
///
/// # Errors
///
/// [`BuildError::Stitch`] where the stitch refuses, or cannot close a solid.
pub fn sew(
    exploded: &Brep,
    mut parts: Assembled,
    kind: SolidOrSheet,
    join: f64,
    cx: &mut Cx<'_>,
) -> Result<(Brep, Assembled, StitchReport)> {
    let want = match kind {
        SolidOrSheet::Solid => Want::Solid,
        SolidOrSheet::Sheet => Want::Sheets,
    };
    let sewn = sew_within(exploded, Length::from_mm(join), want, cx).map_err(BuildError::Stitch)?;
    // The sewn body's faces are the sheets' faces: kept under their ids or derived from them.
    let sheet_face: BTreeMap<FaceId, u64> = parts.faces.iter().map(|&(e, f)| (f, e)).collect();
    parts.faces = sewn
        .done
        .body
        .faces()
        .filter_map(|f| {
            let id = f.id();
            let from = sewn.done.changes.faces.origins(id).map_or(Some(id), |o| {
                o.iter().find_map(|o| match o {
                    Origin::Operand(_, Entity::Face(f)) => Some(*f),
                    _ => None,
                })
            })?;
            sheet_face.get(&from).map(|&e| (e, id))
        })
        .collect();
    // Each face made its own edges and vertices (a source entity once per face that uses it),
    // which the stitch joined, cut and kept: each is followed to the result's.
    parts.edges = through(
        &sewn.done.changes.edges,
        sewn.done.body.edges().map(scx_brep::Edge::id),
        &parts.edges,
    );
    parts.vertices = through(
        &sewn.done.changes.vertices,
        sewn.done.body.vertices().map(scx_brep::Vertex::id),
        &parts.vertices,
    );
    Ok((sewn.done.body, parts, sewn.report))
}

/// Each source entity of `sheet` (its entity and the sheets' copy of it) with the entities of
/// the sewn body that stand for that copy, in `sheet`'s order: the copy itself where the
/// stitch kept it, the survivor that took it in where the stitch merged it, and every piece
/// of it where the stitch cut it (a piece and its derived ones name the copy as their
/// origin). A source entity that two sheets wrote has two copies, so it is listed for each
/// result entity either copy ended in; one the stitch identified with another source entity's
/// is listed under the survivor as well, so the source's entity is found from the result's
/// and the result's from the file's. The stitch's lineage names the survivors in four ways,
/// all read: origins of a new entity, entities a survivor merged, entities found lying on
/// one (`coincident`), and a kept entity's own id.
fn through<I: Tracked>(
    changes: &EntityChanges<I>,
    result: impl Iterator<Item = I>,
    sheet: &[(u64, I)],
) -> Vec<(u64, I)> {
    let from = |o: &Origin| -> Option<I> {
        match *o {
            Origin::Operand(_, e) => I::of(e),
            o => o.part_of().and_then(I::of),
        }
    };
    // Where each sheet entity ended up.
    let mut into: BTreeMap<I, Vec<I>> = BTreeMap::new();
    for r in result {
        let mut sources: Vec<I> = Vec::new();
        match changes.origins(r) {
            Some(o) => sources.extend(o.iter().filter_map(from)),
            None => sources.push(r),
        }
        if let Some(m) = changes.merged.iter().find(|m| m.survivor == r) {
            sources.extend(m.absorbed.iter().copied());
            sources.extend(m.taken.iter().filter_map(from));
        }
        // Entities the stitch found lying on this one and let it stand for.
        sources.extend(
            changes
                .coincident
                .iter()
                .filter(|c| c.onto == r)
                .map(|c| c.entity),
        );
        for s in sources {
            let to = into.entry(s).or_default();
            if !to.contains(&r) {
                to.push(r);
            }
        }
    }
    sheet
        .iter()
        .flat_map(|&(entity, s)| {
            into.get(&s)
                .into_iter()
                .flatten()
                .map(move |&r| (entity, r))
        })
        .collect()
}
