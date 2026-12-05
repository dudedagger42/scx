// Written for solidcorex. Apache-2.0.
//! Running a blend for the suite: the context, picking edges and faces by points, the smooth
//! run of a picked edge ([`chain`]; scx does not propagate an ask along tangent edges), the
//! asks of each [`Kind`], and [`run`], which turns a call into an [`Outcome`] with the
//! measures the judges read.

use std::collections::BTreeSet;
use std::sync::Arc;

use scx_blend::{BlendAsk, BlendOptions, Blended, Chamfer, EdgeLaw, InsertError, PlanError, Size};
use scx_bodyq::pick_at;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Entity, EntityKind, FaceId, VertexId};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{Fullness, LawRound, Measure, Section, SmoothOrder};

/// The work budget of every suite call, in scx's deterministic units (`Report::work`): the
/// one scx's own blend tests give (`Settings::new().with_budget(1_000_000_000)`).
pub const BUDGET: u64 = 1_000_000_000;

/// How near a pick must be to the entity it names, mm.
pub const PICK: f64 = 1e-6;

/// `x` mm.
pub fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The point `q`.
pub fn p3(q: [f64; 3]) -> Point3 {
    Point3::new(q[0], q[1], q[2])
}

/// The suite's document: the default resolution, as every scx blend test uses.
pub fn doc() -> Document {
    Document::default()
}

/// `f` with a fresh context over [`doc`] and a budget of `budget` units.
pub fn with_cx_budget<T>(budget: u64, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = doc();
    let settings = Settings::new().with_budget(budget);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// `f` with a fresh context over [`doc`] and the [`BUDGET`].
pub fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    with_cx_budget(BUDGET, f)
}

/// The entities of `want` within [`PICK`] of `q`, nearest first, by `scx_bodyq::pick_at`.
fn picked(body: &Brep, q: [f64; 3], want: EntityKind) -> Result<Vec<(Entity, f64)>, String> {
    let found = pick_at(
        body,
        &[p3(q)],
        want,
        mm(PICK),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map_err(|e| format!("pick at {q:?}: {e:?}"))?;
    Ok(found
        .into_iter()
        .flatten()
        .map(|p| (p.entity, p.distance))
        .collect())
}

/// The one edge of `body` that passes within [`PICK`] of `q` (anywhere along it, not only
/// at its middle).
///
/// # Errors
///
/// No edge there, or more than one (`q` at a vertex).
pub fn try_edge_at(body: &Brep, q: [f64; 3]) -> Result<EdgeId, String> {
    let found = picked(body, q, EntityKind::Edge)?;
    match found.as_slice() {
        [(Entity::Edge(e), _)] => Ok(*e),
        [] => Err(format!("no edge at {q:?}")),
        more => Err(format!(
            "{} edges at {q:?}: pick off the vertex",
            more.len()
        )),
    }
}

/// [`try_edge_at`], for a pick the case is sure of.
///
/// # Panics
///
/// As [`try_edge_at`] errs.
pub fn edge_at(body: &Brep, q: [f64; 3]) -> EdgeId {
    try_edge_at(body, q).unwrap()
}

/// The one face of `body` holding `q` (within [`PICK`]).
///
/// # Errors
///
/// No face there, or more than one (`q` on an edge).
pub fn try_face_at(body: &Brep, q: [f64; 3]) -> Result<FaceId, String> {
    let found = picked(body, q, EntityKind::Face)?;
    match found.as_slice() {
        [(Entity::Face(f), _)] => Ok(*f),
        [] => Err(format!("no face at {q:?}")),
        more => Err(format!("{} faces at {q:?}: pick off the edge", more.len())),
    }
}

/// [`try_face_at`], for a pick the case is sure of.
///
/// # Panics
///
/// As [`try_face_at`] errs.
pub fn face_at(body: &Brep, q: [f64; 3]) -> FaceId {
    try_face_at(body, q).unwrap()
}

fn unit(v: Vec3) -> Vec3 {
    v / v.length()
}

/// The unit tangent of `edge` leaving `vertex`, by a short chord from that end (a pick's
/// test needs degrees, not ulps); `None` for a collapsed edge.
fn leaving(body: &Brep, edge: EdgeId, vertex: VertexId) -> Option<Vec3> {
    let e = body.edge(edge)?;
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return None;
    };
    let (lo, hi) = (interval.min(), interval.max());
    let h = 1e-7 * (hi - lo);
    let at_start = e.ends()[0] == vertex;
    let (a, b) = if at_start {
        (curve.point(lo), curve.point(lo + h))
    } else {
        (curve.point(hi), curve.point(hi - h))
    };
    Some(unit(b - a))
}

/// The edge after `edge` through `vertex` on a smooth run: the one other edge there leaving
/// within 2° of straight on, when it is the only edge there that does so.
fn next_smooth(body: &Brep, edge: EdgeId, vertex: VertexId) -> Option<EdgeId> {
    let t = leaving(body, edge, vertex)?;
    let cos2 = scx_num::fmath::cos(2f64.to_radians());
    let on: Vec<EdgeId> = body
        .vertex(vertex)?
        .edges()
        .map(scx_brep::Edge::id)
        .filter(|&e| e != edge)
        .filter(|&e| leaving(body, e, vertex).is_some_and(|u| u.dot(t) <= -cos2))
        .collect();
    match on.as_slice() {
        [one] => Some(*one),
        _ => None,
    }
}

/// `seed` and every edge it runs on into smoothly, both ways, in run order: at each end
/// vertex the run goes on when exactly one other edge there leaves within 2° of straight on
/// (a split edge's other piece; not a split line, not a box's next edge). A closed run stops
/// where it began.
pub fn chain(body: &Brep, seed: EdgeId) -> Vec<EdgeId> {
    let Some(e) = body.edge(seed) else {
        return vec![seed];
    };
    let [start, end] = e.ends();
    let mut run = vec![seed];
    let mut seen: BTreeSet<EdgeId> = BTreeSet::from([seed]);
    let walk = |from: VertexId, seen: &mut BTreeSet<EdgeId>| {
        let mut out = Vec::new();
        let (mut edge, mut v) = (seed, from);
        while let Some(next) = next_smooth(body, edge, v) {
            if !seen.insert(next) {
                break;
            }
            out.push(next);
            let Some(n) = body.edge(next) else { break };
            let [a, b] = n.ends();
            v = if a == v { b } else { a };
            edge = next;
        }
        out
    };
    let after = walk(end, &mut seen);
    let before = walk(start, &mut seen);
    let mut out: Vec<EdgeId> = before.into_iter().rev().collect();
    out.append(&mut run);
    out.extend(after);
    out
}

/// What is blended, by kind.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Kind {
    /// `Size::Radius` with `Section::Circle`.
    Round,
    /// `Chamfer::Equal` with `Section::Chord`.
    Chamfer,
    /// `Chamfer::Distances`: the size along each edge's face that lies in the direction
    /// `along` from the edge, `second` (a share of the size) along the other. scx takes one
    /// `along` face per ask, so the edges are asked in groups by that face.
    Chamfer2 {
        /// The second distance as a share of the size.
        second: f64,
        /// A direction from the edges into the face the first distance is on.
        along: [f64; 3],
    },
    /// `Size::Radius` with `Section::Smooth` of order G2 and the default fullness.
    G2,
    /// A linear radius law (cross-section round) from `from` to `to` times the size, from the
    /// run's first vertex: of the run's two ends, the least by (x, y, z), so the law does not
    /// turn with an edge's orientation or ids.
    Law {
        /// The share of the size at the run's first vertex.
        from: f64,
        /// The share at its last.
        to: f64,
    },
}

impl Kind {
    /// The name used in case ids and reports.
    pub fn name(self) -> &'static str {
        match self {
            Self::Round => "round",
            Self::Chamfer => "chamfer",
            Self::Chamfer2 { .. } => "chamfer2",
            Self::G2 => "g2",
            Self::Law { .. } => "law",
        }
    }
}

/// The face of `edge` that lies in the direction `dir` from its middle: of its faces, the
/// one nearest the point `1e-3` mm that way.
fn face_toward(body: &Brep, edge: EdgeId, dir: [f64; 3]) -> Result<FaceId, String> {
    let e = body.edge(edge).ok_or("edge gone")?;
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return Err("a collapsed edge".into());
    };
    let d = unit(Vec3::new(dir[0], dir[1], dir[2])) * 1e-3;
    let q = curve.point(interval.mid()) + d;
    let mine: Vec<FaceId> = e.fins().map(|f| f.face).collect();
    let near = pick_at(
        body,
        &[q],
        EntityKind::Face,
        mm(1e-2),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map_err(|x| format!("pick: {x:?}"))?;
    near.into_iter()
        .flatten()
        .find_map(|p| match p.entity {
            Entity::Face(f) if mine.contains(&f) => Some(f),
            _ => None,
        })
        .ok_or_else(|| format!("no face of edge {edge:?} along {dir:?}"))
}

/// The first vertex of the run `edges`: of its ends (vertices one edge of the run ends at),
/// the least by (x, y, z); a closed run's first edge's start.
fn run_start(body: &Brep, edges: &[EdgeId]) -> Result<VertexId, String> {
    let mut count: std::collections::BTreeMap<VertexId, usize> = std::collections::BTreeMap::new();
    for &e in edges {
        for v in body.edge(e).ok_or("edge gone")?.ends() {
            *count.entry(v).or_default() += 1;
        }
    }
    let key = |v: VertexId| body.vertex(v).map(scx_brep::Vertex::point);
    let ends = count
        .into_iter()
        .filter(|&(_, n)| n == 1)
        .filter_map(|(v, _)| key(v).map(|p| (v, p)))
        .min_by(|a, b| {
            a.1.x
                .total_cmp(&b.1.x)
                .then(a.1.y.total_cmp(&b.1.y))
                .then(a.1.z.total_cmp(&b.1.z))
        });
    match ends {
        Some((v, _)) => Ok(v),
        None => edges
            .first()
            .and_then(|&e| body.edge(e))
            .map(|e| e.ends()[0])
            .ok_or_else(|| "an empty run".into()),
    }
}

/// The ask of `kind` at `size` on the run `edges`.
///
/// # Errors
///
/// A run with no edge, or a law or two-distance chamfer scx does not take as asked.
pub fn ask_of(body: &Brep, edges: Vec<EdgeId>, kind: Kind, size: f64) -> Result<BlendAsk, String> {
    let first = *edges.first().ok_or("an ask with no edge")?;
    let (size, section) = match kind {
        Kind::Round => (Size::Radius(mm(size)), Section::Circle),
        Kind::Chamfer => (Size::Chamfer(Chamfer::Equal(mm(size))), Section::Chord),
        Kind::Chamfer2 { second, along } => (
            Size::Chamfer(Chamfer::Distances {
                first: mm(size),
                second: mm(size * second),
                along: face_toward(body, first, along)?,
            }),
            Section::Chord,
        ),
        Kind::G2 => (
            Size::Radius(mm(size)),
            Section::Smooth {
                order: SmoothOrder::G2,
                fullness: Fullness::default(),
            },
        ),
        Kind::Law { from, to } => {
            let v0 = run_start(body, &edges)?;
            let law = EdgeLaw::new(
                Measure::Radius,
                LawRound::CrossSection,
                &[mm(size * from), mm(size * to)],
                v0,
            )
            .map_err(|e| format!("law: {e:?}"))?;
            (Size::Law(Arc::new(law)), Section::Circle)
        }
    };
    Ok(BlendAsk {
        edges,
        size,
        section,
    })
}

/// One ask of `kind` at `size` on every picked edge and its smooth run ([`chain`]), each
/// edge once, in pick then run order. A law takes one run only. A two-distance chamfer is
/// one ask per face its first distance is on (scx takes one such face per ask), in order of
/// each group's first edge.
///
/// # Errors
///
/// A pick that names no edge or more than one, a law over picks on several runs, or as
/// [`ask_of`].
pub fn asks(
    body: &Brep,
    picks: &[[f64; 3]],
    kind: Kind,
    size: f64,
) -> Result<Vec<BlendAsk>, String> {
    let mut edges: Vec<EdgeId> = Vec::new();
    let mut runs = 0;
    for &q in picks {
        let e = try_edge_at(body, q)?;
        if edges.contains(&e) {
            continue;
        }
        runs += 1;
        for x in chain(body, e) {
            if !edges.contains(&x) {
                edges.push(x);
            }
        }
    }
    if runs > 1 && matches!(kind, Kind::Law { .. }) {
        return Err(format!("a law over {runs} runs"));
    }
    if let Kind::Chamfer2 { along, .. } = kind {
        let mut groups: Vec<(FaceId, Vec<EdgeId>)> = Vec::new();
        for e in edges {
            let f = face_toward(body, e, along)?;
            match groups.iter_mut().find(|g| g.0 == f) {
                Some(g) => g.1.push(e),
                None => groups.push((f, vec![e])),
            }
        }
        return groups
            .into_iter()
            .map(|(_, es)| ask_of(body, es, kind, size))
            .collect();
    }
    Ok(vec![ask_of(body, edges, kind, size)?])
}

/// `size` scaled by `k`, keeping its kind and faces; `None` for a law (its values are
/// scaled by building it again).
pub fn scaled(size: &Size, k: f64) -> Option<Size> {
    let s = |l: Length| mm(l.mm() * k);
    Some(match size {
        Size::Radius(l) => Size::Radius(s(*l)),
        Size::ChordWidth(l) => Size::ChordWidth(s(*l)),
        Size::Chamfer(Chamfer::Equal(l)) => Size::Chamfer(Chamfer::Equal(s(*l))),
        Size::Chamfer(Chamfer::Distances {
            first,
            second,
            along,
        }) => Size::Chamfer(Chamfer::Distances {
            first: s(*first),
            second: s(*second),
            along: *along,
        }),
        Size::Chamfer(Chamfer::DistanceAngle {
            distance,
            angle,
            along,
        }) => Size::Chamfer(Chamfer::DistanceAngle {
            distance: s(*distance),
            angle: *angle,
            along: *along,
        }),
        _ => return None,
    })
}

/// What a blend call came to.
#[derive(Clone, Debug)]
pub enum Outcome {
    /// Built.
    Built {
        /// The body.
        body: Brep,
        /// Its volume to `1e-12` relative; `NaN` when the measure refused it.
        volume: f64,
        /// Its faces.
        faces: usize,
        /// Its faces once healed ([`healed`]): the count no split of a support changes.
        /// `None` when the heal refused.
        healed_faces: Option<usize>,
        /// The blend faces made.
        made: usize,
        /// The setback corners filled.
        fills: usize,
        /// The work spent, in budget units (`Report::work`).
        work: u64,
        /// I1 on the body ([`super::judge::sound`]), run once.
        sound: Result<(), String>,
    },
    /// Refused, by scx's error.
    Refused {
        /// The error's kind.
        kind: ErrorKind,
        /// Its stable name.
        name: &'static str,
        /// scx's plan row, where the error has one.
        row: Option<&'static str>,
        /// The size that fits, mm, for the three sized refusals.
        fits: Option<f64>,
        /// The edge the sized refusal names.
        edge: Option<EdgeId>,
        /// `{err}`.
        text: String,
        /// The error itself (for the determinism check).
        error: Box<InsertError>,
    },
    /// The case could not be set up (a pick, a law, a body); no blend ran.
    SetUp(String),
}

impl Outcome {
    /// The body, when built.
    pub fn body(&self) -> Option<&Brep> {
        match self {
            Self::Built { body, .. } => Some(body),
            _ => None,
        }
    }

    /// One line for a report.
    pub fn line(&self) -> String {
        match self {
            Self::Built {
                volume,
                faces,
                healed_faces,
                ..
            } => format!("built, volume {volume}, {faces} faces ({healed_faces:?} healed)"),
            Self::Refused {
                kind,
                name,
                row,
                fits,
                text,
                ..
            } => format!(
                "{kind:?} {name} ({}){}: {text}",
                row.unwrap_or("-"),
                fits.map_or(String::new(), |f| format!(", fits {f}"))
            ),
            Self::SetUp(s) => format!("not set up: {s}"),
        }
    }
}

/// `body`'s volume to `1e-12` relative.
///
/// # Errors
///
/// The measure's refusal.
pub fn vol(body: &Brep) -> Result<f64, String> {
    volume(
        body,
        RelAccuracy::new(1e-12).map_err(|e| format!("{e:?}"))?,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map(|e| e.value)
    .map_err(|e| format!("volume: {e:?}"))
}

/// `body` healed: faces on one surface merged and edges on one curve joined until nothing
/// changes (`Draft::heal`, nothing protected). Coplanar pieces of a split face, and the
/// pieces of one cylinder, become one face again.
///
/// # Errors
///
/// The heal's or the finish's refusal.
pub fn healed(body: &Brep) -> Result<Brep, String> {
    let doc = doc();
    let mut d = body.edit();
    d.heal(&BTreeSet::new(), &doc)
        .map_err(|e| format!("heal: {e:?}"))?;
    d.finish(&doc)
        .map(|(b, _)| b)
        .map_err(|u| format!("finish after heal: {:?}", u.cause))
}

/// The size a sized refusal names, mm, and its edge.
pub fn fits_of(e: &InsertError) -> Option<(EdgeId, f64)> {
    match e {
        InsertError::TooLarge { edge, fits, .. }
        | InsertError::TooSmall { edge, fits }
        | InsertError::Plan(PlanError::IntoThePart { edge, fits, .. }) => Some((*edge, *fits)),
        _ => None,
    }
}

/// The raw call: `blend_with` under a fresh context and `budget`.
///
/// # Errors
///
/// scx's refusal.
pub fn blend_raw(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    budget: u64,
) -> Result<Blended, InsertError> {
    with_cx_budget(budget, |cx| scx_blend::blend_with(body, asks, opts, cx))
}

/// The outcome of a blend result.
pub fn outcome(r: Result<Blended, InsertError>) -> Outcome {
    match r {
        Ok(b) => {
            let body = b.done.body;
            let volume = vol(&body).unwrap_or(f64::NAN);
            let faces = body.faces().len();
            let healed_faces = healed(&body).ok().map(|h| h.faces().len());
            let sound = super::judge::sound(&body);
            Outcome::Built {
                volume,
                faces,
                healed_faces,
                made: b.made.len(),
                fills: b.fills.len(),
                work: b.done.report.work,
                sound,
                body,
            }
        }
        Err(e) => {
            let sized = fits_of(&e);
            Outcome::Refused {
                kind: e.kind(),
                name: e.name(),
                row: e.row(),
                fits: sized.map(|s| s.1),
                edge: sized.map(|s| s.0),
                text: e.to_string(),
                error: Box::new(e),
            }
        }
    }
}

/// `asks` blended on `body` with `opts` under the [`BUDGET`].
pub fn run(body: &Brep, asks: &[BlendAsk], opts: &BlendOptions) -> Outcome {
    outcome(blend_raw(body, asks, opts, BUDGET))
}

/// As [`run`] under `budget` units (the speed family's allowance).
pub fn run_budget(body: &Brep, asks: &[BlendAsk], opts: &BlendOptions, budget: u64) -> Outcome {
    outcome(blend_raw(body, asks, opts, budget))
}
