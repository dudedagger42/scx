// Written for solidcorex. Apache-2.0.
//! The closed-form run (OF4f): a ball of one radius rolled along a line between supports it
//! keeps a fixed wedge to (its round a cylinder), or about a circle's axis (its round a
//! torus coaxial with the spine), is a rigid motion of one section. Its centre is the round's
//! axis point (a cylinder's) or its centre circle's point (a torus's) at the spine's
//! parameter, and each rail is the spine's rigid copy through one foot: a line along the
//! spine, or a circle coaxial with it. Nothing is marched.
//!
//! 1. **Class.** The seed blend's [`Blend::exact`] is a cylinder along a line spine, or a
//!    torus coaxial with a circle spine, of the asked constant radius; the section is a
//!    circle. A chord about a circle spine (row `BL53`) is closed form too where its round is
//!    a coaxial cone or cylinder, or a plane square to the axis: its feet and centre are the
//!    meridian section's in closed form where both supports' meridians are lines
//!    ([`crate::meridian`]), else one certified station's at the edge's middle, and every
//!    rail is a coaxial circle. Anything else is the general trace's ([`crate::trace`]).
//! 2. **Feet.** At the edge's middle the centre is inverted on each support (a closed form
//!    on every analytic surface); the foot must be the radius off the centre and inside its
//!    face. A ball whose feet are off its faces there is read at a joined end instead
//!    ([`Ask::from`]), where a foot is on its face's boundary, on the edge out of the join.
//! 3. **Bound.** The rail is the spine's copy through the foot, so its distance to the
//!    exact foot curve is affine along a line and constant about a circle: the largest
//!    residual at the reach's ends and middle (the distance from the rail's point to the
//!    centre's foot, and how far that foot is off the radius) bounds it everywhere, to
//!    rounding. Twice that plus a rounding term is the run's bound. It is a closed-form
//!    claim at the rounding level, not an interval certificate; a bound past a thousandth of
//!    the tolerance is the general trace's.
//! 4. **Ends.** Each boundary edge of the rail's face (as [`crate::leaves`] takes them) is
//!    cut by the rail in closed form ([`intersect_curve`]): a crossing counts where its
//!    point is on the edge as [`crate::leaves`] judges it, and the first along each way from
//!    the middle ends the rail there, with its [`Leave`] made at once. A tangent contact or
//!    an overlap is the general trace's. A crossing read at a limit that joins nothing is
//!    sought again past it ([`inside_limit`]): a face across at a small angle has it farther
//!    in. With no crossing the rail joins the next edge or runs out at the march's limit.
//! 5. **Rails.** Each rail's pcurve on its support is [`pcurve_of`]'s closed form.
//!
//! **Poles (row `BL31b`).** Two rims close the round to a point, where no station has a
//! regular root:
//!
//! - a ball whose centre stands still on a circle spine's axis (the sphere class: a round
//!   as large as a cylinder's top, a floor round as tight as a pocket's corners) is the
//!   sphere about that centre, its foot on one support the axis point;
//! - a chord whose foot on one support is on the axis (a chamfer as large as the top) is
//!   the class's cone, its apex that foot.
//!
//! That rail is a pole: one point, its curves constant, its edge on the round collapsed.
//! The feet are the seeds' points (a centre on the axis of a support of revolution has a
//! circle of feet, so it is not inverted). A pole run is closed form only where exactly one
//! rail is a pole and the other leaves its face nowhere; a sphere or chord class without a
//! pole is the general trace's, as before, after two surface points. A grazing hit read as
//! a crossing at a join (a corner arc's rail meeting the straight wall it runs on into) is
//! passed over as a tangent one is.
//!
//! Every work unit is one inversion, one curve-surface cut or one pcurve.
//!
//! **A face's edges, listed once ([`Rims`]).** Runs share their faces (a rim of many
//! edges rounds every one on the same cap), so each face's boundary edges are listed once
//! for all the chains planned on a body, with a box tree over the surfaces across them,
//! each over its padded uv box. A rail is cut only with the surfaces whose box comes within
//! [`FAR_ZONES`] zones of the rail's: the cut's hits lie within the zone of its surface
//! over that uv box, so a surface boxed farther off has none, and passing it over changes
//! nothing but the work (a rim's far edges). Where an edge's face across has no uv box,
//! every edge of the face is cut, as the cut of that one gives the run up; on a face of
//! [`FEW_EDGES`] or fewer every edge is cut, unboxed.

// `!(x < bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use scx_algo::box_tree::BoxTree;
use scx_brep::{Brep, EdgeId, FaceId, UvSide, VertexId};
use std::collections::BTreeMap;
use std::ops::Deref;
use std::sync::{Arc, OnceLock};

use scx_curve::{Circle, Curve, Curve2, Inversion, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_surface::blend::{Blend, ExactRound, Section, Size as DefSize, StationCache, Support};
use scx_surface::{
    Aim, Contact, CurveSurfaceHit, GapError, Short, Sphere, Surface, SurfaceError, intersect_curve,
    pcurve_edge_gap, pcurve_of, pcurve_through,
};

use crate::leave::{self, Candidate};
use crate::{Leave, TraceEnd, TraceError};

pub(crate) mod past_end;
pub(crate) mod still;

use still::Turned;

/// The share of the tolerance a closed-form run's bound may reach.
const SHARE: f64 = 1e-3;

/// How far off the radius (relative to it) the middle's foot may be.
const ON_RADIUS: f64 = 1e-9;

/// The least sine of the angle a rail crosses the surface across an edge at.
const LEAST_SINE: f64 = 1e-6;

/// The rounding term of the bound, relative to the model's scale.
const ROUNDING: f64 = 1e-12;

/// A closed-form run's proof: its bound and where its rails leave their faces.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Closed {
    pub(crate) bound: f64,
    pub(crate) leaves: Vec<Leave>,
    /// The rail that is one point, where one is (row `BL31b`).
    pub(crate) pole: Option<Pole>,
    /// The centre of a ball that stands still along its edge, its blend's spine the ball's
    /// great circle ([`still`]).
    pub(crate) still: Option<Point3>,
}

/// A rail that stays at one point on the spine's axis: the ball's foot there while its
/// centre stands on the axis (a sphere's pole), or a chamfer's apex.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Pole {
    /// Which rail.
    pub(crate) rail: usize,
    /// The point.
    pub(crate) point: Point3,
    /// Its parameters on the rail's support.
    pub(crate) uv: Point2,
}

/// Each face's boundary edges for the chains of one body ([`leave::candidates_of`]),
/// listed on first read (module docs, "A face's edges, listed once").
pub(crate) struct Rims<'a> {
    body: &'a Brep,
    faces: BTreeMap<FaceId, OnceLock<Rim<'a>>>,
    /// The plan's asked edges, where it has given them ([`Rims::asked`]): a still ball's
    /// zone runs on at an end another of them leaves ([`still::open_zone`]).
    asked: Vec<EdgeId>,
    /// The sides of asked edges that roll over onto the face beyond (row `PF80`).
    rolled: Vec<crate::tangent_roll::RolledOver>,
    /// The ends of asked edges the plan settles by its roll-on to an End (row `PF1002`): an
    /// End at a smooth vertex, each edge with the vertex ([`Rims::to_ends`]).
    to_ends: Vec<(EdgeId, VertexId)>,
}

/// A face's [`Rim`]: the shared one, or one listed for a face not in the body's list.
enum RimOf<'s, 'a> {
    Shared(&'s Rim<'a>),
    Own(Box<Rim<'a>>),
}

impl<'a> Deref for RimOf<'_, 'a> {
    type Target = Rim<'a>;

    fn deref(&self) -> &Rim<'a> {
        match self {
            Self::Shared(r) => r,
            Self::Own(r) => r,
        }
    }
}

/// One face's boundary edges (`None` where listing them failed), those whose face across
/// is NURBS, and the box tree over the surfaces across, made when a rail is first cut.
struct Rim<'a> {
    cands: Option<Vec<Candidate<'a>>>,
    nurbs: Vec<EdgeId>,
    boxes: OnceLock<Option<Boxes>>,
    /// The cylinder or torus a NURBS face is, with the proved distance ([`still`]).
    round: OnceLock<Option<(Surface, f64)>>,
}

/// The surfaces across a face's edges, each over its padded uv box: the tree over those
/// that have a box, and those that have none (cut always). `None` in [`Rim`] where some
/// face across has no uv box.
struct Boxes {
    tree: BoxTree<Extent3d>,
    items: Vec<usize>,
    unboxed: Vec<usize>,
}

impl<'a> Rims<'a> {
    /// The rims of the body's faces, each listed when first read.
    pub(crate) fn new(body: &'a Brep) -> Self {
        Self {
            body,
            faces: body.faces().map(|f| (f.id(), OnceLock::new())).collect(),
            asked: Vec::new(),
            rolled: Vec::new(),
            to_ends: Vec::new(),
        }
    }

    /// These rims with the sides that roll over (row `PF80`).
    pub(crate) fn rolled(mut self, rolled: Vec<crate::tangent_roll::RolledOver>) -> Self {
        self.rolled = rolled;
        self
    }

    /// The face edge `e`'s side on `face` rolls over onto, where it does (row `PF80`).
    pub(crate) fn onto(&self, e: EdgeId, face: FaceId) -> Option<FaceId> {
        self.rolled
            .iter()
            .find(|r| r.edge == e && r.off == face)
            .map(|r| r.onto)
    }

    /// These rims with the ends of asked edges the plan settles by its roll-on to an End.
    pub(crate) fn rolling_to(mut self, ends: Vec<(EdgeId, VertexId)>) -> Self {
        self.to_ends = ends;
        self
    }

    /// At `e`'s start and end, whether the plan settles the end by its roll-on to an End
    /// (the pin's `end_past_tangent_edge`): a march toward it that stalls after a rail left
    /// its face runs out there (the pin's #2406). Neither for an edge not asked.
    pub(crate) fn to_ends(&self, e: EdgeId) -> [bool; 2] {
        let Some(edge) = self.body.edge(e) else {
            return [false; 2];
        };
        [edge.start().id(), edge.end().id()].map(|v| self.to_ends.contains(&(e, v)))
    }

    /// Whether the plan settles `e`'s end at `v` by its roll-on to an End.
    pub(crate) fn rolls_to_end(&self, e: EdgeId, v: VertexId) -> bool {
        self.to_ends.contains(&(e, v))
    }

    /// These rims with the plan's asked edges.
    pub(crate) fn asked(mut self, edges: &[EdgeId]) -> Self {
        self.asked = edges.to_vec();
        self
    }

    /// Whether an asked edge other than `own` ends at `v`: the chain runs on there into
    /// another blended edge's round (the pin's `end_runs_on`).
    fn runs_on(&self, v: VertexId, own: EdgeId) -> bool {
        self.body.vertex(v).is_some_and(|vx| {
            vx.edges()
                .any(|e| e.id() != own && self.asked.contains(&e.id()))
        })
    }

    fn rim(&self, face: FaceId) -> RimOf<'_, 'a> {
        match self.faces.get(&face) {
            Some(cell) => RimOf::Shared(cell.get_or_init(|| Rim::of(self.body, face))),
            None => RimOf::Own(Box::new(Rim::of(self.body, face))),
        }
    }
}

impl<'a> Rim<'a> {
    fn of(body: &'a Brep, face: FaceId) -> Self {
        let Ok(cands) = leave::candidates_of(body, None, face) else {
            return Self {
                cands: None,
                nurbs: Vec::new(),
                boxes: OnceLock::new(),
                round: OnceLock::new(),
            };
        };
        let nurbs = cands
            .iter()
            .filter(|c| !c.across.is_analytic())
            .map(|c| c.edge)
            .collect();
        Self {
            cands: Some(cands),
            nurbs,
            boxes: OnceLock::new(),
            round: OnceLock::new(),
        }
    }

    /// Whether an edge of `face` other than `own` has a NURBS or a procedural face across;
    /// `None` where the face's edges other than `own` fail to list (a missing face across).
    /// A face whose every edge failed to list is listed without `own`, as it may be the
    /// one that failed.
    fn nurbs_of(&self, body: &Brep, own: EdgeId, face: FaceId) -> Option<bool> {
        match &self.cands {
            Some(_) => Some(self.nurbs.iter().any(|e| *e != own)),
            None => leave::candidates(body, own, face)
                .ok()
                .map(|cs| cs.iter().any(|c| !c.across.is_analytic())),
        }
    }

    /// Whether the closed-form run gives way on `face` for a NURBS or procedural face across
    /// another edge (row `BL7n`): `true` too where the edges fail to list, as the run then does.
    fn nurbs(&self, body: &Brep, own: EdgeId, face: FaceId) -> bool {
        self.nurbs_of(body, own, face) != Some(false)
    }

    /// The face's edges other than `own` a rail boxed `rail` may cut (module docs), in the
    /// face's order; every one on a face of [`FEW_EDGES`] or fewer, or where the rail or a
    /// face across has no box.
    fn near(
        &self,
        body: &Brep,
        own: EdgeId,
        rail: Option<&Extent3d>,
        near: f64,
    ) -> Vec<&Candidate<'a>> {
        let Some(cands) = &self.cands else {
            return Vec::new();
        };
        if cands.len() <= FEW_EDGES {
            return cands.iter().filter(|c| c.edge != own).collect();
        }
        let boxes = self.boxes.get_or_init(|| Boxes::of(body, cands));
        let picked = match (boxes, rail) {
            (Some(b), Some(rail)) => {
                let mut at: Vec<usize> = b
                    .tree
                    .overlapping(rail, near)
                    .into_iter()
                    .filter_map(|i| b.items.get(i).copied())
                    .chain(b.unboxed.iter().copied())
                    .collect();
                at.sort_unstable();
                at
            }
            _ => (0..cands.len()).collect(),
        };
        picked
            .into_iter()
            .filter_map(|k| cands.get(k))
            .filter(|c| c.edge != own)
            .collect()
    }
}

impl Boxes {
    fn of(body: &Brep, cands: &[Candidate<'_>]) -> Option<Self> {
        let mut boxes = Vec::with_capacity(cands.len());
        let mut items = Vec::with_capacity(cands.len());
        let mut unboxed = Vec::new();
        for (k, c) in cands.iter().enumerate() {
            let across = body.face(c.onto)?;
            let se = across.uv_box().and_then(|b| padded(&b))?;
            match across.surface().box_over(se) {
                Some(b) => {
                    boxes.push(b);
                    items.push(k);
                }
                None => unboxed.push(k),
            }
        }
        Some(Self {
            tree: BoxTree::new(&boxes),
            items,
            unboxed,
        })
    }
}

/// What the closed-form run is asked over: the trace's own reading of the edge.
pub(crate) struct Ask<'a, 'r> {
    pub(crate) body: &'a Brep,
    /// The body's faces' boundary edges, listed once for all its chains.
    pub(crate) rims: &'a Rims<'r>,
    pub(crate) edge: EdgeId,
    pub(crate) faces: [FaceId; 2],
    pub(crate) lims: [f64; 2],
    pub(crate) tm: f64,
    /// The joined end's vertex, where the run starts there and not inside the edge (`tm` is
    /// that end's limit; row `PF901` group 14).
    pub(crate) from: Option<VertexId>,
    pub(crate) joins: [Option<VertexId>; 2],
    /// The chain's links across the joins, each end's.
    pub(crate) beside: [Option<EdgeId>; 2],
    pub(crate) seeds: [Point2; 2],
    pub(crate) blend: &'a Blend,
    pub(crate) tol: f64,
}

/// A closed-form run, ready for [`crate::Run`].
pub(crate) struct Made {
    /// The run's limits on its blend's spine: the asked ones, or a still ball's ([`still`]).
    pub(crate) lims: [f64; 2],
    pub(crate) rails: [[f64; 2]; 2],
    pub(crate) ends: [[TraceEnd; 2]; 2],
    pub(crate) blend: Blend,
    pub(crate) exact: ExactRound,
    pub(crate) closed: Closed,
}

/// The ball's centre along the spine.
#[derive(Clone, Copy)]
enum Centre {
    Axis { o: Point3, z: Vec3 },
    Ring { o: Point3, z: Vec3, major: f64 },
    Fixed { c: Point3 },
}

impl Centre {
    fn at(&self, p: Point3) -> Option<Point3> {
        match *self {
            Self::Axis { o, z } => Some(o + z * (p - o).dot(z)),
            Self::Ring { o, z, major } => {
                let w = p - o;
                let radial = (w - z * w.dot(z)).normalized()?.as_vec();
                Some(o + radial * major)
            }
            Self::Fixed { c } => Some(c),
        }
    }
}

/// One rail's crossing of a boundary edge.
struct Crossing {
    t: f64,
    k: usize,
    /// The candidate's vertex the crossing is at, within its window's reach.
    vertex: Option<VertexId>,
    at: f64,
    on_edge: Point3,
    gap: f64,
    delta: f64,
}

pub(crate) fn surface_err(e: SurfaceError) -> Option<TraceError> {
    match e {
        SurfaceError::Exhausted(x) => Some(TraceError::Exhausted(x)),
        SurfaceError::Stopped => Some(TraceError::Stopped),
        _ => None,
    }
}

/// The closed-form run (the module docs), or `None` where it does not apply and the
/// general trace takes the edge. `side` tells a support's uv against its face.
///
/// # Errors
///
/// The budget's and the stop's; a blend not made from the closed rails.
pub(crate) fn run(
    ask: &Ask<'_, '_>,
    side: impl Fn(usize, Point2) -> Result<UvSide, TraceError>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Made>, TraceError> {
    // a rail the part cannot resolve is refused before any shape is built (the pin's
    // `refuse_rails_below_resolution`, #2546); one past the axis is told after the ball's
    // regularity, by the march ([`crate::trace`])
    if let Some(rail) = crate::meridian::rail_below_resolution(
        ask.body, ask.edge, ask.blend, ask.tm, ask.tol, budget, stop,
    )? && !rail.past_axis
    {
        return Err(TraceError::RailBelowResolution {
            edge: ask.edge,
            chord: rail.chord,
            resolution: rail.resolution,
            fits: rail.fits,
            point_size: rail.point_size,
        });
    }
    let mut shape = match ask.blend.section() {
        Section::Chord => match apex(ask, &side, budget, stop)? {
            Some(shape) => Some(shape),
            None => chord(ask, &side, budget, stop)?,
        },
        _ => ball(ask, &side, budget, stop)?,
    };
    // a ball that stands still is run along its own great circle; where its zone is open at
    // an end, refused before the march, naming the size below which it rolls (row `PF952`)
    let still = match shape {
        Some(_) => None,
        None => still::turned(ask, &side, budget, stop)?,
    };
    let margin = ask.body.edge(ask.edge).map_or(0.0, |e| {
        crate::plan::FIT_MARGIN * crate::chain::accuracy(ask.body, e)
    });
    if shape.is_none()
        && still.is_none()
        && let Some((face, fits)) = still::open_zone(ask, budget, stop)?
    {
        // just below the face's radius the ball rolls, but its round may still have no
        // section between the edge's ends: then the size named is the one at which it first
        // has one (#14846)
        let past = past_end::past_an_end(ask, Some(fits + margin), budget, stop)?
            .filter(|p| p.radius < fits + margin);
        let fits = match past {
            Some(p) => past_end::fit(ask, p.radius, margin, budget, stop)?.unwrap_or(fits),
            None => fits,
        };
        return Err(TraceError::OffsetCollapses {
            edge: ask.edge,
            face,
            fits,
        });
    }
    // after the collapsed offsets, a ball every one of whose positions on the faces lies
    // past an end: refused before the march, naming the size whose round has a section
    // between the ends less the fit margin (the pin's `refuse_balls_past_an_end`, #14846)
    if let Some(past) = past_end::past_an_end(ask, None, budget, stop)? {
        return Err(TraceError::RollsPastEnd {
            edge: ask.edge,
            at: past.at,
            fits: past_end::fit(ask, past.radius, margin, budget, stop)?,
        });
    }
    let mut centre = None;
    let own;
    let ask = match still {
        Some(Turned {
            centre: c,
            blend,
            lims,
            tm,
            shape: turned,
        }) => {
            shape = Some(turned);
            centre = Some(c);
            own = blend;
            &Ask {
                lims,
                tm,
                blend: &own,
                ..*ask
            }
        }
        None => ask,
    };
    let blend = ask.blend;
    let spine = blend.spine();
    let res = ask.body.resolution();
    let Some(reach) = Extent1d::new(ask.lims[0], ask.lims[1]) else {
        return Ok(None);
    };
    let supports = blend.supports();
    let Some(Shape {
        rails: rails3,
        bound,
        round,
        pole,
    }) = shape
    else {
        return Ok(None);
    };
    // a pole stands for the old edge only where the run is joined at both ends to links on
    // the pole's support (a closed rim, a pocket floor's walls): their rails there carry the
    // pole on, since a join's section is shared. At an unjoined end, or a join onto another
    // pair of faces, the support's other edges still meet the old end, which the pole does
    // not reach, so the general trace decides
    if let Some(p) = &pole
        && !held_on(ask, p.rail)
    {
        return Ok(None);
    }
    if !(bound <= SHARE * ask.tol) {
        return Ok(None);
    }

    // each rail's ends: the first crossing of a boundary edge each way, else the limits
    let mut rails = [ask.lims; 2];
    let mut ends = [[TraceEnd::RunsOut { t: ask.tm }; 2]; 2];
    let mut leaves = Vec::new();
    let unmet = |end: usize| {
        let lim = ask.lims.get(end).copied().unwrap_or(ask.tm);
        match ask.joins.get(end).copied().flatten() {
            Some(vertex) => (lim, TraceEnd::Join { vertex }),
            None => (lim, TraceEnd::RunsOut { t: lim }),
        }
    };
    for (j, rail) in rails3.iter().enumerate() {
        let Rail3::Curve(rail) = rail else {
            // a pole crosses no edge: it holds to the limits, as the other rail's run
            for end in 0..2 {
                let (t_end, how) = unmet(end);
                if let (Some(run), Some(e)) = (rails.get_mut(j), ends.get_mut(j))
                    && let (Some(x), Some(y)) = (run.get_mut(end), e.get_mut(end))
                {
                    *x = t_end;
                    *y = how;
                }
            }
            continue;
        };
        let face = ask
            .faces
            .get(j)
            .copied()
            .ok_or(TraceError::NotTwoFaces { edge: ask.edge })?;
        let rim = ask.rims.rim(face);
        // a NURBS face across: its hit with the rail is not certified to the window's
        // rule here, so the general trace's certified system decides it (row `BL7n`)
        if rim.nurbs(ask.body, ask.edge, face) {
            return Ok(None);
        }
        let own;
        let cands: Vec<&Candidate<'_>> = if rim.cands.is_some() {
            let near = FAR_ZONES * ask.body.resolution().zone().mm();
            rim.near(ask.body, ask.edge, rail_box(rail, &reach).as_ref(), near)
        } else {
            // the face's list failed on the run's own edge only: listed without it
            let Ok(cs) = leave::candidates(ask.body, ask.edge, face) else {
                return Ok(None);
            };
            own = cs;
            own.iter().collect()
        };
        let Some(hits) = crossings(ask, face, rail, &reach, &cands, bound, budget, stop)? else {
            return Ok(None);
        };
        if ask.from.is_some() && hits.iter().any(|h| (h.t - ask.tm).abs() <= 2.0 * h.delta) {
            // the rail crosses an edge where it starts: which way it leaves is not decided
            return Ok(None);
        }
        let edge_ends = ask
            .body
            .edge(ask.edge)
            .map(|x| [x.start().id(), x.end().id()]);
        for end in 0..2 {
            let dir = if end == 0 { -1.0 } else { 1.0 };
            let v = edge_ends.and_then(|e| e.get(end).copied());
            let onto = |h: &Crossing| cands.get(h.k).map(|c| c.onto);
            let first = hits
                .iter()
                .filter(|h| dir * (h.t - ask.tm) > 0.0)
                .min_by(|a, b| match (onto(a), onto(b)) {
                    // through a vertex: which edge comes first is not decided by the bounds
                    (Some(fa), Some(fb))
                        if a.vertex.is_some()
                            && a.vertex == b.vertex
                            && (a.t - b.t).abs() <= a.delta + b.delta =>
                    {
                        leave::through_vertex(ask.body, v, (fa, a.k), (fb, b.k))
                    }
                    _ => (dir * a.t).total_cmp(&(dir * b.t)),
                });
            let lim = ask.lims.get(end).copied().unwrap_or(ask.tm);
            let (t_end, how) = match first {
                Some(h) => {
                    if pole.is_some() {
                        // a rail that leaves its face while the other stands at a pole:
                        // the face's end there is not built in closed form
                        return Ok(None);
                    }
                    if ask.joins.get(end).copied().flatten().is_some()
                        && (lim - h.t).abs() <= 2.0 * h.delta
                    {
                        // a crossing at the join itself: the general trace decides it
                        return Ok(None);
                    }
                    let Some(c) = cands.get(h.k) else {
                        return Ok(None);
                    };
                    let point = rail.point(h.t);
                    let speed = rail.jet::<1>(h.t, Approach::Above).d[0].length();
                    let lb = up(bound + speed * h.delta);
                    let vertex = leave::near_vertex(c, point, lb + c.accuracy);
                    leaves.push(Leave {
                        rail: j,
                        end,
                        t: [h.t - h.delta, h.t + h.delta],
                        point,
                        bound: lb,
                        edge: c.edge,
                        at: h.at,
                        on_edge: h.on_edge,
                        gap: h.gap,
                        onto: c.onto,
                        vertex,
                        smooth: false,
                    });
                    let bracket = [h.t - dir * h.delta, h.t + dir * h.delta];
                    (bracket[1], TraceEnd::Boundary { bracket })
                }
                None => unmet(end),
            };
            if let (Some(run), Some(e)) = (rails.get_mut(j), ends.get_mut(j))
                && let (Some(x), Some(y)) = (run.get_mut(end), e.get_mut(end))
            {
                *x = t_end;
                *y = how;
            }
        }
    }
    // leaves in rail order, then start before end (as `crate::leaves`)
    leaves.sort_by_key(|l: &Leave| (l.rail, l.end));

    // the pcurves, closed form; a pole's is its one point
    let mut made = Vec::with_capacity(2);
    for (j, (s, rail)) in supports.iter().zip(&rails3).enumerate() {
        let pc = match rail {
            Rail3::Curve(rail) => {
                let [a, b] = rails.get(j).copied().unwrap_or(ask.lims);
                let Some(over) = Extent1d::new(a.min(b), a.max(b)) else {
                    return Ok(None);
                };
                budget.charge(1)?;
                match pcurve_of(rail, s.surface(), over, res) {
                    Ok(pc) => pc,
                    // a still ball's circle inside a NURBS round's domain
                    Err(_) if matches!(s.surface(), Surface::Nurbs(_)) => {
                        let mid = rail.point(over.mid());
                        let through = foot_on(s.surface(), mid, None, budget, stop)?
                            .and_then(|(uv, _)| pcurve_through(rail, s.surface(), uv, over, res));
                        let pc = match through {
                            Some(pc) => Some(pc),
                            None => traced_on(rail, s.surface(), over, res, budget, stop)?,
                        };
                        let Some(pc) = pc else {
                            return Ok(None);
                        };
                        pc
                    }
                    Err(_) => return Ok(None),
                }
            }
            Rail3::Point => {
                let Some(pc) = pole.and_then(|p| constant2(p.uv)) else {
                    return Ok(None);
                };
                pc
            }
        };
        made.push(Support::new(s.shared().clone(), s.side(), pc));
    }
    let Ok(pair) = <[Support; 2]>::try_from(made) else {
        return Ok(None);
    };
    let out = Blend::new(pair, spine.clone(), blend.size(), blend.section())
        .map_err(|cause| TraceError::Blend { cause })?;
    let Some(exact) = round.or_else(|| out.exact()) else {
        return Ok(None);
    };
    Ok(Some(Made {
        lims: ask.lims,
        rails,
        ends,
        blend: out,
        exact,
        closed: Closed {
            bound,
            leaves,
            pole,
            still: centre,
        },
    }))
}

/// The sections [`traced_on`] takes along the circle.
const TRACED: usize = 65;

/// The pcurve of a still ball's circle `rail` on a NURBS round whose iso it is across a span
/// break (row `PF1021`), where no one span's arc carries it ([`pcurve_through`]). The pin
/// traces the round there (#2652, `fillet_exact.rs` `ball_on_face_along_arc`): the ball's
/// sections at the still centre, its feet on the round along the contact arc, give the
/// pcurve. Here the feet are the circle's own points, found on the round section by section
/// (each from the last), and the pcurve is the cubic through their parameters, held to the
/// tolerance by a certified bound on its same-parameter gap ([`pcurve_edge_gap`]). `None`
/// where a foot is not on the round within the tolerance or the bound is not proved within
/// it: the run then is not closed form.
fn traced_on(
    rail: &Curve,
    surface: &Surface,
    over: Extent1d,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Curve2>, TraceError> {
    let tol = res.approx().mm();
    let (lo, hi) = (over.min(), over.max());
    let mut ts = Vec::with_capacity(TRACED);
    let mut uvs = Vec::with_capacity(TRACED);
    let mut near = None;
    for i in 0..TRACED {
        let t = match i {
            0 => lo,
            i if i == TRACED - 1 => hi,
            i => lo + (hi - lo) * (i as f64 / (TRACED - 1) as f64),
        };
        let p = rail.point(t);
        let Some((uv, foot)) = foot_on(surface, p, near, budget, stop)? else {
            return Ok(None);
        };
        if !((foot - p).length() <= tol) {
            return Ok(None);
        }
        near = Some(uv);
        ts.push(t);
        uvs.push([uv.x, uv.y]);
    }
    let end = scx_nurbs::fit::End::Point;
    let Ok(fit) = scx_nurbs::fit::interpolate(&uvs, &ts, 3, &end, &end) else {
        return Ok(None);
    };
    let Ok(fit) = fit.into_curve() else {
        return Ok(None);
    };
    let pc = Curve2::Nurbs(Arc::new(fit));
    match pcurve_edge_gap(surface, &pc, rail, &over, Aim::Against(tol), budget, stop) {
        Ok(b) if b.exceeds(tol) == Some(false) => Ok(Some(pc)),
        Err(GapError::Undecided {
            why: Short::Exhausted(e),
            ..
        }) => Err(TraceError::Exhausted(e)),
        Err(GapError::Undecided {
            why: Short::Stopped,
            ..
        }) => Err(TraceError::Stopped),
        _ => Ok(None),
    }
}

/// One rail of a closed-form run: the spine's rigid copy through its foot, or the one point
/// its foot stays at (a pole of the round).
enum Rail3 {
    Curve(Curve),
    Point,
}

/// The rails, the bound and (where a rail is a pole) the round with its pole there.
struct Shape {
    rails: Vec<Rail3>,
    bound: f64,
    round: Option<ExactRound>,
    pole: Option<Pole>,
}

/// The rolling ball's rails (steps 1 to 3): about a line or a circle's axis, or, a ball
/// whose centre stays on a circle spine's axis, with one rail the pole its foot stays at on
/// that axis (row `BL31b`).
fn ball(
    ask: &Ask<'_, '_>,
    side: &impl Fn(usize, Point2) -> Result<UvSide, TraceError>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Shape>, TraceError> {
    let blend = ask.blend;
    // a constant radius, or a constant chord width whose wedge the class holds fixed (its
    // radius the round's)
    let asked = match (blend.size(), blend.section()) {
        (DefSize::Constant(r), Section::Circle) => Some(r.mm()),
        (DefSize::ChordWidth(_), Section::Circle) => None,
        _ => return Ok(None),
    };
    let spine = blend.spine();
    let exact = blend.exact();
    let Some((centre, r)) = centre_of(spine, exact, asked) else {
        return Ok(None);
    };
    if let Centre::Fixed { c } = centre {
        return dome(ask, side, c, r, budget, stop);
    }
    let [lo, hi] = ask.lims;
    let mut rails3 = Vec::with_capacity(2);
    let mut bound = 0.0_f64;
    let mut scale = r;
    for (j, s) in blend.supports().iter().enumerate() {
        let Some(c) = centre.at(spine.point(ask.tm)) else {
            return Ok(None);
        };
        let seed = ask.seeds.get(j).copied();
        let Some(foot) = foot_on(s.surface(), c, seed, budget, stop)? else {
            return Ok(None);
        };
        if !(((foot.1 - c).length() - r).abs() <= ON_RADIUS * (1.0 + r)) {
            return Ok(None);
        }
        if side(j, foot.0)? != UvSide::Inside {
            let Some(&face) = ask.faces.get(j) else {
                return Ok(None);
            };
            if !on_join_edge(ask.rims, ask.edge, ask.from, face, foot.1, budget, stop)? {
                return Ok(None);
            }
        }
        let Some(rail) = rigid(spine, foot.1, ask.tm) else {
            return Ok(None);
        };
        for t in [lo, ask.tm, hi] {
            let p = rail.point(t);
            let Some(c) = centre.at(spine.point(t)) else {
                return Ok(None);
            };
            let Some(f) = foot_on(s.surface(), c, None, budget, stop)? else {
                return Ok(None);
            };
            let off = ((f.1 - c).length() - r).abs();
            bound = bound.max((p - f.1).length()).max(off);
            scale = scale.max(p.to_vec().length());
        }
        rails3.push(Rail3::Curve(rail));
    }
    Ok(Some(Shape {
        rails: rails3,
        bound: up(2.0 * bound + ROUNDING * (1.0 + scale)),
        round: None,
        pole: None,
    }))
}

/// Whether the first foot `p` on `face`, of a run along `own` that starts at the joined end
/// `from`, is on the face's boundary there: on an edge of the face out of that vertex, within
/// the edge's recorded bound (at least the zone). The round's section at a join is square to
/// the edge, so its foot on a wall is on the edge the wall ends at. A run started inside its
/// edge (`from` none) has its feet proved inside their faces, and a free end is no start.
#[allow(clippy::too_many_arguments)]
fn on_join_edge(
    rims: &Rims<'_>,
    own: EdgeId,
    from: Option<VertexId>,
    face: FaceId,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let Some(v) = from else {
        return Ok(false);
    };
    let rim = rims.rim(face);
    let beside = rim.cands.iter().flatten();
    for c in beside.filter(|c| c.edge != own && c.ends.iter().any(|(x, _)| *x == v)) {
        let [a, b] = c.interval;
        let Some(domain) = Extent1d::new(a, b) else {
            continue;
        };
        budget.charge(1)?;
        match c.curve.invert_within(p, Some(&domain), budget, stop) {
            Ok(i) if up(i.foot().distance) <= c.accuracy => return Ok(true),
            Err(scx_curve::CurveError::Exhausted(x)) => return Err(TraceError::Exhausted(x)),
            Err(scx_curve::CurveError::Stopped) => return Err(TraceError::Stopped),
            _ => {}
        }
    }
    Ok(false)
}

/// The ball that stands still on a circle spine's axis (row `BL31b`): the round is the
/// sphere about its centre `c`, closed form only where one foot is on the axis (the pole,
/// where the round closes to a point). The feet are the seeds' points (the centre's foot on
/// a support of revolution about the same axis is any point of a circle, so it is not
/// inverted for): each must be `r` from the centre with the support's normal along the
/// radius there. The other rail is the spine's rigid copy through its foot; the bound is
/// how far it is off its support and off the sphere at the reach's ends and middle.
fn dome(
    ask: &Ask<'_, '_>,
    side: &impl Fn(usize, Point2) -> Result<UvSide, TraceError>,
    c: Point3,
    r: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Shape>, TraceError> {
    let blend = ask.blend;
    let spine = blend.spine();
    let (Some(ExactRound::Sphere(k)), [s0, s1]) = (blend.exact(), blend.supports()) else {
        return Ok(None);
    };
    let supports = [s0, s1];
    let feet = [(0, s0), (1, s1)].map(|(j, s)| {
        let uv = ask.seeds.get(j).copied().unwrap_or(Point2::ORIGIN);
        (uv, s.surface().point(uv))
    });
    let scale = r + c.to_vec().length();
    // the pole first: a sphere-class rim without one is the general trace's, at two points'
    // cost
    let pk = match feet.map(|f| on_axis(spine, f.1, scale)) {
        [true, false] => 0,
        [false, true] => 1,
        _ => return Ok(None),
    };
    let both = [Approach::Above, Approach::Above];
    for (j, (s, f)) in supports.iter().zip(&feet).enumerate() {
        let d = f.1 - c;
        if !((d.length() - r).abs() <= ON_RADIUS * (1.0 + r)) {
            return Ok(None);
        }
        let Some(n) = s.surface().normal(f.0, both) else {
            return Ok(None);
        };
        if !(n.as_vec().cross(d).length() <= ON_RADIUS * (1.0 + r)) {
            return Ok(None);
        }
        if side(j, f.0)? != UvSide::Inside {
            return Ok(None);
        }
    }
    let Some(&tip) = feet.get(pk) else {
        return Ok(None);
    };
    let Some(round) = pole_sphere(c, r, tip.1, k.sense()) else {
        return Ok(None);
    };
    let [lo, hi] = ask.lims;
    let mut bound = 0.0_f64;
    let mut scale = scale;
    let mut rails3 = Vec::with_capacity(2);
    for (j, (s, f)) in supports.iter().zip(&feet).enumerate() {
        if j == pk {
            rails3.push(Rail3::Point);
            continue;
        }
        let Some(rail) = rigid(spine, f.1, ask.tm) else {
            return Ok(None);
        };
        for t in [lo, ask.tm, hi] {
            let p = rail.point(t);
            let Some(g) = foot_on(s.surface(), p, None, budget, stop)? else {
                return Ok(None);
            };
            bound = bound
                .max((p - g.1).length())
                .max(((p - c).length() - r).abs());
            scale = scale.max(p.to_vec().length());
        }
        rails3.push(Rail3::Curve(rail));
    }
    Ok(Some(Shape {
        rails: rails3,
        bound: up(2.0 * bound + ROUNDING * (1.0 + scale)),
        round: Some(round),
        pole: Some(Pole {
            rail: pk,
            point: tip.1,
            uv: tip.0,
        }),
    }))
}

/// The chamfer to an apex (row `BL31b`): a chord section on a circle spine whose foot on one
/// support is on the spine's axis at the middle is the cone the class gives, its apex that
/// foot. The other rail is the spine's rigid copy through its foot; the bound is how far
/// that rail is off its support and off the cone at the reach's ends and middle.
fn apex(
    ask: &Ask<'_, '_>,
    side: &impl Fn(usize, Point2) -> Result<UvSide, TraceError>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Shape>, TraceError> {
    let blend = ask.blend;
    let spine = blend.spine();
    if !matches!(spine, Curve::Circle(_)) {
        return Ok(None);
    }
    let supports = blend.supports();
    let feet = [0, 1].map(|j| {
        let uv = ask.seeds.get(j).copied().unwrap_or(Point2::ORIGIN);
        supports.get(j).map(|s| (uv, s.surface().point(uv)))
    });
    let [Some(f0), Some(f1)] = feet else {
        return Ok(None);
    };
    let feet = [f0, f1];
    let scale = f0.1.to_vec().length().max(f1.1.to_vec().length());
    let on = feet.map(|f| on_axis(spine, f.1, scale));
    let k = match on {
        [true, false] => 0,
        [false, true] => 1,
        _ => return Ok(None),
    };
    let Some(ExactRound::Cone(cone)) = blend.exact() else {
        return Ok(None);
    };
    let tip = feet.get(k).copied().unwrap_or(f0);
    if !((cone.pole().point - tip.1).length() <= ON_RADIUS * (1.0 + scale)) {
        return Ok(None);
    }
    for (j, f) in feet.iter().enumerate() {
        if side(j, f.0)? != UvSide::Inside {
            return Ok(None);
        }
    }
    let round = Surface::Cone(cone);
    let [lo, hi] = ask.lims;
    let mut bound = 0.0_f64;
    let mut scale = scale;
    let mut rails3 = Vec::with_capacity(2);
    for (j, (s, f)) in supports.iter().zip(feet).enumerate() {
        if j == k {
            rails3.push(Rail3::Point);
            continue;
        }
        let Some(rail) = rigid(spine, f.1, ask.tm) else {
            return Ok(None);
        };
        for t in [lo, ask.tm, hi] {
            let p = rail.point(t);
            for on in [s.surface(), &round] {
                let Some(g) = foot_on(on, p, None, budget, stop)? else {
                    return Ok(None);
                };
                bound = bound.max((p - g.1).length());
            }
            scale = scale.max(p.to_vec().length());
        }
        rails3.push(Rail3::Curve(rail));
    }
    Ok(Some(Shape {
        rails: rails3,
        bound: up(2.0 * bound + ROUNDING * (1.0 + scale)),
        round: Some(ExactRound::Cone(cone)),
        pole: Some(Pole {
            rail: k,
            point: tip.1,
            uv: tip.0,
        }),
    }))
}

/// A chamfer about a circle's axis with no pole (row `BL53`): a chord section of the circle
/// class (both supports of revolution about the spine's axis) is the [`Cone`], [`Cylinder`]
/// or [`Plane`] the chord between the feet sweeps ([`Blend::exact`]), and the point the feet
/// are its offsets from (the ball's centre for a constant size) sweeps a circle coaxial with
/// the spine. Where both supports' meridians are lines, the meridian section gives that
/// point, its offsets and the feet in closed form ([`crate::meridian`], the pin's #2546
/// reading: a station's certified box widens as a rail nears the axis, which left a chamfer
/// nearly as wide as its round to the march). Otherwise one certified station at the middle
/// gives them (the same station a march would start from). Each foot must be its offset
/// from the point and inside its face, and its rail is the spine's rigid copy through it.
/// The bound is the station's where one was read, and how far each
/// rail is off its support, off the swept point's inversion there, and off the round, and
/// how far that inversion is off the offset, at the reach's ends and middle.
///
/// [`Cone`]: scx_surface::Cone
/// [`Cylinder`]: scx_surface::Cylinder
/// [`Plane`]: scx_surface::Plane
fn chord(
    ask: &Ask<'_, '_>,
    side: &impl Fn(usize, Point2) -> Result<UvSide, TraceError>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Shape>, TraceError> {
    let blend = ask.blend;
    let Curve::Circle(spine_circle) = blend.spine() else {
        return Ok(None);
    };
    let spine = blend.spine();
    let f = spine_circle.frame();
    let (o, z) = (f.origin(), f.z().as_vec());
    let reach = 1.0 + spine_circle.radius().mm();
    // the round is about the spine's axis (a plane square to it): the class's axis is the
    // spine's, so the swept point's circle and the rigid rails are coaxial with the round
    let about = |g: &Frame| {
        let w = g.origin() - o;
        z.cross(g.z().as_vec()).length() <= ON_RADIUS
            && (w - z * w.dot(z)).length() <= ON_RADIUS * reach
    };
    let round = match blend.exact() {
        Some(ExactRound::Cone(k)) if about(k.frame()) => Surface::Cone(k),
        Some(ExactRound::Cylinder(k)) if about(k.frame()) => Surface::Cylinder(k),
        Some(ExactRound::Plane(k)) if z.cross(k.frame().z().as_vec()).length() <= ON_RADIUS => {
            Surface::Plane(k)
        }
        _ => return Ok(None),
    };
    // a NURBS face across a support turns the run back to the general trace (below), so
    // that is known before any work is spent on the shape
    let nurbs = |face: FaceId| ask.rims.rim(face).nurbs_of(ask.body, ask.edge, face) == Some(true);
    if ask.faces.iter().any(|&face| nurbs(face)) {
        return Ok(None);
    }
    // the swept point at the middle with its offsets off each support and its feet: in
    // closed form where both supports' meridians are lines ([`crate::meridian`], a claim at
    // the rounding level that the residuals below check), else the certified station, whose
    // box widens as a rail nears the axis
    let (c0, offsets, feet, mut bound) =
        if let Some(sec) = crate::meridian::section(blend, ask.tm, ask.tol, budget, stop)? {
            // a rail at or past the axis is the apex's or the march's
            if !sec.rho.iter().all(|r| *r > 0.0) {
                return Ok(None);
            }
            let mut feet = [(Point2::ORIGIN, Point3::ORIGIN); 2];
            for ((s, p), slot) in blend.supports().iter().zip(sec.feet).zip(&mut feet) {
                let Some(f) = foot_on(s.surface(), p, None, budget, stop)? else {
                    return Ok(None);
                };
                *slot = f;
            }
            (sec.centre, sec.offsets, feet, 0.0_f64)
        } else {
            budget.charge(1)?;
            let Ok(station) = blend.station_in(ask.tm, &mut StationCache::new()) else {
                return Ok(None);
            };
            let [u0, u1] = station.uv();
            let [p0, p1] = station.feet();
            (
                station.centre(),
                station.offsets(),
                [(u0, p0), (u1, p1)],
                station.bound(),
            )
        };
    let h = (c0 - o).dot(z);
    let w = c0 - o - z * h;
    let centre = Centre::Ring {
        o: o + z * h,
        z,
        major: w.length(),
    };
    let [lo, hi] = ask.lims;
    let mut rails3 = Vec::with_capacity(2);
    let mut scale = offsets[0].max(offsets[1]).max(c0.to_vec().length());
    for (j, s) in blend.supports().iter().enumerate() {
        let Some(&r) = offsets.get(j) else {
            return Ok(None);
        };
        let Some(c) = centre.at(spine.point(ask.tm)) else {
            return Ok(None);
        };
        let Some(&foot) = feet.get(j) else {
            return Ok(None);
        };
        if !(((foot.1 - c).length() - r).abs() <= ON_RADIUS * (1.0 + r)) {
            return Ok(None);
        }
        if side(j, foot.0)? != UvSide::Inside {
            return Ok(None);
        }
        let Some(rail) = rigid(spine, foot.1, ask.tm) else {
            return Ok(None);
        };
        for t in [lo, ask.tm, hi] {
            let p = rail.point(t);
            let Some(c) = centre.at(spine.point(t)) else {
                return Ok(None);
            };
            let Some(g) = foot_on(s.surface(), c, None, budget, stop)? else {
                return Ok(None);
            };
            let Some(k) = foot_on(&round, p, None, budget, stop)? else {
                return Ok(None);
            };
            let off = ((g.1 - c).length() - r).abs();
            bound = bound
                .max((p - g.1).length())
                .max((p - k.1).length())
                .max(off);
            scale = scale.max(p.to_vec().length());
        }
        rails3.push(Rail3::Curve(rail));
    }
    Ok(Some(Shape {
        rails: rails3,
        bound: up(2.0 * bound + ROUNDING * (1.0 + scale)),
        round: None,
        pole: None,
    }))
}

/// Whether `p` is on a circle spine's axis, to the radius rule at `scale`.
fn on_axis(spine: &Curve, p: Point3, scale: f64) -> bool {
    let Curve::Circle(c) = spine else {
        return false;
    };
    let f = c.frame();
    let z = f.z().as_vec();
    let w = p - f.origin();
    (w - z * w.dot(z)).length() <= ON_RADIUS * (1.0 + scale)
}

/// The sphere about `c` of radius `r` framed so its pole `v = 1` is at `pole`: its frame's z
/// points away from there where its sense is reversed (D14).
fn pole_sphere(c: Point3, r: f64, pole: Point3, sense: Sense) -> Option<ExactRound> {
    let z = (pole - c).normalized()?.as_vec() * sense.sign();
    let hint = if z.x.abs() <= z.y.abs() && z.x.abs() <= z.z.abs() {
        Vec3::new(1.0, 0.0, 0.0)
    } else if z.y.abs() <= z.z.abs() {
        Vec3::new(0.0, 1.0, 0.0)
    } else {
        Vec3::new(0.0, 0.0, 1.0)
    };
    let frame = Frame::new(c, z, hint)?;
    Sphere::new(frame, Length::from_mm(r), sense)
        .ok()
        .map(ExactRound::Sphere)
}

/// The constant curve at `p` in a support's parameters: a pole's rail.
pub(crate) fn constant2(p: Point2) -> Option<Curve2> {
    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).ok()?;
    let c = NurbsCurve::new(knots, vec![[p.x, p.y]; 2], None).ok()?;
    Some(Curve2::Nurbs(Arc::new(c)))
}

/// The constant curve at `p`: a pole's rail in space.
pub(crate) fn constant3(p: Point3) -> Option<Curve> {
    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).ok()?;
    let c = NurbsCurve::new(knots, vec![[p.x, p.y, p.z]; 2], None).ok()?;
    Some(Curve::Nurbs(Arc::new(c)))
}

/// The centre's path and the ball's radius where the class holds (step 1), the radius the
/// asked one where one is asked.
fn centre_of(
    spine: &Curve,
    exact: Option<ExactRound>,
    asked: Option<f64>,
) -> Option<(Centre, f64)> {
    let near =
        |a: f64| asked.is_none_or(|b| (a - b).abs() <= ON_RADIUS * (1.0 + a.abs().max(b.abs())));
    match (spine, exact?) {
        (Curve::Line(l), ExactRound::Cylinder(c)) => {
            let f = c.frame();
            let z = f.z().as_vec();
            let d = l.direction().normalized()?.as_vec();
            let r = c.radius().mm();
            (z.cross(d).length() <= ON_RADIUS && near(r))
                .then_some((Centre::Axis { o: f.origin(), z }, r))
        }
        (Curve::Circle(s), ExactRound::Torus(t)) => {
            let f = t.frame();
            let z = f.z().as_vec();
            let sf = s.frame();
            let w = sf.origin() - f.origin();
            let coaxial = z.cross(sf.z().as_vec()).length() <= ON_RADIUS
                && (w - z * w.dot(z)).length() <= ON_RADIUS * (1.0 + s.radius().mm());
            let r = t.minor().mm();
            (coaxial && near(r)).then_some((
                Centre::Ring {
                    o: f.origin(),
                    z,
                    major: t.major().mm(),
                },
                r,
            ))
        }
        (Curve::Circle(s), ExactRound::Sphere(k)) => {
            // the ball's centre stands on the spine's axis (a sphere-class rim, BL31b)
            let c = k.frame().origin();
            let r = k.radius().mm();
            (on_axis(spine, c, s.radius().mm().max(r)) && near(r))
                .then_some((Centre::Fixed { c }, r))
        }
        _ => None,
    }
}

/// The nearest point of `s` to `c`: its parameters and point; `None` where the inversion has
/// no closed answer.
fn foot_on(
    s: &Surface,
    c: Point3,
    near: Option<Point2>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Point2, Point3)>, TraceError> {
    budget.charge(1)?;
    match s.invert(c, near, None, budget, stop) {
        Ok(inv) => {
            let f = inv.foot();
            Ok(Some((f.at, f.point)))
        }
        Err(e) => surface_err(e).map_or(Ok(None), Err),
    }
}

/// The spine's rigid copy through `foot` at `t0`: a line along a line spine, a circle
/// coaxial with a circle spine, each by the spine's own parameter.
pub(crate) fn rigid(spine: &Curve, foot: Point3, t0: f64) -> Option<Curve> {
    Some(match spine {
        Curve::Line(l) => {
            let offset = foot - l.origin() - l.direction() * t0;
            Curve::Line(Line::new(l.origin() + offset, l.direction()).ok()?)
        }
        Curve::Circle(c) => {
            let f = c.frame();
            let (o, z) = (f.origin(), f.z().as_vec());
            let h = (foot - o).dot(z);
            let w = foot - o - z * h;
            let rho = w.length();
            let u = w.normalized()?.as_vec();
            let v = z.cross(u);
            let sg = c.sense().sign();
            let x = u * fmath::cos(t0) - v * (sg * fmath::sin(t0));
            let frame = Frame::new(o + z * h, z, x)?;
            Curve::Circle(Circle::new(frame, Length::from_mm(rho), c.sense()).ok()?)
        }
        _ => return None,
    })
}

/// The most edges a face may have for its rails to be cut with every one, unboxed: boxing
/// a surface costs about what cutting it does, so the tree pays only on a face of many.
const FEW_EDGES: usize = 16;

/// How many zones apart a surface across's box and the rail's must be for it to be passed
/// over uncut: its hits lie within the zone of it, so the rest is margin.
const FAR_ZONES: f64 = 16.0;

/// The rail's crossings of its face's boundary edges over `reach` (step 4); `None` where a
/// contact is tangent, an overlap or not decided.
#[allow(clippy::too_many_arguments)]
fn crossings(
    ask: &Ask<'_, '_>,
    face: FaceId,
    rail: &Curve,
    reach: &Extent1d,
    cands: &[&Candidate<'_>],
    bound: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Crossing>>, TraceError> {
    let res = ask.body.resolution();
    let mut out = Vec::new();
    for (k, c) in cands.iter().enumerate() {
        let Some(across) = ask.body.face(c.onto) else {
            return Ok(None);
        };
        let Some(se) = across.uv_box().and_then(|b| padded(&b)) else {
            return Ok(None);
        };
        budget.charge(1)?;
        let hits = match intersect_curve(rail, reach, across.surface(), &se, res, budget, stop) {
            Ok(h) => h,
            Err(e) => return surface_err(e).map_or(Ok(None), Err),
        };
        for h in hits {
            let h = inside_limit(ask, rail, reach, across.surface(), &se, h, budget, stop)?;
            if at_join(ask, rail, &h) {
                // the chain runs on there: the trace stops at the join before it
                continue;
            }
            if matches!(h, CurveSurfaceHit::Overlap { .. }) && seam_at_end(ask, face, rail, c) {
                // a seam out of the edge's own corner, splitting the face (row `BL14e`)
                continue;
            }
            let CurveSurfaceHit::Point {
                t,
                uv,
                point,
                contact: Contact::Crossing,
            } = h
            else {
                return Ok(None);
            };
            // the crossing's window: the rail is within `bound` of the exact one, which
            // crosses within `bound / (speed sin a)` of `t`
            let vel = rail.jet::<1>(t, Approach::Above).d[0];
            let Some(n) = across.surface().normal(uv, [Approach::Above; 2]) else {
                return Ok(None);
            };
            let speed = vel.length();
            let sine = n.as_vec().dot(vel).abs() / speed;
            if !(sine >= LEAST_SINE) {
                if near_join(ask, rail, [t, t]) {
                    // a grazing hit at a join, read as a crossing: the face across is the
                    // next link's, met tangentially where the chain runs on (row `BL31b`)
                    continue;
                }
                return Ok(None);
            }
            let delta = up(2.0 * bound / (speed * sine) + 4.0 * f64::EPSILON * (1.0 + t.abs()));
            let lb = up(bound + speed * delta);
            budget.charge(1)?;
            let Some(domain) = Extent1d::new(c.interval[0], c.interval[1]) else {
                return Ok(None);
            };
            let inv = match c.curve.invert_within(point, Some(&domain), budget, stop) {
                Ok(i) => i,
                Err(scx_curve::CurveError::Exhausted(x)) => return Err(TraceError::Exhausted(x)),
                Err(scx_curve::CurveError::Stopped) => return Err(TraceError::Stopped),
                Err(_) => return Ok(None),
            };
            let foot = *inv.foot();
            let gap = up(foot.distance);
            let vertex = leave::near_vertex(c, point, lb + c.accuracy);
            let near_end = vertex.is_some();
            let on = match inv {
                Inversion::Inside(_) => gap <= lb + c.accuracy,
                Inversion::Outside(_) => near_end,
            };
            if on {
                out.push(Crossing {
                    t,
                    k,
                    vertex,
                    at: foot.at,
                    on_edge: foot.point,
                    gap,
                    delta,
                });
            }
        }
    }
    Ok(Some(out))
}

/// The crossing a hit at an open limit of `reach` stands for, where that lies inside it.
///
/// [`intersect_curve`] places a crossing at the curve's end where the curve keeps within
/// the zone of the surface from the one to the other. A limit no link joins is only how
/// far the rail is searched: on a face across at a small angle the crossing may lie several
/// section widths before it, on the edge where the limit's point is off it. The rail is
/// cut again, run on past the limit until it is clear of the surface.
#[allow(clippy::too_many_arguments)]
fn inside_limit(
    ask: &Ask<'_, '_>,
    rail: &Curve,
    reach: &Extent1d,
    across: &Surface,
    se: &Extent2d,
    h: CurveSurfaceHit,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<CurveSurfaceHit, TraceError> {
    let CurveSurfaceHit::Point {
        t,
        uv,
        contact: Contact::Crossing,
        ..
    } = h
    else {
        return Ok(h);
    };
    let open = ask
        .lims
        .iter()
        .zip(ask.joins)
        .any(|(lim, join)| *lim == t && join.is_none());
    let Some(n) = across.normal(uv, [Approach::Above; 2]).filter(|_| open) else {
        return Ok(h);
    };
    let vel = rail.jet::<1>(t, Approach::Above).d[0];
    let off = n.as_vec().dot(vel).abs();
    if !(off >= LEAST_SINE * vel.length()) {
        return Ok(h);
    }
    let res = ask.body.resolution();
    let on = 2.0 * res.zone().mm() / off;
    let (lo, hi) = (reach.min(), reach.max());
    let Some(past) = Extent1d::new(
        if t == lo { lo - on } else { lo },
        if t == hi { hi + on } else { hi },
    ) else {
        return Ok(h);
    };
    budget.charge(1)?;
    let hits = match intersect_curve(rail, &past, across, se, res, budget, stop) {
        Ok(hits) => hits,
        Err(e) => return surface_err(e).map_or(Ok(h), Err),
    };
    Ok(hits
        .into_iter()
        .filter(|x| {
            matches!(x, CurveSurfaceHit::Point { t, contact: Contact::Crossing, .. }
                if lo < *t && *t < hi)
        })
        .min_by(|a, b| away(a, t).total_cmp(&away(b, t)))
        .unwrap_or(h))
}

/// How far a point hit is from parameter `t`.
fn away(h: &CurveSurfaceHit, t: f64) -> f64 {
    match h {
        CurveSurfaceHit::Point { t: at, .. } => (at - t).abs(),
        CurveSurfaceHit::Overlap { .. } => f64::INFINITY,
    }
}

/// The rail's certified box over `reach`; `None` where it cannot be enclosed.
fn rail_box(rail: &Curve, reach: &Extent1d) -> Option<Extent3d> {
    let p = rail.enclose_over(reach.min(), reach.max());
    Extent3d::from_corners(
        Point3::new(p.x.lo, p.y.lo, p.z.lo),
        Point3::new(p.x.hi, p.y.hi, p.z.hi),
    )
}

/// Whether a hit that is not a plain crossing lies at a limit where the chain runs on: within
/// the tolerance (by the rail's speed) of a joined end. A tangent edge into the next face
/// of a smooth chain is met there tangentially.
fn at_join(ask: &Ask<'_, '_>, rail: &Curve, h: &CurveSurfaceHit) -> bool {
    let ts: [f64; 2] = match h {
        CurveSurfaceHit::Point {
            contact: Contact::Crossing,
            ..
        } => return false,
        CurveSurfaceHit::Point { t, .. } => [*t, *t],
        CurveSurfaceHit::Overlap { t } => [t.min(), t.max()],
    };
    near_join(ask, rail, ts)
}

/// Whether every parameter in `ts` is within the tolerance (by the rail's speed) of a
/// joined limit.
/// Whether both ends of the run join links that bound the face of rail `j` too.
fn held_on(ask: &Ask<'_, '_>, j: usize) -> bool {
    let Some(&face) = ask.faces.get(j) else {
        return false;
    };
    ask.beside.iter().all(|b| {
        b.and_then(|e| ask.body.edge(e))
            .is_some_and(|e| e.fins().any(|fin| fin.face == face))
    })
}

fn near_join(ask: &Ask<'_, '_>, rail: &Curve, ts: [f64; 2]) -> bool {
    ask.joins.iter().zip(ask.lims).any(|(join, lim)| {
        let speed = rail.jet::<1>(lim, Approach::Above).d[0].length();
        join.is_some() && speed > 0.0 && ts.iter().all(|t| (t - lim).abs() * speed <= ask.tol)
    })
}

/// Whether the candidate is a straight seam out of the asked edge's own end vertex, between
/// the rail's plane and a coplanar one: the rail runs in the plane the seam splits, so it
/// overlaps the face across, and it meets the seam only at the corner the setback cuts back
/// from (row `BL14e`). A seam elsewhere, or one the rail meets off its segment, is not one.
fn seam_at_end(ask: &Ask<'_, '_>, face: FaceId, rail: &Curve, c: &Candidate<'_>) -> bool {
    let (Curve::Line(_), Curve::Line(_)) = (rail, c.curve) else {
        return false;
    };
    let Some(edge) = ask.body.edge(ask.edge) else {
        return false;
    };
    let ends = edge.ends();
    if !c.ends.iter().any(|(v, _)| ends.contains(v)) {
        return false;
    }
    let normal = |f: FaceId| match ask.body.face(f).map(scx_brep::Face::surface) {
        Some(Surface::Plane(p)) => Some(p.normal(Point2::new(0.0, 0.0)).as_vec()),
        _ => None,
    };
    let (Some(n0), Some(n1)) = (normal(face), normal(c.onto)) else {
        return false;
    };
    if n0.cross(n1).length() > 1e-12 {
        return false;
    }
    // the rail's line `o + t v` and the seam's `a + s d` meet where the 2 x 2 normal
    // equations put them
    let (a, b) = (c.ends[0].1, c.ends[1].1);
    let d = b - a;
    let o = rail.point(ask.tm);
    let v = rail.jet::<1>(ask.tm, Approach::Above).d[0];
    let w = o - a;
    let (vv, vd, dd) = (v.dot(v), v.dot(d), d.dot(d));
    let det = vd * vd - vv * dd;
    if !(det.abs() > LEAST_SINE * vv * dd) {
        return false;
    }
    let t = (dd * w.dot(v) - vd * w.dot(d)) / det;
    let s = (vd * w.dot(v) - vv * w.dot(d)) / det;
    let gap = (o + v * t - (a + d * s)).length();
    let len = dd.sqrt();
    let reach = ask.tol / len;
    let tt = ask.tm + t;
    let [l0, l1] = ask.lims;
    gap <= ask.tol && (-reach..=1.0 + reach).contains(&s) && l0.min(l1) <= tt && tt <= l0.max(l1)
}

/// `b` widened by a quarter of each side (and a little where a side has no width).
fn padded(b: &Extent2d) -> Option<Extent2d> {
    let (x, y) = (b.x_interval(), b.y_interval());
    let px = 0.25 * x.length() + 1e-6;
    let py = 0.25 * y.length() + 1e-6;
    Extent2d::from_bounds(x.min() - px, y.min() - py, x.max() + px, y.max() + py)
}

fn up(x: f64) -> f64 {
    scx_num::interval::round_up(x)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use scx_brep::Document;
    use scx_testkit::bodies::made;

    /// A foot on the edge out of a join is on the face; one a little more than the edge's
    /// bound off it is not, on either side; and at a free end, or of a run started inside
    /// its edge, no foot is taken by this.
    #[test]
    fn a_first_foot_on_the_boundary_is_taken_at_a_join_only() {
        let body = made::block(
            &Frame::WORLD,
            [Length::from_mm(10.0); 3],
            &Document::default(),
        )
        .unwrap()
        .body;
        let zone = body.resolution().zone().mm();
        // an upright edge, one of its faces and the face's other edge at the upright's end
        let upright = body
            .edges()
            .find(|e| {
                let d = e.end().point() - e.start().point();
                d.x.abs() + d.y.abs() < 1e-9
            })
            .unwrap();
        let v = upright.end();
        let face = upright.fins().next().unwrap().face;
        let own = v
            .edges()
            .find(|e| e.id() != upright.id() && e.fins().any(|f| f.face == face))
            .unwrap();
        let far = [own.start(), own.end()]
            .into_iter()
            .find(|x| x.id() != v.id())
            .unwrap();
        let along = (far.point() - v.point()).normalized().unwrap().as_vec();
        let foot = v.point() + (upright.start().point() - v.point()) * 0.2;
        let rims = Rims::new(&body);
        let on = |from: Option<VertexId>, off: f64| {
            on_join_edge(
                &rims,
                own.id(),
                from,
                face,
                foot + along * off,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
        };
        for side in [1.0, -1.0] {
            assert!(on(Some(v.id()), side * 0.9 * zone));
            assert!(!on(Some(v.id()), side * 1.1 * zone));
        }
        assert!(on(Some(v.id()), 0.0));
        assert!(!on(None, 0.0), "a free end, or a start inside the edge");
        assert!(!on(Some(far.id()), 0.0), "the edge's other end");
    }
}
