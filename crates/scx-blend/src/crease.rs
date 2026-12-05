// Written for solidcorex. Apache-2.0.
//! The crease trim (research 80, rows `BL36c`, `BL36d`, `BL36e`): where a rail leaves its face
//! partway ([`Overflow::Leaves`]), or the round is wider than a face it rolls on
//! ([`Overflow::Off`]) and the analytic roll-over does not take it, the round runs on past
//! the face's edge and is cut where it meets the body's other faces (the creases), keeping
//! what lies in the material. An `Off` chain has no trace, so its round's definition is
//! built here from the edge and its two planes (the rails continued along the edge).
//!
//! **The pin's method.** The pin's `fillet_overflow` (its `TrimAtCreases` path) builds the
//! round's sheet on the supports continued past their faces' edges, sections it by the body's
//! faces, keeps the pieces in the material, extends the supports to the new boundary and sews
//! the sheet in. The blending literature (Vida, Martin and Várady's survey; Hoschek and
//! Lasser's blending chapter) names the same rule: a round's cross-section is kept and the
//! round is trimmed by the faces it runs into.
//!
//! **Here.** The same order of work as one Boolean per round: each round's region `W`, the
//! solid between its section and the edge it rounds, swept along the edge and cut at its
//! ends, is taken away from the body, `B \ W_1 \ W_2 ...`. The boundary of the result is the
//! round continued to where it meets the body's faces (the section by the creases), only the
//! part in the material kept, the supports run on to it: the trimmed sheet sewn in, built by
//! the Boolean that sections and sews every other body. The round keeps its definition (the
//! run's supports, size and section), so [`MadeFace::blend`](crate::MadeFace::blend) stays the
//! definition the face is.
//!
//! **Concave (row `BL36d`, the pin's WR-631 finite wall).** Where every chain of an overflow
//! is concave, the region lies in the air at the edge and the round adds it: the body is
//! `B u W_1 u W_2 ...`, the same regions joined instead of taken away. The round is cut where
//! it meets the body's other faces as before: what of `W` lies in the material already adds
//! nothing, so the round runs on to the creases with the faces it meets. A concave chain is
//! taken with end planes and mitres only; a run-on past an end face, an end gap, a cliff end,
//! a turned round, a mix of bends, or [`meet`]'s entry stays refused ([`RollWhy::Concave`]).
//!
//! **Taken.** Every chain of the plan convex (or every one concave, above), every link a line edge between two planes, the
//! ask a circular round or a chord. A NURBS edge proved a line and a NURBS face proved a
//! plane (a loft's flat walls, row `BL16n`, module `flat`) count as the line and the plane;
//! such faces are put on their planes before the Booleans, which do not meet a NURBS face
//! with a plane lying on it. `W` is the section (the wedge corner, the two feet and
//! the arc or chord between them) extruded along the edge and cut by one plane at each end:
//!
//! - where two rounds of one size meet at a turn of three edges, or a chain runs on from one
//!   link to the next, the mitre plane through the vertex halving the turn, normal
//!   `d1 - d2` for the edges' directions away from it. It is taken only where the two
//!   sections are mirror images in it (certified to the model's resolution), so the two
//!   regions meet on the plane with one face between them;
//! - where the chain ends on a face at a vertex of three edges (an end face), that face's
//!   plane.
//!
//! **A cylinder wall (row `PT17`, the pin's `continued_surface`, tangency-labs/smlib@db4a655).**
//! One support of a round on a straight edge may be a cylinder whose axis runs along the
//! edge (a [`Wall`]), the other a plane. Every section square to the edge is then the same:
//! the wall is one circle through the edge, continued as itself past its face as the pin
//! continues a cylinder. The ball lies `r` off the plane and `R - r` from the axis where the
//! plane runs into the wall's circle (`R + r` where it runs outside), the nearer of the two
//! such balls past the edge; `W`'s side on the wall is the circle's short arc from the edge
//! to the foot, so `W` is still that section run along the edge, its surfaces the planes,
//! the wall's cylinder and the round's. A wall is not mirrored at a turn, not cut by another
//! round's wall and not proved apart from another region; a wall that runs on smoothly into
//! the next face is the rollover's ([`RollWhy::Rollover`]). Two walls, a chord on a wall, and
//! cones, spheres and tori stay refused ([`RollWhy::NotPlane`]).
//!
//! **Turned (row `BL36e`).** A circular edge between faces coaxial with it (planes square
//! to its axis, coaxial cylinders and cones) has the same section in every plane through
//! the axis, so `W` is that section turned about the axis through the edge's sweep (a whole
//! turn for a whole circle): its round is the exact torus, and its chord the exact cone,
//! plane or cylinder. Each end is cut by its end face's plane: one through the axis ends the
//! turn there; another (the pin's tangent end, a plane square to the radius) keeps the side
//! towards the arc's middle, taken only where the section lies wholly past it at the vertex
//! and wholly before it at the far end, and each rail off its own face crosses it on an
//! edge at the vertex. A mitre between turned rounds is taken only in a plane through the
//! axis. Because the region turns through the material about the axis, it may reach another
//! feature there: a face it cuts that is not the edge's, one across a face the round is off,
//! one a rail leaves onto, or one at the edge's ends is refused ([`RollWhy::Blocked`]).
//!
//! **An end section off its end face** ([`Overflow::End`], row `PF819`). A lip, a boss or a
//! notch of the end face stands in the corner the blend cuts off ([`crate::end_fits`]). The
//! region is the same, cut at the end face's plane, so what stands on the corner stays over
//! it, its foot a face of its own where it hung over the part cut off. Refused where the
//! round would share an edge with a face that is not its own or at its ends (a pocket it
//! opens, [`RollWhy::Blocked`]).
//!
//! **An end that runs out beside another round** (rows `PF899`, `PF984`, pin #12342). A wall
//! stands on a ledge, and the round of the ledge's edge is wide enough to pass under the wall:
//! its rail runs out at the ledge's end ([`EndKind::RunsOut`]). Alone it is capped on the
//! ledge's plane and leaves the wall's underside there, in the pin and here, with no crease
//! trim. Beside a round that needs the trim it is capped on that plane too ([`ran_out`]), as
//! the pin does: its `overflow_first` takes the overflowing round first, trimmed at its
//! creases, and the round that runs out in a second pass on that body, capped on the end
//! face's plane like any rail that runs out, whatever of the wall's underside the first round
//! left. The two regions lie on either side of the plane (`apart`, [`back_to_back`]), so the
//! body is the same in either order.
//!
//! **Two rounds that run out on one face from either side** (row `PF978`, pin #12342 with the
//! wall's round 1 and the ledge's 5). With no overflow in the plan, the wall's round runs out on
//! the ledge's top from above and the ledge's round from below: each section runs past the face,
//! and the face's edge the one would run on along is the edge the other's end trims, which the
//! insert does not build ([`InsertError::PastFace`]). The case is decided once, before anything
//! is inserted ([`meet`]): two chains end [`EndKind::RunsOut`] at two vertices of three edges
//! whose end face is one plane, every chain passes the checks here, and every two regions are
//! proved apart or meet back to back on that face (`apart`). Each region is then capped on the
//! face's plane, as the pin caps a rail that runs out alone, and taken away in the body's order
//! of the edges, whatever the order of the asks. The pin reaches the same body by its overflow
//! passes (`overflow_first`): the ledge's round, which overflows alone, goes first and is
//! trimmed at its creases and capped; the wall's round goes second on that body, trimmed and
//! capped the same way. The two regions lie on either side of the plane, so the order does not
//! change the body, and what each leaves on the plane (the ledge's top, the wall's underside)
//! meets the other's only where the two caps' arcs cross. Where the test fails the insert
//! answers as before. The Boolean builds the near-coincident sizes just past 3 and 4 (rows
//! `PF983`, `PF991`), so it answers there as anywhere else.
//!
//! **Two regions on either side of one end face** (row `PF989`, pin #12342 with the wall's
//! round 1 and the ledge's 7). Wherever two rounds' cuts lie on one planar end face, coplanar
//! and facing apart ([`back_to_back`]), each region lies in its own closed half-space of that
//! plane, so the two share only the plane, whichever entry made the cuts: here the ledge's round,
//! exactly as wide as the base, is off its face ([`Overflow::Off`]) and the wall's round runs
//! on that face too.
//!
//! **Pieces.** A region that leaves more separate solids than the body had (a boss that
//! stood on the part cut off alone, a wall cut through) is refused ([`RollWhy::Loose`]).
//!
//! **Certified.** Every surface is exact: the planes, and the run's cylinder (a turned
//! round's torus or cone) for a circular round; the Boolean's sections and its classification certify the rest. Nothing is fitted.
//! A NURBS line or plane is read only under a proof: the convex hull of its control points,
//! and [`scx_surface::recognize`]'s certificate within the approximation tolerance.
//!
//! **Refused by name** ([`RollWhy`]): a concave chain outside the concave case above
//! ([`RollWhy::Concave`]), a chain with no trace ([`RollWhy::Chain`]), an edge neither a line
//! nor a circle, a NURBS curve not proved a line among them ([`RollWhy::NotLine`]), a support
//! not a plane, a NURBS face proved one or a wall above, or one whose vertices would move past the
//! tolerance when put on its plane (for a circle: not coaxial, [`RollWhy::NotPlane`]), another section or size
//! ([`RollWhy::Section`]), a corner that is no turn of two rounds or end face
//! ([`RollWhy::Corner`]), a vertex not of three edges ([`RollWhy::Crowded`]), rounds that do
//! not mirror at their turn ([`RollWhy::NotMirror`]), an edge too short for its two end
//! planes ([`RollWhy::Short`]), a face the round is off running on smoothly into the next
//! ([`RollWhy::Rollover`], the pin's tangent rollover, a different definition), and another
//! overflow in the plan or another chain rounding an edge of the face a round is off, unless
//! every two regions are proved apart (`apart`, row `PF836`: [`RollWhy::Interacts`]).

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::Cx;
use scx_brep::{
    Brep, Changes, EdgeId, EdgeShape, Entity, FaceId, Operand, Origin, Origins, VertexId,
};

use scx_curve::{Circle, Curve, Line};
use scx_local::LocalError;
use scx_make::{MakeError, Span, Turn, extrude, polyhedron, revolve};
use scx_num::budget::Budget;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::{Blend, Section, Support};
use scx_surface::{Surface, pcurve_of};

use crate::chain::{decide_sides, read};
use crate::flat::{Flats, line_of};
use crate::overflow::past_cap;
use crate::{
    Bend, BlendAsk, CornerKind, EndKind, InsertError, MadeFace, MadeFill, Overflow, Plan,
    PlanError, RollWhy,
};

/// Why a crease trim the checks took did not finish.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum CreaseError {
    /// A round's region was not made.
    Make(MakeError),
    /// A Boolean did not finish.
    Boolean(BooleanError),
    /// A round's region has no face on the round's surface: a defect.
    NoRound,
    /// The NURBS faces proved planes were not put on their planes (row `BL16n`).
    Flatten(LocalError),
}

impl CreaseError {
    /// What kind of failure.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Make(e) => e.kind(),
            Self::Boolean(e) => e.kind(),
            Self::NoRound => ErrorKind::Defect,
            Self::Flatten(e) => e.kind(),
        }
    }
}

impl core::fmt::Display for CreaseError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Make(e) => write!(f, "a round's region is not made: {e}"),
            Self::Boolean(e) => write!(f, "the Boolean does not finish: {e}"),
            Self::NoRound => write!(f, "a round's region has no face on the round"),
            Self::Flatten(e) => write!(f, "the faces read as planes are not put on them: {e}"),
        }
    }
}

/// The plan's first [`Overflow::Leaves`] the crease trim is for: every overflow a rail
/// leaving and one of them not past a cap. `None` leaves the plan to [`crate::plan_overflow`].
pub(crate) fn leaves(body: &Brep, plan: &Plan) -> Option<Overflow> {
    let all = plan.overflows();
    if !all
        .iter()
        .all(|o| matches!(o, Overflow::Leaves { .. } | Overflow::Off { .. }))
    {
        return None;
    }
    all.iter().copied().find(|o| match o {
        Overflow::Leaves { chain, run, leave } => !past_cap(body, plan, *chain, *run, leave),
        Overflow::Off { .. } => true,
        Overflow::Unsettled { .. } | Overflow::End { .. } => false,
    })
}

/// The section of one round at the edge's start, and the round's surface.
struct Round {
    chain: usize,
    edge: EdgeId,
    ask: usize,
    /// The edge's start point and unit direction.
    start: Point3,
    dir: Vec3,
    /// The vectors from the edge to the feet, square to it.
    feet: [Vec3; 2],
    /// The circle's centre and radius from the edge, for a circular round.
    circle: Option<(Vec3, f64)>,
    /// The ends: the edge's start and end vertices.
    ends: [VertexId; 2],
    /// The edge's faces, in the order of `feet`.
    faces: [FaceId; 2],
    /// The round's definition, for a chain off its face from the start (no trace to take it
    /// from): the supports are the faces' planes, each rail the edge's copy through a foot.
    blend: Option<Blend>,
    /// For a circular edge, the turn it runs about (`start`, `dir`, `feet` and `circle` are
    /// then those at the edge's start).
    turned: Option<Turned>,
    /// A support that is a cylinder along the straight edge ([`Wall`]): the round stands on
    /// it continued past its face (the pin's `continued_surface`, row `PT17`).
    wall: Option<Wall>,
}

/// A round's support that is a cylinder whose axis runs along the straight edge: in every
/// section square to the edge it is one circle through the edge, so the region between the
/// round and its supports is still that section run along the edge, the wall's side an arc.
#[derive(Clone, Copy)]
struct Wall {
    /// Which support (an index into `feet` and `faces`).
    k: usize,
    /// The vector from the edge's start to the axis, square to the edge.
    centre: Vec3,
    radius: f64,
}

/// The turn of a circular edge: the section is the same in every plane through the axis,
/// turned with the edge.
#[derive(Clone, Copy)]
struct Turned {
    centre: Point3,
    /// The unit axis, the edge running right-handed about it.
    axis: Vec3,
    radius: f64,
    /// The angle from the edge's start to its end.
    sweep: f64,
    /// The edge is a whole circle.
    whole: bool,
}

impl Turned {
    /// `w` turned by `angle` about the axis.
    fn turn(&self, w: Vec3, angle: f64) -> Vec3 {
        let (s, c) = (fmath::sin(angle), fmath::cos(angle));
        let a = self.axis;
        w * c + a.cross(w) * s + a * (a.dot(w) * (1.0 - c))
    }

    /// The angle of the vertex `v` of `r` along the edge: 0 at its start.
    fn angle(&self, r: &Round, v: VertexId) -> f64 {
        if r.ends[0] == v { 0.0 } else { self.sweep }
    }
}

/// `r`'s section where it reaches its end vertex `v`: the direction of the edge away from
/// `v`, the feet and the circle's centre there.
fn at_end(r: &Round, v: VertexId) -> (Vec3, [Vec3; 2], Option<(Vec3, f64)>) {
    let Some(t) = r.turned else {
        let d = if r.ends[0] == v { r.dir } else { -r.dir };
        return (d, r.feet, r.circle);
    };
    let angle = t.angle(r, v);
    let dir = t.turn(r.dir, angle);
    let d = if r.ends[0] == v { dir } else { -dir };
    (
        d,
        r.feet.map(|f| t.turn(f, angle)),
        r.circle.map(|(c, rad)| (t.turn(c, angle), rad)),
    )
}

/// One end plane of a round's region: through `at`, keeping `(p - at) . normal >= 0`.
#[derive(Clone, Copy)]
struct Cut {
    at: Point3,
    normal: Vec3,
    /// The end face the region runs on through, past the body ([`line_cap`]'s run-on): the
    /// Boolean then trims the round at the creases beyond it.
    past: Option<FaceId>,
    /// A face of the round a rail runs off across a cliff at this end (the pin's cliff
    /// overflow, `fillet_cliff_overflow`, row `BL16-rest`): the face ends short of the rail
    /// along the end face's edge, so the region runs on past it and the faces it changes are
    /// checked after the Boolean ([`ran_past`]).
    cliff: Option<FaceId>,
    /// The planar end face whose plane this is.
    on: Option<FaceId>,
    /// At a turn whose rounds do not mirror: the part of the region past this plane.
    gap: Option<Gap>,
}

/// The part of a round's region past the neighbour's wall at a turn of two rounds whose walls
/// lean differently ([`uneven`], row `PF837`): in the neighbour's wedge, on this round's own
/// side of the plane through the crossing of the two blend surfaces.
#[derive(Clone, Copy)]
struct Gap {
    /// The corner.
    vertex: VertexId,
    /// The neighbour's edge.
    with: EdgeId,
    /// The wedge: from its apex (the vertex) to the neighbour's foot on its own wall, and past
    /// its foot on the shared face.
    wedge: [Vec3; 3],
    /// The neighbour's direction away from the vertex.
    along: Vec3,
    /// The plane through the crossing, its normal to this round's side.
    at: Point3,
    normal: Vec3,
    /// How far from the vertex, along either round, the two prisms may still meet, with room:
    /// with `s` the longest foot and `a` the angle between the edges, a point of both is
    /// `p d1 + x = q d2 + y` with `|x| <= s` and `|y| <= 2 s`, so `|p|` and `|q|` are within
    /// `3 s / sin a`.
    reach: f64,
}

impl Gap {
    /// The corners of the wedge between the crossing's plane and a square end past the reach
    /// of both prisms, and past that plane's corners.
    fn corners(&self, v: Point3) -> Option<[Point3; 6]> {
        let den = self.along.dot(self.normal);
        let at = self
            .wedge
            .map(|w| (self.at - (v + w)).dot(self.normal) / den);
        // the far end is away from the neighbour's edge
        let far = at.into_iter().fold(0.0, f64::min) - self.reach;
        if !far.is_finite() || at.iter().any(|t| !t.is_finite()) {
            return None;
        }
        let mut out = [v; 6];
        for (j, (w, t)) in self.wedge.iter().zip(at).enumerate() {
            *out.get_mut(j)? = v + *w + self.along * t;
            *out.get_mut(j + 3)? = v + *w + self.along * far;
        }
        Some(out)
    }
}

/// What [`crease`] answers: the body, its changes, the made faces and fills (none).
type Creased = (Brep, Changes, Vec<MadeFace>, Vec<MadeFill>);

/// `Err(why)` out of a check.
type Check<T> = Result<T, RollWhy>;

fn unit(v: Vec3) -> Option<Vec3> {
    let l = v.length();
    (l > 0.0 && l.is_finite()).then(|| v / l)
}

/// The plan's chains, each round taken away from `body` (module docs).
///
/// # Errors
///
/// [`InsertError::Unrolled`] for `overflow` with the [`RollWhy`] where a check refuses;
/// [`InsertError::Crease`] where a region is not made or a Boolean does not finish;
/// [`InsertError::Plan`] where an edge cannot be read.
pub(crate) fn crease(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    overflow: Overflow,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Creased, InsertError> {
    let ready = prepare(body, plan, asks, overflow, Entry::Overflow, budget, cx)?;
    take(body, plan, ready, budget, cx)
}

/// How the crease trim was entered: by an overflow of the plan or of the ends, or by
/// [`meet`]'s test, which also asks every two regions to be proved apart or to meet back to
/// back on the one end face both run out on.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Entry {
    Overflow,
    Meet,
}

/// The rounds and their regions, every check passed: what [`take`] takes away.
struct Ready {
    overflow: Overflow,
    rounds: Vec<Round>,
    regions: Vec<(Brep, FaceId)>,
    /// The end faces each region runs on through, by round.
    cuts_of: Vec<[Option<(FaceId, VertexId)>; 2]>,
    /// The faces each region runs off across a cliff, by round (row `BL16-rest`).
    cliffs_of: Vec<[Option<FaceId>; 2]>,
    flats: Flats,
    tol: f64,
    /// Every chain concave: the regions are added to the body, not taken away (row `BL36d`).
    fill: bool,
}

/// Rounds whose rails run out on one planar end face from either side (row `PF978`, pin
/// #12342 wall 1 with ledge 5): with no overflow in the plan, two chains end
/// [`EndKind::RunsOut`] at two vertices of three edges whose end face is one plane. Each
/// section runs past the face (the `PT10c` run-on), and the face's edge at one end is the
/// edge the other end trims, which the insert does not build ([`InsertError::PastFace`]).
/// Where every chain is the crease trim's (straight circular rounds and chords of line edges
/// between planes) and every two regions are proved apart or meet back to back on that face,
/// the body less each region, as [`crease`]. `None`, and nothing charged past the plan's
/// corners, where the test fails: the insert then answers as before.
///
/// # Errors
///
/// [`InsertError::Exhausted`] and [`InsertError::Stopped`] from the test;
/// [`InsertError::Crease`] where a Boolean does not finish, and the refusals of the checks
/// after the Booleans, as [`crease`].
pub(crate) fn meet(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Creased>, InsertError> {
    let Some(overflow) = met_ends(body, plan) else {
        return Ok(None);
    };
    match prepare(body, plan, asks, overflow, Entry::Meet, budget, cx) {
        Ok(ready) => take(body, plan, ready, budget, cx).map(Some),
        Err(e @ (InsertError::Exhausted(_) | InsertError::Stopped)) => Err(e),
        Err(_) => Ok(None),
    }
}

/// The first of two [`EndKind::RunsOut`] ends of different chains on one planar end face
/// ([`meet`]), as the [`Overflow::End`] of the first, or `None`.
fn met_ends(body: &Brep, plan: &Plan) -> Option<Overflow> {
    if !plan.overflows().is_empty() {
        return None;
    }
    let mut ends: Vec<(usize, VertexId, FaceId)> = Vec::new();
    for c in plan.corners() {
        if c.kind() != CornerKind::End(EndKind::RunsOut) {
            continue;
        }
        let ([e], Some(vx)) = (c.blended(), body.vertex(c.vertex())) else {
            continue;
        };
        let Some(chain) = plan
            .chains()
            .iter()
            .position(|p| p.chain().links().iter().any(|l| l.edge() == *e))
        else {
            continue;
        };
        let mut es: Vec<EdgeId> = vx.edges().map(scx_brep::Edge::id).collect();
        es.sort_unstable();
        es.dedup();
        let Some(g) = end_face(body, *e, &es) else {
            continue;
        };
        if !matches!(
            body.face(g).map(scx_brep::Face::surface),
            Some(Surface::Plane(_))
        ) {
            continue;
        }
        if ends
            .iter()
            .any(|&(o, w, f)| o != chain && w != c.vertex() && f == g)
        {
            let (chain, vertex, face) = *ends.iter().find(|&&(o, _, f)| o != chain && f == g)?;
            return Some(Overflow::End {
                chain,
                vertex,
                face,
                met: None,
            });
        }
        ends.push((chain, c.vertex(), g));
    }
    None
}

/// The one face at a vertex of three edges `es` that is not one of edge `e`'s faces.
fn end_face(body: &Brep, e: EdgeId, es: &[EdgeId]) -> Option<FaceId> {
    if es.len() != 3 {
        return None;
    }
    let ours: Vec<FaceId> = body
        .edge(e)
        .map_or_else(Vec::new, |e| e.fins().map(|f| f.face).collect());
    let mut theirs: Vec<FaceId> = es
        .iter()
        .filter(|x| **x != e)
        .filter_map(|x| body.edge(*x))
        .flat_map(|x| x.fins().map(|f| f.face).collect::<Vec<_>>())
        .filter(|f| !ours.contains(f))
        .collect();
    theirs.sort_unstable();
    theirs.dedup();
    match theirs[..] {
        [g] => Some(g),
        _ => None,
    }
}

/// The chain of an overflow.
const fn overflow_chain(o: &Overflow) -> usize {
    match *o {
        Overflow::Leaves { chain, .. }
        | Overflow::Off { chain, .. }
        | Overflow::Unsettled { chain, .. }
        | Overflow::End { chain, .. } => chain,
    }
}

/// Every check of the crease trim, and the regions: no Boolean yet.
fn prepare(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    overflow: Overflow,
    entry: Entry,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Ready, InsertError> {
    let refuse = |why| InsertError::Unrolled {
        overflow: Box::new(overflow),
        why,
    };
    let tol = cx.doc.resolution().approx().mm();
    // a rail leaving past its planar end face: refused here, it runs out at the end face
    // instead (row BL23), so the run-on ([`line_cap`]) is not taken
    let beyond = matches!(
        overflow,
        Overflow::Leaves { chain, run, leave } if plan.beyond(chain, run, &leave)
    );
    let mut rounds = Vec::new();
    let mut flats = Flats::default();
    // every chain concave (row `BL36d`): the regions are added. Only an overflow's own
    // chains, every one concave, are taken so; a mix of bends is refused as before.
    let fill = entry == Entry::Overflow
        && plan
            .chains()
            .iter()
            .all(|planned| planned.bend() == Bend::Concave);
    let bend = if fill { Bend::Concave } else { Bend::Convex };
    for (chain, planned) in plan.chains().iter().enumerate() {
        if planned.bend() != bend {
            return Err(refuse(RollWhy::Concave));
        }
        // a chain with no trace is one off its face from the start (its blend made here)
        let off = plan
            .overflows()
            .iter()
            .any(|o| matches!(o, Overflow::Off { chain: c, .. } if *c == chain));
        if planned.trace().is_none() && !off {
            return Err(refuse(RollWhy::Chain));
        }
        let ask = asks
            .get(planned.ask())
            .ok_or_else(|| InsertError::Plan(PlanError::NoEdges { ask: planned.ask() }))?;
        for link in planned.chain().links() {
            budget.charge(1)?;
            let r = match section(
                body,
                chain,
                planned.ask(),
                ask,
                link.edge(),
                off,
                &mut flats,
                budget,
                cx,
            )? {
                Ok(r) => r,
                Err(why) => return Err(refuse(why)),
            };
            // a concave turned round is not taken: its region's checks (`strayed`) read
            // what a Boolean took away
            if fill && r.turned.is_some() {
                return Err(refuse(RollWhy::Concave));
            }
            rounds.push(r);
        }
    }
    // entered by [`meet`]'s test, the regions are taken away in the body's order of their
    // edges, whatever the order of the asks
    if entry == Entry::Meet {
        rounds.sort_by_key(|r| r.edge);
    }
    // a face a round is off that runs on smoothly into the next face is rolled over there,
    // not cut at a crease
    for o in plan.overflows() {
        if let Overflow::Off { edge, face, .. } = o
            && let Some(x) = smooth_edge(body, *face, *edge, budget, cx)?
        {
            // a face beyond that does not carry the ball (row `PF80`): no ball of the size.
            // A wall runs on into its own cylinder continued, which carries the ball: it is
            // the rollover's
            let wall = rounds
                .iter()
                .any(|r| r.wall.is_some_and(|w| r.faces.get(w.k) == Some(face)));
            return Err(refuse(match plan.folded_onto(*edge, *face) {
                Some(beyond) if !wall => RollWhy::Folds { face: beyond },
                _ => RollWhy::Rollover { edge: x },
            }));
        }
    }
    // a face a round is off whose other edge another chain rounds: the two rounds may meet
    // over the face (a narrow flat both swallow), which their two cut regions do not build,
    // so the regions are proved apart below
    let mut near = None;
    for o in plan.overflows() {
        let Overflow::Off { chain, edge, face } = o else {
            continue;
        };
        let Some(f) = body.face(*face) else {
            continue;
        };
        let bounds: Vec<EdgeId> = f.uses().map(|u| u.record().edge).collect();
        for (c, other) in plan.chains().iter().enumerate() {
            if c == *chain {
                continue;
            }
            budget.charge(1)?;
            if other
                .chain()
                .links()
                .iter()
                .any(|l| l.edge() != *edge && bounds.contains(&l.edge()))
            {
                near = near.or(Some(c));
            }
        }
    }
    // each round's end cuts
    let mut ends_of: Vec<[Option<Cut>; 2]> = Vec::with_capacity(rounds.len());
    for r in &rounds {
        let mut cuts = [None; 2];
        // a whole circle's region is its section turned a whole turn: no ends to cut
        let whole = r.turned.is_some_and(|t| t.whole);
        for (k, v) in r.ends.into_iter().enumerate() {
            if whole {
                break;
            }
            let cut: Cut = loop {
                // an end face written as a NURBS surface is read (`flat`) when a cut first
                // asks for it, and the cut tried again
                match end_cut(body, plan, &rounds, r, v, &flats, tol) {
                    Ok(c) => break c,
                    Err(RollWhy::NotPlane { face }) if !flats.tried(face) => {
                        flats.plane(body, face, r.chain, budget, cx)?;
                        // a face that is not a NURBS surface (a cylinder, a cone) is never
                        // read, so it never counts as tried: asking again would loop for
                        // good. Its refusal stands.
                        if !flats.tried(face) {
                            return Err(refuse(RollWhy::NotPlane { face }));
                        }
                    }
                    Err(why) => return Err(refuse(why)),
                }
            };
            // a corner of unequal walls on a rail leaving past its planar end face: the rail
            // runs out at the end face (row BL23), as the pin runs it out there before its
            // corner fills the gap, so the gap is not filled here (row PF985)
            // a concave round is cut at end planes and mitres only: a run-on past the end
            // face, a gap's part or a cliff are read for a region taken away
            if fill && (cut.past.is_some() || cut.gap.is_some() || cut.cliff.is_some()) {
                return Err(refuse(RollWhy::Concave));
            }
            if beyond && let Some(g) = cut.gap {
                return Err(refuse(RollWhy::NotMirror { vertex: g.vertex }));
            }
            // a run-on past the end face: every edge at the vertex convex, so the body
            // lies behind the end face there
            if cut.past.is_some() && (beyond || !convex_edges_at(body, v, r, budget, cx)?) {
                return Err(refuse(RollWhy::Cap { vertex: v }));
            }
            if let Some(slot) = cuts.get_mut(k) {
                *slot = Some(cut);
            }
        }
        ends_of.push(cuts);
    }
    // entered by [`meet`]'s test, every two regions are proved apart or meet back to back
    let near = near.or_else(|| (entry == Entry::Meet).then_some(overflow_chain(&overflow)));
    if let Some(chain) = near
        && !all_apart(&rounds, &ends_of, cx.doc.resolution().zone().mm(), budget)?
    {
        return Err(refuse(RollWhy::Interacts { chain }));
    }
    // each round's region, cut at both ends
    let mut regions = Vec::with_capacity(rounds.len());
    // the end faces each region runs on through, by round
    let mut cuts_of: Vec<[Option<(FaceId, VertexId)>; 2]> = Vec::with_capacity(rounds.len());
    // the faces each region runs off across a cliff, by round (row BL16-rest)
    let mut cliffs_of: Vec<[Option<FaceId>; 2]> = Vec::with_capacity(rounds.len());
    for (r, cuts) in rounds.iter().zip(ends_of) {
        budget.charge(1)?;
        let made = if let Some(t) = r.turned {
            turned_region(r, &t, &cuts, budget, cx)
        } else {
            let [Some(c0), Some(c1)] = cuts else {
                return Err(refuse(RollWhy::Short { edge: r.edge }));
            };
            region(r, &[c0, c1], cx)
        };
        // a run-on that does not make its region answers the refusal it had before
        let ran_on = r
            .ends
            .into_iter()
            .zip(cuts)
            .find_map(|(v, c)| c.and_then(|c| c.past).map(|_| v));
        let made = match (made, ran_on) {
            (Ok(Ok(w)), _) => w,
            (Ok(Err(_)) | Err(_), Some(v)) => return Err(refuse(RollWhy::Cap { vertex: v })),
            (Ok(Err(why)), None) => return Err(refuse(why)),
            (Err(cause), None) => {
                return Err(InsertError::Crease {
                    chain: r.chain,
                    cause,
                });
            }
        };
        regions.push(made);
        let mut pasts = [None; 2];
        for ((slot, v), c) in pasts.iter_mut().zip(r.ends).zip(cuts) {
            *slot = c.and_then(|c| c.past).map(|g| (g, v));
        }
        cuts_of.push(pasts);
        // a region off a face across its cliff runs off both faces it rounds: the faces
        // across either one's edges are its creases
        let cliff = cuts.iter().flatten().any(|c| c.cliff.is_some());
        cliffs_of.push(if cliff { r.faces.map(Some) } else { [None; 2] });
    }
    Ok(Ready {
        overflow,
        rounds,
        regions,
        cuts_of,
        cliffs_of,
        flats,
        tol,
        fill,
    })
}

/// The Booleans of [`crease`]: each region of `ready` taken away from `body`, and the checks
/// of what they changed.
fn take(
    body: &Brep,
    plan: &Plan,
    ready: Ready,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Creased, InsertError> {
    let Ready {
        overflow,
        rounds,
        regions,
        cuts_of,
        cliffs_of,
        flats,
        tol,
        fill,
    } = ready;
    let op = if fill {
        BooleanOp::Union
    } else {
        BooleanOp::Subtract
    };
    let refuse = |why| InsertError::Unrolled {
        overflow: Box::new(overflow),
        why,
    };
    // the Booleans, in plan order, their changes composed into one edit of `body`
    // (step `i`'s region is the composed edit's operand `i + 1`)
    let mut at = body.clone();
    let mut changes: Option<Changes> = None;
    // the NURBS faces read as planes put on them, so the Booleans meet planes: refused where
    // a vertex would move past the tolerance (two such planes near parallel)
    if let (with, Some(chain)) = flats.proved() {
        cx.stop.check()?;
        // The lines shared with faces left nets are kept where they are proved on both, not
        // traced (row PF838).
        let given = crate::flat::kept_lines(body, &with, tol);
        let done = scx_local::replace_faces_given(body, &with, given, cx).map_err(|e| {
            InsertError::Crease {
                chain,
                cause: CreaseError::Flatten(e),
            }
        })?;
        for (face, _) in &with {
            budget.charge(1)?;
            if moved(body, &done.body, *face, tol) {
                return Err(refuse(RollWhy::NotPlane { face: *face }));
            }
        }
        at = done.body;
        changes = Some(done.changes);
    }
    let mut table = Vec::with_capacity(rounds.len());
    for (i, (r, (w, round))) in rounds.iter().zip(&regions).enumerate() {
        budget.charge(1)?;
        cx.stop.check()?;
        let pasts = cuts_of.get(i).copied().unwrap_or([None; 2]);
        let ran_on = pasts.iter().flatten().map(|(_, v)| *v).next();
        let done = match boolean(&at, w, op, cx) {
            Ok(done) => done,
            // a run-on the Boolean does not finish answers the refusal it had before
            Err(e) if e.kind() == ErrorKind::Unsupported && ran_on.is_some() => {
                return Err(refuse(RollWhy::Cap {
                    vertex: ran_on.unwrap_or(r.ends[0]),
                }));
            }
            Err(e) => {
                return Err(InsertError::Crease {
                    chain: r.chain,
                    cause: CreaseError::Boolean(e),
                });
            }
        };
        if r.turned.is_some()
            && let Some(face) = strayed(body, plan, r, &done.changes)
        {
            return Err(refuse(RollWhy::Blocked { face }));
        }
        // a run-on that changed a face farther off answers the refusal it had before
        if let Some(v) = ran_on
            && ran_past(body, r, &pasts.map(|p| p.map(|(g, _)| g)), &done.changes).is_some()
        {
            return Err(refuse(RollWhy::Cap { vertex: v }));
        }
        // a region run off a face across its cliff that changed a face farther off: the
        // roll's refusal (row BL16-rest)
        if let Some(face) = ran_past(
            body,
            r,
            &cliffs_of.get(i).copied().unwrap_or([None; 2]),
            &done.changes,
        ) {
            return Err(refuse(RollWhy::Blocked { face }));
        }
        // a concave round's region adds only its round: a face left of the region alone, not
        // its round (its side on a support past the face's edge, over a pocket or past a rim),
        // is a lip standing where the body is not, which the pin refuses ("adds material")
        if fill && lip(&done.changes, *round) {
            return Err(refuse(RollWhy::Concave));
        }
        // what stood only on the part taken away is not left loose (row PF819)
        if solids(&done.body) > solids(&at) {
            return Err(refuse(RollWhy::Loose { edge: r.edge }));
        }
        let k = u32::try_from(i + 1).unwrap_or(u32::MAX);
        let renumber = |o: Operand| {
            if o.raw() == 1 {
                Operand::from_raw(k)
            } else {
                o
            }
        };
        changes = Some(match changes {
            None => done.changes,
            Some(c) => c.then(done.changes, &done.body, renumber),
        });
        table.push((*round, r.edge));
        at = done.body;
    }
    let changes = own(changes.unwrap_or_default(), &table);
    // the made faces: those the rounds' surfaces left, by the edge each was made along
    let mut by_edge: BTreeMap<EdgeId, &Round> = BTreeMap::new();
    for r in &rounds {
        by_edge.insert(r.edge, r);
    }
    let mut made = Vec::new();
    for (face, origins) in &changes.faces.created {
        let Some(r) = origins.iter().find_map(|o| match o {
            Origin::Edge(e) => by_edge.get(e).copied(),
            _ => None,
        }) else {
            continue;
        };
        let blend = plan
            .chains()
            .get(r.chain)
            .and_then(crate::Planned::trace)
            .and_then(|t| t.runs().iter().find(|run| run.edge() == r.edge))
            .map(|run| run.blend().clone())
            .or_else(|| r.blend.clone());
        if let Some(blend) = blend {
            made.push(MadeFace {
                face: *face,
                edge: r.edge,
                chain: r.chain,
                ask: r.ask,
                blend,
            });
        }
    }
    if matches!(overflow, Overflow::End { .. })
        && let Some(face) = opened(body, &at, &rounds, &changes, &made)
    {
        return Err(refuse(RollWhy::Blocked { face }));
    }
    Ok((at, changes, made, Vec::new()))
}

/// A face of `body` that a made face of `out` shares an edge with and that is not one of a
/// round's faces or at one of its ends: the round opened a pocket or a cavity there (row
/// `PF819`), which the room check ([`crate::room`]) refuses of a round trimmed on its own
/// faces.
fn opened(
    body: &Brep,
    out: &Brep,
    rounds: &[Round],
    changes: &Changes,
    made: &[MadeFace],
) -> Option<FaceId> {
    let ends = rounds
        .iter()
        .flat_map(|r| r.ends)
        .filter_map(|v| body.vertex(v))
        .flat_map(scx_brep::Vertex::edges)
        .flat_map(|e| e.fins().map(|f| f.face));
    let own: BTreeSet<FaceId> = rounds.iter().flat_map(|r| r.faces).chain(ends).collect();
    made.iter()
        .filter_map(|m| out.face(m.face))
        .flat_map(|f| f.uses().flat_map(|u| u.edge().fins().map(|x| x.face)))
        .flat_map(|g| match changes.faces.origins(g) {
            Some(from) => from
                .iter()
                .filter_map(|o| match o {
                    Origin::Face(f) => Some(*f),
                    _ => None,
                })
                .collect(),
            None => vec![g],
        })
        .find(|f| !own.contains(f))
}

/// Whether the union that added a concave round's region (operand 1, its round `round`) made
/// a face of the region's alone other than the round: a side of the region the body does not
/// cover.
fn lip(changes: &Changes, round: FaceId) -> bool {
    changes.faces.created.iter().any(|(_, origins)| {
        let mut theirs = origins.iter().map(|o| match o {
            Origin::Operand(k, Entity::Face(f)) if k.raw() == 1 => Some(*f),
            _ => None,
        });
        origins.iter().next().is_some() && theirs.all(|f| f.is_some_and(|f| f != round))
    })
}

/// The body's separate solids.
fn solids(body: &Brep) -> usize {
    body.regions().filter(|r| r.is_solid()).count()
}

/// The round's definition of `edge` alone, its supports the edge's faces as the round
/// stands on them (a chain whose trace kept no run, research 80 `BL15t`); `None` where the
/// section is not one this module reads.
///
/// # Errors
///
/// A spent budget or a stop, or a reading of the edge that fails.
pub(crate) fn blend_of(
    body: &Brep,
    ask_index: usize,
    ask: &BlendAsk,
    edge: EdgeId,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Blend>, InsertError> {
    let mut flats = Flats::default();
    Ok(
        section(body, 0, ask_index, ask, edge, true, &mut flats, budget, cx)?
            .ok()
            .and_then(|r| r.blend),
    )
}

/// The round of `edge`: its section from the edge's faces and the ask's size.
#[allow(clippy::too_many_arguments)]
fn section(
    body: &Brep,
    chain: usize,
    ask_index: usize,
    ask: &BlendAsk,
    edge: EdgeId,
    off: bool,
    flats: &mut Flats,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Check<Round>, InsertError> {
    let Some(e) = body.edge(edge) else {
        return Ok(Err(RollWhy::NotLine { edge }));
    };
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return Ok(Err(RollWhy::NotLine { edge }));
    };
    let tol = cx.doc.resolution().approx().mm();
    // a line runs from its start along its direction; a circle turns about its axis, the
    // section the same in every plane through the axis where each face is a line there
    let (start, dir, turned) = match curve {
        Curve::Line(_) | Curve::Nurbs(_) => {
            // a NURBS curve only where it is proved a line (`flat`)
            let Some((start, dir)) = line_of(curve, *interval, tol) else {
                return Ok(Err(RollWhy::NotLine { edge }));
            };
            (start, dir, None)
        }
        Curve::Circle(c) => {
            let axis: Vec3 = c.frame().z().into();
            let axis = axis * c.sense().sign();
            let sweep = interval.max() - interval.min();
            let whole = (sweep - std::f64::consts::TAU).abs() <= 1e-12 * std::f64::consts::TAU;
            if !(sweep > 0.0 && sweep <= std::f64::consts::TAU * (1.0 + 1e-12)) {
                return Ok(Err(RollWhy::NotLine { edge }));
            }
            let start = c.point(interval.min());
            let Some(x0) = unit(start - c.frame().origin()) else {
                return Ok(Err(RollWhy::NotLine { edge }));
            };
            let t = Turned {
                centre: c.frame().origin(),
                axis,
                radius: c.radius().mm(),
                sweep: if whole { std::f64::consts::TAU } else { sweep },
                whole,
            };
            (start, axis.cross(x0), Some(t))
        }
        _ => return Ok(Err(RollWhy::NotLine { edge })),
    };
    let reading = read(body, edge, interval.mid(), budget, cx.stop)
        .map_err(|cause| InsertError::Plan(PlanError::trace(ask_index, cause)))?;
    // each face's surface as the round stands on it: a plane (a NURBS one proved a plane,
    // `flat`), or for a circle one about its axis
    let mut on = Vec::with_capacity(2);
    let mut wall = None;
    for (k, f) in reading.faces.into_iter().enumerate() {
        let s = match turned {
            None => match flats.plane(body, f, chain, budget, cx)? {
                Some(p) => Some(Surface::Plane(p)),
                // a cylinder along the edge, under a round: one such wall, the other support
                // a plane
                None => match body.face(f).map(scx_brep::Face::surface) {
                    Some(s @ Surface::Cylinder(cy))
                        if wall.is_none() && ask.section == Section::Circle =>
                    {
                        along(cy, start, dir, tol).map(|(centre, radius)| {
                            wall = Some(Wall { k, centre, radius });
                            s.clone()
                        })
                    }
                    _ => None,
                },
            },
            Some(t) => body
                .face(f)
                .map(scx_brep::Face::surface)
                .filter(|s| about_axis(&t, s, tol))
                .cloned(),
        };
        let Some(s) = s else {
            return Ok(Err(RollWhy::NotPlane { face: f }));
        };
        on.push(s);
    }
    let [ia, ib] = reading.into;
    let wedge = fmath::acos(ia.dot(ib).clamp(-1.0, 1.0));
    let circle = match ask.section {
        Section::Circle => true,
        Section::Chord => false,
        _ => return Ok(Err(RollWhy::Section)),
    };
    let Ok(at) = ask.size.at_wedge(edge, reading.faces, wedge, ask.section) else {
        return Ok(Err(RollWhy::Section));
    };
    let [sa, sb] = at.setbacks;
    // the directions into the faces, read at the edge's middle, carried to its start: a
    // circle's in the plane through the axis there, turned back by half the sweep
    let back = |w: Vec3| match turned {
        Some(t) => t.turn(w, -0.5 * t.sweep),
        None => w,
    };
    if let Some(t) = turned {
        // each direction lies in the plane through the axis at the middle
        let mid = t.turn(dir, 0.5 * t.sweep);
        if ia.dot(mid).abs() > 1e-9 || ib.dot(mid).abs() > 1e-9 {
            return Ok(Err(RollWhy::NotPlane {
                face: reading.faces[0],
            }));
        }
    }
    let (ia, ib) = (back(ia), back(ib));
    let mut feet = [ia * sa, ib * sb];
    let mut circle = if circle {
        let [r, r1] = at.offsets;
        let Some(bis) = unit(ia + ib) else {
            return Ok(Err(RollWhy::Section));
        };
        let half = fmath::sin(0.5 * wedge);
        if !(half > 0.0 && (r - r1).abs() <= 1e-12 * r.max(1.0)) {
            return Ok(Err(RollWhy::Section));
        }
        Some((bis * (r / half), r))
    } else {
        None
    };
    // on a wall, the ball is placed on the plane and the wall's circle
    if let Some(w) = wall {
        let Some((at_feet, centre)) = walled(w, [ia, ib], at.offsets[0]) else {
            return Ok(Err(RollWhy::Section));
        };
        feet = at_feet;
        circle = Some((centre, at.offsets[0]));
    }
    // a circle's section lies on the axis's one side
    if let Some(t) = turned {
        let x0 = unit(start - t.centre).unwrap_or(dir);
        let least = feet
            .iter()
            .map(|f| t.radius + f.dot(x0))
            .fold(t.radius, f64::min);
        if least <= tol {
            return Ok(Err(RollWhy::Section));
        }
    }
    let blend = if off {
        let reach = 2.0 * sa.max(sb) + at.offsets[0].max(at.offsets[1]);
        let (sides, _) = decide_sides(body, edge, &reading, at.offsets[0].max(at.offsets[1]))
            .map_err(|cause| InsertError::Plan(PlanError::trace(ask_index, cause)))?;
        let rails: Vec<Option<(Curve, Option<Extent1d>)>> = feet
            .iter()
            .map(|foot| rail(curve, *interval, start, dir, *foot, reach, turned))
            .collect();
        let mut supports = Vec::with_capacity(2);
        for ((s, rail), side) in on.iter().zip(rails).zip(sides) {
            let pc = match rail {
                Some((c, Some(over))) => pcurve_of(&c, s, over, cx.doc.resolution()).ok(),
                _ => None,
            };
            let Some(pc) = pc else {
                return Ok(Err(RollWhy::NotExact));
            };
            supports.push(Support::new(Arc::new(s.clone()), side, pc));
        }
        let Ok(supports) = <[Support; 2]>::try_from(supports) else {
            return Ok(Err(RollWhy::NotExact));
        };
        let spine = match turned {
            Some(_) => curve.clone(),
            None => match Line::new(start, dir) {
                Ok(l) => Curve::Line(l),
                Err(_) => return Ok(Err(RollWhy::NotExact)),
            },
        };
        match Blend::new(supports, spine, at.size, ask.section) {
            Ok(b) => Some(b),
            Err(_) => return Ok(Err(RollWhy::NotExact)),
        }
    } else {
        None
    };
    Ok(Ok(Round {
        chain,
        edge,
        ask: ask_index,
        start,
        dir,
        feet,
        circle,
        ends: [e.start().id(), e.end().id()],
        faces: reading.faces,
        blend,
        turned,
        wall,
    }))
}

/// The cylinder `cy` as a wall of the straight edge through `start` along `dir` ([`Wall`]):
/// its axis along the edge and the edge on it within `tol`. The vector from `start` to the
/// axis, square to the edge, and the radius.
fn along(cy: &scx_surface::Cylinder, start: Point3, dir: Vec3, tol: f64) -> Option<(Vec3, f64)> {
    let axis: Vec3 = cy.frame().z().into();
    if axis.cross(dir).length() > 1e-9 {
        return None;
    }
    let off = cy.frame().origin() - start;
    let centre = off - dir * off.dot(dir);
    let radius = cy.radius().mm();
    ((centre.length() - radius).abs() <= tol).then_some((centre, radius))
}

/// The feet and the ball's centre of a round of radius `r` on a plane and the wall `w`, in
/// the section square to the edge, from the edge (`into`: the directions into the two
/// faces there, the wall's its tangent). The plane is the line along its direction; the
/// centre lies `r` off it towards the wall's side, and `R - r` from the axis where the
/// plane runs into the wall's circle (`R + r` where it runs outside). Of the two such centres
/// the one whose foot on the plane is nearest past the edge, as the plane's round's is; its
/// foot on the wall is on the line from the axis through it. `None` where there is none (a
/// ball as wide as the wall).
fn walled(w: Wall, into: [Vec3; 2], r: f64) -> Option<([Vec3; 2], Vec3)> {
    let (k, j) = (w.k, 1 - w.k);
    let (dp, dw) = (*into.get(j)?, *into.get(k)?);
    let n = unit(dw - dp * dw.dot(dp))?;
    let d = if dp.dot(w.centre) > 0.0 {
        w.radius - r
    } else {
        w.radius + r
    };
    if d.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
        return None;
    }
    // |n r + dp t - centre| = d
    let u = n * r - w.centre;
    let b = u.dot(dp);
    let disc = b * b - (u.dot(u) - d * d);
    if disc.partial_cmp(&0.0) == Some(core::cmp::Ordering::Less) || disc.is_nan() {
        return None;
    }
    let sq = disc.sqrt();
    let t = [-b - sq, -b + sq]
        .into_iter()
        .filter(|t| *t > 0.0)
        .fold(f64::INFINITY, f64::min);
    if !t.is_finite() {
        return None;
    }
    let c = n * r + dp * t;
    let mut feet = [dp * t; 2];
    *feet.get_mut(k)? = w.centre + unit(c - w.centre)? * w.radius;
    Some((feet, c))
}

/// Whether `s` is a surface the section of a circular edge about `t`'s axis may stand on:
/// a plane square to the axis, or a cylinder or cone about it (each a line in every plane
/// through the axis).
/// Whether a vertex of `face` lies farther than `tol` from where it was in `before`.
pub(crate) fn moved(before: &Brep, after: &Brep, face: FaceId, tol: f64) -> bool {
    let Some(f) = before.face(face) else {
        return true;
    };
    f.uses().any(|u| {
        let e = u.record().edge;
        let ends = |b: &Brep| b.edge(e).map(|e| [e.start().point(), e.end().point()]);
        match (ends(before), ends(after)) {
            (Some(a), Some(b)) => a.iter().zip(&b).any(|(p, q)| {
                let d = (*p - *q).length();
                d.is_nan() || d > tol
            }),
            _ => true,
        }
    })
}

fn about_axis(t: &Turned, s: &Surface, tol: f64) -> bool {
    let on_axis = |f: &Frame| {
        let z: Vec3 = f.z().into();
        let off = f.origin() - t.centre;
        let across = off - t.axis * off.dot(t.axis);
        z.cross(t.axis).length() <= 1e-9 && across.length() <= tol
    };
    match s {
        Surface::Plane(p) => {
            let z: Vec3 = p.frame().z().into();
            z.cross(t.axis).length() <= 1e-9
        }
        Surface::Cylinder(c) => on_axis(c.frame()),
        Surface::Cone(c) => on_axis(c.frame()),
        _ => false,
    }
}

/// The rail through `foot` (from the edge's start, square to it): the edge's copy moved by
/// it (a line), or the circle about the same axis through it (the same parameter), and the
/// span its pcurve is taken over, the edge's run on by `reach` each way.
fn rail(
    curve: &Curve,
    interval: Extent1d,
    start: Point3,
    dir: Vec3,
    foot: Vec3,
    reach: f64,
    turned: Option<Turned>,
) -> Option<(Curve, Option<Extent1d>)> {
    match (curve, turned) {
        (_, None) => {
            let len = (curve.point(interval.max()) - curve.point(interval.min())).length();
            let line = Line::new(start + foot, dir).ok()?;
            Some((Curve::Line(line), Extent1d::new(-reach, len + reach)))
        }
        (Curve::Circle(c), Some(t)) => {
            let x0 = unit(c.point(interval.min()) - t.centre)?;
            let (drho, dh) = (foot.dot(x0), foot.dot(t.axis));
            let z: Vec3 = c.frame().z().into();
            let x: Vec3 = c.frame().x().into();
            let frame = Frame::new(t.centre + t.axis * dh, z, x)?;
            let rail = Circle::new(frame, Length::from_mm(t.radius + drho), c.sense()).ok()?;
            let over = if t.whole {
                Some(interval)
            } else {
                let room = 0.45 * (std::f64::consts::TAU - t.sweep);
                let pad = (reach / t.radius).min(room);
                Extent1d::new(interval.min() - pad, interval.max() + pad)
            };
            Some((Curve::Circle(rail), over))
        }
        _ => None,
    }
}

/// The least sine of the angle between two faces' normals across an edge that is not
/// smooth.
const SMOOTH: f64 = 1e-6;

/// An edge of `face` other than `rounded` across which the face runs on smoothly into the
/// next (normals parallel at the edge's middle, the faces continuing each other).
fn smooth_edge(
    body: &Brep,
    face: FaceId,
    rounded: EdgeId,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<EdgeId>, InsertError> {
    let Some(f) = body.face(face) else {
        return Ok(None);
    };
    let mut es: Vec<EdgeId> = f.uses().map(|u| u.record().edge).collect();
    es.sort_unstable();
    es.dedup();
    for x in es {
        if x == rounded {
            continue;
        }
        let Some(EdgeShape::Curve { interval, .. }) = body.edge(x).map(scx_brep::Edge::shape)
        else {
            continue;
        };
        budget.charge(1)?;
        let Ok(rd) = read(body, x, interval.mid(), budget, cx.stop) else {
            continue;
        };
        let [n0, n1] = rd.n;
        let [b0, b1] = rd.into;
        if n0.cross(n1).length() <= SMOOTH * n0.length() * n1.length() && b0.dot(b1) <= 0.0 {
            return Ok(Some(x));
        }
    }
    Ok(None)
}

/// The plane cutting `r`'s region at its end vertex `v` (module docs).
#[allow(clippy::too_many_arguments)]
fn end_cut(
    body: &Brep,
    plan: &Plan,
    rounds: &[Round],
    r: &Round,
    v: VertexId,
    flats: &Flats,
    tol: f64,
) -> Check<Cut> {
    let Some(vx) = body.vertex(v) else {
        return Err(RollWhy::Crowded { vertex: v });
    };
    let mut es: Vec<EdgeId> = vx.edges().map(scx_brep::Edge::id).collect();
    es.sort_unstable();
    es.dedup();
    if es.len() != 3 {
        return Err(RollWhy::Crowded { vertex: v });
    }
    let at = vx.point();
    // the other round at v: a turn's other edge, or the chain's next link
    let other = rounds
        .iter()
        .find(|o| o.edge != r.edge && o.chain == r.chain && o.ends.contains(&v));
    let corner = plan.corner(v);
    match corner.map(crate::Corner::kind) {
        Some(CornerKind::Turn) | None => {
            let Some(o) = other.or_else(|| {
                let c = corner?;
                let e2 = c.blended().iter().find(|e| **e != r.edge)?;
                rounds.iter().find(|o| o.edge == *e2)
            }) else {
                return Err(RollWhy::Corner { vertex: v });
            };
            match mitre(r, o, v, at, tol) {
                Err(why @ RollWhy::NotMirror { .. }) => uneven(r, o, at, tol).ok_or(why),
                cut => cut,
            }
        }
        Some(CornerKind::End(kind @ (EndKind::OnEndFace | EndKind::RunsOut))) => {
            // the face at v that is neither of the edge's
            let ours: Vec<FaceId> = body
                .edge(r.edge)
                .map_or_else(Vec::new, |e| e.fins().map(|f| f.face).collect());
            let mut theirs: Vec<FaceId> = es
                .iter()
                .filter(|e| **e != r.edge)
                .filter_map(|e| body.edge(*e))
                .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
                .filter(|f| !ours.contains(f))
                .collect();
            theirs.sort_unstable();
            theirs.dedup();
            let [g] = theirs.as_slice() else {
                return Err(RollWhy::Corner { vertex: v });
            };
            let p = match body.face(*g).map(scx_brep::Face::surface) {
                Some(Surface::Plane(p)) => Some(p),
                _ => flats.get(*g),
            };
            // a rail that runs out there and runs on into its face past the vertex ends on the
            // end face continued (row `PF837`, [`runs_into`]); any other run-out is capped on
            // the end face's plane ([`ran_out`], row `PF984`). A NURBS end face is read
            // first, as below, to see whether the rail runs into it.
            if kind == EndKind::RunsOut
                && p.is_none()
                && r.turned.is_none()
                && matches!(
                    body.face(*g).map(scx_brep::Face::surface),
                    Some(Surface::Nurbs(_))
                )
                && !flats.tried(*g)
            {
                return Err(RollWhy::NotPlane { face: *g });
            }
            let into = kind == EndKind::RunsOut
                && r.turned.is_none()
                && p.is_some_and(|p| {
                    let n: Vec3 = p.frame().z().into();
                    (0..2).any(|k| runs_into(body, r, k, &es, at, (*g, n), tol))
                });
            if kind == EndKind::RunsOut && !into {
                return ran_out(body, r, (v, at), *g);
            }
            let Some(p) = p else {
                // a NURBS end face is read first (the caller's `NotPlane` turn): one that is
                // a plane is capped on, not run on past
                let unread = matches!(
                    body.face(*g).map(scx_brep::Face::surface),
                    Some(Surface::Nurbs(_))
                ) && !flats.tried(*g);
                if r.turned.is_none() && !unread {
                    return curved_cap(plan, r, &es, body, v, at, *g, tol);
                }
                return Err(RollWhy::NotPlane { face: *g });
            };
            let n: Vec3 = p.frame().z().into();
            match r.turned {
                None => line_cap(plan, r, &es, body, (v, into), at, (*g, n), tol),
                Some(t) => turned_cap(plan, r, &t, &es, body, v, at, n, tol),
            }
        }
        Some(_) => Err(RollWhy::Corner { vertex: v }),
    }
}

/// The cap on the planar end face `g` of the straight round `r` whose rail runs out at `v`
/// (rows `PF899`, `PF978`, `PF984`; module docs): `g`'s plane ([`plane_cap`]), as the pin caps a
/// rail that runs out, in its second pass on the body the overflowing rounds left
/// (`overflow_first`). What `r`'s section has past the plane is left standing; another round
/// may take it or not. Refused ([`RollWhy::Corner`]) for a turned round or an edge along the
/// plane.
fn ran_out(body: &Brep, r: &Round, (v, at): (VertexId, Point3), g: FaceId) -> Check<Cut> {
    let refused = RollWhy::Corner { vertex: v };
    let Some(Surface::Plane(p)) = body.face(g).map(scx_brep::Face::surface) else {
        return Err(refused);
    };
    if r.turned.is_some() {
        return Err(refused);
    }
    plane_cap(r, v, at, g, p.frame().z().into()).ok_or(refused)
}

/// The straight round `r` capped at its end vertex `v` (at `at`) on the plane of end face
/// `g`, normal `n`, keeping the side the edge runs on to: the pin's cap where a rail runs out
/// ([`meet`]). `None` where the edge lies along the plane.
fn plane_cap(r: &Round, v: VertexId, at: Point3, g: FaceId, n: Vec3) -> Option<Cut> {
    let (d, _, _) = at_end(r, v);
    let s = n.dot(d);
    (s.abs() > 1e-6).then_some(Cut {
        at,
        normal: if s > 0.0 { n } else { -n },
        past: None,
        cliff: None,
        on: Some(g),
        gap: None,
    })
}

/// Whether the two cuts lie on one planar end face, each keeping its own side of it.
fn back_to_back(a: &Cut, b: &Cut, gap: f64) -> bool {
    a.on.is_some()
        && a.on == b.on
        && a.normal == -b.normal
        && (a.at - b.at).dot(a.normal).abs() <= gap * a.normal.length()
}

/// The end face's plane (normal `n`) as the cap of the straight round `r` at `v`.
///
/// The end face is the cap where each rail ends on it or has left its face before `v`: a
/// rail ends on it where it meets its plane on one of the face's own edges at `v` (the pin's
/// "the rail reaches its face's end there"); a rail that left its face (a Leaves of the plan
/// on this chain, before `v`) is past its face. With `into` (the plan's rail runs out at `v`,
/// [`EndKind::RunsOut`]) a rail that runs on into its face past `v` ends there too
/// ([`runs_into`]); otherwise such a rail runs on as below.
///
/// A rail still on its face past the end face's plane makes the cap depend on more than the
/// vertex. For a chamfer (a chamfer over a neighbouring chamfer wider than it) the region
/// runs on through the end face, as the pin's crease trim continues the sheet past its faces
/// and trims it where it meets the body (`fillet_overflow`'s `TrimAtCreases`, row `PT7`):
/// the region is cut square to the edge past the body's box, so the Boolean trims the flat
/// sheet at the creases beyond the end face. Taken only where every edge at `v` is convex
/// (the body lies behind the end face there, checked by [`crease`]); the faces the run-on
/// changes are checked after the Boolean ([`ran_past`]); so does a circular round, unless the
/// vertex is smooth ([`smooth`], a shallow crease), where it ends instead on the plane through
/// the crease ([`crease_end`]).
#[allow(clippy::too_many_arguments)]
fn line_cap(
    plan: &Plan,
    r: &Round,
    es: &[EdgeId],
    body: &Brep,
    (v, into): (VertexId, bool),
    at: Point3,
    (g, n): (FaceId, Vec3),
    tol: f64,
) -> Check<Cut> {
    let (d, _, _) = at_end(r, v);
    let s = n.dot(d);
    if s.abs().partial_cmp(&1e-6) != Some(std::cmp::Ordering::Greater) {
        return Err(RollWhy::Corner { vertex: v });
    }
    let dn = n.dot(r.dir);
    let mut runs_on = false;
    let mut cliff = None;
    for (k, foot) in r.feet.into_iter().enumerate() {
        let o = r.start + foot;
        let q = o + r.dir * (n.dot(at - o) / dn);
        if on_end(body, r, es, q, tol)
            || left(plan, r, k, o, at, d, tol)
            || (into && runs_into(body, r, k, es, at, (g, n), tol))
        {
            continue;
        }
        match r.faces.get(k).copied() {
            Some(f) if cliff.is_none() && off_cliff(body, r, es, (f, g), at, (o, q), tol) => {
                cliff = Some(f);
            }
            _ => runs_on = true,
        }
    }
    if !runs_on {
        return Ok(Cut {
            at,
            normal: if s > 0.0 { n } else { -n },
            past: None,
            cliff,
            on: Some(g),
            gap: None,
        });
    }
    // run on: square to the edge, past every point of the body; a circular round at a
    // smooth vertex (a shallow crease) ends on the plane through the crease instead
    if r.circle.is_some() && smooth(body, r, es, v, d) {
        return crease_end(r, es, body, at, (g, d, n), tol).ok_or(RollWhy::Cap { vertex: v });
    }
    run_on(r, body, v, at, g)
}

/// Whether the rail `k` of the straight round `r` meets the end face `g`'s plane (normal `n`)
/// past the vertex `at` on the line of the edge between its face and `g`, away from that edge:
/// the face turns back there (the top round an opening), and the round ends in it on the end
/// face continued (the pin's `make_extension_face`, row `PF837`).
fn runs_into(
    body: &Brep,
    r: &Round,
    k: usize,
    es: &[EdgeId],
    at: Point3,
    (g, n): (FaceId, Vec3),
    tol: f64,
) -> bool {
    let (Some(foot), Some(f)) = (r.feet.get(k), r.faces.get(k)) else {
        return false;
    };
    let o = r.start + *foot;
    let q = o + r.dir * (n.dot(at - o) / n.dot(r.dir));
    es.iter().filter(|e| **e != r.edge).any(|e| {
        let Some(edge) = body.edge(*e) else {
            return false;
        };
        let mut faces = edge.fins().map(|x| x.face);
        if !(faces.clone().any(|x| x == *f) && faces.any(|x| x == g)) {
            return false;
        }
        let (a, b) = (edge.start().point(), edge.end().point());
        let far = if (a - at).length() <= tol { b } else { a };
        // both faces are planes, so their edge is a line
        let Some(c) = unit(at - far) else {
            return false;
        };
        let w = q - at;
        w.dot(c) > tol && (w - c * w.dot(c)).length() <= tol
    })
}

/// Whether the edge of the straight round `r` runs on at `v` into another edge of one of its
/// faces, leaving `v` opposite to `d` (the edge's direction into the round) within the pin's
/// fillet tangency of 10 degrees: the pin's End at a smooth vertex (`EndAtSmoothVertex`, its
/// tangency tolerance unset), where the round stops at the first end of a face it rolls on
/// ([`crease_end`], #15437). Elsewhere (a chamfer's slant edge beside a round larger than the
/// chamfer, #18204) the pin's crease trim runs the round on and the body trims it
/// ([`run_on`]).
fn smooth(body: &Brep, r: &Round, es: &[EdgeId], v: VertexId, d: Vec3) -> bool {
    let len = d.length();
    if len.partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater) {
        return false;
    }
    let d = d * (1.0 / len);
    es.iter().filter(|e| **e != r.edge).any(|e| {
        body.edge(*e).is_some_and(|edge| {
            edge.fins().any(|f| r.faces.contains(&f.face))
                && crate::runout::leaving(body, *e, v).is_some_and(|t| {
                    t.dot(d) < 0.0 && t.cross(d).length() <= crate::corner::PIN_TANGENCY_SIN
                })
        })
    })
}

/// The run-on cut of `r` at `v`: square to the edge past every point of the body, the end
/// face `g` the region runs through (checked after the Boolean, [`ran_past`]).
fn run_on(r: &Round, body: &Brep, v: VertexId, at: Point3, g: FaceId) -> Check<Cut> {
    let cap = RollWhy::Cap { vertex: v };
    let (d, _, _) = at_end(r, v);
    let Some(b) = body.bounding_box() else {
        return Err(cap);
    };
    let size = r.feet[0].length().max(r.feet[1].length());
    let reach = (at - b.mid()).length() + (b.max() - b.min()).length() + 2.0 * size + 1.0;
    if !reach.is_finite() {
        return Err(cap);
    }
    Ok(Cut {
        at: at - d * reach,
        normal: d,
        past: Some(g),
        cliff: None,
        on: None,
        gap: None,
    })
}

/// The curved end face `g` (no plane to cap on) of the straight round `r` at `v`: a rail
/// that left its face before `v` (no plane past `g` to stop it) or does not end on `g` at
/// an edge of its own face runs on, and then the region is carried on past the edge's end
/// as far as the part goes, the pin's crease trim (`fillet_overflow`'s `TrimAtCreases`) as
/// for a planar end face ([`line_cap`], row `BL16-rest`). Where every rail ends on `g`, the
/// end needs a cap on `g` itself, which is not built: [`RollWhy::NotPlane`].
#[allow(clippy::too_many_arguments)]
fn curved_cap(
    plan: &Plan,
    r: &Round,
    es: &[EdgeId],
    body: &Brep,
    v: VertexId,
    at: Point3,
    g: FaceId,
    tol: f64,
) -> Check<Cut> {
    let (d, _, _) = at_end(r, v);
    let mut runs_on = false;
    for (k, foot) in r.feet.into_iter().enumerate() {
        let o = r.start + foot;
        if left(plan, r, k, o, at, d, tol) {
            runs_on = true;
            continue;
        }
        let Some(f) = r.faces.get(k).copied() else {
            return Err(RollWhy::NotPlane { face: g });
        };
        match meets_end(body, r, es, (f, g), o, tol) {
            Some(true) => {}
            Some(false) => runs_on = true,
            None => return Err(RollWhy::NotPlane { face: g }),
        }
    }
    if !runs_on {
        return Err(RollWhy::NotPlane { face: g });
    }
    run_on(r, body, v, at, g)
}

/// Whether the rail through `o` along `r`'s edge meets the edge at the vertex between its
/// face `f` and the end face `g` (both in `f`'s plane): `None` when that edge is not a line
/// or a circle.
fn meets_end(
    body: &Brep,
    r: &Round,
    es: &[EdgeId],
    (f, g): (FaceId, FaceId),
    o: Point3,
    tol: f64,
) -> Option<bool> {
    let u = r.dir;
    let uu = u.dot(u);
    if uu.partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater) {
        return None;
    }
    let mut seen = false;
    for e in es.iter().filter(|e| **e != r.edge) {
        let edge = body.edge(*e)?;
        let mut faces = edge.fins().map(|x| x.face);
        if !(faces.clone().any(|x| x == f) && faces.any(|x| x == g)) {
            continue;
        }
        seen = true;
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return None;
        };
        let ts: Vec<f64> = match curve {
            Curve::Line(l) => {
                let w = l.direction();
                let (uw, ww) = (u.dot(w), w.dot(w));
                let den = uu * ww - uw * uw;
                if den.abs() <= 1e-12 * uu * ww {
                    continue;
                }
                let c = l.origin() - o;
                vec![(c.dot(u) * ww - c.dot(w) * uw) / den]
            }
            Curve::Circle(c) => {
                let t0 = (c.frame().origin() - o).dot(u) / uu;
                let h = (c.frame().origin() - (o + u * t0)).length();
                let rad = c.radius().mm();
                if h > rad + tol {
                    continue;
                }
                let s = ((rad * rad - h * h).max(0.0) / uu).sqrt();
                vec![t0 - s, t0 + s]
            }
            _ => return None,
        };
        let hit = ts.into_iter().any(|t| {
            matches!(curve.invert(o + u * t, Some(interval)),
                Ok(scx_curve::Inversion::Inside(foot)) if foot.distance <= tol)
        });
        if hit {
            return Some(true);
        }
    }
    seen.then_some(false)
}

/// The open end of the circular round `r` at a crease `v` (row `PT7b`): an edge `c` at `v`
/// between the end face `g` and one of the round's faces `F`, crossed there by `F`'s rail.
/// The round ends on the plane through `v` that holds `c` and is otherwise square to the edge
/// (normal `d` less its part along `c`, `d` the edge's direction into the round): `F`'s rail
/// reaches its face's end on `c` there, the other rail is still on its face. `None` where no
/// such edge is crossed by its rail on it, or where that plane is the end face's own (normal
/// `n`; a rail running on there is not a shallow crease's).
fn crease_end(
    r: &Round,
    es: &[EdgeId],
    body: &Brep,
    at: Point3,
    (g, d, n): (FaceId, Vec3, Vec3),
    tol: f64,
) -> Option<Cut> {
    let above = |x: f64, eps: f64| x.partial_cmp(&eps) == Some(std::cmp::Ordering::Greater);
    for e in es.iter().filter(|e| **e != r.edge) {
        let Some(edge) = body.edge(*e) else {
            continue;
        };
        let faces: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
        if !faces.contains(&g) {
            continue;
        }
        let Some(k) = r.faces.iter().position(|f| faces.contains(f)) else {
            continue;
        };
        let (a, b) = (edge.start().point(), edge.end().point());
        let c = b - a;
        let len = c.length();
        if !above(len, tol) {
            continue;
        }
        let c = c * (1.0 / len);
        let m = d - c * d.dot(c);
        let ml = m.length();
        if !above(ml, 1e-6) {
            continue;
        }
        let m = m * (1.0 / ml);
        // the plane through the crease is the end face's own: not a shallow crease
        if !above(m.cross(n).length(), 1e-9) {
            continue;
        }
        // F's rail, through its foot at v along the edge, meets the plane on c
        let o = r.start + *r.feet.get(k)?;
        let dm = d.dot(m);
        if !above(dm.abs(), 1e-9) {
            continue;
        }
        let q = o + d * ((at - o).dot(m) / dm);
        if !near_segment(q, a, b, tol) {
            continue;
        }
        return Some(Cut {
            at,
            normal: m,
            past: None,
            cliff: None,
            on: None,
            gap: None,
        });
    }
    None
}

/// Whether the rail of `r` on face `f` runs off `f` across a cliff at the end vertex `at`
/// of end face `g` (row `BL16-rest`; the pin's cliff overflow, `fillet_cliff_overflow`
/// `cut_fillet_at_open_end`, whose open end is cut by a planar end face): the rail crosses
/// `g`'s plane at `q` on the line of the edge between `f` and `g` at the vertex, and the
/// rail (through `o`) lies past that edge's far end already at the vertex's station, so `f`
/// ends short of the rail there. A rail on `f` at the vertex that only crosses `g`'s plane
/// past the edge's end (a shallow crease, [`crease_end`]) is not off a cliff.
fn off_cliff(
    body: &Brep,
    r: &Round,
    es: &[EdgeId],
    (f, g): (FaceId, FaceId),
    at: Point3,
    (o, q): (Point3, Point3),
    tol: f64,
) -> bool {
    let uu = r.dir.dot(r.dir);
    if uu.partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater) {
        return false;
    }
    let pv = o + r.dir * ((at - o).dot(r.dir) / uu);
    es.iter().filter(|e| **e != r.edge).any(|e| {
        let Some(edge) = body.edge(*e) else {
            return false;
        };
        if !matches!(edge.shape(), EdgeShape::Curve { curve, .. } if matches!(curve, Curve::Line(_)))
        {
            return false;
        }
        let mut faces = edge.fins().map(|x| x.face);
        if !(faces.clone().any(|x| x == f) && faces.any(|x| x == g)) {
            return false;
        }
        let (a, b) = (edge.start().point(), edge.end().point());
        let far = if (a - at).length() <= tol { b } else { a };
        let c = far - at;
        let len2 = c.dot(c);
        if len2 <= tol * tol {
            return false;
        }
        let t = (q - at).dot(c) / len2;
        let off = q - (at + c * t);
        let tv = (pv - at).dot(c) / len2;
        t > 1.0 && off.dot(off) <= tol * tol && tv > 1.0 && (pv - far).length() > tol
    })
}

/// Whether `q` lies on one of the edges `es` at the vertex other than `r`'s own.
fn on_end(body: &Brep, r: &Round, es: &[EdgeId], q: Point3, tol: f64) -> bool {
    es.iter().filter(|e| **e != r.edge).any(|e| {
        body.edge(*e)
            .is_some_and(|e| near_segment(q, e.start().point(), e.end().point(), tol))
    })
}

/// The end face's plane (normal `n`) as the cap of the turned round `r` at `v` (module
/// docs): a plane through the axis ends the region where the edge ends; a plane along the
/// axis is taken only where it leaves the whole section past it at `v` and before it at the
/// edge's other end, so it cuts each circle of the section once between them. Each rail
/// ends on the end face at one of its edges at `v` or is off its face, as for a line.
#[allow(clippy::too_many_arguments)]
fn turned_cap(
    plan: &Plan,
    r: &Round,
    t: &Turned,
    es: &[EdgeId],
    body: &Brep,
    v: VertexId,
    at: Point3,
    n: Vec3,
    tol: f64,
) -> Check<Cut> {
    let angle = t.angle(r, v);
    let other = t.sweep - angle;
    let tangent = t.turn(r.dir, angle);
    let through = n.cross(tangent).length() <= 1e-9;
    if !through && n.dot(t.axis).abs() > 1e-9 {
        return Err(RollWhy::Corner { vertex: v });
    }
    // the side kept: the edge's middle
    let w = r.start - t.centre;
    let mid = t.centre + t.turn(w, 0.5 * t.sweep);
    let side = n.dot(mid - at);
    if side.abs() <= tol {
        return Err(RollWhy::Corner { vertex: v });
    }
    let n = if side > 0.0 { n } else { -n };
    if !through {
        let corners = [Vec3::new(0.0, 0.0, 0.0), r.feet[0], r.feet[1]];
        for c in corners {
            let p = |a: f64| t.centre + t.turn(w + c, a);
            if n.dot(p(angle) - at) > tol || n.dot(p(other) - at) < -tol {
                return Err(RollWhy::Cap { vertex: v });
            }
        }
    }
    for (k, foot) in r.feet.into_iter().enumerate() {
        if off_face(plan, r, k) {
            continue;
        }
        let Some(q) = crossing(t, w + foot, angle, at, n) else {
            return Err(RollWhy::Cap { vertex: v });
        };
        if !on_end(body, r, es, q, tol) {
            return Err(RollWhy::Cap { vertex: v });
        }
    }
    Ok(Cut {
        at,
        normal: n,
        past: None,
        cliff: None,
        on: None,
        gap: None,
    })
}

/// A face of `body` a turned round's region cut (`changes`) that it has no business with:
/// not one of the edge's faces, a face across a face the round is off (where the region runs
/// on to), a face a rail leaves onto (the crease it is cut at), a wall of an opening the rail
/// of a whole turn runs over ([`openings`]), or a face at one of the edge's ends. Its region turns through the material about
/// the axis, so it may reach another feature there (a second hole, a boss), whose faces the
/// trim does not certify.
fn strayed(body: &Brep, plan: &Plan, r: &Round, changes: &Changes) -> Option<FaceId> {
    let faces_of = |e: EdgeId| -> Vec<FaceId> {
        body.edge(e)
            .map_or_else(Vec::new, |x| x.fins().map(|f| f.face).collect())
    };
    let mut ok: Vec<FaceId> = r.faces.to_vec();
    for (k, f) in r.faces.iter().enumerate() {
        if !off_face(plan, r, k) {
            continue;
        }
        if let Some(face) = body.face(*f) {
            for u in face.uses() {
                ok.extend(faces_of(u.record().edge));
            }
        }
    }
    for v in r.ends {
        if let Some(x) = body.vertex(v) {
            for e in x.edges() {
                ok.extend(faces_of(e.id()));
            }
        }
    }
    // the faces a rail leaves onto: the creases the round runs on to and is cut at
    ok.extend(plan.overflows().iter().filter_map(|o| match o {
        Overflow::Leaves { chain, leave, .. } if *chain == r.chain => Some(leave.onto),
        _ => None,
    }));
    ok.extend(openings(body, plan, r));
    let f = &changes.faces;
    f.replaced
        .iter()
        .map(|(id, _)| *id)
        .chain(f.split.iter().map(|s| s.from))
        .chain(f.removed.iter().copied())
        .find(|id| body.face(*id).is_some() && !ok.contains(id))
}

/// The walls of the openings a rail of the whole circle `r` runs over (row `PF676`): the
/// faces across the loop it leaves its face through, where that is another loop than the
/// rounded edge's. Such a rail comes back onto its face through the same loop, and the plan
/// names only the face it left onto: an opening of several walls (two holes that overlap) is
/// left over one and come back to from another, and the round is cut at each.
fn openings(body: &Brep, plan: &Plan, r: &Round) -> Vec<FaceId> {
    if !r.turned.is_some_and(|t| t.whole) {
        return Vec::new();
    }
    let mut out = Vec::new();
    for o in plan.overflows() {
        let Overflow::Leaves { chain, leave, .. } = o else {
            continue;
        };
        let Some(face) = r.faces.get(leave.rail).filter(|_| *chain == r.chain) else {
            continue;
        };
        let Some(face) = body.face(*face) else {
            continue;
        };
        for l in face.loops() {
            let has = |e: EdgeId| l.uses().any(|u| u.record().edge == e);
            if !has(leave.edge) || has(r.edge) {
                continue;
            }
            for u in l.uses() {
                if let Some(x) = body.edge(u.record().edge) {
                    out.extend(x.fins().map(|f| f.face));
                }
            }
        }
    }
    out
}

/// A face of `body` a run-on region (one cut past an end face `pasts`, [`line_cap`]) changed
/// that is none of: the edge's faces, a face at one of the edge's ends, the end face run
/// through, or a face across one of its edges. The run-on carries the round on through the
/// end face to the creases beyond it, the pin's crease trim; a face farther off is another
/// feature the prism reached, which the trim does not take.
fn ran_past(
    body: &Brep,
    r: &Round,
    pasts: &[Option<FaceId>; 2],
    changes: &Changes,
) -> Option<FaceId> {
    if pasts.iter().all(Option::is_none) {
        return None;
    }
    let faces_of = |e: EdgeId| -> Vec<FaceId> {
        body.edge(e)
            .map_or_else(Vec::new, |x| x.fins().map(|f| f.face).collect())
    };
    let mut ok: Vec<FaceId> = r.faces.to_vec();
    for v in r.ends {
        if let Some(x) = body.vertex(v) {
            for e in x.edges() {
                ok.extend(faces_of(e.id()));
            }
        }
    }
    for &g in pasts.iter().flatten() {
        ok.push(g);
        if let Some(face) = body.face(g) {
            for u in face.uses() {
                ok.extend(faces_of(u.record().edge));
            }
        }
    }
    let f = &changes.faces;
    f.replaced
        .iter()
        .map(|(id, _)| *id)
        .chain(f.split.iter().map(|s| s.from))
        .chain(f.removed.iter().copied())
        .find(|id| body.face(*id).is_some() && !ok.contains(id))
}

/// Whether every edge at `v` other than `rounded` is convex.
fn convex_edges_at(
    body: &Brep,
    v: VertexId,
    r: &Round,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let size = r.feet[0].length().max(r.feet[1].length());
    let Some(x) = body.vertex(v) else {
        return Ok(false);
    };
    let mut es: Vec<EdgeId> = x.edges().map(scx_brep::Edge::id).collect();
    es.sort_unstable();
    es.dedup();
    for e in es.into_iter().filter(|e| *e != r.edge) {
        budget.charge(1)?;
        match crate::plan::convex(body, e, size, budget, cx.stop) {
            Ok(true) => {}
            Err(PlanError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
            Err(PlanError::Stopped) => return Err(InsertError::Stopped),
            // a concave edge, or one not read as sharp (smooth, or no bend)
            Ok(false) | Err(_) => return Ok(false),
        }
    }
    Ok(true)
}

/// Whether the plan has `r`'s chain off its `k`th face.
fn off_face(plan: &Plan, r: &Round, k: usize) -> bool {
    let face = r.faces.get(k).copied();
    plan.overflows().iter().any(|o| {
        matches!(o, Overflow::Off { chain, face: f, .. } if *chain == r.chain && face == Some(*f))
    })
}

/// Where the circle about `t`'s axis through `t.centre + w` meets the plane through `at`
/// square to `n`, nearest the angle `near` (from `w`): `None` where it does not.
fn crossing(t: &Turned, w: Vec3, near: f64, at: Point3, n: Vec3) -> Option<Point3> {
    let h = w.dot(t.axis);
    let across = w - t.axis * h;
    let rho = across.length();
    let u = unit(across)?;
    let s = t.axis.cross(u);
    let (a, b) = (rho * u.dot(n), rho * s.dot(n));
    let c = (at - t.centre - t.axis * h).dot(n);
    let amp = fmath::hypot(a, b);
    if amp.is_nan() || amp <= 1e-12 {
        return None;
    }
    let ratio = c / amp;
    if ratio.abs() > 1.0 + 1e-9 {
        return None;
    }
    let phi = fmath::atan2(b, a);
    let delta = fmath::acos(ratio.clamp(-1.0, 1.0));
    let tau = std::f64::consts::TAU;
    let gap = |x: f64| {
        let d = (x - near).rem_euclid(tau);
        d.min(tau - d)
    };
    let (x, y) = (phi + delta, phi - delta);
    let best = if gap(x) <= gap(y) { x } else { y };
    Some(t.centre + t.turn(w, best))
}

/// Whether the rail of `r` through `o` (along `r.dir`) leaves its face before the vertex
/// `at`, `d` pointing from `at` back along the edge: a Leaves of the plan on `r`'s chain
/// with its point on that rail, on the edge's side of `at`.
fn left(plan: &Plan, r: &Round, k: usize, o: Point3, at: Point3, d: Vec3, tol: f64) -> bool {
    let face = r.faces.get(k).copied();
    plan.overflows().iter().any(|ov| match ov {
        Overflow::Off { chain, face: f, .. } if *chain == r.chain => face == Some(*f),
        Overflow::Leaves { chain, leave, .. } if *chain == r.chain => {
            let w = leave.point - o;
            let off = w - r.dir * w.dot(r.dir);
            off.dot(off).sqrt() <= tol + leave.bound && (leave.point - at).dot(d) > tol
        }
        _ => false,
    })
}

/// Whether `q` lies within `tol` of the segment `a`-`b`.
fn near_segment(q: Point3, a: Point3, b: Point3, tol: f64) -> bool {
    let ab = b - a;
    let len2 = ab.dot(ab);
    let t = if len2 > 0.0 {
        ((q - a).dot(ab) / len2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let off = q - (a + ab * t);
    off.dot(off) <= tol * tol
}

/// The mitre plane of `r` and `o` at `v`, certified: `o`'s section is `r`'s mirrored in it.
fn mitre(r: &Round, o: &Round, v: VertexId, at: Point3, tol: f64) -> Check<Cut> {
    // a round on a wall is not mirrored: the walls' circles are not compared
    if r.wall.is_some() || o.wall.is_some() {
        return Err(RollWhy::NotMirror { vertex: v });
    }
    let (d1, rf, rc) = at_end(r, v);
    let (d2, of, oc) = at_end(o, v);
    let Some(m) = unit(d1 - d2) else {
        return Err(RollWhy::NotMirror { vertex: v });
    };
    // a turned round's region ends on the plane through its axis at `v` only: the plane
    // square to its edge there
    for (x, d) in [(r, d1), (o, d2)] {
        if x.turned.is_some() && m.cross(d).length() > 1e-9 {
            return Err(RollWhy::NotMirror { vertex: v });
        }
    }
    let mirror = |x: Vec3| x - m * (2.0 * x.dot(m));
    let near = |a: Vec3, b: Vec3| (a - b).length() <= tol;
    let [fa, fb] = rf.map(mirror);
    let [ga, gb] = of;
    let feet = (near(fa, ga) && near(fb, gb)) || (near(fa, gb) && near(fb, ga));
    let circles = match (rc, oc) {
        (Some((c1, r1)), Some((c2, r2))) => near(mirror(c1), c2) && (r1 - r2).abs() <= tol,
        (None, None) => true,
        _ => false,
    };
    if !(feet && circles) {
        return Err(RollWhy::NotMirror { vertex: v });
    }
    Ok(Cut {
        at,
        normal: m,
        past: None,
        cliff: None,
        on: None,
        gap: None,
    })
}

/// Whether every two rounds' regions are proved apart ([`apart`]), their end cuts `ends`:
/// the Booleans then take each away on its own, in any order.
fn all_apart(
    rounds: &[Round],
    ends: &[[Option<Cut>; 2]],
    gap: f64,
    budget: &mut Budget,
) -> Result<bool, InsertError> {
    let mut seen: Vec<(&Round, [Cut; 2])> = Vec::with_capacity(rounds.len());
    for (r, cuts) in rounds.iter().zip(ends) {
        let [Some(c0), Some(c1)] = *cuts else {
            return Ok(false);
        };
        for (o, theirs) in &seen {
            budget.charge(1)?;
            if !apart((r, &[c0, c1]), (o, theirs), gap) {
                return Ok(false);
            }
        }
        seen.push((r, [c0, c1]));
    }
    Ok(true)
}

/// Whether the regions of two straight rounds, each between its end cuts, are proved apart:
/// - the two are cut by one plane, each kept on its own side (the mitre where they meet, or
///   one planar end face both end on from either side, [`back_to_back`], row `PF989`), so
///   they share a face there and nothing else; or
/// - a plane lies between them, with more than `gap` left. A region lies in the prism on its
///   section's triangle (the edge and its two feet, the round bulging towards the edge) cut
///   at both ends, run-ons past the body among them, so in the hull of that prism's six
///   corners ([`region`] refuses cuts that cross inside it). The normals of both prisms'
///   sides and ends are tried, the corners' heights bounded by intervals.
///
/// A turned round is not read: its region may pass a plane through its axis again.
fn apart((r, rc): (&Round, &[Cut; 2]), (o, oc): (&Round, &[Cut; 2]), gap: f64) -> bool {
    if r.turned.is_some() || o.turned.is_some() || r.wall.is_some() || o.wall.is_some() {
        return false;
    }
    if rc.iter().any(|a| {
        oc.iter()
            .any(|b| (a.at == b.at && a.normal == -b.normal) || back_to_back(a, b, gap))
    }) {
        return true;
    }
    // a turn whose rounds do not mirror: the gap is split by one plane, and outside it each
    // round is on the other's wall's far side ([`uneven`])
    let with = |c: &[Cut; 2], e: EdgeId| c.iter().any(|c| c.gap.is_some_and(|g| g.with == e));
    if with(rc, o.edge) && with(oc, r.edge) {
        return true;
    }
    let sides = |x: &Round, c: &[Cut; 2]| {
        let [a, b] = x.feet;
        [
            c[0].normal,
            c[1].normal,
            x.dir.cross(a),
            x.dir.cross(b),
            x.dir.cross(b - a),
        ]
    };
    sides(r, rc).into_iter().chain(sides(o, oc)).any(|n| {
        let Some(n) = unit(n) else {
            return false;
        };
        let (Some((r0, r1)), Some((o0, o1))) = (heights(r, rc, n), heights(o, oc, n)) else {
            return false;
        };
        r0 - o1 > gap || o0 - r1 > gap
    })
}

/// Bounds on the heights along `n` of the prism on `r`'s section triangle between `cuts`.
fn heights(r: &Round, cuts: &[Cut; 2], n: Vec3) -> Option<(f64, f64)> {
    let iv = |v: Vec3| v.map(Ivl::from);
    let (start, dir, up) = (iv(r.start.to_vec()), iv(r.dir), iv(n));
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for foot in [Vec3::new(0.0, 0.0, 0.0), r.feet[0], r.feet[1]] {
        let q = start + iv(foot);
        for c in cuts {
            // on along the edge from the ridge's point to the cut
            let m = iv(c.normal);
            let t = (iv(c.at.to_vec()) - q).dot(m) / dir.dot(m);
            let h = q.dot(up) + t * dir.dot(up);
            if !h.is_finite() {
                return None;
            }
            (lo, hi) = (lo.min(h.lo), hi.max(h.hi));
        }
    }
    for c in cuts {
        let Some(gap) = c.gap else {
            continue;
        };
        for q in gap.corners(c.at)? {
            let h = iv(q.to_vec()).dot(up);
            (lo, hi) = (lo.min(h.lo), hi.max(h.hi));
        }
    }
    Some((lo, hi))
}

/// The end of the straight round `r` at a turn (`at`) where the round `o`'s wall leans
/// otherwise, so no plane mirrors one onto the other (row `PF837`; the pin's mitre gap, WR-644):
/// `r`'s region ends on `o`'s wall, and past it fills its part of the gap, the points in both
/// rounds' prisms, up to the plane through the crossing of the two blend surfaces.
///
/// That plane is proved to hold the crossing:
/// - two rounds of one radius whose axes meet: two equal cylinders cross in the two planes
///   through the point the axes meet at, square to the axes' plane, that halve their
///   directions. Taken is the one the axes run off from on two sides, by the two edges'
///   directions away from the vertex, so neither the edges' order nor a turn changes it;
/// - two chamfers: the plane through their crossing line and the vertex.
///
/// Taken where the two share one face that turns back at the vertex (each round's foot on it
/// lies past the other's wall), so the two prisms meet only in the gap.
fn uneven(r: &Round, o: &Round, at: Point3, tol: f64) -> Option<Cut> {
    if r.turned.is_some() || o.turned.is_some() || r.wall.is_some() || o.wall.is_some() {
        return None;
    }
    let v = r.ends.into_iter().find(|v| o.ends.contains(v))?;
    let (d1, rf, rc) = at_end(r, v);
    let (d2, of, oc) = at_end(o, v);
    let mut shared = (0..2).flat_map(|i| (0..2).map(move |j| (i, j)));
    let (i, j) = shared.find(|(i, j)| r.faces.get(*i) == o.faces.get(*j))?;
    if shared.any(|(i, j)| r.faces.get(i) == o.faces.get(j)) {
        return None;
    }
    let (rt, rw) = (*rf.get(i)?, *rf.get(1 - i)?);
    let (ot, ow) = (*of.get(j)?, *of.get(1 - j)?);
    // a wall's plane, its normal to the other round's edge, the foot across it past it
    let wall = |d: Vec3, w: Vec3, top: Vec3, other: Vec3| {
        let n = unit(d.cross(w))?;
        let n = if n.dot(other) > 0.0 { n } else { -n };
        (n.dot(other) > 1e-6 && n.dot(top) < -tol).then_some(n)
    };
    let n = wall(d2, ow, ot, d1)?;
    wall(d1, rw, rt, d2)?;
    // the point of the lines p + s d1 and q + t d2 (from the vertex), where they meet
    let meet = |p: Vec3, q: Vec3| {
        let x = d1.cross(d2);
        let x2 = x.dot(x);
        if x2 <= 1e-12 {
            return None;
        }
        let a = p + d1 * ((q - p).cross(d2).dot(x) / x2);
        let b = q + d2 * ((q - p).cross(d1).dot(x) / x2);
        ((a - b).length() <= tol).then_some(a)
    };
    let (m, through) = match (rc, oc) {
        (Some((c1, r1)), Some((c2, r2))) if (r1 - r2).abs() <= f64::EPSILON * r1 => {
            (unit(d1 - d2)?, meet(c1, c2)?)
        }
        (None, None) => {
            let line = d1.cross(rw - rt).cross(d2.cross(ow - ot));
            let m = unit(unit(line)?.cross(meet(rt, ot)?))?;
            (
                if m.dot(d1) > 0.0 { m } else { -m },
                Vec3::new(0.0, 0.0, 0.0),
            )
        }
        _ => return None,
    };
    if !(m.dot(d1) > 1e-6 && m.dot(d2) < -1e-6) {
        return None;
    }
    let longest = (rf.iter().chain(&of)).fold(0.0_f64, |m, f| m.max(f.length()));
    Some(Cut {
        at,
        normal: n,
        past: None,
        cliff: None,
        on: None,
        gap: Some(Gap {
            vertex: v,
            with: o.edge,
            wedge: [Vec3::new(0.0, 0.0, 0.0), ot * 2.0, ow],
            along: d2,
            at: at + through,
            normal: m,
            reach: 3.1 * longest / d1.cross(d2).length(),
        }),
    })
}

/// `slab` with the parts of `r`'s region past its neighbours' walls ([`Gap`]) joined to it.
fn with_gaps(
    r: &Round,
    slab: Brep,
    cuts: &[Cut; 2],
    cx: &mut Cx<'_>,
) -> Result<Check<Brep>, CreaseError> {
    let mut slab = slab;
    for c in cuts {
        let Some(gap) = c.gap else {
            continue;
        };
        let Some(corners) = gap.corners(c.at) else {
            return Ok(Err(RollWhy::Short { edge: r.edge }));
        };
        let rings = oriented(
            &corners,
            vec![
                vec![0, 1, 2],
                vec![3, 4, 5],
                vec![0, 1, 4, 3],
                vec![1, 2, 5, 4],
                vec![2, 0, 3, 5],
            ],
        );
        let wedge = polyhedron(&corners, &rings, cx)
            .map_err(CreaseError::Make)?
            .body;
        slab = boolean(&slab, &wedge, BooleanOp::Union, cx)
            .map_err(CreaseError::Boolean)?
            .body;
    }
    Ok(Ok(slab))
}

/// `r`'s region between `cuts` and the face of it on the round, or the check that refuses.
fn region(
    r: &Round,
    cuts: &[Cut; 2],
    cx: &mut Cx<'_>,
) -> Result<Check<(Brep, FaceId)>, CreaseError> {
    let doc = cx.doc;
    let [fa, fb] = r.feet;
    let size = fa.length().max(fb.length());
    let (Some(ua), Some(ub)) = (unit(fa), unit(fb)) else {
        return Ok(Err(RollWhy::Section));
    };
    // a wall's arc lies within its sagitta of its chord, the foot: that far out along either
    // side of the parallelogram, the sagitta over the sine of the angle between them
    let bulge = match r.wall {
        None => 0.0,
        Some(w) => {
            let chord = r.feet.get(w.k).map_or(0.0, |f| f.length());
            let sag = w.radius - (w.radius * w.radius - 0.25 * chord * chord).max(0.0).sqrt();
            let sin = ua.cross(ub).length();
            if sin.partial_cmp(&1e-9) != Some(core::cmp::Ordering::Greater) {
                return Ok(Err(RollWhy::Section));
            }
            sag / sin
        }
    };
    // a parallelogram about the section, a little wider: the slab's lines along the edge
    let eps = 0.05 * size + bulge;
    let (sa, sb) = (fa.length(), fb.length());
    let quad = [
        ua * -eps + ub * -eps,
        ua * (sa + eps) + ub * -eps,
        ua * (sa + eps) + ub * (sb + eps),
        ua * -eps + ub * (sb + eps),
    ];
    let mut corners = Vec::with_capacity(8);
    let mut ts = [[0.0_f64; 2]; 4];
    for (j, q) in quad.iter().enumerate() {
        let base = r.start + *q;
        for (k, c) in cuts.iter().enumerate() {
            let den = r.dir.dot(c.normal);
            let t = (c.at - base).dot(c.normal) / den;
            if !(den.abs() > 1e-9 && t.is_finite()) {
                return Ok(Err(RollWhy::Short { edge: r.edge }));
            }
            if let Some(slot) = ts.get_mut(j).and_then(|x| x.get_mut(k)) {
                *slot = t;
            }
        }
    }
    // the start cut keeps what is past it along the edge, the end cut what is before it
    for t in &ts {
        let [t0, t1] = *t;
        if (t1 - t0).partial_cmp(&eps) != Some(std::cmp::Ordering::Greater) {
            return Ok(Err(RollWhy::Short { edge: r.edge }));
        }
    }
    for k in 0..2 {
        for (q, t) in quad.iter().zip(&ts) {
            corners.push(r.start + *q + r.dir * t.get(k).copied().unwrap_or(0.0));
        }
    }
    let rings = oriented(
        &corners,
        vec![
            vec![0, 1, 2, 3],
            vec![4, 5, 6, 7],
            vec![0, 1, 5, 4],
            vec![1, 2, 6, 5],
            vec![2, 3, 7, 6],
            vec![3, 0, 4, 7],
        ],
    );
    let slab = polyhedron(&corners, &rings, cx)
        .map_err(CreaseError::Make)?
        .body;
    let slab = match with_gaps(r, slab, cuts, cx)? {
        Ok(slab) => slab,
        Err(why) => return Ok(Err(why)),
    };
    // the section in the frame at the edge's start, x along the first foot
    let Some(frame) = Frame::new(r.start, r.dir, ua) else {
        return Ok(Err(RollWhy::Section));
    };
    let (x, y): (Vec3, Vec3) = (frame.x().into(), frame.y().into());
    let local = |w: Vec3| Point2::new(w.dot(x), w.dot(y));
    let (p, a, b) = (Point2::ORIGIN, local(fa), local(fb));
    let mid = match r.circle {
        Some((c, _)) => {
            let c2 = local(c);
            let (u, w) = (a - c2, b - c2);
            let turn = u.x * w.y - u.y * w.x;
            let sense = if turn > 0.0 {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            Segment::arc(c2, a, b, sense)
        }
        None => Segment::line(a, b),
    };
    // each side from the edge to a foot: a line on a plane, the short arc on a wall
    let side = |k: usize, from: Point2, to: Point2| match r.wall.filter(|w| w.k == k) {
        Some(w) => {
            let c2 = local(w.centre);
            let (u, v) = (from - c2, to - c2);
            let sense = if u.x * v.y - u.y * v.x > 0.0 {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            Segment::arc(c2, from, to, sense)
        }
        None => Segment::line(from, to),
    };
    let segs = vec![side(0, p, a), mid, side(1, b, p)];
    let reg =
        Region::new(segs, Vec::new(), doc.resolution()).map_err(|e| CreaseError::Make(e.into()))?;
    let (lo, hi) = ts
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), t| {
            (lo.min(t[0].min(t[1])), hi.max(t[0].max(t[1])))
        });
    // a gap's part is within its reach of the vertex, along this edge too
    let gaps = cuts.iter().filter_map(|c| c.gap.map(|g| g.reach));
    let pad = 1.0 + gaps.fold(size, f64::max);
    let span = Span::new(Length::from_mm(lo - pad), Length::from_mm(hi + pad));
    let prism = extrude(&reg, &frame, span, cx)
        .map_err(CreaseError::Make)?
        .body;
    let w = boolean(&prism, &slab, BooleanOp::Intersect, cx)
        .map_err(CreaseError::Boolean)?
        .body;
    let round = w
        .faces()
        .find(|f| on_round(r, f.surface(), doc.resolution().approx().mm()));
    let Some(round) = round else {
        return Err(CreaseError::NoRound);
    };
    let id = round.id();
    Ok(Ok((w, id)))
}

/// The turned round `r`'s region (module docs): its section, in the plane through the axis
/// at the edge's start, turned about the axis through the edge's sweep (a whole turn for a
/// whole circle), and kept on the near side of each end cut that is not a plane through the
/// axis (the turn ends on those).
fn turned_region(
    r: &Round,
    t: &Turned,
    cuts: &[Option<Cut>; 2],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Check<(Brep, FaceId)>, CreaseError> {
    let doc = cx.doc;
    let tol = doc.resolution().approx().mm();
    let w = r.start - t.centre;
    let Some(x0) = unit(w - t.axis * w.dot(t.axis)) else {
        return Ok(Err(RollWhy::Section));
    };
    // the region's plane: x out from the axis at the start, y along the axis
    let Some(frame) = Frame::new(t.centre, x0.cross(t.axis), x0) else {
        return Ok(Err(RollWhy::Section));
    };
    let local = |q: Vec3| Point2::new(q.dot(x0), q.dot(t.axis));
    let [fa, fb] = r.feet;
    let (p, a, b) = (local(w), local(w + fa), local(w + fb));
    let mid = match r.circle {
        Some((c, _)) => {
            let c2 = local(w + c);
            let (u, v) = (a - c2, b - c2);
            let sense = if u.x * v.y - u.y * v.x > 0.0 {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            Segment::arc(c2, a, b, sense)
        }
        None => Segment::line(a, b),
    };
    let segs = vec![Segment::line(p, a), mid, Segment::line(b, p)];
    let reg =
        Region::new(segs, Vec::new(), doc.resolution()).map_err(|e| CreaseError::Make(e.into()))?;
    let turn = if t.whole {
        Turn::Full
    } else {
        Turn::Partial {
            from: 0.0,
            to: t.sweep,
        }
    };
    let mut w_body = revolve(&reg, &frame, turn, cx)
        .map_err(CreaseError::Make)?
        .body;
    // each cut along the axis: a box on its kept side, about the region
    let size = fa.length().max(fb.length());
    let big = 2.0 * (t.radius + 2.0 * size) + 1.0;
    for (k, cut) in cuts.iter().enumerate() {
        let Some(c) = cut else {
            continue;
        };
        let end = if k == 0 { 0.0 } else { t.sweep };
        if c.normal.cross(t.turn(r.dir, end)).length() <= 1e-9 {
            continue;
        }
        let n = c.normal;
        let Some(e1) = unit(t.axis.cross(n)).or_else(|| unit(x0.cross(n))) else {
            return Ok(Err(RollWhy::Short { edge: r.edge }));
        };
        let e2 = n.cross(e1);
        let foot = t.centre - n * (t.centre - c.at).dot(n);
        let mut corners = Vec::with_capacity(8);
        for lift in [0.0, big] {
            for (s1, s2) in [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)] {
                corners.push(foot + e1 * (s1 * big) + e2 * (s2 * big) + n * lift);
            }
        }
        let rings = oriented(
            &corners,
            vec![
                vec![0, 1, 2, 3],
                vec![4, 5, 6, 7],
                vec![0, 1, 5, 4],
                vec![1, 2, 6, 5],
                vec![2, 3, 7, 6],
                vec![3, 0, 4, 7],
            ],
        );
        let half = polyhedron(&corners, &rings, cx)
            .map_err(CreaseError::Make)?
            .body;
        w_body = boolean(&w_body, &half, BooleanOp::Intersect, cx)
            .map_err(CreaseError::Boolean)?
            .body;
    }
    // the round's face: the torus (or the chord's cone, plane or cylinder) through the feet
    // and the section's middle, each taken at another angle
    let middle = match r.circle {
        Some((c, rad)) => {
            let m = unit((fa + fb) * 0.5 - c).unwrap_or(fa);
            c + m * rad
        }
        None => (fa + fb) * 0.5,
    };
    let samples =
        [(fa, 0.3), (middle, 0.5), (fb, 0.7)].map(|(f, s)| t.centre + t.turn(w + f, s * t.sweep));
    let mut round = None;
    for f in w_body.faces() {
        let s = f.surface();
        let kind = matches!(
            (s, r.circle),
            (Surface::Torus(_), Some(_))
                | (
                    Surface::Cone(_) | Surface::Plane(_) | Surface::Cylinder(_),
                    None
                )
        );
        if !kind {
            continue;
        }
        let mut on = true;
        for q in samples {
            let d = s
                .invert(q, None, None, budget, cx.stop)
                .map_or(f64::INFINITY, |i| i.foot().distance);
            on &= d <= tol;
        }
        if on {
            round = Some(f.id());
            break;
        }
    }
    let Some(id) = round else {
        return Err(CreaseError::NoRound);
    };
    Ok(Ok((w_body, id)))
}

/// Whether `s` is `r`'s round: its cylinder, or its chord's plane.
fn on_round(r: &Round, s: &Surface, tol: f64) -> bool {
    let [fa, fb] = r.feet;
    match (s, r.circle) {
        (Surface::Cylinder(cy), Some((c, rad))) => {
            let axis: Vec3 = cy.frame().z().into();
            let off = cy.frame().origin() - (r.start + c);
            let across = off - r.dir * off.dot(r.dir);
            axis.cross(r.dir).length() <= 1e-9
                && across.length() <= tol
                && (cy.radius().mm() - rad).abs() <= tol
        }
        (Surface::Plane(p), None) => {
            let n: Vec3 = p.frame().z().into();
            let Some(want) = unit((fb - fa).cross(r.dir)) else {
                return false;
            };
            n.cross(want).length() <= 1e-9
                && (p.frame().origin() - (r.start + fa)).dot(want).abs() <= tol
        }
        _ => false,
    }
}

/// `rings` each turned to run counter-clockwise seen from outside the convex hull of
/// `corners`.
pub(crate) fn oriented(corners: &[Point3], rings: Vec<Vec<usize>>) -> Vec<Vec<usize>> {
    let n = corners.len().max(1) as f64;
    let centre = corners.iter().fold(Vec3::new(0.0, 0.0, 0.0), |acc, c| {
        acc + (*c - Point3::ORIGIN)
    }) / n;
    rings
        .into_iter()
        .map(|mut ring| {
            let pts: Vec<Point3> = ring
                .iter()
                .filter_map(|i| corners.get(*i).copied())
                .collect();
            let mut normal = Vec3::new(0.0, 0.0, 0.0);
            let mut mid = Vec3::new(0.0, 0.0, 0.0);
            for (i, a) in pts.iter().enumerate() {
                let b = pts.get((i + 1) % pts.len()).copied().unwrap_or(*a);
                normal += (*a - Point3::ORIGIN).cross(b - Point3::ORIGIN);
                mid += *a - Point3::ORIGIN;
            }
            let mid = mid / pts.len().max(1) as f64;
            if normal.dot(mid - centre) < 0.0 {
                ring.reverse();
            }
            ring
        })
        .collect()
}

/// The composed Booleans' changes as the blend's own: region `i`'s round face (operand
/// `i + 1`, `table[i]`) is made along its edge, the rest of each region is new, and the
/// regions' coincidences are dropped (the blend has no other operand).
pub(crate) fn own(mut c: Changes, table: &[(FaceId, EdgeId)]) -> Changes {
    let map = |o: &Origin| match *o {
        Origin::Operand(op, Entity::Face(f)) => op
            .index()
            .checked_sub(1)
            .and_then(|i| table.get(i))
            .filter(|(round, _)| *round == f)
            .map_or(Origin::Free, |(_, e)| Origin::Edge(*e)),
        Origin::Operand(..) => Origin::Free,
        o => o,
    };
    let fix = |os: &Origins| Origins::new(os.iter().map(map).collect());
    let taken = |t: &mut Vec<Origin>| {
        let mut out: Vec<Origin> = t.iter().map(map).collect();
        out.sort_unstable();
        out.dedup();
        *t = out;
    };
    for (_, os) in &mut c.faces.created {
        *os = fix(os);
    }
    for (_, os) in &mut c.edges.created {
        *os = fix(os);
    }
    for (_, os) in &mut c.vertices.created {
        *os = fix(os);
    }
    for m in &mut c.faces.merged {
        taken(&mut m.taken);
    }
    for m in &mut c.edges.merged {
        taken(&mut m.taken);
    }
    for m in &mut c.vertices.merged {
        taken(&mut m.taken);
    }
    c.faces.coincident.clear();
    c.edges.coincident.clear();
    c.vertices.coincident.clear();
    c
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)] // test

    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_num::budget::Stop;

    use super::*;

    /// A chamfer of leg 1 under the edge from `x0` to `x0 + 10` along x at `y`, its feet
    /// towards `side` in y and down, cut square at both ends.
    fn chamfer(body: &Brep, x0: f64, y: f64, side: f64) -> (Round, [Cut; 2]) {
        let at = |x: f64| Point3::new(x, y, 0.0);
        let (edge, face) = (body.edges().next().unwrap(), body.faces().next().unwrap());
        let cut = |x: f64, n: f64| Cut {
            at: at(x),
            normal: Vec3::new(n, 0.0, 0.0),
            past: None,
            cliff: None,
            on: None,
            gap: None,
        };
        let r = Round {
            chain: 0,
            edge: edge.id(),
            ask: 0,
            start: at(x0),
            dir: Vec3::new(1.0, 0.0, 0.0),
            feet: [Vec3::new(0.0, side, 0.0), Vec3::new(0.0, 0.0, -1.0)],
            circle: None,
            ends: [edge.start().id(), edge.end().id()],
            faces: [face.id(); 2],
            blend: None,
            turned: None,
            wall: None,
        };
        (r, [cut(x0, 1.0), cut(x0 + 10.0, -1.0)])
    }

    #[test]
    fn regions_that_touch_are_not_apart() {
        let doc = scx_brep::Document::default();
        let (settings, mut scratch) = (Settings::new(), Scratch::new());
        let stop = Stop::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let body = scx_make::block(&Frame::WORLD, [Length::from_mm(1.0); 3], &mut cx)
            .unwrap()
            .body;
        let gap = doc.resolution().zone().mm();
        let one = chamfer(&body, 0.0, 0.0, 1.0);
        let is = |x0: f64, y: f64| {
            let two = chamfer(&body, x0, y, -1.0);
            let got = apart((&one.0, &one.1), (&two.0, &two.1), gap);
            assert_eq!(got, apart((&two.0, &two.1), (&one.0, &one.1), gap));
            got
        };
        // across from each other, their feet 0.5 over, on one line, and past it
        assert!(!is(0.0, 1.5));
        assert!(!is(0.0, 2.0));
        assert!(!is(0.0, 2.0 + 0.5 * gap));
        assert!(is(0.0, 2.0 + 2.0 * gap));
        // end to end
        assert!(!is(10.0, 1.5));
        assert!(is(10.0 + 2.0 * gap, 1.5));
    }
}
