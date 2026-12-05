// Written for solidcorex. Apache-2.0.
//! The flat faces a round of a concave straight edge can be carried on past (row `PT204`,
//! the pin's `blend::carried_face`, #3252): for an application that builds a round wider
//! than the flat face beside its edge (a boss's foot on a plate whose face turns into a
//! rounded corner within the round's width) by rounding the edge on the body with that face
//! carried on as a slab behind its plane, and keeping the material the round adds within the
//! face's outline.
//!
//! [`carried_faces`] decides where that construction gives the round the kernel would build
//! on an unbounded face, and measures the slab: the edge is a straight line between two
//! vertices, concave, a face of it is planar, and at each end of the edge a planar face
//! (other than the edge's own) ends the round: one whose plane holds the carried face's
//! normal and crosses the edge no flatter than [`LEAN`]. The slab is what lies behind the
//! face's plane between those two planes, so each of its ends lies in the plane of the face
//! that ends the round there and adds nothing the round could run into. A face square to the
//! edge is such a face for both faces of the edge, and the slab's outline is then a
//! rectangle; a face that leans (the edge ends on a sloped cut) is one for the face of the
//! edge whose normal its plane holds, and the outline's end follows its trace
//! ([`slab_outline`]). The directions are read at the edge's middle; the squareness is
//! compared at [`SQUARE`]. A face is planar as the pin reads it: a plane, or a NURBS surface
//! proved within the body's tolerance of one (its box's diagonal times 1e-9, at least 1e-9),
//! by [`scx_surface::recognize`]'s certificate (row `PF1058`).

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};

use crate::flat::{Halt, proved_plane};
use crate::plan::{Bend, Character, character};
use crate::query::outward;
use crate::{PlanError, TraceError};

/// How far from 0 the cosine between two directions may be for them to be square to each
/// other: the edge and the normal of a face it lies in, the carried face's normal and that
/// of a face whose plane holds it.
pub const SQUARE: f64 = 1e-9;

/// The least cosine between the edge and the normal of a face that ends the round: such a
/// face leans at most 60 degrees from square to the edge, so its trace in the carried face's
/// plane runs at most √3 along the edge for each unit across it.
pub const LEAN: f64 = 0.5;

/// Why [`carried_faces`], [`slab_outline`] or [`past_edge_outline`] gave no answer.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum CarryError {
    /// A radius or room not finite and positive, or a length, trace or reach not finite.
    Argument,
    /// The edge is not read: its convexity or its faces' normals at its middle.
    Read(PlanError),
}

impl CarryError {
    /// What kind of failure.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Argument => ErrorKind::Refused,
            Self::Read(e) => e.kind(),
        }
    }

    fn read(edge: EdgeId, cause: TraceError) -> Self {
        Self::Read(match cause {
            TraceError::Exhausted(x) => PlanError::Exhausted(x),
            TraceError::Stopped => PlanError::Stopped,
            cause => PlanError::Read { edge, cause },
        })
    }
}

impl core::fmt::Display for CarryError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Argument => write!(f, "a measure of the slab is not finite (or not positive)"),
            Self::Read(e) => write!(f, "the edge is not read: {e}"),
        }
    }
}

/// A flat face of a concave straight edge and the slab that carries it on.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CarriedFace {
    /// The flat face.
    pub face: FaceId,
    /// The edge's start vertex: the origin of the slab's frame.
    pub origin: Point3,
    /// The unit direction of the edge, from its start to its end.
    pub along: Vec3,
    /// The unit direction in the face's plane square to the edge, with `along` × `across`
    /// the face's outward normal.
    pub across: Vec3,
    /// The slab's outline in (`along`, `across`) from `origin` ([`slab_outline`]): the edge
    /// from the first side to the second, `reach` to either side across it (less on a side
    /// where the ends' traces close on each other), each end along the trace of the face
    /// that ends the round there. A rectangle between square ends.
    pub outline: [[f64; 2]; 4],
    /// The edge's length: how far along it the slab's end lies from its start, on the edge's
    /// line.
    pub length: f64,
    /// How far along the edge the slab's start and its end run for each unit across it: the
    /// traces of the faces that end the round there, 0 for a face square to the edge.
    pub ends: [f64; 2],
    /// The slab's extent along the outward normal: from `-reach` to the face's plane.
    pub depth: [f64; 2],
    /// How far the slab reaches behind the plane and to either side of the edge, and how
    /// far to either side of the plane the face's outline is to be carried: four times the
    /// body's diagonal and the radius together, past everything the round can touch.
    pub reach: f64,
    /// Which way along `across` from the edge's line the other face's material stands, in
    /// the face's plane (`1.0` or `-1.0`): against the other face's outward normal, the edge
    /// being concave.
    pub other_side: f64,
}

impl CarriedFace {
    /// The outline of the region past the edge's line on the other face's side of it, out
    /// to `room` from the line ([`past_edge_outline`]).
    ///
    /// # Errors
    ///
    /// As [`past_edge_outline`].
    pub fn past_edge(&self, room: f64) -> Result<[[f64; 2]; 4], CarryError> {
        past_edge_outline(self.length, self.ends, &self.outline, self.other_side, room)
    }
}

/// The quadrilateral between a slab's two ends from `from` to `to` across the edge, in
/// (`along`, `across`) from the edge's start: the start's corner at `from`, the end's, the
/// end's at `to`, the start's. The start follows the trace `along = start · across` and the
/// end `along = length + end · across`.
fn band(length: f64, [start, end]: [f64; 2], from: f64, to: f64) -> [[f64; 2]; 4] {
    // between square ends (both traces 0) these are exactly 0 and `length`
    let first = |across: f64| 0.0 + start * across;
    let last = |across: f64| length + end * across;
    [
        [first(from), from],
        [last(from), from],
        [last(to), to],
        [first(to), to],
    ]
}

/// The outline of the slab that carries a face on past an edge of length `length`, in the
/// face's plane: (`along`, `across`) from the edge's start, as [`CarriedFace::outline`]
/// lists it (the start's side at `-across`, the end's, the end's at `+across`, the
/// start's). The slab's start follows the trace `along = start · across` of the face that
/// ends the round there and its end `along = length + end · across` (`start` and `end` are 0
/// for faces square to the edge), out to `reach` on either side.
///
/// Where the traces close on each other on a side they cross `length / |end - start|` from
/// the edge's line, and the slab has nothing past there. On that side it reaches half way
/// from `need` (how far from the edge's line the blend touches the face) to the crossing, so
/// it is past the blend's contact line and short of the crossing by as much. `None` where
/// the crossing is no further than `need`: the blend's contact line has no room between the
/// two faces.
///
/// # Errors
///
/// [`CarryError::Argument`] for an argument that is not finite.
pub fn slab_outline(
    length: f64,
    start: f64,
    end: f64,
    need: f64,
    reach: f64,
) -> Result<Option<[[f64; 2]; 4]>, CarryError> {
    if ![length, start, end, need, reach]
        .iter()
        .all(|x| x.is_finite())
    {
        return Err(CarryError::Argument);
    }
    let closing = end - start;
    // how far the slab reaches at -across and at +across
    let mut sides = [reach, reach];
    if closing != 0.0 {
        let crossing = length / closing.abs();
        if crossing <= need {
            return Ok(None);
        }
        let side = usize::from(closing < 0.0);
        if let Some(s) = sides.get_mut(side) {
            *s = reach.min(0.5 * (need + crossing));
        }
    }
    let [low, high] = sides;
    Ok(Some(band(length, [start, end], -low, high)))
}

/// The outline of the region past the edge's line on the other face's side of it, for a
/// slab of outline `outline` ([`slab_outline`]) on an edge of length `length` whose ends run
/// `ends` along the edge for each unit across it: between the slab's two ends, from the
/// edge's line out to `room`, or to where the slab stops if that is nearer, on the side
/// `other_side` (`1.0` or `-1.0` along `across`). In (`along`, `across`) from the edge's
/// start, as [`slab_outline`] lists it. What a blend adds over the other face lies here, not
/// over the carried face's outline.
///
/// # Errors
///
/// [`CarryError::Argument`] for a `room` that is not finite and positive, or another
/// argument that is not finite.
pub fn past_edge_outline(
    length: f64,
    ends: [f64; 2],
    outline: &[[f64; 2]; 4],
    other_side: f64,
    room: f64,
) -> Result<[[f64; 2]; 4], CarryError> {
    let finite = [length, ends[0], ends[1], other_side]
        .iter()
        .chain(outline.iter().flatten())
        .all(|x| x.is_finite());
    if !(finite && room.is_finite() && room > 0.0) {
        return Err(CarryError::Argument);
    }
    // the slab reaches from `low` (negative) to `high` across the edge
    let [[_, low], _, [_, high], _] = *outline;
    let (from, to) = if other_side > 0.0 {
        (0.0, room.min(high))
    } else {
        (-room.min(-low), 0.0)
    };
    Ok(band(length, ends, from, to))
}

/// How far along a trace runs for each unit across, for the planar face at the vertex `v`
/// that ends a round carried on past the face of normal `normal`: a face other than `own`
/// whose plane holds `normal` ([`SQUARE`]) and crosses the edge no flatter than [`LEAN`]; of
/// several, the nearest to square. A face square to the edge ([`SQUARE`]) has the trace 0
/// exactly, not its normal's rounding, so the slab between square ends is the rectangle to
/// the last bit. `None` without one.
fn end_trace(
    body: &Brep,
    v: VertexId,
    own: [FaceId; 2],
    frame: [Vec3; 3],
    (tol, budget, stop): (f64, &mut Budget, &Stop),
) -> Result<Option<f64>, CarryError> {
    let [along, across, normal] = frame;
    let Some(vx) = body.vertex(v) else {
        return Ok(None);
    };
    let mut faces: Vec<FaceId> = vx
        .edges()
        .flat_map(|e| e.fins().map(|fin| fin.face))
        .filter(|f| !own.contains(f))
        .collect();
    faces.sort_unstable();
    faces.dedup();
    let mut best: Option<f64> = None;
    for f in faces {
        let Some(n) = planar(body, f, tol, budget, stop)? else {
            continue;
        };
        let lean = n.dot(along);
        if lean.abs() > 1.0 - SQUARE {
            return Ok(Some(0.0));
        }
        if n.dot(normal).abs() > SQUARE || lean.abs() < LEAN {
            continue;
        }
        let trace = -n.dot(across) / lean;
        if best.is_none_or(|least| trace.abs() < least.abs()) {
            best = Some(trace);
        }
    }
    Ok(best)
}

/// The unit normal (either way) of `face`'s plane: a plane as it is, or a NURBS surface
/// proved within `tol` of one ([`proved_plane`], the pin's `is_planar` within `tol`). `None`
/// for another surface.
fn planar(
    body: &Brep,
    face: FaceId,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec3>, CarryError> {
    let Some(acc) = Accuracy::new(Length::from_mm(tol)) else {
        return Ok(None);
    };
    match proved_plane(body, face, acc, budget, stop) {
        Ok(p) => Ok(p.map(|p| Vec3::from(p.frame().z()))),
        Err(Halt::Exhausted(x)) => Err(CarryError::Read(PlanError::Exhausted(x))),
        Err(Halt::Stopped) => Err(CarryError::Read(PlanError::Stopped)),
    }
}

/// The flat faces of the straight concave edge `edge` that a round of radius `radius` can be
/// carried on past, each with its slab, in the edge's fin order. None where the construction
/// does not apply: an edge that is not a straight line between two vertices, not between two
/// faces, or not concave; a face of it that is not planar; an end of the edge without a
/// planar face that ends the round for that face ([`LEAN`]); ends whose traces cross within
/// the round's contact line ([`slab_outline`]). `radius` is how far the blend reaches from
/// the edge: the contact line of a round lies `radius` times the tangent of half the angle
/// between the two faces' normals from it, and no blend is taken to touch the face further
/// off than the larger of the two.
///
/// The work is the edge's convexity and two foot inversions at its middle, then the planes
/// of the faces at its two vertices.
///
/// # Errors
///
/// [`CarryError::Argument`] for a radius that is not finite and positive;
/// [`CarryError::Read`] where the edge's convexity or its faces' normals are not read, the
/// budget runs out or the call is stopped.
pub fn carried_faces(
    body: &Brep,
    edge: EdgeId,
    radius: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<CarriedFace>, CarryError> {
    if !(radius.is_finite() && radius > 0.0) {
        return Err(CarryError::Argument);
    }
    let Some(e) = body.edge(edge) else {
        return Err(CarryError::read(edge, TraceError::NoEdge { edge }));
    };
    let [start, end] = e.ends();
    if start == end {
        return Ok(Vec::new());
    }
    let fins: Vec<_> = e.fins().collect();
    if !matches!(fins.as_slice(), [a, b] if a.face != b.face) {
        return Ok(Vec::new());
    }
    let (Some(s), Some(t)) = (body.vertex(start), body.vertex(end)) else {
        return Ok(Vec::new());
    };
    let (origin, tip) = (s.point(), t.point());
    let span = tip - origin;
    let length = span.length();
    if !(length > 0.0 && length.is_finite()) {
        return Ok(Vec::new());
    }
    let along = span / length;
    let Some(size) = body
        .bounding_box()
        .map(|b| (b.max() - b.min()).length())
        .filter(|s| *s > 0.0 && s.is_finite())
    else {
        return Ok(Vec::new());
    };
    let tol = (size * 1e-9).max(1e-9);
    // a straight line, whatever curve it is kept as (a NURBS line too)
    let straight = match e.shape() {
        EdgeShape::Curve { curve, interval } => curve.line_within(*interval, tol).is_some(),
        EdgeShape::Collapsed => false,
    };
    if !straight {
        return Ok(Vec::new());
    }
    match character(body, edge, radius, budget, stop) {
        Ok(Character::Sharp(Bend::Concave)) => {}
        Ok(_) | Err(PlanError::NoBend { .. }) => return Ok(Vec::new()),
        Err(x) => return Err(CarryError::Read(x)),
    }
    let sides = outward(body, edge, budget, stop).map_err(|x| CarryError::read(edge, x))?;
    let own = sides.map(|(f, _)| f);
    let reach = 4.0 * (size + radius);
    let mut out = Vec::new();
    let [first, second] = sides;
    for ((face, normal), (_, other)) in [(first, second), (second, first)] {
        let across = normal.cross(along);
        let other_side = if other.dot(across) < 0.0 { 1.0 } else { -1.0 };
        if planar(body, face, tol, budget, stop)?.is_none() || normal.dot(along).abs() > SQUARE {
            continue;
        }
        // the face that ends the round at each end of the edge, for this face
        let frame = [along, across, normal];
        let at_start = end_trace(body, start, own, frame, (tol, budget, stop))?;
        let at_end = end_trace(body, end, own, frame, (tol, budget, stop))?;
        let (Some(at_start), Some(at_end)) = (at_start, at_end) else {
            continue;
        };
        // the contact line of a round between faces whose normals are an angle apart lies
        // the radius times the tangent of half that angle from the edge
        let cos = normal.dot(other).clamp(-1.0, 1.0);
        let half_tan = ((1.0 - cos) / (1.0 + cos).max(f64::MIN_POSITIVE)).sqrt();
        let need = radius * half_tan.max(1.0);
        let Some(outline) = slab_outline(length, at_start, at_end, need, reach)? else {
            continue;
        };
        out.push(CarriedFace {
            face,
            origin,
            along,
            across,
            outline,
            length,
            ends: [at_start, at_end],
            depth: [-reach, 0.0],
            reach,
            other_side,
        });
    }
    Ok(out)
}
