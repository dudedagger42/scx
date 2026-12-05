// Written for solidcorex. Apache-2.0.
//! [`convex_along`]: whether an edge is convex, concave or tangent at every point of it,
//! proved over the whole edge (research 74 §87).
//!
//! [`convex_at`](crate::convex_at) proves the side at one end, [`convex_mid`](crate::convex_mid)
//! at the middle; on a line or circle between analytic faces the side does not change along
//! the edge, so three readings serve. On any other edge they are samples. Where the faces are
//! tangent at an end (two rim tubes crossing on a Steinmetz ellipse: tangent where the tubes
//! leave the top face, concave between), the end reads `Tangent` and the middle `Concave`, and
//! no sample says what lies between.
//!
//! **First, by form.** Where the edge and both faces share a symmetry that carries the edge
//! onto itself, the faces' angle is the same at every point of it, and one reading
//! ([`convex_mid`](crate::convex_mid)) is the answer for all of it: a line whose faces' normals
//! are constant along it (a plane, a cylinder along its ruling, a cone along a ruling through
//! its apex), and a circle whose faces are surfaces of revolution about its own axis (a
//! plane square to it; a cylinder, cone or torus on that axis; a sphere centred on it). A seam,
//! one surface on both sides, has the same normal from each at every point. That is every
//! edge of a rounded block or cylinder, at the cost of one reading.
//!
//! Otherwise this answers from the interior with a certificate. Its first pass, one
//! enclosure per piece of the curve, decides an edge whose faces are not tangent anywhere;
//! only a piece that cannot be decided is split. The edge is cut into pieces; on each,
//! the edge curve is a Taylor model (`along`'s), and through each face's closed-form normal
//! field so are the faces' normals into the material `m_a`, `m_b` and the directions `w_a`,
//! `w_b` from the edge into each face. A piece is
//!
//! - **tangent** where each coordinate of `m_a - m_b` is enclosed below the smooth angle's
//!   chord over `sqrt 3`,
//! - **convex** or **concave** where `w_b . m_a` or `w_a . m_b` is enclosed away from 0, the
//!   other not of the other sign (the knife-edge rule of `convex_at`, over the piece),
//! - otherwise split in two.
//!
//! The side `w_b . m_a` is zero only where the faces are tangent (or fold back on each
//! other), so near a tangent end its enclosure straddles 0 on the piece that holds the end;
//! that piece is decided by the angle instead, once short enough that the normals stay within
//! the smooth angle over it. Every point of the edge lies in a decided piece, so the answer
//! is a proof over the closed edge, ends included, with no sample and no end reading.

use scx_brep::{Brep, EdgeId, EdgeShape, Entity, FaceSide, Fin};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;
use scx_num::vector3d::{Point3, Vec3 as V3};
use scx_surface::Surface;

use crate::along::{Edge, Field, Num, Tm, thresholds};
use crate::error::{BodyqError, BodyqRefusal, BodyqUnsupported};
use crate::joint::{Convexity, convex_mid};

/// How deep a piece is split before the edge is left undecided: `2^-40` of a first piece.
/// A tangent end needs the piece holding it short enough that the normals turn less than
/// the smooth angle over it, about `log2(rate / smooth)` levels (17 on the rounded L's
/// crease); a fold or a side that changes sign without tangency never decides.
const DEPTH: u8 = 40;

/// What an edge's two faces do along all of it.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum ConvexAlong {
    /// Proved at every point: convex, or within the smooth angle; convex somewhere.
    Convex,
    /// Proved at every point: concave, or within the smooth angle; concave somewhere.
    Concave,
    /// Proved at every point: the faces' normals into the material are within the smooth
    /// angle of each other.
    Tangent,
    /// Proved convex over a piece about one parameter and concave over a piece about
    /// another: the side changes along the edge.
    Mixed {
        /// A parameter of the edge's curve where it is convex.
        convex: f64,
        /// A parameter where it is concave.
        concave: f64,
    },
    /// A piece about `at` could not be decided down to the depth: the faces fold back on
    /// each other there, or the side changes without tangency, or the enclosures are too
    /// wide.
    Undecided {
        /// The parameter of the edge's curve.
        at: f64,
    },
    /// A face of the edge does not bound material on exactly one side.
    NoMaterial {
        /// The face.
        face: scx_brep::FaceId,
    },
}

/// One face across the edge: its normal field and the signs that turn the field's `n0`
/// into the face's normal into the material and into its natural normal times the edge's
/// run along its use.
struct Side {
    field: Field,
    /// `m = into * n0`.
    into: f64,
    /// `w = n0 x C' * cross`: the face's natural normal crossed with the edge's direction
    /// along its use.
    cross: f64,
}

/// What one piece's enclosures say.
enum Piece {
    Tangent,
    Convex,
    Concave,
    Open,
}

/// Whether `edge` is convex, concave or tangent along all of it (module docs): the faces
/// across it meet at less than 180 degrees inside the material at every point where they
/// are not within `smooth` (radians, in `(0, pi / 2)`) of tangent, or more, or are tangent
/// everywhere.
///
/// A proof, not a sample: every answer but `Undecided` covers every point of the edge, its
/// ends included. Each piece's enclosure charges one unit to `budget`; a line between two
/// planes is one unit, a crease tangent at its ends about `4 log2(rate / smooth)`.
///
/// # Errors
///
/// Refused for an edge the body does not have, a collapsed edge, an edge with fewer than
/// two faces, a smooth angle out of range ([`Tolerance`](BodyqRefusal::Tolerance)).
/// Unsupported for more than two faces or a NURBS face. Exhausted or cancelled by `budget`
/// and `stop`.
pub fn convex_along(
    body: &Brep,
    edge: EdgeId,
    smooth: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<ConvexAlong, BodyqError> {
    if !(smooth > 0.0 && smooth < core::f64::consts::FRAC_PI_2) {
        return Err(BodyqError::Refused(BodyqRefusal::Tolerance));
    }
    let run = Edge::of(body, edge)?;
    // its normals are read from the faces' fields: a face read through its use is refused
    run.faces.fields()?;
    let e = body
        .edge(edge)
        .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
            entity: Entity::Edge(edge),
        }))?;
    let fins: Vec<Fin> = e.fins().collect();
    let [fa, fb] = match fins.as_slice() {
        [a, b] => [*a, *b],
        _ => {
            return Err(BodyqError::Unsupported(BodyqUnsupported::NonManifold {
                at: Entity::Edge(edge),
            }));
        }
    };
    let side = |fin: Fin| -> Result<Result<Side, ConvexAlong>, BodyqError> {
        let face = body
            .face(fin.face)
            .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
                entity: Entity::Face(fin.face),
            }))?;
        let (front, back) = (
            face.shell(FaceSide::Front).region().is_solid(),
            face.shell(FaceSide::Back).region().is_solid(),
        );
        if front == back {
            return Ok(Err(ConvexAlong::NoMaterial { face: fin.face }));
        }
        let (field, sense) =
            Field::of(face.surface()).ok_or(BodyqError::Unsupported(BodyqUnsupported::Nurbs {
                at: Entity::Face(fin.face),
            }))?;
        let run = if fin.sense == Sense::Forward {
            1.0
        } else {
            -1.0
        };
        Ok(Ok(Side {
            field,
            into: if front { sense } else { -sense },
            cross: sense * run,
        }))
    };
    let sides = match (side(fa)?, side(fb)?) {
        (Ok(a), Ok(b)) => [a, b],
        (Err(c), _) | (_, Err(c)) => return Ok(c),
    };
    let surfaces = [fa, fb].map(|f| body.face(f.face).map(scx_brep::Face::surface));
    if let (EdgeShape::Curve { curve, .. }, [Some(a), Some(b)]) = (e.shape(), surfaces)
        && (a == b || (symmetric(curve, a) && symmetric(curve, b)))
    {
        stop.check()?;
        budget.charge(1)?;
        match convex_mid(body, edge, smooth)? {
            Convexity::Convex => return Ok(ConvexAlong::Convex),
            Convexity::Concave => return Ok(ConvexAlong::Concave),
            Convexity::Tangent => return Ok(ConvexAlong::Tangent),
            Convexity::NoMaterial { face } => return Ok(ConvexAlong::NoMaterial { face }),
            // undecided at the middle (a knife edge): the proof below reads it
            _ => {}
        }
    }
    // The normals are within the smooth angle where `|m_a - m_b| < 2 sin(smooth / 2)`; each
    // coordinate of the difference is held below that over `sqrt 3`, a bound linear in the
    // enclosures' width (the squared length is quadratic in it, and needs pieces far
    // shorter to reach the same angle).
    let (chord2, _) = thresholds(smooth);
    let reach = (Ivl::from(chord2.lo).sqrt() / Ivl::from(3.0).sqrt()).lo;

    let mut stack: Vec<(f64, f64, u8)> = run
        .pieces()
        .into_iter()
        .rev()
        .map(|(lo, hi)| (lo, hi, 0))
        .collect();
    let (mut convex, mut concave): (Option<f64>, Option<f64>) = (None, None);
    while let Some((lo, hi, depth)) = stack.pop() {
        stop.check()?;
        budget.charge(1)?;
        let m = 0.5 * (lo + hi);
        match on_piece(&run, &sides, reach, lo, hi) {
            Piece::Tangent => {}
            Piece::Convex => {
                convex.get_or_insert(m);
            }
            Piece::Concave => {
                concave.get_or_insert(m);
            }
            Piece::Open if depth < DEPTH && lo < m && m < hi => {
                stack.push((m, hi, depth + 1));
                stack.push((lo, m, depth + 1));
            }
            Piece::Open => return Ok(ConvexAlong::Undecided { at: m }),
        }
        if let (Some(convex), Some(concave)) = (convex, concave) {
            return Ok(ConvexAlong::Mixed { convex, concave });
        }
    }
    Ok(match (convex, concave) {
        (Some(_), _) => ConvexAlong::Convex,
        (None, Some(_)) => ConvexAlong::Concave,
        (None, None) => ConvexAlong::Tangent,
    })
}

/// The piece `[lo, hi]`'s verdict from its Taylor models.
fn on_piece(run: &Edge<'_>, sides: &[Side; 2], reach: f64, lo: f64, hi: f64) -> Piece {
    let Some((p, dp)) = run.piece(lo, hi) else {
        return Piece::Open;
    };
    let Some(([gx, gy, gz], [ab, ba])) = measure(sides, p, dp) else {
        return Piece::Open;
    };
    if [gx, gy, gz].iter().all(|g| g.range().mag() < reach) {
        return Piece::Tangent;
    }
    let sign = |x: Tm| {
        let r = x.range();
        if r.lo > 0.0 {
            Some(true)
        } else if r.hi < 0.0 {
            Some(false)
        } else {
            None
        }
    };
    // Both readings are the side; one proved and the other not against it decides.
    match (sign(ab), sign(ba)) {
        (Some(x), Some(y)) if x != y => Piece::Open,
        (Some(true), _) | (_, Some(true)) => Piece::Convex,
        (Some(false), _) | (_, Some(false)) => Piece::Concave,
        (None, None) => Piece::Open,
    }
}

/// `m_a - m_b`'s coordinates, and `w_b . m_a` and `w_a . m_b`, at the curve's point `p`
/// with derivative `dp`; `None` where a field has no direction there.
fn measure<T: Num>(sides: &[Side; 2], p: Vec3<T>, dp: Vec3<T>) -> Option<([T; 3], [T; 2])> {
    let [a, b] = sides;
    let (na, nb) = (a.field.foot(p)?.n0, b.field.foot(p)?.n0);
    let (ma, mb) = (na * T::num(a.into), nb * T::num(b.into));
    let (wa, wb) = (
        na.cross(dp) * T::num(a.cross),
        nb.cross(dp) * T::num(b.cross),
    );
    let gap = ma - mb;
    Some(([gap.x, gap.y, gap.z], [wb.dot(ma), wa.dot(mb)]))
}

/// How far from parallel (as a sine) and from on the axis (relative to the coordinates) two
/// elements may be and still be taken as sharing the symmetry: rounding of exact
/// constructions, far below what moves the faces' angle by the smooth angle.
const SAME: f64 = 1e-9;

/// Whether `surface`'s normal along `curve` is carried with the curve by a motion that maps
/// both onto themselves (module docs): along a line, the normal is constant; about a
/// circle's axis, the surface is one of revolution about it.
fn symmetric(curve: &Curve, surface: &Surface) -> bool {
    let parallel = |a: V3, b: V3| a.cross(b).length() <= SAME;
    // `p` on the line through `o` along the unit `z`
    let on_axis = |p: Point3, o: Point3, z: V3| {
        let d = p - o;
        let scale = 1.0
            + V3::new(p.x, p.y, p.z)
                .length()
                .max(V3::new(o.x, o.y, o.z).length());
        (d - z * d.dot(z)).length() <= SAME * scale
    };
    match curve {
        Curve::Line(l) => {
            let d = l.direction();
            let Some((_, d)) = d.length_and_unit() else {
                return false;
            };
            let d = d.as_vec();
            match surface {
                Surface::Plane(_) => true,
                Surface::Cylinder(c) => parallel(d, c.frame().z().as_vec()),
                Surface::Cone(c) => on_axis(c.pole().point, l.origin(), d),
                _ => false,
            }
        }
        Curve::Circle(k) => {
            let (o, z) = (k.frame().origin(), k.frame().z().as_vec());
            let coaxial = |f: &scx_num::frame::Frame| {
                parallel(z, f.z().as_vec()) && on_axis(f.origin(), o, z)
            };
            match surface {
                Surface::Plane(p) => parallel(z, p.frame().z().as_vec()),
                Surface::Cylinder(c) => coaxial(c.frame()),
                Surface::Cone(c) => coaxial(c.frame()),
                Surface::Torus(t) => coaxial(t.frame()),
                Surface::Sphere(s) => on_axis(s.frame().origin(), o, z),
                _ => false,
            }
        }
        _ => false,
    }
}
