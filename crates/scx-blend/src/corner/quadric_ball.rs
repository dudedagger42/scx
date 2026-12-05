// Written for solidcorex. Apache-2.0.
//! A ball corner beside curved faces (row `PF898`; the pin's `blend_corner/ball.rs`,
//! `classify_ball`, `ball_centre` and `place_ball_contacts`): three rounds of one radius `r`
//! and one convexity, along every edge of a vertex of three faces, each a plane, a cylinder,
//! a cone or a sphere.
//!
//! **The ball.** Its centre `C` is the point `r` from all three faces, on the side the rounds
//! roll on: where the faces' offsets by `r` meet. It touches each face at `C`'s foot on it. The
//! round along the edge of two faces stands, in its section through `C`, on the same ball, so
//! it ends there, on the great circle between the two feet, whatever the round's own surface
//! is: a cylinder, a torus or a net. The corner is the sphere between the three arcs.
//!
//! **The centre.** With two planes it is in closed form: their offsets meet in a line, and the
//! line meets the third face's offset in a quadratic, of which the root nearest the vertex is
//! taken. With one plane or none it is Newton's root from the vertex, and only one that
//! Krawczyk's test proves alone in a box about it ([`krawczyk_region`]).
//!
//! **What holds it to the rounds.** Each foot is looked for on the rails of the two rounds that
//! touch its face, within their runs, and has to be within the corner's reach of both. A rail's
//! run is the part of its trace on the face's own trimmed region, so a foot off the face, or a
//! centre on another sheet of an offset, is refused ([`CornerError::Apart`]).
//!
//! **Where** ([`takes`], the pin's conditions). A cylinder or a sphere has to be wider than the
//! ball by the approximation tolerance, whichever side the ball is on: at its radius the
//! offset is the axis or the centre. The three normals at the vertex have to be independent.
//! The corner of three rounds along lines between planes stays [`super::ball`]'s own, which
//! meets the rounds' axes. A spline face that is one of these kinds only by its shape, which
//! the pin recognises, is not taken, nor is a corner of a sheet, which has no material.

use core::convert::Infallible;

use scx_algo::krawczyk::{Invert, krawczyk_region, newton};
use scx_brep::{Brep, EdgeId, FaceId, FaceSide, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::ring::Ring;
use scx_num::units::Resolution;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::{
    At, CornerError, CornerFace, FaceEnd, SidesFrom, arc, ends_at, equal_sizes, face_at,
    plane_round, size_of, sphere_on,
};
use crate::{Bend, BlendAsk, Corner, CornerKind, Plan};

/// The least triple product of the three faces' unit normals at the vertex (the pin's
/// `EFF_ZERO_SQRT`).
const INDEPENDENT: f64 = 1e-6;

/// Whether the corner is this module's (module docs).
pub(super) fn takes(body: &Brep, plan: &Plan, asks: &[BlendAsk], corner: &Corner) -> bool {
    Faces::of(body, plan, asks, corner).is_some()
}

/// Whether every round at `corner` is along a line between planes.
fn plane_rounds(body: &Brep, corner: &Corner) -> bool {
    corner.blended().iter().all(|&e| plane_round(body, e))
}

/// The three faces, their surfaces with the normals out of the material, and the signed
/// distance along those to the ball's centre.
struct Faces {
    on: [FaceId; 3],
    kinds: [Quadric; 3],
    by: f64,
}

impl Faces {
    /// `None` where the corner is not this module's.
    fn of(body: &Brep, plan: &Plan, asks: &[BlendAsk], corner: &Corner) -> Option<Self> {
        let CornerKind::Meet { bend: Some(bend) } = corner.kind() else {
            return None;
        };
        let edges: &[EdgeId; 3] = corner.blended().try_into().ok()?;
        if !corner.others().is_empty()
            || !equal_sizes(plan, asks, edges)
            || plane_rounds(body, corner)
        {
            return None;
        }
        let r = size_of(plan, asks, edges[0])?.mm();
        let tol = body.resolution().approx().mm();
        if !(r > tol) {
            return None;
        }
        // three faces, each beside two of the edges
        let mut beside: Vec<FaceId> = Vec::with_capacity(6);
        for &e in edges {
            beside.extend(body.edge(e)?.fins().map(|f| f.face));
        }
        beside.sort_unstable();
        let &[a, a2, b, b2, c, c2] = beside.as_slice() else {
            return None;
        };
        if a != a2 || b != b2 || c != c2 || a == b || b == c {
            return None;
        }
        let on = [a, b, c];
        let at = body.vertex(corner.vertex())?.point();
        let of = |f: FaceId| {
            let f = body.face(f)?;
            let kind = Quadric::of(f.surface(), at)?;
            let solid = |side: FaceSide| f.shell(side).region().is_solid();
            match (solid(FaceSide::Front), solid(FaceSide::Back)) {
                (false, true) => Some(kind),
                (true, false) => Some(kind.turned()),
                _ => None,
            }
        };
        let kinds = [of(a)?, of(b)?, of(c)?];
        if kinds
            .iter()
            .any(|k| k.width().is_some_and(|w| !(w > r + tol)))
        {
            return None;
        }
        let [n0, n1, n2] = kinds.map(|k| k.normal(Vec3::new(0.0, 0.0, 0.0)));
        if !(n0?.dot(n1?.cross(n2?)).abs() > INDEPENDENT) {
            return None;
        }
        let by = match bend {
            Bend::Convex => -r,
            Bend::Concave => r,
        };
        Some(Self { on, kinds, by })
    }

    /// The ball's centre and its feet on the three faces, about the vertex.
    fn ball(&self) -> Option<(Vec3, [Vec3; 3])> {
        let off = self.kinds.map(|k| k.offset(self.by));
        let c = centre(&off)?;
        // the offset's normal at the centre is the face's at the foot
        let [n0, n1, n2] = off.map(|k| k.normal(c));
        let foot = |n: Vec3| c - n * self.by;
        Some((c, [foot(n0?), foot(n1?), foot(n2?)]))
    }
}

/// A face's surface about the corner's vertex: its implicit form is zero on it.
#[derive(Debug, Clone, Copy)]
pub(super) enum Quadric {
    /// The plane through `o` of unit normal `n`.
    Plane { o: Vec3, n: Vec3 },
    /// The cylinder (`k = 0`) or cone about `o` along the unit `z`, of radius `r + k h` at the
    /// height `h`; its normal points out for `sign = 1`.
    Round {
        o: Vec3,
        z: Vec3,
        r: f64,
        k: f64,
        sign: f64,
    },
    /// The sphere about `o`, its normal out for `sign = 1`.
    Sphere { o: Vec3, r: f64, sign: f64 },
}

impl Quadric {
    pub(super) fn of(s: &Surface, at: Point3) -> Option<Self> {
        Some(match s {
            Surface::Plane(p) => Self::Plane {
                o: p.frame().origin() - at,
                n: p.frame().z().as_vec(),
            },
            Surface::Cylinder(c) => Self::Round {
                o: c.frame().origin() - at,
                z: c.frame().z().as_vec(),
                r: c.radius().mm(),
                k: 0.0,
                sign: c.sense().sign(),
            },
            // its heights go along the axis its sense gives
            Surface::Cone(c) => Self::Round {
                o: c.frame().origin() - at,
                z: c.frame().z().as_vec() * c.sense().sign(),
                r: c.radius().mm(),
                k: c.slope(),
                sign: c.sense().sign(),
            },
            Surface::Sphere(c) => Self::Sphere {
                o: c.frame().origin() - at,
                r: c.radius().mm(),
                sign: c.sense().sign(),
            },
            _ => return None,
        })
    }

    /// The same surface with its normal the other way.
    pub(super) fn turned(mut self) -> Self {
        match &mut self {
            Self::Plane { n, .. } => *n = -*n,
            Self::Round { sign, .. } | Self::Sphere { sign, .. } => *sign = -*sign,
        }
        self
    }

    /// The radius of a cylinder or a sphere, which the ball's has to be under.
    fn width(&self) -> Option<f64> {
        match *self {
            Self::Round { r, k, .. } => (k == 0.0).then_some(r),
            Self::Sphere { r, .. } => Some(r),
            Self::Plane { .. } => None,
        }
    }

    /// The surface `d` along the normal.
    fn offset(self, d: f64) -> Self {
        match self {
            Self::Plane { o, n } => Self::Plane { o: o + n * d, n },
            Self::Round { o, z, r, k, sign } => {
                // out of the surface is `(1, -k) / sqrt(1 + k^2)` in (radius, height)
                let c = 1.0 / fmath::hypot(1.0, k);
                Self::Round {
                    o: o - z * (sign * d * k * c),
                    z,
                    r: r + sign * d * c,
                    k,
                    sign,
                }
            }
            Self::Sphere { o, r, sign } => Self::Sphere {
                o,
                r: r + sign * d,
                sign,
            },
        }
    }

    /// The implicit form at `x`, and its gradient.
    fn form<T: Ring>(&self, x: [T; 3]) -> (T, [T; 3]) {
        let v = |v: Vec3| [T::lift(v.x), T::lift(v.y), T::lift(v.z)];
        let dot = |a: [T; 3], b: [T; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
        let from = |o: Vec3| {
            let o = v(o);
            [x[0] - o[0], x[1] - o[1], x[2] - o[2]]
        };
        let two = T::lift(2.0);
        match *self {
            Self::Plane { o, n } => (dot(from(o), v(n)), v(n)),
            Self::Round { o, z, r, k, .. } => {
                let (w, z) = (from(o), v(z));
                let h = dot(w, z);
                let rho = T::lift(r) + T::lift(k) * h;
                let along = h + T::lift(k) * rho;
                let g = |i: usize| match (w.get(i), z.get(i)) {
                    (Some(&w), Some(&z)) => two * (w - z * along),
                    _ => T::lift(f64::NAN),
                };
                (dot(w, w) - h * h - rho * rho, [g(0), g(1), g(2)])
            }
            Self::Sphere { o, r, .. } => {
                let w = from(o);
                let r = T::lift(r);
                (dot(w, w) - r * r, w.map(|w| two * w))
            }
        }
    }

    /// The unit normal of the surface through `x` of the same form; `None` on the axis or the
    /// centre, and on a cone's other nappe.
    pub(super) fn normal(&self, x: Vec3) -> Option<Vec3> {
        let sign = match *self {
            Self::Plane { n, .. } => return Some(n),
            Self::Round {
                o, z, r, k, sign, ..
            } => {
                if !(r + k * z.dot(x - o) > 0.0) {
                    return None;
                }
                sign
            }
            Self::Sphere { sign, .. } => sign,
        };
        let (_, [x, y, z]) = self.form([x.x, x.y, x.z]);
        Some(Vec3::new(x, y, z).normalized()?.as_vec() * sign)
    }
}

/// The point where the three surfaces meet by the origin, the corner's vertex (module docs).
fn centre(of: &[Quadric; 3]) -> Option<Vec3> {
    let planes = of.iter().filter_map(|q| match *q {
        Quadric::Plane { o, n } => Some((n, n.dot(o))),
        _ => None,
    });
    let planes: Vec<(Vec3, f64)> = planes.collect();
    let &[(n0, h0), (n1, h1), ..] = planes.as_slice() else {
        return proved(of);
    };
    // the two planes' line, from its point nearest the origin
    let d = n0.cross(n1).normalized()?.as_vec();
    let s = n0.cross(n1).dot(d);
    let p = (n1.cross(d) * h0 + d.cross(n0) * h1) * (1.0 / s);
    if let Some(&(n2, h2)) = planes.get(2) {
        let along = n2.dot(d);
        return (along != 0.0).then(|| p + d * ((h2 - n2.dot(p)) / along));
    }
    let round = of.iter().find(|q| !matches!(q, Quadric::Plane { .. }))?;
    // the form along the line, `a t^2 + 2 b t + c`
    let (a, b, c) = match *round {
        Quadric::Plane { .. } => return None,
        Quadric::Round { o, z, r, k, .. } => {
            let w = p - o;
            let (dz, h) = (d.dot(z), w.dot(z));
            let rho = r + k * h;
            (
                1.0 - dz * dz * (1.0 + k * k),
                w.dot(d) - dz * (h + k * rho),
                w.dot(w) - h * h - rho * rho,
            )
        }
        Quadric::Sphere { o, r, .. } => {
            let w = p - o;
            (1.0, w.dot(d), w.dot(w) - r * r)
        }
    };
    // the root nearer the origin, without cancellation: the line's point is the nearest to
    // the origin, so it is the smaller root
    let disc = b * b - a * c;
    if !(disc >= 0.0) {
        return None;
    }
    let q = -(b + disc.sqrt().copysign(b));
    let t = if q == 0.0 { 0.0 } else { c / q };
    t.is_finite().then(|| p + d * t)
}

/// [`centre`] by Newton's method from the origin, where Krawczyk's test proves the root.
fn proved(of: &[Quadric; 3]) -> Option<Vec3> {
    // the three values, and the columns of their gradients' matrix
    fn system<T: Ring>(of: &[Quadric; 3], x: [T; 3]) -> ([T; 3], [[T; 3]; 3]) {
        let [(f0, g0), (f1, g1), (f2, g2)] = [of[0].form(x), of[1].form(x), of[2].form(x)];
        (
            [f0, f1, f2],
            [
                [g0[0], g1[0], g2[0]],
                [g0[1], g1[1], g2[1]],
                [g0[2], g1[2], g2[2]],
            ],
        )
    }
    let Ok(root) = newton([0.0; 3], |x| Ok::<_, Infallible>(Some(system(of, x))));
    let x = root?;
    let inverse = system(of, x).1.inverse_of_columns()?;
    let Ok(held) = krawczyk_region(
        x,
        inverse,
        |y: [Ivl; 3]| Ok::<_, Infallible>(Some(system(of, y).0)),
        |y| Ok(Some(system(of, y).1)),
    );
    held.map(|_| Vec3::new(x[0], x[1], x[2]))
}

/// Solves the corner at `v` where it is this module's: trims each round's rails at the ball's
/// feet, ends each round on its arc of the ball, and gives the sphere between them. `None`
/// where it is [`super::ball`]'s own.
///
/// # Errors
///
/// [`CornerError::NoBall`] where no ball is found (module docs); [`CornerError::Apart`] where a
/// rail's run passes a foot by more than `reach`; those of the trims and of the ribs.
#[allow(clippy::too_many_arguments)]
pub(super) fn solve(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    all: &mut [Vec<crate::BlendFace>],
    v: VertexId,
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<CornerFace>, CornerError> {
    let corner = plan.corners().iter().find(|c| c.vertex() == v);
    let Some(found) = corner.and_then(|c| Faces::of(body, plan, asks, c)) else {
        return Ok(None);
    };
    let at: Vec<At> = ends_at(all, v);
    let point = body.vertex(v).ok_or(CornerError::Faces)?.point();
    let (c, feet) = found.ball().ok_or(CornerError::NoBall)?;
    let (centre, r) = (point + c, found.by.abs());
    let foot = |f: FaceId| {
        found
            .on
            .iter()
            .zip(feet)
            .find_map(|(g, p)| (*g == f).then_some(point + p))
            .ok_or(CornerError::Faces)
    };
    let sphere = sphere_on(centre, r, &feet.map(|p| p - c))?;
    let mut ribs = Vec::with_capacity(3);
    for (slot, &x) in at.iter().enumerate() {
        let f = face_at(all, x)?;
        let (surface, edge) = (f.surface.clone(), f.edge);
        let net = f.exact.is_none();
        let ends = [foot(f.rails[0].face)?, foot(f.rails[1].face)?];
        for (rail, want) in f.rails.iter_mut().zip(ends) {
            if net {
                crate::turn::trim_net_to(body, rail, x.2, want, reach, res, edge, budget, stop)?;
            } else {
                crate::turn::trim_exact_to(
                    body, &surface, rail, x.2, want, reach, res, edge, budget, stop,
                )?;
            }
        }
        let axis = (ends[0] - centre)
            .cross(ends[1] - centre)
            .normalized()
            .ok_or(CornerError::Shape)?
            .as_vec();
        let (curve, over) = arc(centre, axis, r, ends[0], ends[1])?;
        ribs.push((
            slot,
            scx_surface::pcurve_of(&curve, &sphere, over, res).map_err(CornerError::Pcurve)?,
        ));
        let rib = if net {
            crate::turn::rib_on_net(f, &curve, over, res, budget, stop)?
        } else {
            super::rib_on(f, &curve, over, res)?
        };
        if let Some(end) = f.ends.get_mut(x.2) {
            *end = FaceEnd::Rounded {
                vertex: v,
                slot,
                rib,
            };
        }
    }
    let like = at.first().copied().ok_or(CornerError::Faces)?;
    Ok(Some(CornerFace {
        vertex: v,
        surface: sphere,
        ribs,
        like,
        sides: SidesFrom::Rib,
        contacts: Vec::new(),
        seams: Vec::new(),
        pole: false,
    }))
}

#[cfg(test)]
mod tests;
