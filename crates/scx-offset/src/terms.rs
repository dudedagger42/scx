// Written for solidcorex. Apache-2.0.
//! The inward sharp shell of a body read as a union of terms of its faces' sides
//! (research 80 `OF15`): where the face-by-face offset changes topology on a body with a
//! concave edge, so it is not the intersection of its sides (`regions`), not revolved and not
//! a prism.
//!
//! Each face's surface bounds a side `L_f` on its material side: a plane's half-space, the
//! inside or outside of a cylinder, cone or sphere. At a convex edge the body is locally
//! `L_f ∩ L_g`; at a concave one `L_f ∪ L_g`. So the body is read as the union of the terms
//! `T_D = ∩ L_f (f ∉ D)`, one per way `D` of dropping one side of every concave edge
//! (Shapiro and Vossler's construction of a body as a Boolean of its faces' half-spaces,
//! restricted to the faces' own sides: no separating half-space is added).
//!
//! **Certificate.** A term is kept only when the Boolean proves it inside the body
//! (`T − body` empty), and the reading only when the kept terms cover it (`body − ∪ T`
//! empty). Then `body = ∪ T` exactly, each side read once per term. Both are topological
//! (the result has no face), not comparisons of volume. Points of the body's own boundary
//! are tried first ([`Samples`]): they only drop a term or give up the reading, where the
//! Boolean would leave a remainder.
//!
//! **Cavity.** The sharp inward offset by the wall is the same union with every closed
//! face's side moved by the wall into the material: a moved side meets its neighbours by
//! extension (∩ at a convex edge, ∪ at a concave one), and a face whose moved side no
//! longer reaches the body's moved boundary drops out (a step face that vanishes). An open
//! face's side is dropped from the cavity (a plane, with a sphere or ring torus in the body, is moved out
//! instead), so the cavity runs out through it; it must hold
//! the whole body (in no concave edge, so in every term). The shell is the body less the
//! cavity.
//!
//! A body that needs a side no face lies on (a cylinder face that is half a turn, its ends
//! tangent to planes) fails the certificate, and the caller keeps its refusal: never a
//! wrong body. Every side is a plane, cylinder, cone, sphere or ring torus; at most [`MAX_CONCAVE`] concave
//! edge pairs (so at most 16 terms). Every Boolean failure gives `None`.

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{BodyqError, ConvexAlong, convex_along};
use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, EdgeShape, Face, FaceId, Fin};
use scx_make::{block, cone, cylinder, sphere, torus};
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::error::OffsetError;
use crate::regions::outward;
use crate::round::fins;
use crate::shell::{Shelled, solid_boolean as boolean};

/// The angle below which two faces are tangent (no convexity).
const SMOOTH: f64 = 1e-4;

/// The most concave side pairs read (`2^4` terms at most).
const MAX_CONCAVE: usize = 4;

/// A face's side, its material where the inequality holds. `own` is the face's frame, whose
/// seam a solid of the side then has: in a body with a sphere face, for the solids compared
/// with the body itself. The curve two round sides meet in is then parted where the body's
/// edge is, and no end of one lies inside the other, which the Boolean does not read on a
/// traced curve. A moved side has none.
#[derive(Debug, Clone, Copy)]
enum Side {
    /// `(q - p) . n <= 0`, `n` the unit normal away from the material.
    Plane { p: Point3, n: Vec3 },
    /// Inside (`inside`) or outside the round of radius `r0 + k v` about the axis through
    /// `o` along the unit `z`, `v = (q - o) . z`.
    Round {
        o: Point3,
        z: Vec3,
        r0: f64,
        k: f64,
        inside: bool,
        own: Option<Frame>,
    },
    /// Inside (`inside`) or outside the ball of radius `r` about `o`.
    Ball {
        o: Point3,
        r: f64,
        inside: bool,
        own: Option<Frame>,
    },
    /// Inside (`inside`) or outside the ring torus whose tube of radius `minor` circles the
    /// axis through `o` along the unit `z` at `major`.
    Ring {
        o: Point3,
        z: Vec3,
        major: f64,
        minor: f64,
        inside: bool,
        own: Option<Frame>,
    },
}

impl Side {
    /// The side moved by `w > 0` into its material.
    fn moved(self, w: f64) -> Self {
        match self {
            Self::Plane { p, n } => Self::Plane { p: p - n * w, n },
            Self::Round {
                o,
                z,
                r0,
                k,
                inside,
                ..
            } => {
                let dr = w * (1.0 + k * k).sqrt();
                Self::Round {
                    o,
                    z,
                    r0: if inside { r0 - dr } else { r0 + dr },
                    k,
                    inside,
                    own: None,
                }
            }
            Self::Ball { o, r, inside, .. } => Self::Ball {
                o,
                r: if inside { r - w } else { r + w },
                inside,
                own: None,
            },
            Self::Ring {
                o,
                z,
                major,
                minor,
                inside,
                ..
            } => Self::Ring {
                o,
                z,
                major,
                minor: if inside { minor - w } else { minor + w },
                inside,
                own: None,
            },
        }
    }

    /// Forgets the face's frame.
    const fn unframe(&mut self) {
        if let Self::Round { own, .. } | Self::Ball { own, .. } | Self::Ring { own, .. } = self {
            *own = None;
        }
    }

    /// How far inside the side `q` lies (negative outside it).
    fn depth(&self, q: Point3) -> f64 {
        let signed = |d: f64, inside: bool| if inside { d } else { -d };
        match *self {
            Self::Plane { p, n } => -(q - p).dot(n),
            Self::Round {
                o,
                z,
                r0,
                k,
                inside,
                ..
            } => {
                let d = q - o;
                let v = d.dot(z);
                let rho = (d - z * v).length();
                signed((r0 + k * v - rho) / (1.0 + k * k).sqrt(), inside)
            }
            Self::Ball { o, r, inside, .. } => signed(r - (q - o).length(), inside),
            Self::Ring {
                o,
                z,
                major,
                minor,
                inside,
                ..
            } => {
                let d = q - o;
                let v = d.dot(z);
                let rho = (d - z * v).length();
                signed(minor - scx_num::fmath::hypot(rho - major, v), inside)
            }
        }
    }

    /// Whether `self` and `other` are one side, to `tol`.
    fn same(&self, other: &Self, tol: f64) -> bool {
        let par = |a: Vec3, b: Vec3| a.cross(b).length() <= 1e-12 && a.dot(b) > 0.0;
        match (*self, *other) {
            (Self::Plane { p, n }, Self::Plane { p: q, n: m }) => {
                par(n, m) && (q - p).dot(n).abs() <= tol
            }
            (
                Self::Round {
                    o,
                    z,
                    r0,
                    k,
                    inside,
                    ..
                },
                Self::Round {
                    o: o2,
                    z: z2,
                    r0: r2,
                    k: k2,
                    inside: i2,
                    ..
                },
            ) => {
                let d = o2 - o;
                let along = d.dot(z);
                inside == i2
                    && par(z, z2)
                    && (d - z * along).length() <= tol
                    && (k - k2).abs() <= 1e-12
                    && (r0 + k * along - r2).abs() <= tol
            }
            (
                Self::Ball { o, r, inside, .. },
                Self::Ball {
                    o: o2,
                    r: r2,
                    inside: i2,
                    ..
                },
            ) => inside == i2 && (o2 - o).length() <= tol && (r - r2).abs() <= tol,
            (
                Self::Ring {
                    o,
                    z,
                    major,
                    minor,
                    inside,
                    ..
                },
                Self::Ring {
                    o: o2,
                    z: z2,
                    major: m2,
                    minor: n2,
                    inside: i2,
                    ..
                },
            ) => {
                inside == i2
                    && (par(z, z2) || par(z, -z2))
                    && (o2 - o).length() <= tol
                    && (major - m2).abs() <= tol
                    && (minor - n2).abs() <= tol
            }
            _ => false,
        }
    }
}

/// The side face `face` bounds; `None` for a surface other than a plane, cylinder, cone,
/// sphere or ring torus.
fn side_of(face: Face<'_>) -> Option<Side> {
    let (q, n) = outward(face)?;
    // A cone's `v` runs along its frame's z times its sense (a reversed cone's runs down
    // that z), and its radius is `r0 + k v`: the side's axis is that direction.
    let (frame, r0, k, sense) = match face.surface() {
        Surface::Plane(_) => return Some(Side::Plane { p: q, n }),
        Surface::Cylinder(c) => (*c.frame(), c.radius().mm(), 0.0, 1.0),
        Surface::Cone(c) => (*c.frame(), c.radius().mm(), c.slope(), c.sense().sign()),
        Surface::Sphere(s) => {
            let o = s.frame().origin();
            return Some(Side::Ball {
                o,
                r: s.radius().mm(),
                inside: (q - o).dot(n) > 0.0,
                own: Some(*s.frame()),
            });
        }
        // A ring torus (no pole): inside its tube where the outward normal points away from
        // the tube's circle.
        Surface::Torus(k) if k.pole().is_none() => {
            let f = *k.frame();
            let (o, z, major) = (f.origin(), f.z().as_vec(), k.major().mm());
            let d = q - o;
            let radial = d - z * d.dot(z);
            let centre = o + radial.normalized()?.as_vec() * major;
            return Some(Side::Ring {
                o,
                z,
                major,
                minor: k.minor().mm(),
                inside: (q - centre).dot(n) > 0.0,
                own: Some(f),
            });
        }
        _ => return None,
    };
    let (o, z) = (frame.origin(), frame.z().as_vec() * sense);
    let radial = (q - o) - z * (q - o).dot(z);
    Some(Side::Round {
        o,
        z,
        r0,
        k,
        inside: radial.dot(n) > 0.0,
        own: Some(frame),
    })
}

/// Whether every fin is a sphere face's.
fn on_sphere(body: &Brep, mut fins: impl Iterator<Item = Fin>) -> bool {
    fins.all(|f| {
        body.face(f.face)
            .is_some_and(|f| matches!(f.surface(), Surface::Sphere(_)))
    })
}

/// A frame at `origin` with the unit `z`.
fn frame_along(origin: Point3, z: Vec3) -> Option<Frame> {
    let hint = if z.x.abs() < 0.9 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    Frame::new(origin, z, hint)
}

/// The box `bx` as a block.
fn box_solid(bx: &Extent3d, cx: &mut Cx<'_>) -> Option<Brep> {
    let (lo, hi) = (bx.min(), bx.max());
    let fr = frame_along(lo, Vec3::new(0.0, 0.0, 1.0))?;
    let size = [hi.x - lo.x, hi.y - lo.y, hi.z - lo.z].map(Length::from_mm);
    block(&fr, size, cx).ok().map(|m| m.body)
}

/// What a side holds of the box.
enum Piece {
    /// Nothing of it (a round wholly past its apex).
    Empty,
    /// A solid covering the side's part of the box.
    Solid(Brep),
}

/// A solid holding exactly the side `s`'s part of the box `bx` (of half-diagonal `big`);
/// `None` when it does not build.
fn side_solid(s: Side, bx: &Extent3d, big: f64, cx: &mut Cx<'_>) -> Option<Piece> {
    match s {
        Side::Plane { p, n } => {
            let fr = frame_along(p, -n)?;
            let (x, y) = (fr.x().as_vec(), fr.y().as_vec());
            let fr = Frame::new(p - x * big - y * big, -n, x)?;
            let size = Length::from_mm(2.0 * big);
            block(&fr, [size; 3], cx).ok().map(|m| Piece::Solid(m.body))
        }
        Side::Round {
            o,
            z,
            r0,
            k,
            inside,
            own,
        } => {
            let (lo, hi) = (bx.min(), bx.max());
            let mut v = [f64::INFINITY, f64::NEG_INFINITY];
            for i in 0..8 {
                let c = Point3::new(
                    if i & 1 == 0 { lo.x } else { hi.x },
                    if i & 2 == 0 { lo.y } else { hi.y },
                    if i & 4 == 0 { lo.z } else { hi.z },
                );
                let a = (c - o).dot(z);
                v = [v[0].min(a), v[1].max(a)];
            }
            let (mut a, mut b) = (v[0] - 1.0, v[1] + 1.0);
            let r = |t: f64| r0 + k * t;
            let floor = cx.doc.resolution().zone().mm();
            // Keep the nappe where the radius is positive; an end at the apex is a point.
            let mut apex = [false; 2];
            if k != 0.0 {
                let va = -r0 / k;
                if va > a && va < b {
                    if k > 0.0 {
                        a = va;
                        apex[0] = true;
                    } else {
                        b = va;
                        apex[1] = true;
                    }
                }
            }
            let inner = if r(a).max(r(b)) <= floor || b - a <= floor {
                None
            } else {
                let fr = match own {
                    Some(f) => Frame::new(o + z * a, z, f.x().as_vec())?,
                    None => frame_along(o + z * a, z)?,
                };
                let h = Length::from_mm(b - a);
                let made = if k == 0.0 {
                    cylinder(&fr, Length::from_mm(r0), h, cx).ok()?.body
                } else {
                    let end = |t: f64, at: bool| Length::from_mm(if at { 0.0 } else { r(t) });
                    cone(&fr, [end(a, apex[0]), end(b, apex[1])], h, cx)
                        .ok()?
                        .body
                };
                Some(made)
            };
            held(inner, inside, bx, cx)
        }
        Side::Ball { o, r, inside, own } => {
            let inner = if r <= cx.doc.resolution().zone().mm() {
                None
            } else {
                let fr = match own {
                    Some(f) => f,
                    None => frame_along(o, Vec3::new(0.0, 0.0, 1.0))?,
                };
                Some(sphere(&fr, Length::from_mm(r), cx).ok()?.body)
            };
            held(inner, inside, bx, cx)
        }
        Side::Ring {
            o,
            z,
            major,
            minor,
            inside,
            own,
        } => {
            let inner = if minor <= cx.doc.resolution().zone().mm() {
                None
            } else {
                let fr = match own {
                    Some(f) => f,
                    None => frame_along(o, z)?,
                };
                Some(
                    torus(&fr, Length::from_mm(major), Length::from_mm(minor), cx)
                        .ok()?
                        .body,
                )
            };
            held(inner, inside, bx, cx)
        }
    }
}

/// The part of the box `bx` inside the solid `inner` (`None` when it is empty), or outside it.
fn held(inner: Option<Brep>, inside: bool, bx: &Extent3d, cx: &mut Cx<'_>) -> Option<Piece> {
    match (inside, inner) {
        (true, None) => Some(Piece::Empty),
        (true, Some(s)) => Some(Piece::Solid(s)),
        (false, None) => box_solid(bx, cx).map(Piece::Solid),
        (false, Some(s)) => {
            let all = box_solid(bx, cx)?;
            let d = boolean(&all, &s, BooleanOp::Subtract, cx).ok()?;
            Some(Piece::Solid(d.body))
        }
    }
}

/// Points of a body's boundary, each with its accuracy: the vertices and the edges' middles.
///
/// They only ever refuse. One strictly inside every side of a term has a neighbourhood in
/// the term, and the body's complement enters it: the term is not inside the body. One
/// outside every term is body the terms do not cover. Each is past its accuracy and twice
/// the resolution, so the Booleans of the certificate would leave a remainder there too.
struct Samples(Vec<(Point3, f64)>);

impl Samples {
    fn of(body: &Brep) -> Self {
        let tol = 2.0 * body.resolution().zone().mm();
        let mut at: Vec<(Point3, f64)> = body
            .vertices()
            .map(|v| {
                (
                    v.point(),
                    tol + v.accuracy().map_or(0.0, |r| r.acc.length().mm()),
                )
            })
            .collect();
        at.extend(body.edges().filter_map(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            let acc = tol + e.accuracy().map_or(0.0, |r| r.acc.length().mm());
            Some((curve.point(interval.mid()), acc))
        }));
        Self(at)
    }

    /// Whether a point lies strictly inside every side of the term.
    fn leave(&self, term: &[Side]) -> bool {
        self.0
            .iter()
            .any(|&(q, m)| term.iter().all(|s| s.depth(q) > m))
    }

    /// Whether every point lies in one of `terms`, to its margin.
    fn covered(&self, terms: &[(Vec<usize>, Vec<Side>)]) -> bool {
        self.0.iter().all(|&(q, m)| {
            terms
                .iter()
                .any(|(_, t)| t.iter().all(|s| s.depth(q) >= -m))
        })
    }
}

/// The intersection of `sides` with the box, with its Boolean work; `Ok(None)` when it is
/// empty, `Err(())` when a solid or Boolean does not build.
fn term(
    sides: &[Side],
    bx: &Extent3d,
    big: f64,
    work: &mut u64,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, ()> {
    let mut acc = box_solid(bx, cx).ok_or(())?;
    for &s in sides {
        let solid = match side_solid(s, bx, big, cx).ok_or(())? {
            Piece::Empty => return Ok(None),
            Piece::Solid(b) => b,
        };
        let d = boolean(&acc, &solid, BooleanOp::Intersect, cx).map_err(|_| ())?;
        *work = work.saturating_add(d.report.work);
        if empty(&d.body) {
            return Ok(None);
        }
        acc = d.body;
    }
    Ok(Some(acc))
}

fn empty(b: &Brep) -> bool {
    b.faces().len() == 0
}

/// `a op b`, with its work; `None` when the Boolean refuses.
fn op(a: &Brep, b: &Brep, o: BooleanOp, work: &mut u64, cx: &mut Cx<'_>) -> Option<Brep> {
    let d = boolean(a, b, o, cx).ok()?;
    *work = work.saturating_add(d.report.work);
    Some(d.body)
}

/// The union of `terms`, each a list of sides, in the box (`None` when every one is empty);
/// `Err(())` when one does not build.
fn union_of(
    terms: &[Vec<Side>],
    bx: &Extent3d,
    big: f64,
    work: &mut u64,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, ()> {
    let mut acc: Option<Brep> = None;
    for t in terms {
        let Some(solid) = term(t, bx, big, work, cx)? else {
            continue;
        };
        acc = Some(match acc {
            None => solid,
            Some(prev) => op(&prev, &solid, BooleanOp::Union, work, cx).ok_or(())?,
        });
    }
    Ok(acc)
}

/// The shell of `body` by the inward wall `t < 0` with `opened` faces open, read as a union
/// of terms of its faces' sides (module docs); `None` when the reading is not proved.
///
/// # Errors
///
/// [`OffsetError::Exhausted`] or [`OffsetError::Stopped`] from the convexity reads.
pub(crate) fn by_terms(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    t: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Shelled>>, OffsetError> {
    sampled(body, opened, t, Samples::of, cx)
}

/// [`by_terms`] with the points tried before the certificate, which alone accepts.
fn sampled(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    t: f64,
    samples: fn(&Brep) -> Samples,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Shelled>>, OffsetError> {
    if t >= 0.0 {
        return Ok(None);
    }
    let tol = body.resolution().zone().mm();
    let mut sides: Vec<Side> = Vec::new();
    let mut of_face: BTreeMap<FaceId, usize> = BTreeMap::new();
    for face in body.faces() {
        let Some(s) = side_of(face) else {
            return Ok(None);
        };
        let i = sides
            .iter()
            .position(|q| q.same(&s, tol))
            .unwrap_or_else(|| {
                sides.push(s);
                sides.len() - 1
            });
        of_face.insert(face.id(), i);
    }
    let mut pairs: BTreeSet<(usize, usize)> = BTreeSet::new();
    let mut budget = cx.budget();
    for edge in body.edges() {
        let e = edge.id();
        // A sphere's pole is a point of that one face, no join.
        if matches!(edge.shape(), EdgeShape::Collapsed) && on_sphere(body, edge.fins()) {
            continue;
        }
        let Some([fa, fb]) = fins(body, e) else {
            return Ok(None);
        };
        let (Some(&a), Some(&b)) = (of_face.get(&fa), of_face.get(&fb)) else {
            return Ok(None);
        };
        if a == b {
            continue;
        }
        match convex_along(body, e, SMOOTH, &mut budget, cx.stop) {
            Ok(ConvexAlong::Concave) => {
                pairs.insert((a.min(b), a.max(b)));
            }
            Ok(ConvexAlong::Convex | ConvexAlong::Tangent) => {}
            Err(BodyqError::Exhausted { .. }) => return Err(OffsetError::Exhausted),
            Err(BodyqError::Cancelled) => return Err(OffsetError::Stopped),
            Ok(_) | Err(_) => return Ok(None),
        }
    }
    let mut work = budget.used();
    // With no concave join the body is one term, the overlap of its sides. The sphere gets
    // that reading (a hole right through a cut ball); every other such body is the offset's.
    let balls = sides.iter().any(|s| matches!(s, Side::Ball { .. }));
    let rings = sides.iter().any(|s| matches!(s, Side::Ring { .. }));
    if (pairs.is_empty() && !balls) || pairs.len() > MAX_CONCAVE {
        return Ok(None);
    }
    if !balls {
        sides.iter_mut().for_each(Side::unframe);
    }
    let pairs: Vec<(usize, usize)> = pairs.into_iter().collect();
    // An open face's side must hold the whole body: in no concave pair, so in every term.
    let open: BTreeSet<usize> = opened
        .iter()
        .filter_map(|f| of_face.get(f).copied())
        .collect();
    let shared = of_face
        .iter()
        .any(|(f, i)| !opened.contains(f) && open.contains(i));
    if shared
        || pairs
            .iter()
            .any(|&(a, b)| open.contains(&a) || open.contains(&b))
    {
        return Ok(None);
    }
    let drops: BTreeSet<BTreeSet<usize>> = (0..1_u32 << pairs.len())
        .map(|mask| {
            pairs
                .iter()
                .enumerate()
                .map(|(i, &(a, b))| if mask >> i & 1 == 1 { b } else { a })
                .collect()
        })
        .collect();
    let samples = samples(body);
    let terms: Vec<(Vec<usize>, Vec<Side>)> = drops
        .iter()
        .map(|d| {
            sides
                .iter()
                .copied()
                .enumerate()
                .filter(|(i, _)| !d.contains(i))
                .unzip()
        })
        .filter(|(_, t): &(Vec<usize>, Vec<Side>)| !samples.leave(t))
        .collect();
    if !samples.covered(&terms) {
        return Ok(None);
    }
    let Some(bb) = body.bounding_box() else {
        return Ok(None);
    };
    let (lo, hi) = (bb.min(), bb.max());
    let diag = (hi - lo).length();
    let Some(bx) = bb.expanded(-t + 0.25 * diag) else {
        return Ok(None);
    };
    let big = 2.0 * (bx.max() - bx.min()).length();
    // The certificate: each kept term inside the body, and the kept terms cover it.
    let mut kept: Vec<Vec<usize>> = Vec::new();
    let mut cover: Option<Brep> = None;
    for (ids, list) in terms {
        let Ok(solid) = term(&list, &bx, big, &mut work, cx) else {
            return Ok(None);
        };
        let Some(solid) = solid else {
            continue;
        };
        let Some(out) = op(&solid, body, BooleanOp::Subtract, &mut work, cx) else {
            return Ok(None);
        };
        if !empty(&out) {
            continue;
        }
        kept.push(ids);
        cover = Some(match cover {
            None => solid,
            Some(prev) => {
                let Some(u) = op(&prev, &solid, BooleanOp::Union, &mut work, cx) else {
                    return Ok(None);
                };
                u
            }
        });
    }
    let Some(cover) = cover else {
        return Ok(None);
    };
    match op(body, &cover, BooleanOp::Subtract, &mut work, cx) {
        Some(rest) if empty(&rest) => {}
        _ => return Ok(None),
    }
    // The cavity: the kept terms with the closed sides moved by the wall, the open dropped.
    // With a sphere or ring torus an open plane is moved out by the wall instead: every term, so the body,
    // is inside the plane, and the cavity is the same in the body; but it stops just past
    // the opening, not over the sphere's far pole or the torus's far half.
    let moved: Vec<Vec<Side>> = kept
        .iter()
        .map(|ids| {
            ids.iter()
                .filter_map(|i| sides.get(*i).map(|s| (open.contains(i), s)))
                .filter_map(|(open, s)| match s {
                    _ if !open => Some(s.moved(-t)),
                    Side::Plane { .. } if balls || rings => Some(s.moved(t)),
                    _ => None,
                })
                .collect()
        })
        .collect();
    let Ok(cavity) = union_of(&moved, &bx, big, &mut work, cx) else {
        return Ok(None);
    };
    // No cavity: the wall fills the body; left to the caller's refusal.
    let Some(cavity) = cavity else {
        return Ok(None);
    };
    let Ok(made) = boolean(body, &cavity, BooleanOp::Subtract, cx) else {
        return Ok(None);
    };
    work = work.saturating_add(made.report.work);
    Ok(Some(Done::new(
        made.body,
        made.changes,
        Report::empty(work),
    )))
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use core::f64::consts::PI;

    use super::*;
    use scx_brep::Document;
    use scx_brep::op::{PlainCx, Scratch};
    use scx_mass::{RelAccuracy, volume};
    use scx_num::budget::{Budget, Stop};

    fn at(x: f64, y: f64, z: f64) -> Frame {
        frame_along(Point3::new(x, y, z), Vec3::new(0.0, 0.0, 1.0)).unwrap()
    }

    fn mm(x: f64) -> Length {
        Length::from_mm(x)
    }

    fn vol(b: &Brep) -> f64 {
        volume(
            b,
            RelAccuracy::new(1e-12).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value
    }

    /// A 20 x 20 x 10 block with a half ball of radius `r` on its top.
    fn domed(r: f64, cx: &mut Cx<'_>) -> Brep {
        let base = block(&at(0.0, 0.0, 0.0), [20.0, 20.0, 10.0].map(mm), cx);
        let dome = sphere(&at(10.0, 10.0, 10.0), mm(r), cx);
        boolean(
            &base.unwrap().body,
            &dome.unwrap().body,
            BooleanOp::Union,
            cx,
        )
        .unwrap()
        .body
    }

    /// The wall at, past and short of the dome's radius: a ball the wall takes whole is an
    /// empty term, never a ball of the radius past zero. Short of it the dome keeps the ball
    /// that is left, above the box's cavity.
    #[test]
    fn a_ball_the_wall_takes_whole_is_empty() {
        let doc = Document::default();
        let mut p = PlainCx::new();
        let mut cx = p.cx(&doc);
        let w = 1.0;
        for (r, left) in [
            (1.1, 0.1),
            (1.0 + 1e-9, 0.0),
            (1.0, 0.0),
            (1.0 - 1e-9, 0.0),
            (0.9, 0.0),
            (0.4, 0.0),
        ] {
            let body = domed(r, &mut cx);
            let made = by_terms(&body, &BTreeSet::new(), -w, &mut cx)
                .unwrap()
                .unwrap_or_else(|| panic!("dome {r}: no reading"));
            let ball = 4.0 / 3.0 * PI * left * left * left;
            let want = 4000.0 + 2.0 / 3.0 * PI * r * r * r - 18.0 * 18.0 * 8.0 - ball;
            let got = vol(&made.body);
            assert!(
                (got - want).abs() < 1e-8 * want,
                "dome {r}: {got} vs {want}"
            );
        }
    }

    /// Every term empty: no cavity, left to the caller's refusal.
    #[test]
    fn a_wall_that_fills_the_body_gives_nothing() {
        let doc = Document::default();
        let mut p = PlainCx::new();
        let mut cx = p.cx(&doc);
        let body = domed(3.0, &mut cx);
        for w in [5.0, 10.0] {
            let made = by_terms(&body, &BTreeSet::new(), -w, &mut cx).unwrap();
            assert!(made.is_none(), "wall {w}");
        }
    }

    /// The cover is proved by the Boolean, not by volume. A narrow hole ends in a wider ball
    /// `gap` above the block's bottom, so no term holds the column of material under the
    /// ball inside the hole's cylinder: 3e-9 of the body and less, and the reading is refused,
    /// by the points and, with no points to try, by the Boolean.
    #[test]
    fn a_sliver_no_term_covers_is_refused() {
        let doc = Document::default();
        let mut p = PlainCx::new();
        let mut cx = p.cx(&doc);
        for gap in [1e-2, 1e-3] {
            let base = domed(3.0, &mut cx);
            let hole = cylinder(&at(3.0, 3.0, 1.5), mm(0.02), mm(20.0), &mut cx);
            let ball = sphere(&at(3.0, 3.0, 1.0 + gap), mm(1.0), &mut cx);
            let cut = |a: &Brep, b: &Brep, cx: &mut Cx<'_>| {
                boolean(a, b, BooleanOp::Subtract, cx).unwrap().body
            };
            let through = cylinder(&at(3.0, 3.0, -1.0), mm(0.02), mm(20.0), &mut cx);
            let covered = cut(&base, &through.unwrap().body, &mut cx);
            let made = by_terms(&covered, &BTreeSet::new(), -0.1, &mut cx).unwrap();
            assert!(made.is_some(), "the hole right through reads");
            let body = cut(&base, &hole.unwrap().body, &mut cx);
            let body = cut(&body, &ball.unwrap().body, &mut cx);
            assert!(Samples::of(&body).0.len() > 12);
            let made = by_terms(&body, &BTreeSet::new(), -0.1, &mut cx).unwrap();
            assert!(made.is_none(), "gap {gap}");
            let none = |_: &Brep| Samples(Vec::new());
            let made = sampled(&covered, &BTreeSet::new(), -0.1, none, &mut cx).unwrap();
            assert!(
                made.is_some(),
                "the hole right through reads without points"
            );
            let made = sampled(&body, &BTreeSet::new(), -0.1, none, &mut cx).unwrap();
            assert!(made.is_none(), "gap {gap} without points");
        }
    }
}
