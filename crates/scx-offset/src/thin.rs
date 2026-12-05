// Written for solidcorex. Apache-2.0.
//! Thin features (research 80 `OF8`, `OF9`, `OF13`): an inward shell of a body with a pin,
//! boss or cone no wider than twice the wall.
//!
//! A feature whose material the wall reaches through holds no cavity: its sides' insets
//! collapse or cross, and the offset refuses. The shell is still defined: with the feature's
//! faces taken off (the footprint dropped from the face it stands on,
//! [`scx_local::delete_faces`]) the body's offset is the cavity, the face under the feature
//! running on across its footprint as a mitred offset does; the shell is the whole body, the
//! feature left solid, less that cavity.
//!
//! **The feature.** A plane face, the *base*, neither open nor curved, and one of its loops,
//! the *footprint*: the feature is every face reached from the faces across the footprint
//! without crossing the base. It is a feature only when none of its faces meets the base
//! elsewhere, none is open, and every point of its edges lies on the base's outer side.
//! Then the feature is a solid standing on the base over the footprint, bounded by its
//! faces and the footprint's disc in the base plane.
//!
//! **Certificate.** A feature is taken off only where every point in it lies within the wall
//! of the body's boundary, so no cavity is lost. Its faces are planes, cylinders and cones:
//! each is ruled, so along any direction its extent is its edges' (a line on the face carries
//! a linear function to the face's boundary), and the footprint's disc has its loop's extent.
//! The feature is thin when along some direction `u` in the base plane it is no wider than
//! twice the wall. From any point `p` of it the line through `p` along `u` runs parallel to
//! the base, so it leaves the feature through the feature's own faces (the body's boundary),
//! on both sides, at most that width apart: one of the two is at most the wall away. The
//! directions read are the base's axes, the normals of the feature's planes, for each
//! cylinder or cone the direction across its axis in the base plane (and square to that),
//! and each footprint edge's chord laid in the base (and square to that; at most 64 in
//! all); a line's extent is its ends', a circle's or ellipse's that of the whole curve
//! (never less than the arc's).
//!
//! **NURBS faces** (the pin's #23953, `consumed.rs` `hull`): a face on a NURBS surface with
//! positive weights lies in the hull of its control net restricted to the face's uv box,
//! and in the union of the pieces' hulls when that box is cut into 2, 4 or 8 pieces along
//! each parameter; its edges lie on it, so they are read through it. The box is cut finer
//! until a direction shows the feature thin (a lofted neck whose net bulges past the
//! surface). Any other face or edge kind is not certified.
//!
//! This covers the cylinder pins of `OF8` (width `2r`), the convex prism bosses of `OF9`
//! (two opposite sides), and (`OF13`) bosses of planes that are not convex, cones and
//! frustums, and pins tilted on their base. The pin's lesson (`thin_features.rs`,
//! solidcore#3353): every thin feature is taken off together, before one offset of what is
//! left, never one shell per feature. The pin finds features across convex edges and
//! takes one off where its room test shows no cavity (a test that proves a cavity, not its
//! absence); here the width proves there is none.
//!
//! **Dome** (research 80 `PM1-3ac`, the pin's #23036, solidcore `thin_features.rs`
//! `Reached`): a feature of one sphere face holding its material inside, its centre on the
//! base's inner side, is thin when its radius `R` is at most the wall. Every point `p` of
//! it lies in the ball; the ray from the centre through `p` rises away from the base (the
//! centre is on or below it), so it leaves the ball through the face itself, at most `R`
//! from `p`. The pin takes such a single face whose rim is all creases where its inset
//! collapses; the radius is that collapse, certified.
//!
//! Not built (research 80 `OF13 as built`): features on curved bases or on an open face,
//! faces of other kinds (a dome of several faces, a torus, a procedural surface), outward
//! shells (an outward wall
//! never fills a convex feature).

use std::collections::BTreeSet;

use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, EdgeId, EdgeShape, Face, FaceId, FaceSide};
use scx_curve::Curve;
use scx_local::LocalError;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::error::OffsetError;
use crate::join::{Join, offset_faces_by};
use crate::shell::{Shelled, by_boolean};

/// How close two directions are to parallel (the sine of their angle).
const PARALLEL: f64 = 1.0e-9;

/// The faces of every thin feature of `body` the inward wall `t < 0` reaches through (module
/// docs), ascending; empty when there is none.
pub(crate) fn thin_pins(body: &Brep, opened: &BTreeSet<FaceId>, t: Length) -> Vec<FaceId> {
    let mut out: BTreeSet<FaceId> = BTreeSet::new();
    if t.mm() >= 0.0 {
        return Vec::new();
    }
    for face in body.faces() {
        if opened.contains(&face.id()) {
            continue;
        }
        let Some((o, n)) = outward_plane(face) else {
            continue;
        };
        for lp in face.loops() {
            // Each set of faces joined across edges off the base is a feature of its own: a
            // boss whose footprint touches the base's rim (the pin's #23121) shares its loop
            // with the body's sides.
            let mut seen: BTreeSet<FaceId> = BTreeSet::new();
            for u in lp.uses() {
                for seed in u.edge().fins().map(|f| f.face) {
                    if seed == face.id() || seen.contains(&seed) {
                        continue;
                    }
                    let (reached, thin) = feature(body, face.id(), lp, seed, (o, n), opened, t);
                    seen.extend(reached);
                    out.extend(thin.unwrap_or_default());
                }
            }
        }
    }
    out.into_iter().collect()
}

/// The faces joined to `seed` across edges off `base`, and the feature they make standing on
/// `base` over its edges in the loop `footprint`, when it is one (module docs) and thin for
/// the wall `t`.
fn feature(
    body: &Brep,
    base: FaceId,
    footprint: scx_brep::Loop<'_>,
    seed: FaceId,
    on: (Point3, Vec3),
    opened: &BTreeSet<FaceId>,
    t: Length,
) -> (BTreeSet<FaceId>, Option<Vec<FaceId>>) {
    let rim: BTreeSet<EdgeId> = footprint.uses().map(|u| u.edge().id()).collect();
    let mut found: BTreeSet<FaceId> = BTreeSet::from([seed]);
    let mut todo: Vec<FaceId> = vec![seed];
    let mut whole = true;
    while let Some(f) = todo.pop() {
        whole &= !opened.contains(&f);
        let Some(face) = body.face(f) else {
            return (found, None);
        };
        for u in face.uses() {
            let e = u.edge();
            for g in e.fins().map(|x| x.face) {
                if g == base {
                    // The feature meets the base only round its footprint.
                    whole &= rim.contains(&e.id());
                } else if found.insert(g) {
                    todo.push(g);
                }
            }
        }
    }
    let thin = if whole {
        let chords: Vec<Vec3> = footprint
            .uses()
            .map(|u| u.end().point() - u.start().point())
            .collect();
        thin_feature(body, base, &found, &chords, on, t)
    } else {
        None
    };
    (found, thin)
}

/// The faces `found`, a feature standing on `base` over a footprint whose edges run along
/// `chords` (module docs), when it is thin for the wall `t`.
fn thin_feature(
    body: &Brep,
    base: FaceId,
    found: &BTreeSet<FaceId>,
    chords: &[Vec3],
    (o, n): (Point3, Vec3),
    t: Length,
) -> Option<Vec<FaceId>> {
    let tol = body.resolution().xsect().mm();
    // The directions across the feature, in the base plane.
    let fr = body.face(base)?;
    let Surface::Plane(bp) = fr.surface() else {
        return None;
    };
    let mut dirs: Vec<Vec3> = vec![bp.frame().x().as_vec(), bp.frame().y().as_vec()];
    let mut across = |v: Vec3| {
        let w = v - n * n.dot(v);
        if let Some(u) = w.normalized() {
            let u = u.as_vec();
            if w.length() > PARALLEL && dirs.len() < MAX_DIRECTIONS {
                dirs.push(u);
                dirs.push(n.cross(u));
            }
        }
    };
    // The footprint's chords laid in the base (the pin's #23953): a neck lofted from a turned
    // section is thinnest across its own edges, not the base's axes.
    for &c in chords {
        across(c);
    }
    let mut edges: BTreeSet<EdgeId> = BTreeSet::new();
    // The NURBS faces, read by their control nets (module docs).
    let mut nets: Vec<(
        &scx_nurbs_surface::NurbsSurface<3>,
        scx_num::extent2d::Extent2d,
    )> = Vec::new();
    // A dome's radius: the feature one sphere face holding its material inside, its centre
    // on the base's inner side.
    let mut dome: Option<f64> = None;
    for &f in found {
        let face = body.face(f)?;
        match face.surface() {
            Surface::Plane(pl) => across(pl.frame().z().as_vec()),
            Surface::Cylinder(c) => across(n.cross(c.frame().z().as_vec())),
            Surface::Cone(c) => across(n.cross(c.frame().z().as_vec())),
            Surface::Sphere(s) if found.len() == 1 => {
                let c = s.frame().origin();
                if n.dot(c - o) > tol || !holds_inside(face, s) {
                    return None;
                }
                dome = Some(s.radius().mm());
            }
            Surface::Nurbs(s) => {
                let positive = s
                    .weights()
                    .is_none_or(|w| w.points().iter().all(|&x| x > 0.0));
                let uv = face.uv_box()?.intersect(s.domain())?;
                if !positive {
                    return None;
                }
                nets.push((s, uv));
            }
            _ => return None,
        }
        edges.extend(face.uses().map(|u| u.edge().id()));
    }
    // A dome is thin by its radius alone (module docs); its edges' extents are not read (its
    // seam's circle reaches below the base).
    if let Some(r) = dome {
        return (r <= -t.mm() + tol).then(|| found.iter().copied().collect());
    }
    // Every edge's extent along each direction, and on the base's outer side.
    let mut lo = vec![f64::INFINITY; dirs.len()];
    let mut hi = vec![f64::NEG_INFINITY; dirs.len()];
    let mut low = f64::INFINITY;
    let mut take = |c: Point3, reach: &dyn Fn(Vec3) -> f64| {
        for (i, &u) in dirs.iter().enumerate() {
            let (m, r) = (u.dot(c.to_vec()), reach(u));
            if let (Some(l), Some(h)) = (lo.get_mut(i), hi.get_mut(i)) {
                *l = l.min(m - r);
                *h = h.max(m + r);
            }
        }
        low = low.min(n.dot(c - o) - reach(n));
    };
    // Points on the feature (its edges' ends): their spread along a direction is a lower
    // bound on its width there.
    let mut on: Vec<Point3> = Vec::new();
    for e in edges {
        let edge = body.edge(e)?;
        on.extend([edge.start().point(), edge.end().point()]);
        match edge.shape() {
            EdgeShape::Collapsed => take(edge.start().point(), &|_| 0.0),
            EdgeShape::Curve { curve, .. } => match curve {
                Curve::Line(_) => {
                    take(edge.start().point(), &|_| 0.0);
                    take(edge.end().point(), &|_| 0.0);
                }
                Curve::Circle(c) => {
                    let (fz, r) = (c.frame().z().as_vec(), c.radius().mm());
                    take(c.frame().origin(), &|u: Vec3| {
                        r * (u - fz * fz.dot(u)).length()
                    });
                }
                Curve::Ellipse(c) => {
                    let (fx, fy) = (c.frame().x().as_vec(), c.frame().y().as_vec());
                    let (a, b) = (c.semi_x().mm(), c.semi_y().mm());
                    take(c.frame().origin(), &|u: Vec3| {
                        scx_num::fmath::hypot(a * fx.dot(u), b * fy.dot(u))
                    });
                }
                // An edge of a NURBS face lies in that face's net hull, read below.
                _ if edge
                    .fins()
                    .any(|x| found.contains(&x.face) && on_net(body, x.face)) => {}
                _ => return None,
            },
        }
    }
    let wall = 2.0 * -t.mm() + tol;
    if nets.is_empty() {
        let thin = low >= -tol && lo.iter().zip(&hi).any(|(l, h)| h - l <= wall);
        return thin.then(|| found.iter().copied().collect());
    }
    // No cut can show it thin where its own points are already wider along every direction.
    let spread = |u: Vec3| {
        let (l, h) = on
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), p| {
                let m = u.dot(p.to_vec());
                (l.min(m), h.max(m))
            });
        h - l
    };
    if dirs.iter().all(|&u| spread(u) > wall) {
        return None;
    }
    // Each NURBS face lies in the hull of its net over its uv box (positive weights), and
    // in the union of its pieces' hulls when the box is cut: cut finer until a direction
    // shows the feature thin (the pin's 1, 2, 4, 8 pieces).
    let mut pieces = 1_u32;
    while pieces <= MAX_PIECES {
        let (mut lo, mut hi, mut low) = (lo.clone(), hi.clone(), low);
        for (s, uv) in &nets {
            for p in net_hull(s, *uv, pieces)? {
                for (i, &u) in dirs.iter().enumerate() {
                    let m = u.dot(p.to_vec());
                    if let (Some(l), Some(h)) = (lo.get_mut(i), hi.get_mut(i)) {
                        *l = l.min(m);
                        *h = h.max(m);
                    }
                }
                low = low.min(n.dot(p - o));
            }
        }
        if low >= -tol && lo.iter().zip(&hi).any(|(l, h)| h - l <= wall) {
            return Some(found.iter().copied().collect());
        }
        pieces *= 2;
    }
    None
}

/// The most pieces a NURBS face's uv box is cut into along each parameter.
const MAX_PIECES: u32 = 8;

/// The most directions read across a feature.
const MAX_DIRECTIONS: usize = 64;

/// Whether the face `f` of `body` lies on a NURBS surface.
fn on_net(body: &Brep, f: FaceId) -> bool {
    body.face(f)
        .is_some_and(|x| matches!(x.surface(), Surface::Nurbs(_)))
}

/// The control points of `s` over the box `uv` cut into `pieces` by `pieces` boxes, or
/// `None` when a piece cannot be cut out.
pub(crate) fn net_hull(
    s: &scx_nurbs_surface::NurbsSurface<3>,
    uv: scx_num::extent2d::Extent2d,
    pieces: u32,
) -> Option<Vec<Point3>> {
    let k = f64::from(pieces);
    let at = |a: f64, b: f64, i: u32| a + (b - a) * f64::from(i) / k;
    let (u0, u1, v0, v1) = (uv.x_min(), uv.x_max(), uv.y_min(), uv.y_max());
    let mut out = Vec::new();
    for i in 0..pieces {
        for j in 0..pieces {
            let b = scx_num::extent2d::Extent2d::from_bounds(
                at(u0, u1, i),
                at(v0, v1, j),
                at(u0, u1, i + 1),
                at(v0, v1, j + 1),
            )?;
            let piece = s.restrict(&b).ok()?;
            out.extend(
                piece
                    .points()
                    .points()
                    .iter()
                    .map(|&[x, y, z]| Point3::new(x, y, z)),
            );
        }
    }
    Some(out)
}

/// The inward shell of `body` by the wall `thickness` with `opened` open, its thin pins
/// ([`thin_pins`]) left solid (module docs): the body less the offset of the body without
/// them. `None` when there is no such pin, or a step refuses (the caller's refusal stands);
/// a stop or an exhausted budget is returned.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`] from any step.
pub(crate) fn shell_without_pins(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    thickness: Length,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Shelled>>, OffsetError> {
    let pins = thin_pins(body, opened, thickness);
    if pins.is_empty() {
        return Ok(None);
    }
    let kept = |e: OffsetError| match e {
        OffsetError::Stopped | OffsetError::Exhausted => Err(e),
        _ => Ok(None),
    };
    let base = match scx_local::delete_faces(body, &pins, cx) {
        Ok(d) => d,
        Err(LocalError::Stopped) => return Err(OffsetError::Stopped),
        Err(_) => return Ok(None),
    };
    let asks: Vec<(FaceId, Length)> = base
        .body
        .faces()
        .map(Face::id)
        .filter(|f| !opened.contains(f))
        .map(|f| (f, thickness))
        .collect();
    let other = match offset_faces_by(&base.body, &asks, Join::Extend, cx) {
        Ok(o) => o,
        Err(e) => return kept(e),
    };
    let work = base.report.work.saturating_add(other.report.work);
    match by_boolean(body, &other, opened, thickness.mm(), work, cx) {
        Ok(done) => Ok(Some(done)),
        Err(e) => kept(e),
    }
}

/// Whether the sphere face `face` (on `s`) holds its material inside the sphere: its solid
/// side is the one the sphere's normal points away from, where that normal points out of
/// the centre, or the other way round.
fn holds_inside(face: Face<'_>, s: &scx_surface::Sphere) -> bool {
    let uv = scx_num::vector2d::Point2::new(0.0, 0.5);
    let out = s.normal(uv).as_vec().dot(s.point(uv) - s.frame().origin()) > 0.0;
    let solid = |side| face.shell(side).region().is_solid();
    match (solid(FaceSide::Front), solid(FaceSide::Back)) {
        (false, true) => out,
        (true, false) => !out,
        _ => false,
    }
}

/// A face's plane with its unit normal pointing away from the material, or `None` for a
/// face not on a plane or with material on neither or both sides.
pub(crate) fn outward_plane(face: Face<'_>) -> Option<(Point3, Vec3)> {
    let Surface::Plane(pl) = face.surface() else {
        return None;
    };
    let solid = |side| face.shell(side).region().is_solid();
    let z = pl.frame().z().as_vec();
    let n = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
        (false, true) => z,
        (true, false) => -z,
        _ => return None,
    };
    Some((pl.frame().origin(), n))
}
