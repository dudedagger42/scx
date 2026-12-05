// Written for solidcorex. Apache-2.0.
//! A rolling-ball round at a corner of its radius law (row `PT200`; the pin's
//! `blend::law_corners`, `LawCornerPieces::classify`, `sphere_zone` and `curve_between`, and
//! its executive's `build_law_corners`, pin #22016).
//!
//! The round is the union of its balls. Each piece of a linear law between two planes is a
//! cone ([`scx_surface::blend::law_cone`], or a cylinder where the piece is constant), and
//! [`crate::law_split`] cut the edge at the law's corner, so each piece is the face of its own
//! edge. At the cut vertex one ball, the corner ball, belongs to both pieces: its centre is on
//! both cones' axes and both cones touch it, each along its own circle (a parallel of the
//! cone), and both circles pass through the ball's feet on the two planes, the rails' shared
//! ends. Where the law's slope changes the circles differ, and how they lie decides the
//! corner, as the pin's `classify` does: along the edge, the middle of the circle after lies
//!
//! - within the approximation tolerance of the one before: the pieces meet on one circle
//!   (`Matching`), one edge between them;
//! - ahead of it: the law dips (each cone's circle leans toward its larger balls, away from
//!   the corner), the pieces end apart on their circles, and the corner ball's sphere fills
//!   the zone between them, a face of its own (`Dip`; the pin's `sphere_zone`, here the
//!   sphere itself, trimmed by the two arcs);
//! - behind it: the law peaks, the pieces run past each other and each ends on their
//!   crossing (`Peak`), one curve from foot to foot. Two cones touching one sphere meet in two
//!   plane conics (`scx_ssi::analytic`, the inscribed sphere's pair), and the crossing is the
//!   one whose arc between the feet lies nearer the edge.
//!
//! Each circle is the parallel of its cone through the feet, its arc the one between the
//! feet that faces the edge. G1 at a dip (the zone touches both cones along their circles),
//! G0 at a peak: the shape the law's corner gives.
//!
//! Not the pin's: the pin finds the corners from its skins' C0 knots (`touch_circle`'s
//! `fillet_curve_corners`, `find_law_corner_pieces`) after skinning the whole round and
//! splits its faces there; here each piece is its own edge's face from the start, so the
//! corner is the vertex between them. The zone is the corner ball's sphere, not a rational
//! patch kept beside it, and the crossing is the closed-form conic, not a general march.
//!
//! One call per law-corner vertex; nothing loops beyond the two faces and the conics found.

// `!(x <= reach)` refuses a NaN too
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use scx_brep::{Brep, VertexId};
use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::analytic::{self, Intersection};
use scx_surface::{Closed, Sphere, Surface};

use crate::corner::{At, CornerError, CornerFace, SidesFrom, arc, end_on, rib_on, short_arc};
use crate::turn::face_box;
use crate::{BlendFace, FaceEnd};

/// How a law corner's two touch circles lie (the pin's `LawCornerKind`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Kind {
    /// One circle, within the tolerance.
    Matching,
    /// The circle after lies ahead of the one before: the corner ball's zone between them.
    Dip,
    /// The circle after lies behind: the pieces cross.
    Peak,
}

/// One piece's end at the corner: its face end, its touch circle's arc between the feet, and
/// the corner ball it reads.
struct Side {
    at: At,
    arc: (Curve, Extent1d),
    ball: (Point3, f64),
    /// The middle of its rails' far ends.
    far: Point3,
}

/// The face ends at `v` a law corner ends: each piece's end the geometry left to the corner
/// ([`FaceEnd::Corner`]), or a constant piece's join ([`FaceEnd::Join`]); `None` unless
/// there are two and at least one is a corner end of a round of varying radius.
pub(crate) fn ends(all: &[Vec<BlendFace>], v: VertexId) -> Option<[At; 2]> {
    let mut out = Vec::with_capacity(2);
    let mut cone = false;
    for (c, faces) in all.iter().enumerate() {
        for (r, f) in faces.iter().enumerate() {
            for (k, end) in f.ends.iter().enumerate() {
                match end {
                    FaceEnd::Corner { vertex } if *vertex == v => {
                        cone |= matches!(f.surface, Surface::Cone(_));
                        out.push((c, r, k));
                    }
                    FaceEnd::Join { vertex, .. } if *vertex == v => out.push((c, r, k)),
                    _ => {}
                }
            }
        }
    }
    match out.as_slice() {
        [a, b] if cone => Some([*a, *b]),
        _ => None,
    }
}

/// Solves the law corner at `v` between the face ends `[a, b]` ([`ends`]): each ends on its
/// touch circle, the zone between them a corner face at a dip, on their crossing at a peak.
///
/// # Errors
///
/// [`CornerError::Faces`] for an end that is no face's; [`CornerError::NotCylinder`] for a
/// piece that is not a cone or a cylinder; [`CornerError::Apart`] where the pieces' feet or
/// corner balls stand apart by more than `reach`; [`CornerError::Shape`] where a circle's arc
/// does not face the edge, or a peak's pieces have no crossing between the feet;
/// [`CornerError::Pcurve`] for a rib off its surface.
pub(crate) fn solve(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    [a, b]: [At; 2],
    reach: f64,
    res: Resolution,
) -> Result<Option<CornerFace>, CornerError> {
    let vertex = body.vertex(v).ok_or(CornerError::Faces)?.point();
    let fa = face(all, a)?;
    // the feet: face a's rails' ends at the vertex, by support
    let [r0, r1] = &fa.rails;
    let feet = [r0, r1].map(|r| near_end(r, vertex));
    let supports = [r0.face, r1.face];
    let one = side(all, a, feet, vertex, reach)?;
    // face b's rails on the same supports end at the same feet
    let fb = face(all, b)?;
    for (s, foot) in supports.iter().zip(feet) {
        let rail = fb
            .rails
            .iter()
            .find(|r| r.face == *s)
            .ok_or(CornerError::Faces)?;
        let gap = (near_end(rail, vertex) - foot).length();
        if !(gap <= reach) {
            return Err(CornerError::Apart { gap });
        }
    }
    let two = side(all, b, feet, vertex, reach)?;
    let gap = (one.ball.0 - two.ball.0).length() + (one.ball.1 - two.ball.1).abs();
    if !(gap <= reach) {
        return Err(CornerError::Apart { gap });
    }
    let along = (two.far - one.far)
        .normalized()
        .ok_or(CornerError::Shape)?
        .as_vec();
    let mid = |s: &Side| s.arc.0.point(s.arc.1.mid());
    let kind = classify(mid(&two) - mid(&one), along, res.approx().mm());
    match kind {
        Kind::Matching => {
            let (curve, over) = one.arc.clone();
            for at in [a, b] {
                rounded(all, at, v, 0, &curve, over, res)?;
            }
            Ok(None)
        }
        Kind::Dip => {
            let (centre, radius) = one.ball;
            // the seam opposite the arcs, the poles along the edge, far from them
            let frame = Frame::new(centre, along, centre - mid(&one)).ok_or(CornerError::Shape)?;
            let sphere = Surface::Sphere(
                Sphere::new(frame, Length::from_mm(radius), Sense::Forward)
                    .map_err(|_| CornerError::Shape)?,
            );
            let mut ribs = Vec::with_capacity(2);
            for (slot, s) in [&one, &two].into_iter().enumerate() {
                let (curve, over) = &s.arc;
                end_on(all, s.at, v, slot, curve, *over, &sphere, res, &mut ribs)?;
            }
            Ok(Some(CornerFace {
                vertex: v,
                surface: sphere,
                ribs,
                like: a,
                sides: SidesFrom::Rib,
                contacts: Vec::new(),
                seams: Vec::new(),
                pole: false,
            }))
        }
        Kind::Peak => {
            let (curve, over) = crossing(all, [a, b], feet, vertex, reach, res)?;
            for at in [a, b] {
                rounded(all, at, v, 0, &curve, over, res)?;
            }
            Ok(None)
        }
    }
}

/// The pin's `classify` of one corner: how far the circle after's middle lies ahead of the
/// one before's (`gap`) along the edge (`along`), against `tol`.
pub(crate) fn classify(gap: Vec3, along: Vec3, tol: f64) -> Kind {
    let ahead = gap.dot(along);
    if ahead > tol {
        Kind::Dip
    } else if ahead < -tol {
        Kind::Peak
    } else {
        Kind::Matching
    }
}

fn face(all: &[Vec<BlendFace>], at: At) -> Result<&BlendFace, CornerError> {
    all.get(at.0)
        .and_then(|f| f.get(at.1))
        .ok_or(CornerError::Faces)
}

/// `rail`'s end nearer `vertex`.
fn near_end(rail: &crate::FaceRail, vertex: Point3) -> Point3 {
    let (p, q) = (
        rail.curve.point(rail.over.min()),
        rail.curve.point(rail.over.max()),
    );
    if (p - vertex).length() <= (q - vertex).length() {
        p
    } else {
        q
    }
}

/// `rail`'s end farther from `vertex`.
fn far_end(rail: &crate::FaceRail, vertex: Point3) -> Point3 {
    let (p, q) = (
        rail.curve.point(rail.over.min()),
        rail.curve.point(rail.over.max()),
    );
    if (p - vertex).length() <= (q - vertex).length() {
        q
    } else {
        p
    }
}

/// The piece at `at`: its touch circle through `feet` (the cone's parallel there), the arc
/// of it between them that faces the edge (toward `vertex`), and the corner ball it touches.
fn side(
    all: &[Vec<BlendFace>],
    at: At,
    [p, q]: [Point3; 2],
    vertex: Point3,
    reach: f64,
) -> Result<Side, CornerError> {
    let f = face(all, at)?;
    let (frame, sense, slope) = match &f.surface {
        Surface::Cone(c) => (*c.frame(), c.sense(), c.slope()),
        Surface::Cylinder(c) => (*c.frame(), c.sense(), 0.0),
        _ => return Err(CornerError::NotCylinder { edge: f.edge }),
    };
    let z = frame.z().as_vec() * sense.sign();
    let o = frame.origin();
    // `p`'s height and its radial part: the radius grows by `slope` per unit of height, so the
    // normal there is `e - slope z` and meets the axis `rho` along it
    let h = (p - o).dot(z);
    let centre = o + z * h;
    let w = p - centre;
    let rho = w.length();
    let off = ((q - o).dot(z) - h)
        .abs()
        .max(((q - centre).length() - rho).abs());
    if !(off <= reach) {
        return Err(CornerError::Apart { gap: off });
    }
    let ball = (
        o + z * (h + rho * slope),
        rho * (1.0 + slope * slope).sqrt(),
    );
    let (curve, over) = arc(centre, z, rho, p, q)?;
    // the round's arc faces the edge, whichever way the edge bends
    let chord = p + (q - p) * 0.5;
    if !((curve.point(over.mid()) - chord).dot(vertex - chord) > 0.0) {
        return Err(CornerError::Shape);
    }
    let far = {
        let [r0, r1] = &f.rails;
        let (x, y) = (far_end(r0, vertex), far_end(r1, vertex));
        x + (y - x) * 0.5
    };
    Ok(Side {
        at,
        arc: (curve, over),
        ball,
        far,
    })
}

/// Ends face end `at` on `curve` over `over` at `slot`, the rib shared with every face that
/// names the slot.
fn rounded(
    all: &mut [Vec<BlendFace>],
    at: At,
    v: VertexId,
    slot: usize,
    curve: &Curve,
    over: Extent1d,
    res: Resolution,
) -> Result<(), CornerError> {
    let f = crate::corner::face_at(all, at)?;
    let rib = rib_on(f, curve, over, res)?;
    if let Some(end) = f.ends.get_mut(at.2) {
        *end = FaceEnd::Rounded {
            vertex: v,
            slot,
            rib,
        };
    }
    Ok(())
}

/// The two pieces' crossing at a peak: of the conics where their surfaces meet (over boxes
/// about their rails), the one through both feet, its arc between them nearer `vertex`.
fn crossing(
    all: &[Vec<BlendFace>],
    [a, b]: [At; 2],
    [p, q]: [Point3; 2],
    vertex: Point3,
    reach: f64,
    res: Resolution,
) -> Result<(Curve, Extent1d), CornerError> {
    let (fa, fb) = (face(all, a)?, face(all, b)?);
    let (Some(ba), Some(bb)) = (face_box(fa), face_box(fb)) else {
        return Err(CornerError::Shape);
    };
    let Closed::Solved(Intersection::Pieces { curves, .. }) =
        analytic::intersect(&fa.surface, &ba, &fb.surface, &bb, [Accuracy::ZERO; 2], res)
    else {
        return Err(CornerError::Shape);
    };
    let mut best: Option<(f64, Curve, Extent1d)> = None;
    for piece in curves {
        let curve = piece.curve;
        let mut ts = [0.0; 2];
        let mut on = true;
        for (t, x) in ts.iter_mut().zip([p, q]) {
            match curve.invert(x, None) {
                Ok(inv) if inv.foot().distance <= reach => *t = inv.foot().at,
                _ => on = false,
            }
        }
        if !on {
            continue;
        }
        let [t0, t1] = ts;
        let overs: Vec<Extent1d> = if curve.domain().period().is_some() {
            // both ways round: the short arc and the rest of the turn
            short_arc(t0, t1)
                .into_iter()
                .flat_map(|s| {
                    let rest = Extent1d::new(s.max(), s.min() + core::f64::consts::TAU);
                    [Some(s), rest]
                })
                .flatten()
                .collect()
        } else {
            Extent1d::new(t0.min(t1), t0.max(t1))
                .filter(|o| o.length() > 0.0)
                .into_iter()
                .collect()
        };
        for over in overs {
            let d = (curve.point(over.mid()) - vertex).length();
            if best.as_ref().is_none_or(|(e, ..)| d < *e) {
                best = Some((d, curve.clone(), over));
            }
        }
    }
    best.map(|(_, c, o)| (c, o)).ok_or(CornerError::Shape)
}
