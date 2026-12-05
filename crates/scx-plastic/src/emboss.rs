// Written for solidcorex. Apache-2.0.
//! [`emboss`]: raise (`depth > 0`) or sink (`depth < 0`) planar profiles onto a picked face
//! of a body (research 88 PT38; the pin's `emboss::emboss_project_face`, `emboss_anchor`).
//!
//! Each profile is cut out of a slab between two offsets of the face, so the raised or sunk
//! cap follows the face at `depth`, and the pieces are joined to or cut from the body in one
//! Boolean. On a cylindrical wall (outside, or a bore) each profile is laid on the wall at
//! its centroid's arc length from the sketch, wrapped by its tangent frame there; on any
//! other face it is projected along the sketch normal.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `emboss_project_face` | [`emboss`] (partial: below) |
//! | `emboss_anchor`, `cylinder_emboss_anchor` | [`emboss_anchor`] (whole; the cylinder-only form is its cylinder arm) |
//! | slab: `offset_faces` of the face as a sheet, then `thicken` | the body with the face (a cylinder's whole wall) offset outward by `hi`, less the body with it offset by `lo` ([`scx_offset::offset_faces`]): the same strip over the face, without a sheet of the face (scx has no face extraction) |
//! | cylinder slab: the ring between two cylinders | the same offset difference over every face of the wall |
//! | `wall_angles`, `face_axial_bounds` | private `wall_angles`, `axial_bounds` |
//! | `crate::boolean` `Intersect`, `Union`, `Cut`; `join_pieces` | [`scx_boolean::boolean`], pieces unioned one by one into a tool |
//! | `crate::extrude` | [`scx_make::extrude`] |
//! | `Region2::centroid`, `polyline(1e-4)` | the outline sampled 64 times a segment (private `outline`) |
//! | `nearest_projected_patch`, `patch_separates_ends`, the `whole_slab_fits` lump count | not ported: a piece in several parts is [`EmbossCause::PatchChoice`] (needs `point_closest` over faces and lump splitting, Open) |
//! | `emboss_cylinder`, `emboss_cylinder_at`, `infer_cylinder_emboss`, `has_cylinder_emboss_wall`, `emboss_impl` and their helpers | the exact wrap, [`wrap`] ([`emboss_cylinder`]): the profiles' prisms bent round the axis and joined in one Boolean; its table names each helper |
//! | `emboss/{chain, flat, strip}` | not ported: a profile past a partial wall's side is [`EmbossCause::CrossesEdge`] (Open) |
//!
//! The faces offset are those `scx_offset` offsets: planes, cylinders, spheres and cones and
//! the rest it takes; where it refuses, the refusal is [`EmbossCause::Offset`].

use core::f64::consts::TAU;

use scx_boolean::{BooleanError, BooleanOp, NoItems, boolean};
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeShape, FaceId};
use scx_check::Contacts;
use scx_make::MakeError;
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, offset_faces};
use scx_planar::Region;
use scx_surface::Surface;

use crate::error::Feature;
use crate::error::{Caused, FeatureError, Stage, StepName};
use crate::exit::{Featured, exit_since};

/// The largest and smallest depth (mm) the pin takes.
pub const DEPTH: core::ops::RangeInclusive<f64> = 1e-6..=1e6;
/// The most profiles one emboss takes.
pub const MAX_PROFILES: usize = 4096;
/// The largest coordinate (mm) of the picked point.
pub const MAX_COORD: f64 = 1e9;
pub mod wrap;
pub use wrap::{
    CylinderEmboss, MAX_WRAP_PROFILES, emboss_cylinder, has_cylinder_emboss_wall,
    infer_cylinder_emboss,
};

/// Samples a segment of a profile's outline is read at for its centroid and box.
const SAMPLES: usize = 64;

/// An emboss: the profiles, where they are drawn, the face and how far.
#[derive(Debug, Clone, Copy)]
pub struct Emboss<'a> {
    /// The profiles, each a region in `plane`'s x, y plane.
    pub regions: &'a [Region],
    /// The sketch plane; a cylinder's text reads round the wall when its x runs round it,
    /// along the axis otherwise.
    pub plane: Frame,
    /// The face the profiles are put on.
    pub face: FaceId,
    /// A point on the face (the pick), which names the wall's side for a cylinder.
    pub at: Point3,
    /// Raised (`> 0`) or sunk (`< 0`), in mm.
    pub depth: f64,
}

/// Why an emboss gave no body.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum EmbossCause {
    /// A depth that is not finite or outside [`DEPTH`], or no profile or more than
    /// [`MAX_PROFILES`].
    Params,
    /// A sketch frame or picked point that is not finite (or past [`MAX_COORD`]).
    Frame,
    /// The face is not in the body.
    NoFace,
    /// A picked point too far from the face, or on a cylinder's axis.
    Pick,
    /// The depth reaches the cylinder's radius.
    DepthPastRadius,
    /// The profiles do not fit the face: the listed profiles (from 1) lie off it. The pin's
    /// text for the user: scale the face up or the text down.
    NotFitting {
        /// The profiles that miss the face.
        profiles: Vec<usize>,
    },
    /// A piece of a profile on the face is in several parts (a face crossing the prism more
    /// than once); the pin picks the part nearest the pick, which needs more than this build
    /// has.
    PatchChoice {
        /// The profile (from 1).
        profile: usize,
    },
    /// No cylindrical wall the sketch plane touches clear of its seam (the exact wrap).
    NoWall,
    /// Several walls touch the sketch plane and the profiles reach them; a pick names one.
    AmbiguousWall,
    /// A partial wall whose boundary is not read: an edge neither along the axis, round it,
    /// nor a plane's cut across it, a pole, or a boundary winding round the axis.
    WallShape,
    /// A profile (from 1) reaches the wall's seam, its side or its ends: the pin's strip
    /// across a tangent plane (`emboss/{chain, flat, strip}`) is not built.
    CrossesEdge {
        /// The profile (from 1).
        profile: usize,
    },
    /// The sketch's normal points into the outside wall it touches.
    Facing,
    /// On a partial wall, raised material runs into the body or sunk material breaks out.
    Meets {
        /// Raised (runs into another part) or sunk (breaks through).
        raised: bool,
    },
    /// The bend of a profile's prism round the axis was refused.
    Deform(scx_deform::DeformError),
    /// A tool of a profile was not made.
    Make(MakeError),
    /// The offset of the face was refused.
    Offset(OffsetError),
    /// A Boolean was refused.
    Boolean(BooleanError),
    /// The tool does not meet the body.
    Misses,
}

impl Caused for EmbossCause {
    fn kind(&self) -> ErrorKind {
        match self {
            Self::PatchChoice { .. } | Self::CrossesEdge { .. } => ErrorKind::Unsupported,
            Self::Deform(e) => wrap::deform_kind(e),
            Self::Make(e) => e.kind(),
            Self::Offset(e) => e.kind(),
            Self::Boolean(e) => e.kind(),
            _ => ErrorKind::Refused,
        }
    }

    fn name(&self) -> &'static str {
        match self {
            Self::Params => "params",
            Self::Frame => "frame",
            Self::NoFace => "no_face",
            Self::Pick => "pick",
            Self::DepthPastRadius => "depth_past_radius",
            Self::NotFitting { .. } => "not_fitting",
            Self::PatchChoice { .. } => "patch_choice",
            Self::NoWall => "no_wall",
            Self::AmbiguousWall => "ambiguous_wall",
            Self::WallShape => "wall_shape",
            Self::CrossesEdge { .. } => "crosses_edge",
            Self::Facing => "facing",
            Self::Meets { .. } => "meets",
            Self::Deform(_) => "deform",
            Self::Make(e) => e.name(),
            Self::Offset(_) => "offset",
            Self::Boolean(e) => e.name(),
            Self::Misses => "misses",
        }
    }
}

type EmbossError = FeatureError<EmbossCause>;

fn fail(stage: Stage, cause: EmbossCause) -> EmbossError {
    FeatureError::Op {
        step: StepName::new(Feature::Emboss, stage),
        cause,
    }
}

fn finite(p: Point3) -> bool {
    p.x.is_finite() && p.y.is_finite() && p.z.is_finite()
}

/// A point on the face's surface for a pick on it: a plane (the pick's foot), a cylinder or
/// a sphere (the pick scaled to the radius). A pick on another surface is kept as given.
///
/// # Errors
///
/// [`EmbossCause::Frame`] for a pick that is not finite; [`EmbossCause::NoFace`];
/// [`EmbossCause::Pick`] for a pick further from the face than a thousandth of the body
/// (at least a thousandth of a millimetre, and a twentieth of a radius on a round face), or
/// on the axis or the centre.
pub fn emboss_anchor(body: &Brep, face: FaceId, at: Point3) -> Result<Point3, EmbossError> {
    if !(finite(at) && at.to_vec().length() <= MAX_COORD) {
        return Err(fail(Stage::Params, EmbossCause::Frame));
    }
    let f = body
        .face(face)
        .ok_or_else(|| fail(Stage::Params, EmbossCause::NoFace))?;
    let size = body
        .bounding_box()
        .map_or(1.0, |b| (b.max() - b.min()).length());
    let near = (size * 1e-3).max(1e-3);
    let pick = || fail(Stage::Params, EmbossCause::Pick);
    let onto = |c: Point3, r: f64, w: Vec3| -> Result<Point3, EmbossError> {
        if (w.length() - r).abs() > near.min(r * 0.05) {
            return Err(pick());
        }
        let u = w.normalized().ok_or_else(pick)?;
        Ok(c + Vec3::from(u) * r)
    };
    Ok(match f.surface() {
        Surface::Plane(pl) => {
            let n = Vec3::from(pl.frame().z());
            let off = (at - pl.frame().origin()).dot(n);
            if off.abs() > near {
                return Err(pick());
            }
            at - n * off
        }
        Surface::Cylinder(c) => {
            let o = c.frame().origin();
            let a = Vec3::from(c.frame().z());
            let h = a * (at - o).dot(a);
            onto(o + h, c.radius().mm(), at - o - h)?
        }
        Surface::Sphere(s) => {
            let o = s.frame().origin();
            onto(o, s.radius().mm(), at - o)?
        }
        _ => at,
    })
}

/// A profile's outline sampled: the points of every segment of the outer loop.
fn outline(region: &Region) -> Vec<Point2> {
    let mut out = Vec::new();
    for s in region.outer().segments() {
        for k in 0..SAMPLES {
            #[allow(clippy::cast_precision_loss)]
            out.push(s.point_at(k as f64 / SAMPLES as f64));
        }
    }
    out
}

/// The centroid of the polygon of the outline.
fn centroid(pts: &[Point2]) -> Point2 {
    let (mut a2, mut cx, mut cy) = (0.0, 0.0, 0.0);
    for (i, p) in pts.iter().enumerate() {
        let q = pts.get((i + 1) % pts.len()).copied().unwrap_or(*p);
        let w = p.x * q.y - q.x * p.y;
        a2 += w;
        cx += (p.x + q.x) * w;
        cy += (p.y + q.y) * w;
    }
    if a2 == 0.0 {
        pts.first().copied().unwrap_or(Point2::new(0.0, 0.0))
    } else {
        Point2::new(cx / (3.0 * a2), cy / (3.0 * a2))
    }
}

/// The angles a wall face spans about the axis, from one of its arcs about the axis: the
/// angles of the arc's ends about the angle of its middle, seen from `radial`.
fn wall_angles(
    body: &Brep,
    face: FaceId,
    o: Point3,
    axis: Vec3,
    radial: Vec3,
    tangent: Vec3,
) -> Option<(f64, f64)> {
    let f = body.face(face)?;
    let angle = |p: Point3| {
        let w = p - o;
        let w = w - axis * w.dot(axis);
        scx_num::fmath::atan2(w.dot(tangent), w.dot(radial))
    };
    for u in f.uses() {
        let e = body.edge(u.record().edge)?;
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        if !matches!(curve, scx_curve::Curve::Circle(_)) {
            continue;
        }
        let (t0, t1) = (interval.min(), interval.max());
        let (a, b) = (curve.point(t0), curve.point(t1));
        let m = curve.point(0.5 * (t0 + t1));
        // a circle about the axis: its points are at one height
        if ((a - o).dot(axis) - (b - o).dot(axis)).abs() > 1e-9 * (1.0 + (a - o).length()) {
            continue;
        }
        let mid = angle(m);
        let wrap = |x: f64| mid + (x - mid + TAU / 2.0).rem_euclid(TAU) - TAU / 2.0;
        let (lo, hi) = (wrap(angle(a)), wrap(angle(b)));
        // a whole turn from its seam: both ends at one angle
        if (lo - hi).abs() < 1e-9 {
            return Some((mid - TAU / 2.0, mid + TAU / 2.0));
        }
        return Some((lo.min(hi), lo.max(hi)));
    }
    None
}

/// The heights along the axis a face reaches, read at its edges' ends and middles.
fn axial_bounds(body: &Brep, face: FaceId, o: Point3, axis: Vec3) -> Option<(f64, f64)> {
    let f = body.face(face)?;
    let mut range: Option<(f64, f64)> = None;
    for u in f.uses() {
        let e = body.edge(u.record().edge)?;
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return None;
        };
        for k in 0..=4 {
            let t = interval.min() + (interval.max() - interval.min()) * f64::from(k) / 4.0;
            let h = (curve.point(t) - o).dot(axis);
            range = Some(range.map_or((h, h), |(l, u)| (l.min(h), u.max(h))));
        }
    }
    range
}

/// The raised or sunk caps of `emboss` joined to or cut from `body`: each profile is cut out
/// of a slab over the face (the face offset by a little against `depth` and by `depth`), by
/// a prism along the sketch normal, or on a cylinder one laid on the wall; the pieces are
/// united into one tool and applied in one Boolean, then the contract.
///
/// # Errors
///
/// [`FeatureError::Op`] with an [`EmbossCause`]: parameters and the pick at
/// [`Stage::Params`]; the slab, the prisms and the Booleans at `Make`, `Boolean`;
/// [`EmbossCause::NotFitting`] for profiles that miss the face (all are checked before any is
/// reported). [`FeatureError::Contract`] when the result fails the contract.
pub fn emboss(
    body: &Brep,
    e: &Emboss<'_>,
    cx: &mut Cx<'_>,
) -> Result<Featured<NoItems>, EmbossError> {
    let params = || fail(Stage::Params, EmbossCause::Params);
    if !(e.depth.is_finite() && DEPTH.contains(&e.depth.abs()))
        || e.regions.is_empty()
        || e.regions.len() > MAX_PROFILES
    {
        return Err(params());
    }
    if !(finite(e.at) && e.at.to_vec().length() <= MAX_COORD && finite(e.plane.origin())) {
        return Err(fail(Stage::Params, EmbossCause::Frame));
    }
    let face = body
        .face(e.face)
        .ok_or_else(|| fail(Stage::Params, EmbossCause::NoFace))?;
    let zone = cx.doc.resolution().zone().mm();
    let d = e.depth.abs();
    // The slab reaches a little past the face on the side away from the depth, so the pieces
    // overlap the body rather than touch it.
    let overlap = (d * 0.2).clamp(0.1, 2.0);
    let (lo, hi) = if e.depth > 0.0 {
        (-overlap, d)
    } else {
        (-d, overlap)
    };
    let mut prisms: Vec<Brep> = Vec::new();
    let wall: Vec<FaceId> = match face.surface() {
        Surface::Cylinder(c) => {
            let (o, a, r) = (
                c.frame().origin(),
                Vec3::from(c.frame().z()),
                c.radius().mm(),
            );
            // The prisms reach at most the radius either side of the wall.
            if d + overlap >= r {
                return Err(fail(Stage::Params, EmbossCause::DepthPastRadius));
            }
            // the wall is every face of the body on this cylinder: stored as several faces
            let tol = zone.max(1e-7);
            let on_cylinder = |f: &scx_brep::Face<'_>| match f.surface() {
                Surface::Cylinder(g) => {
                    let (go, ga) = (g.frame().origin(), Vec3::from(g.frame().z()));
                    g.sense() == c.sense()
                        && (g.radius().mm() - r).abs() <= tol
                        && ga.dot(a).abs() > 1.0 - 1e-8
                        && ((go - o) - a * (go - o).dot(a)).length() <= tol
                }
                _ => false,
            };
            body.faces()
                .filter(|f| f.id() == e.face || on_cylinder(f))
                .map(scx_brep::Face::id)
                .collect()
        }
        _ => vec![e.face],
    };
    // the slab: the wall's faces offset out by `hi` less the same offset by `lo`
    let offset = |by: f64, cx: &mut Cx<'_>| -> Result<Brep, EmbossError> {
        let asks: Vec<(FaceId, Length)> = wall.iter().map(|&f| (f, Length::from_mm(by))).collect();
        offset_faces(body, &asks, Join::Extend, cx)
            .map(|done| done.body)
            .map_err(|e| fail(Stage::Make, EmbossCause::Offset(e)))
    };
    let (outer, inner) = (offset(hi, cx)?, offset(lo, cx)?);
    let slab = boolean(&outer, &inner, BooleanOp::Subtract, cx)
        .map_err(|e| fail(Stage::Boolean, EmbossCause::Boolean(e)))?
        .body;

    if let Surface::Cylinder(c) = face.surface() {
        let (o, a, r) = (
            c.frame().origin(),
            Vec3::from(c.frame().z()),
            c.radius().mm(),
        );
        let w = e.at - o;
        let radial_at = (w - a * w.dot(a))
            .normalized()
            .map(Vec3::from)
            .ok_or_else(|| fail(Stage::Params, EmbossCause::Pick))?;
        let plane = &e.plane;
        let (px, py) = (Vec3::from(plane.x()), Vec3::from(plane.y()));
        // Text reads round the wall when the sketch's x runs round it, along the axis otherwise.
        let (kx, ky) = (px.dot(a), py.dot(a));
        let along_axis = kx.abs() > ky.abs();
        let reading = if along_axis { py } else { px };
        let v = reading.cross(a).normalized().map_or(radial_at, Vec3::from);
        let radial0 = if v.dot(radial_at) >= 0.0 { v } else { -v };
        let t = a.cross(radial0);
        let tangent0 = if t.dot(reading) >= 0.0 { t } else { -t };
        let rel = plane.origin() - o;
        let (u0, z0) = (rel.dot(tangent0), rel.dot(a));
        let pad = ((d + overlap) * 2.5 + 2.0).min(r);
        let angles: Vec<_> = wall
            .iter()
            .map(|&f| wall_angles(body, f, o, a, radial0, tangent0))
            .collect();
        let bounds: Vec<_> = wall.iter().map(|&f| axial_bounds(body, f, o, a)).collect();
        let (tx, ty) = (px.dot(tangent0), py.dot(tangent0));
        // A sketch point's angle about the axis and height along it, as the wall lays it out.
        let laid = |p: Point2| ((u0 + p.x * tx + p.y * ty) / r, z0 + p.x * kx + p.y * ky);
        let eps = 1e-9 * (1.0 + r);
        let on_wall = |(theta, height): (f64, f64)| {
            angles.iter().zip(&bounds).any(|(turn, along)| {
                turn.is_none_or(|(alo, ahi)| {
                    [theta - TAU, theta, theta + TAU]
                        .iter()
                        .any(|t| (alo - eps..=ahi + eps).contains(t))
                }) && along.is_none_or(|(zl, zh)| (zl - eps..=zh + eps).contains(&height))
            })
        };
        let mut missed = Vec::new();
        for (i, reg) in e.regions.iter().enumerate() {
            let pts = outline(reg);
            let c0 = centroid(&pts);
            let (theta, height) = laid(c0);
            let (lo2, hi2) = pts.iter().fold((c0, c0), |(l, h), p| {
                (
                    Point2::new(l.x.min(p.x), l.y.min(p.y)),
                    Point2::new(h.x.max(p.x), h.y.max(p.y)),
                )
            });
            let corners = [
                lo2,
                Point2::new(hi2.x, lo2.y),
                hi2,
                Point2::new(lo2.x, hi2.y),
            ];
            if !on_wall((theta, height)) || !corners.into_iter().all(|p| on_wall(laid(p))) {
                missed.push(i + 1);
                continue;
            }
            let (st, ct) = scx_num::fmath::sin_cos(theta);
            let radial = radial0 * ct + tangent0 * st;
            let tangent = tangent0 * ct - radial0 * st;
            let at_c = o + a * height + radial * r;
            let (x, y) = if along_axis {
                (a * kx.signum(), tangent)
            } else {
                (tangent, a * ky.signum())
            };
            let origin = at_c - x * c0.x - y * c0.y;
            let Some(local) = Frame::new(origin, x.cross(y), x) else {
                continue;
            };
            let made = scx_make::extrude(
                reg,
                &local,
                scx_make::Span::new(Length::from_mm(-pad), Length::from_mm(pad)),
                cx,
            )
            .map_err(|e| fail(Stage::Make, EmbossCause::Make(e)))?;
            prisms.push(made.body);
        }
        if !missed.is_empty() {
            return Err(fail(
                Stage::Make,
                EmbossCause::NotFitting { profiles: missed },
            ));
        }
    } else {
        let bx = slab
            .bounding_box()
            .ok_or_else(|| fail(Stage::Make, EmbossCause::Misses))?;
        let n = Vec3::from(e.plane.z());
        let (mut h0, mut h1) = (f64::INFINITY, f64::NEG_INFINITY);
        for corner in 0..8_u8 {
            let pick = |bit: u8, l: f64, u: f64| if corner & bit == 0 { l } else { u };
            let p = Point3::new(
                pick(1, bx.min().x, bx.max().x),
                pick(2, bx.min().y, bx.max().y),
                pick(4, bx.min().z, bx.max().z),
            );
            let h = (p - e.plane.origin()).dot(n);
            h0 = h0.min(h);
            h1 = h1.max(h);
        }
        let (start, end) = (h0 - d - 1.0, h1 + d + 1.0);
        for reg in e.regions {
            let made = scx_make::extrude(
                reg,
                &e.plane,
                scx_make::Span::new(Length::from_mm(start), Length::from_mm(end)),
                cx,
            )
            .map_err(|e| fail(Stage::Make, EmbossCause::Make(e)))?;
            prisms.push(made.body);
        }
    }

    // Every profile must reach the face: one that misses it would leave its letter out.
    let mut pieces = Vec::new();
    let mut missed = Vec::new();
    for (i, prism) in prisms.iter().enumerate() {
        let piece = boolean(prism, &slab, BooleanOp::Intersect, cx)
            .map_err(|e| fail(Stage::Boolean, EmbossCause::Boolean(e)))?
            .body;
        if piece.faces().len() == 0 {
            missed.push(i + 1);
            continue;
        }
        if piece.regions().filter(|r| r.is_solid()).count() > 1 {
            return Err(fail(
                Stage::Boolean,
                EmbossCause::PatchChoice { profile: i + 1 },
            ));
        }
        pieces.push(piece);
    }
    if !missed.is_empty() {
        return Err(fail(
            Stage::Make,
            EmbossCause::NotFitting { profiles: missed },
        ));
    }
    // united into one tool, applied in one Boolean
    let mut tool: Option<Brep> = None;
    for piece in pieces {
        tool = Some(match tool {
            None => piece,
            Some(t) => {
                boolean(&t, &piece, BooleanOp::Union, cx)
                    .map_err(|e| fail(Stage::Boolean, EmbossCause::Boolean(e)))?
                    .body
            }
        });
    }
    let tool = tool.ok_or_else(|| fail(Stage::Boolean, EmbossCause::Misses))?;
    let op = if e.depth > 0.0 {
        BooleanOp::Union
    } else {
        BooleanOp::Subtract
    };
    let done =
        boolean(body, &tool, op, cx).map_err(|e| fail(Stage::Boolean, EmbossCause::Boolean(e)))?;
    if done.changes.is_empty() {
        return Err(fail(Stage::Boolean, EmbossCause::Misses));
    }
    exit_since(Feature::Emboss, body, done, cx, Contacts::Refused)
}
