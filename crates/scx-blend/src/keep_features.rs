// Written for solidcorex. Apache-2.0.
//! A feature standing inside a round's band is kept (row `PT202`, the pin's
//! `blend/fillet_executive/session/keep_features.rs`, the SolidCraft fork's WR-703).
//!
//! A boss or a cut whose footprint is an inner loop of a face a round rolls on, lying whole in
//! the strip of that face the round takes (its band), stays: the round is built as if the
//! feature were not there, a cut's walls go on down to the round, and a boss's walls are
//! continued down from its footprint, along the face's normal, to the round.
//!
//! **The pin's method** (`FilletSession::keep_features_in_bands`): the round's sheet is built
//! along the whole edge; each sheet face is sectioned by each feature wall (a boss's walls
//! swept down from its footprint first), the pieces bounded by one feature's creases alone go,
//! and the kept sheet is imprinted on the body, the faces it encloses deleted, and the sheet
//! and the continued walls sewn in.
//!
//! **Here**, the same solid by the Boolean, as [`crate::crease`] replaces the pin's sheet trim
//! at creases. With `B` the body, `B0` the body with the features' faces deleted (the
//! footprint loop dropped, [`scx_local::delete_faces`]: no geometry is computed) and `R0` the
//! blend of `B0`:
//!
//! - a cut is kept by `R0 ∩ B`: the round less the cut's void, which is exactly the round
//!   trimmed at the cut's own walls;
//! - a boss is kept by `R ∪ (B ∩ C)`, with `C` the footprint swept along the face's normal
//!   from past the reaching rounds' faces to past the body: the boss and the column under its
//!   footprint, the pin's continued walls.
//!
//! The pieces of the pin (sections, piece classification, imprint, deletion and sewing) are
//! the Boolean's; none is written twice.
//!
//! **Decided before the blend** ([`ahead`]), on the pin's step 1 and the band's closed form:
//! an asked edge of one size (not a law), either straight between two planes or a closed
//! circle on a plane square to its axis whose other face turns about that axis (a rim); on
//! each of its planar faces, a loop holding no asked edge whose rim edges are all concave (a
//! boss) or all convex (a cut), its faces cut off from the rest of the body by the rim; the
//! footprint, of lines and circles, lies strictly inside the band: for a straight edge along
//! it strictly between its ends and between the edge and the line of the ball's contact on
//! that face, for a rim strictly between the edge's circle and the circle of the contact
//! ([`crate::trace::contact`] at the edge). A boss's walls must keep inside its
//! footprint's column: planes and cylinders along the normal, cones about it narrowing away
//! from the face, capped by planes square to it. Anything else (a footprint astride the
//! contact line, a curved support, a leaning or overhanging boss) takes the blend as it is,
//! which refuses a footprint in the band as [`InsertError::Consumed`].
//!
//! **A concave edge** keeps only bosses: its round only adds material, so a boss in its band
//! stands through the round, `R ∪ (B ∩ C)` as above, where the boss's top is clear of the fill
//! over all its footprint (above the chord between the round's contacts at the footprint's
//! nearest point to the edge, on a straight round). A boss the fill covers in part, and a cut
//! under the fill, have no one answer (the ball rolled over the boss, a closed cavity, or
//! filled as the pin fills a cut) and keep the refusal.
//!
//! **Differs from the pin.** The pin refuses a boss whose walls lean past the fillet's angular
//! tolerance (30 and 45 degrees in its tests); a cone narrowing away from the face is inside
//! its footprint's column at any lean and is kept here, the column under the footprint as for
//! an upright boss. That refusal is the tolerance cap of the pin's normal test, not a limit of
//! the result. On a rim the pin keeps a hole but loses its void (its volume is the round's
//! without the hole) and refuses a boss (`RoundNotSewn`); in a concave round's band it loses
//! a boss standing through the fill. Here each is its closed form (the tests in
//! `tests/keep_features.rs`).

use std::collections::BTreeSet;

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, Changes, EdgeShape, Entity, FaceId, Origin, Origins};
use scx_curve::Curve;
use scx_local::LocalError;
use scx_make::{MakeError, Span, extrude};
use scx_num::error::ErrorKind;
use scx_num::extent3d::Extent3d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

use crate::corner::BlendOptions;
use crate::flat::line_of;
use crate::insert::{blend_with, reported};
use crate::plan::{Bend, Character};
use crate::{BlendAsk, Blended, InsertError, MadeFace, Size, TraceError};

/// Why a feature kept in a band was not built.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum KeepError {
    /// The features' faces were not deleted.
    Delete(LocalError),
    /// A boss's column was not made.
    Make(MakeError),
    /// A Boolean did not finish.
    Boolean(BooleanError),
    /// A boss's column reaches the face of a round that does not roll on its face (pin
    /// #22144): the column would put back what that round takes.
    OtherRound {
        /// That round's face, in the blend of the body without the features.
        face: FaceId,
    },
}

impl KeepError {
    /// What kind of failure.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Delete(e) => e.kind(),
            Self::Make(e) => e.kind(),
            Self::Boolean(e) => e.kind(),
            Self::OtherRound { .. } => ErrorKind::Unsupported,
        }
    }
}

impl core::fmt::Display for KeepError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Delete(e) => write!(f, "the features' faces are not deleted: {e}"),
            Self::Make(e) => write!(f, "a boss's column is not made: {e}"),
            Self::Boolean(e) => write!(f, "the Boolean does not finish: {e}"),
            Self::OtherRound { .. } => write!(
                f,
                "a boss's column reaches a round that does not roll on the boss's face"
            ),
        }
    }
}

/// A feature kept in a band.
struct Feature {
    /// The face its footprint is a loop of.
    support: FaceId,
    /// Its faces: walls, caps, a cut's floor.
    faces: Vec<FaceId>,
    /// A boss's column: the footprint in its frame (origin on the support, z away from the
    /// material, towards the boss), and the footprint's box.
    column: Option<(Frame, Vec<Segment>, Extent3d)>,
}

/// The features `asks` keep on `body` (module docs), decided before the blend.
pub(crate) struct Kept {
    features: Vec<Feature>,
}

/// [`Kept`] for `asks` on `body`, `None` where no feature lies whole in a band of an asked
/// edge this module reads (module docs). Only an asked edge with a candidate loop on a face
/// reads its contact.
///
/// # Errors
///
/// A spent budget and a stop, from reading a contact or an edge.
pub(crate) fn ahead(
    body: &Brep,
    asks: &[BlendAsk],
    cx: &Cx<'_>,
) -> Result<Option<Kept>, InsertError> {
    let asked: BTreeSet<_> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    let zone = body.resolution().zone().mm();
    let mut features: Vec<Feature> = Vec::new();
    let mut taken: BTreeSet<FaceId> = BTreeSet::new();
    let mut budget = cx.budget();
    for ask in asks {
        if matches!(ask.size, Size::Law(_)) {
            continue;
        }
        for &edge in &ask.edges {
            let Some(e) = body.edge(edge) else { continue };
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            let fins: Vec<_> = e.fins().collect();
            let &[fa, fb] = fins.as_slice() else { continue };
            if fa.face == fb.face {
                continue;
            }
            let plane = |f: FaceId| {
                body.face(f).and_then(|f| match f.surface() {
                    Surface::Plane(p) => Some(*p.frame()),
                    _ => None,
                })
            };
            let Some(along) = Along::of(body, e.ends(), curve, *interval, [fa.face, fb.face])
            else {
                continue;
            };
            // the cheap test first: a loop on a face of the edge that holds no asked edge
            let candidates = |f: FaceId| {
                body.face(f).is_some_and(|face| {
                    face.loops()
                        .any(|l| l.uses().all(|u| !asked.contains(&u.edge().id())))
                })
            };
            if !candidates(fa.face) && !candidates(fb.face) {
                continue;
            }
            let size = ask.size.scale().mm();
            // a concave round only adds material: a boss in its band stands through it, and a
            // cut under it has no one answer (module docs), so only bosses are kept there
            let Character::Sharp(bend) =
                crate::plan::character(body, edge, size, &mut budget, cx.stop)
                    .map_err(InsertError::Plan)?
            else {
                continue;
            };
            // so a concave edge reads its contact only with a loop whose first rim edge is
            // concave (a boss's) on a face of the edge: a cut keeps main's cost to its refusal
            if bend == Bend::Concave {
                let mut boss_loop = false;
                for f in [fa.face, fb.face] {
                    let Some(face) = body.face(f) else { continue };
                    for l in face.loops() {
                        if boss_loop || l.uses().any(|u| asked.contains(&u.edge().id())) {
                            continue;
                        }
                        let Some(first) = l.uses().next() else {
                            continue;
                        };
                        boss_loop = crate::plan::character(
                            body,
                            first.edge().id(),
                            size,
                            &mut budget,
                            cx.stop,
                        )
                        .map_err(InsertError::Plan)?
                            == Character::Sharp(Bend::Concave);
                    }
                }
                if !boss_loop {
                    continue;
                }
            }
            let read = crate::trace::contact(
                body,
                edge,
                &ask.size,
                ask.section,
                cx.doc.resolution().approx(),
                &mut budget,
                cx.stop,
            );
            let contact = match read {
                Ok(Some(c)) => c,
                Ok(None) => continue,
                Err(TraceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
                Err(_) => return Err(InsertError::Stopped),
            };
            let (a, b) = (curve.point(interval.min()), curve.point(interval.max()));
            for (k, &support) in contact.faces.iter().enumerate() {
                let Some(&foot) = contact.station.feet().get(k) else {
                    continue;
                };
                let Some(normal) = plane(support).map(|f| Vec3::from(f.z())) else {
                    continue;
                };
                let band = match along {
                    Along::Line(dir) => Band::strip(a, b, dir, foot),
                    Along::Ring { centre, axis } => Band::ring(centre, axis, a, foot),
                };
                let Some(face) = body.face(support) else {
                    continue;
                };
                for l in face.loops() {
                    if l.uses().any(|u| asked.contains(&u.edge().id())) {
                        continue;
                    }
                    budget.charge(1)?;
                    let rim: Vec<_> = l.uses().map(|u| u.edge().id()).collect();
                    let Some(segs) = footprint(l, &band, normal, zone) else {
                        continue;
                    };
                    let Some(feature) = feature(
                        body,
                        support,
                        &rim,
                        &asked,
                        normal,
                        segs,
                        size,
                        &mut budget,
                        cx,
                    )?
                    else {
                        continue;
                    };
                    if bend == Bend::Concave
                        && !clears_fill(body, &feature, &band, &contact, k, rim.as_slice())
                    {
                        continue;
                    }
                    if feature.faces.iter().any(|f| taken.contains(f)) {
                        continue;
                    }
                    taken.extend(feature.faces.iter().copied());
                    features.push(feature);
                }
            }
        }
    }
    Ok((!features.is_empty()).then_some(Kept { features }))
}

/// Whether boss `feature` in the band of a concave straight round stands clear of the round's
/// fill over all its footprint (module docs): its top, at its lowest, above the chord from the
/// contact `k` on its support to the other contact, at the footprint's nearest point to the
/// edge. The fill lies under that chord (the round's arc bulges towards the corner, a chamfer's
/// is the chord), so the boss's top is out of the fill; `false` for a cut, a ring, or a boss
/// whose top is not found.
fn clears_fill(
    body: &Brep,
    feature: &Feature,
    band: &Band,
    contact: &crate::trace::Contact,
    k: usize,
    rim: &[scx_brep::EdgeId],
) -> bool {
    let Some((frame, _, footbox)) = &feature.column else {
        return false;
    };
    let Band::Strip {
        at, into, width, ..
    } = *band
    else {
        return false;
    };
    if k > 1 || width <= 0.0 {
        return false;
    }
    let feet = contact.station.feet();
    let (Some(&foot), Some(&other)) = (feet.get(k), feet.get(1 - k)) else {
        return false;
    };
    let up: Vec3 = frame.z().into();
    let o = frame.origin();
    let rise = (other - foot).dot(up).abs();
    let near = corners(*footbox)
        .into_iter()
        .map(|c| (c - at).dot(into))
        .fold(f64::INFINITY, f64::min)
        .max(0.0);
    let chord = rise * (1.0 - near / width).max(0.0);
    // the boss's top: its faces off the rim, each no lower than its box's lowest corner
    let rims: BTreeSet<_> = rim.iter().copied().collect();
    let top = feature
        .faces
        .iter()
        .filter_map(|&f| body.face(f))
        .filter(|f| f.uses().all(|u| !rims.contains(&u.edge().id())))
        .filter_map(scx_brep::Face::bounding_box)
        .map(|b| {
            corners(b)
                .into_iter()
                .map(|c| (c - o).dot(up))
                .fold(f64::INFINITY, f64::min)
        })
        .fold(f64::INFINITY, f64::min);
    top.is_finite() && top > chord + body.resolution().zone().mm()
}

/// How an asked edge runs, where this module reads its band ([`ahead`]).
#[derive(Clone, Copy)]
enum Along {
    /// A straight edge between two planes: its direction.
    Line(Vec3),
    /// A closed circle on a plane square to its axis, its other face turning about that axis
    /// (a rim): the round is the same in every section, so its contact on the plane is a
    /// circle about the axis.
    Ring {
        /// The circle's centre.
        centre: Point3,
        /// Its axis.
        axis: Vec3,
    },
}

impl Along {
    /// How the edge of `ends` along `curve` over `interval`, between `faces`, runs; `None`
    /// for any other edge.
    fn of(
        body: &Brep,
        ends: [scx_brep::VertexId; 2],
        curve: &Curve,
        interval: scx_num::extent1d::Extent1d,
        faces: [FaceId; 2],
    ) -> Option<Self> {
        let zone = body.resolution().zone().mm();
        let surface = |f: FaceId| body.face(f).map(scx_brep::Face::surface);
        let [sa, sb] = faces.map(surface);
        let (sa, sb) = (sa?, sb?);
        if let Some((_, dir)) = line_of(curve, interval, 1e-3 * zone) {
            return matches!((sa, sb), (Surface::Plane(_), Surface::Plane(_)))
                .then_some(Self::Line(dir));
        }
        let Curve::Circle(c) = curve else {
            return None;
        };
        if ends[0] != ends[1] {
            return None;
        }
        let (centre, z) = (c.frame().origin(), c.frame().z());
        let axis = Vec3::from(z);
        let radius = c.radius().mm();
        // a plane square to the axis on one side, a surface about the axis on the other
        let square = |s: &Surface| match s {
            Surface::Plane(p) => Vec3::from(p.frame().z()).cross(axis).length() <= zone / radius,
            _ => false,
        };
        let about = |s: &Surface| {
            scx_surface::turns_about(s, centre, z, Length::from_mm(zone), Length::from_mm(radius))
        };
        ((square(sa) && about(sb)) || (square(sb) && about(sa)))
            .then_some(Self::Ring { centre, axis })
    }
}

/// The part of a planar support a round takes (its band).
enum Band {
    /// A straight round's: from the edge's line to the line of the ball's contact, between
    /// the edge's ends.
    Strip {
        /// A point of the edge's line.
        at: Point3,
        /// Along the edge.
        dir: Vec3,
        /// Into the face, square to the edge.
        into: Vec3,
        /// The edge's ends along `dir`.
        ends: [f64; 2],
        /// The contact line's distance from the edge.
        width: f64,
    },
    /// A rim round's: the ring between the edge's circle and the circle of the ball's
    /// contact.
    Ring {
        /// The circles' centre.
        centre: Point3,
        /// Their axis.
        axis: Vec3,
        /// A direction square to the axis.
        x: Vec3,
        /// The ring's inner and outer radius.
        radii: [f64; 2],
    },
}

/// What a footprint reaches, in its band's measures: for a strip, along and across it; for a
/// ring, its least and greatest distance from the axis (`across` unused).
struct Reach {
    along: [f64; 2],
    across: [f64; 2],
}

impl Reach {
    const NONE: Self = Self {
        along: [f64::INFINITY, f64::NEG_INFINITY],
        across: [f64::INFINITY, f64::NEG_INFINITY],
    };
}

/// `span` grown to hold `lo..hi`.
fn grow(span: &mut [f64; 2], lo: f64, hi: f64) {
    *span = [span[0].min(lo), span[1].max(hi)];
}

impl Band {
    fn strip(a: Point3, b: Point3, dir: Vec3, foot: Point3) -> Self {
        let w = foot - a;
        let across = w - dir * w.dot(dir);
        let width = across.length();
        let into = if width > 0.0 { across / width } else { across };
        let (s, t) = (0.0_f64, (b - a).dot(dir));
        Self::Strip {
            at: a,
            dir,
            into,
            ends: [s.min(t), s.max(t)],
            width,
        }
    }

    /// The ring about `axis` through `centre`, between the circle through `on` and the one
    /// through `foot`.
    fn ring(centre: Point3, axis: Vec3, on: Point3, foot: Point3) -> Self {
        let off = |p: Point3| {
            let w = p - centre;
            w - axis * w.dot(axis)
        };
        let (edge, contact) = (off(on), off(foot).length());
        let r = edge.length();
        let x = if r > 0.0 { edge / r } else { edge };
        Self::Ring {
            centre,
            axis,
            x,
            radii: [r.min(contact), r.max(contact)],
        }
    }

    /// A point of the support where the footprint's frame stands, and that frame's x.
    fn frame_at(&self) -> (Point3, Vec3) {
        match *self {
            Self::Strip { at, dir, .. } => (at, dir),
            Self::Ring { centre, x, .. } => (centre, x),
        }
    }

    /// `reach` grown by the segment `p`..`q` (in the support).
    fn line(&self, p: Point3, q: Point3, reach: &mut Reach) {
        match *self {
            Self::Strip { at, dir, into, .. } => {
                for v in [p, q] {
                    let (s, t) = ((v - at).dot(dir), (v - at).dot(into));
                    grow(&mut reach.along, s, s);
                    grow(&mut reach.across, t, t);
                }
            }
            Self::Ring { centre, axis, .. } => {
                let off = |v: Point3| {
                    let w = v - centre;
                    w - axis * w.dot(axis)
                };
                let (a, b) = (off(p), off(q));
                let d = b - a;
                let len2 = d.dot(d);
                let t = if len2 > 0.0 {
                    (-a.dot(d) / len2).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                let near = (a + d * t).length();
                grow(&mut reach.along, near, a.length().max(b.length()));
            }
        }
    }

    /// `reach` grown by the disc of radius `r` about `c` (in the support).
    fn disc(&self, c: Point3, r: f64, reach: &mut Reach) {
        match *self {
            Self::Strip { at, dir, into, .. } => {
                let (s, t) = ((c - at).dot(dir), (c - at).dot(into));
                grow(&mut reach.along, s - r, s + r);
                grow(&mut reach.across, t - r, t + r);
            }
            Self::Ring { centre, axis, .. } => {
                let w = c - centre;
                let d = (w - axis * w.dot(axis)).length();
                grow(&mut reach.along, (d - r).max(0.0), d + r);
            }
        }
    }

    /// Whether `reach` lies strictly inside, by more than `zone`.
    fn holds(&self, reach: &Reach, zone: f64) -> bool {
        let (along, across) = (reach.along, reach.across);
        match *self {
            Self::Strip { ends, width, .. } => {
                along[0] > ends[0] + zone
                    && along[1] < ends[1] - zone
                    && across[0] > zone
                    && across[1] < width - zone
            }
            Self::Ring { radii, .. } => along[0] > radii[0] + zone && along[1] < radii[1] - zone,
        }
    }
}

/// The footprint loop `l` of a support of normal `normal` as segments in a frame on the
/// support (x along the band's edge, z along `normal`), where it is made of lines and circles
/// in the support's plane and lies whole in `band`; `None` otherwise.
fn footprint(
    l: scx_brep::Loop<'_>,
    band: &Band,
    normal: Vec3,
    zone: f64,
) -> Option<(Frame, Vec<Segment>, Extent3d)> {
    let (at, x_dir) = band.frame_at();
    let frame = Frame::new(at, normal, x_dir)?;
    let (x, y): (Vec3, Vec3) = (frame.x().into(), frame.y().into());
    let local = |p: Point3| Point2::new((p - at).dot(x), (p - at).dot(y));
    let mut reach = Reach::NONE;
    let mut segs = Vec::new();
    let mut boxed = scx_num::extent3d::Hull3d::EMPTY;
    for u in l.uses() {
        let edge = u.edge();
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return None;
        };
        let (p, q) = (u.start().point(), u.end().point());
        boxed.add_extent(edge.bounding_box()?);
        match curve {
            Curve::Line(_) => {
                band.line(p, q, &mut reach);
                segs.push(Segment::line(local(p), local(q)));
            }
            Curve::Circle(c) => {
                if Vec3::from(c.frame().z()).cross(normal).length() > zone / c.radius().mm() {
                    return None;
                }
                let centre = c.frame().origin();
                if (centre - at).dot(normal).abs() > zone {
                    return None;
                }
                let r = c.radius().mm();
                band.disc(centre, r, &mut reach);
                if (p - q).length() <= zone {
                    segs.push(Segment::Circle {
                        centre: local(centre),
                        radius: r,
                        sense: Sense::Forward,
                    });
                } else {
                    let (a, b, m) = (local(p), local(q), local(curve.point(interval.mid())));
                    let (ab, am) = (b - a, m - a);
                    let sense = if ab.x * am.y - ab.y * am.x < 0.0 {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    };
                    segs.push(Segment::arc(local(centre), a, b, sense));
                }
            }
            _ => return None,
        }
    }
    band.holds(&reach, zone)
        .then(|| boxed.finish().map(|b| (frame, segs, b)))
        .flatten()
}

/// The feature whose footprint is the loop of rim edges `rim` on `support`: its faces, cut
/// off from the rest of the body by the rim, and a boss's column; `None` where the rim is not
/// all of one bend, the faces reach the support or an asked edge, or a boss's faces do not
/// keep inside its column (module docs).
#[allow(clippy::too_many_arguments)]
fn feature(
    body: &Brep,
    support: FaceId,
    rim: &[scx_brep::EdgeId],
    asked: &BTreeSet<scx_brep::EdgeId>,
    normal: Vec3,
    (frame, segs, footbox): (Frame, Vec<Segment>, Extent3d),
    size: f64,
    budget: &mut scx_num::budget::Budget,
    cx: &Cx<'_>,
) -> Result<Option<Feature>, InsertError> {
    let zone = body.resolution().zone().mm();
    let mut bends = BTreeSet::new();
    let mut walls: BTreeSet<FaceId> = BTreeSet::new();
    for &e in rim {
        let Some(edge) = body.edge(e) else {
            return Ok(None);
        };
        let fins: Vec<_> = edge.fins().collect();
        let &[a, b] = fins.as_slice() else {
            return Ok(None);
        };
        let wall = if a.face == support { b.face } else { a.face };
        if wall == support {
            return Ok(None);
        }
        walls.insert(wall);
        match crate::plan::character(body, e, size, budget, cx.stop).map_err(InsertError::Plan)? {
            Character::Sharp(bend) => {
                bends.insert(bend == Bend::Convex);
            }
            Character::Smooth => return Ok(None),
        }
    }
    let [convex] = bends.into_iter().collect::<Vec<_>>()[..] else {
        return Ok(None);
    };
    let boss = !convex;
    // the faces the rim cuts off: across every edge but the rim's
    let rims: BTreeSet<_> = rim.iter().copied().collect();
    let mut faces: BTreeSet<FaceId> = walls.clone();
    let mut front: Vec<FaceId> = walls.iter().copied().collect();
    while let Some(f) = front.pop() {
        budget.charge(1)?;
        let Some(face) = body.face(f) else {
            return Ok(None);
        };
        for u in face.uses() {
            let e = u.edge();
            if rims.contains(&e.id()) {
                continue;
            }
            if asked.contains(&e.id()) {
                return Ok(None);
            }
            for fin in e.fins() {
                if fin.face == support {
                    return Ok(None);
                }
                if faces.insert(fin.face) {
                    front.push(fin.face);
                }
            }
        }
    }
    let faces: Vec<FaceId> = faces.into_iter().collect();
    if !boss {
        return Ok(Some(Feature {
            support,
            faces,
            column: None,
        }));
    }
    // a boss: towards it from the support
    let o = frame.origin();
    let side = faces
        .iter()
        .filter_map(|&f| body.face(f))
        .flat_map(|f| f.uses().map(|u| u.start().point()).collect::<Vec<_>>())
        .map(|p| (p - o).dot(normal))
        .find(|h| h.abs() > zone);
    let Some(side) = side else {
        return Ok(None);
    };
    let up = if side > 0.0 { normal } else { -normal };
    let reach = footbox.max_length();
    if !faces
        .iter()
        .all(|&f| inside_column(body, f, &walls, up, &frame, reach, zone))
    {
        return Ok(None);
    }
    let Some(frame) = Frame::new(o, up, frame.x().into()) else {
        return Ok(None);
    };
    // the footprint seen from the boss side: x kept, y turned with z
    let segs = if side > 0.0 {
        segs
    } else {
        segs.into_iter().map(mirror_y).collect()
    };
    Ok(Some(Feature {
        support,
        faces,
        column: Some((frame, segs, footbox)),
    }))
}

/// A segment with its y coordinates negated (the frame turned half about its x axis).
fn mirror_y(s: Segment) -> Segment {
    let m = |p: Point2| Point2::new(p.x, -p.y);
    match s {
        Segment::Line { start, end } => Segment::line(m(start), m(end)),
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => Segment::arc(m(centre), m(start), m(end), sense.reversed()),
        Segment::Circle {
            centre,
            radius,
            sense,
        } => Segment::Circle {
            centre: m(centre),
            radius,
            sense: sense.reversed(),
        },
        other => other,
    }
}

/// Whether boss face `f` keeps inside its footprint's column (module docs): a wall a plane or
/// cylinder along `up`, or a cone about it narrowing away from the support; any other face a
/// plane square to `up` bounded by walls and such planes alone.
fn inside_column(
    body: &Brep,
    f: FaceId,
    walls: &BTreeSet<FaceId>,
    up: Vec3,
    frame: &Frame,
    reach: f64,
    zone: f64,
) -> bool {
    let Some(face) = body.face(f) else {
        return false;
    };
    // an angle read within the zone over the footprint's size
    let tilt = zone / reach.max(zone);
    let along = |z: Vec3| z.cross(up).length() <= tilt;
    match face.surface() {
        Surface::Plane(p) => {
            let z: Vec3 = p.frame().z().into();
            if walls.contains(&f) {
                z.dot(up).abs() <= tilt
            } else {
                along(z)
            }
        }
        Surface::Cylinder(c) => walls.contains(&f) && along(c.frame().z().into()),
        Surface::Cone(c) => {
            if !walls.contains(&f) || !along(c.frame().z().into()) {
                return false;
            }
            // narrowing away from the support: every point of the face no farther from the
            // axis than the rim's
            let (centre, axis): (Point3, Vec3) = (c.frame().origin(), c.frame().z().into());
            let off = |p: Point3| {
                let w = p - centre;
                (w - axis * w.dot(axis)).length()
            };
            let o = frame.origin();
            let pts: Vec<(f64, f64)> = face
                .uses()
                .map(|u| {
                    let p = u.start().point();
                    ((p - o).dot(up), off(p))
                })
                .collect();
            let rim = pts
                .iter()
                .filter(|(h, _)| h.abs() <= zone)
                .map(|(_, r)| *r)
                .fold(f64::NEG_INFINITY, f64::max);
            rim.is_finite() && pts.iter().all(|(_, r)| *r <= rim + zone)
        }
        _ => false,
    }
}

/// `body` with `asks` blended and the features of `kept` kept (module docs).
///
/// # Errors
///
/// [`InsertError::Kept`] where a step does not finish, and [`blend_with`]'s errors of the body
/// without the features.
pub(crate) fn blend_kept(
    body: &Brep,
    asks: &[BlendAsk],
    kept: &Kept,
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    let first = kept
        .features
        .first()
        .map_or(FaceId::from_raw(0), |f| f.support);
    let refuse = |face: FaceId| move |cause: KeepError| InsertError::Kept { face, cause };
    let gone: Vec<FaceId> = kept.features.iter().flat_map(|f| f.faces.clone()).collect();
    let deleted = scx_local::delete_faces(body, &gone, cx)
        .map_err(|e| refuse(first)(KeepError::Delete(e)))?;
    let Blended {
        done,
        mut made,
        mut fills,
    } = blend_with(&deleted.body, asks, opts, cx)?;
    let mut work = done.report.work;
    let mut changes = deleted.changes.then(done.changes, &done.body, |o| o);
    let mut at = done.body;
    let live = |r0: &Brep, e: Entity| -> Origin {
        let here = match e {
            Entity::Face(f) => r0.face(f).is_some().then_some(Origin::Face(f)),
            Entity::Edge(g) => r0.edge(g).is_some().then_some(Origin::Edge(g)),
            Entity::Vertex(v) => r0.vertex(v).is_some().then_some(Origin::Vertex(v)),
            _ => None,
        };
        here.unwrap_or(Origin::Free)
    };
    // the cuts: what is left of the round in the body
    if kept.features.iter().any(|f| f.column.is_none()) {
        let face = kept
            .features
            .iter()
            .find(|f| f.column.is_none())
            .map_or(first, |f| f.support);
        let step = boolean(&at, body, BooleanOp::Intersect, cx)
            .map_err(|e| refuse(face)(KeepError::Boolean(e)))?;
        let mapped = operand_origins(step.changes, |e| vec![live(&at, e)]);
        work += step.report.work;
        carry_made(&mut made, &mut fills, &mapped, &step.body);
        changes = changes.then(mapped, &step.body, |o| o);
        at = step.body;
    }
    // the bosses: each with the column under its footprint
    let reaching = |m: &MadeFace, support: FaceId| {
        body.edge(m.edge)
            .is_some_and(|e| e.fins().any(|f| f.face == support))
    };
    for f in &kept.features {
        let Some((frame, segs, footbox)) = &f.column else {
            continue;
        };
        let up: Vec3 = frame.z().into();
        let o = frame.origin();
        let depth_of = |b: Extent3d| {
            corners(b)
                .into_iter()
                .map(|c| (o - c).dot(up))
                .fold(0.0, f64::max)
        };
        let mut sheet = scx_num::extent3d::Hull3d::EMPTY;
        for m in made.iter().filter(|m| reaching(m, f.support)) {
            if let Some(b) = at.face(m.face).and_then(scx_brep::Face::bounding_box) {
                sheet.add_extent(b);
            }
        }
        let Some(sheet) = sheet.finish() else {
            continue;
        };
        let depth = depth_of(sheet) + sheet.max_length();
        let whole = body.bounding_box().unwrap_or(sheet);
        let height = corners(whole)
            .into_iter()
            .map(|c| (c - o).dot(up))
            .fold(0.0, f64::max)
            + whole.max_length();
        // the column's box, and the rounds that do not roll on the support kept clear of it
        let column_box = Extent3d::hull(
            corners(*footbox)
                .into_iter()
                .flat_map(|c| [c - up * depth, c + up * height]),
        );
        if let Some(cb) = column_box
            && let Some(other) = made.iter().filter(|m| !reaching(m, f.support)).find(|m| {
                at.face(m.face)
                    .and_then(scx_brep::Face::bounding_box)
                    .is_some_and(|b| !b.are_disjoint(&cb, 0.0))
            })
        {
            return Err(refuse(f.support)(KeepError::OtherRound {
                face: other.face,
            }));
        }
        let region = Region::new(segs.clone(), Vec::new(), cx.doc.resolution())
            .map_err(|e| refuse(f.support)(KeepError::Make(e.into())))?;
        let span = Span::new(Length::from_mm(-depth), Length::from_mm(height));
        let column = extrude(&region, frame, span, cx)
            .map_err(|e| refuse(f.support)(KeepError::Make(e)))?
            .body;
        let tool = boolean(body, &column, BooleanOp::Intersect, cx)
            .map_err(|e| refuse(f.support)(KeepError::Boolean(e)))?;
        let step = boolean(&at, &tool.body, BooleanOp::Union, cx)
            .map_err(|e| refuse(f.support)(KeepError::Boolean(e)))?;
        work += tool.report.work + step.report.work;
        // the tool's entities stand for the body's they came from, where the round left them
        let of_tool = |e: Entity| -> Vec<Origin> {
            let created = match e {
                Entity::Face(x) => tool.changes.faces.origins(x),
                Entity::Edge(x) => tool.changes.edges.origins(x),
                Entity::Vertex(x) => tool.changes.vertices.origins(x),
                _ => None,
            };
            match created {
                Some(os) => os
                    .iter()
                    .map(|o| match o {
                        Origin::Face(x) => live(&at, Entity::Face(*x)),
                        Origin::Edge(x) => live(&at, Entity::Edge(*x)),
                        Origin::Vertex(x) => live(&at, Entity::Vertex(*x)),
                        _ => Origin::Free,
                    })
                    .collect(),
                None => vec![live(&at, e)],
            }
        };
        let mapped = operand_origins(step.changes, of_tool);
        carry_made(&mut made, &mut fills, &mapped, &step.body);
        changes = changes.then(mapped, &step.body, |o| o);
        at = step.body;
    }
    let report = reported(&at, work);
    Ok(Blended {
        done: Done::new(at, changes, report),
        made,
        fills,
    })
}

/// The eight corners of a box.
fn corners(b: Extent3d) -> [Point3; 8] {
    let (lo, hi) = (b.min(), b.max());
    core::array::from_fn(|i| {
        Point3::new(
            if i & 1 == 0 { lo.x } else { hi.x },
            if i & 2 == 0 { lo.y } else { hi.y },
            if i & 4 == 0 { lo.z } else { hi.z },
        )
    })
}

/// A Boolean's changes with each origin naming its tool (operand 1) replaced by what `of`
/// says that entity stands for, and the tool's coincidences dropped: the edit then names only
/// the body it edited.
fn operand_origins(mut c: Changes, of: impl Fn(Entity) -> Vec<Origin>) -> Changes {
    let map = |os: &[Origin]| -> Vec<Origin> {
        let mut out: Vec<Origin> = os
            .iter()
            .flat_map(|o| match *o {
                Origin::Operand(op, e) if op.raw() == 1 => of(e),
                Origin::Operand(..) => vec![Origin::Free],
                o => vec![o],
            })
            .collect();
        out.sort_unstable();
        out.dedup();
        if out.len() > 1 {
            out.retain(|o| *o != Origin::Free);
        }
        out
    };
    for (_, os) in &mut c.faces.created {
        *os = Origins::new(map(os.as_slice()));
    }
    for (_, os) in &mut c.edges.created {
        *os = Origins::new(map(os.as_slice()));
    }
    for (_, os) in &mut c.vertices.created {
        *os = Origins::new(map(os.as_slice()));
    }
    for m in &mut c.faces.merged {
        m.taken = map(&m.taken);
    }
    for m in &mut c.edges.merged {
        m.taken = map(&m.taken);
    }
    for m in &mut c.vertices.merged {
        m.taken = map(&m.taken);
    }
    c.faces.coincident.clear();
    c.edges.coincident.clear();
    c.vertices.coincident.clear();
    c
}

/// The made faces and fills carried across one step: a face kept stays, each piece cut from a
/// made face is made as it was, a face gone goes.
fn carry_made(made: &mut Vec<MadeFace>, fills: &mut [crate::MadeFill], c: &Changes, out: &Brep) {
    let mut next = Vec::with_capacity(made.len());
    for m in made.iter() {
        if out.face(m.face).is_some() && !c.faces.removed.contains(&m.face) {
            next.push(m.clone());
        }
        for (piece, os) in &c.faces.created {
            if os.contains(Origin::Face(m.face)) {
                let mut p = m.clone();
                p.face = *piece;
                next.push(p);
            }
        }
    }
    *made = next;
    for fill in fills {
        fill.carried(c, out);
    }
}
