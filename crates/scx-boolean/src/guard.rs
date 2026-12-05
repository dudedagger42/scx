// Written for solidcorex. Apache-2.0.
//! The two guards that keep a Boolean from returning a wrong body as a success (CO8, 74 §77).
//!
//! - **A solid lost below the resolution** ([`thin_at_contacts`]). Where two faces meet
//!   tangentially within coincidence (a touch point, or a tangent section), stage 4 reads them
//!   as touching. Their exact surfaces may still cross there: two balls overlapping by 1e-6
//!   under a 1e-5 resolution have a lens between them that is in both. When the selection
//!   makes that sliver solid and both cells beside it void (an intersection's lens), the
//!   result would drop a whole solid as if it were not there: refused with
//!   [`BooleanRefusal::ThinnerThanResolution`]. A sliver that joins solid on one side (a union's
//!   neck, a subtraction's dimple) is within the resolution of the result and passes; so does
//!   a void sliver (a gap closed within the resolution). At a tangent section the sliver is
//!   refused even where its solid is kept elsewhere: a wall between two voids, thinner than
//!   the resolution along the line, is closed there into an edge of four fins, a body
//!   touching itself where the exact one is a manifold wall (a tube bored a micron from its
//!   wall, brep-bench `tangent/bore-a-micron-from-the-wall`, research 88 `PF506`). Surfaces
//!   tangent within rounding (a wall of nothing) build the four-fin edge as D5 has it. Faces stage 4 found coincident over a
//!   patch are asked the same at points of the patch (`MR1q`, 74 §106): a cube less a copy of
//!   itself raised by less than the resolution would otherwise lose the slab between them, and
//!   a cube in common with the half-space above a plane a millionth steep through its top's
//!   middle the wedge between them (research 88 `BB1`). Where one of them is a net read as the
//!   plane or cylinder it is ([`crate::reading`]), a film no thicker than the net is proved
//!   within of that is the net's own error, not a solid, and passes (`PF907b`).
//! - **A body enclosing no volume** ([`encloses_volume`]). Every solid region of a built
//!   result must enclose a certified volume above the resolution's cube; a region whose
//!   enclosure cannot leave zero, or stays below it, is
//!   [`BooleanDefect::NoVolume`]. An empty result (no faces) is a correct answer and passes.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, FaceId};
use scx_mass::{MassError, MassUnsupported, Sign};
use scx_num::budget::{Budget, Stop};
use scx_num::consts::EPS_REL;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_ssi::general::SharedRegion;
use scx_surface::Surface;

use crate::cells::{Labels, Membership, Rule};
use crate::classify::material_back;
use crate::error::{BooleanDefect, BooleanError, BooleanRefusal};
use crate::faceface::FaceFace;
use crate::geom::{Operands, Side, surface_foot};
use scx_ssi::analytic::Contact;

/// Units in the last place of a foot's coordinates that the offset between two feet may
/// carry: each foot is a closed form of a few roundings at the coordinates' magnitude, and
/// the offset is their difference read along a normal.
const COORD_ROUNDINGS: f64 = 16.0;

/// The rounding of a unit normal's direction, in radians, generously.
const NORMAL_ROUNDING: f64 = 1e-9;

/// Refuses a selection that would drop a solid sliver thinner than the resolution at a
/// tangent contact of stage 4 (a touch point, or a tangent section's middle), where the exact
/// surfaces cross, or between two faces it found coincident over a patch (at the vertex
/// centroid of the patch's first piece and, unless both faces lie on one surface, halfway from
/// it to each of the piece's corners, on `a`'s surface), where the exact surfaces stand apart.
///
/// Along `a`'s face normal at the contact, `a`'s surface is at 0 and `b`'s at `s` (each
/// surface's foot of the contact point). Where `|s|` is above rounding the cells below, between
/// and above the two surfaces are read off the faces' sides; a solid cell between two void
/// ones, of a kind no kept face bounds (`kept` says whether one does), is a solid the result
/// loses; at a tangent section, of any kind, a wall the result pinches to an edge (`PF506`). A component of the same kind kept elsewhere hides a lost one (two separate
/// overlaps, one thin at a touch): not caught.
///
/// Its work is two foot points per tangent contact, and per asked point of a coincident pair
/// (one more than the piece has corners, or the centroid alone on one surface), where the
/// operation could lose a solid there (an intersection's, or a subtraction's across a
/// coincident pair) or, at a tangent section, pinch a wall between two voids (a subtraction
/// whose tangent faces both bound the wall); none elsewhere.
///
/// # Errors
///
/// [`BooleanRefusal::ThinnerThanResolution`] as above; the feet's errors.
pub(crate) fn thin_at_contacts(
    ops: Operands<'_>,
    ff: &FaceFace,
    rule: &Rule<'_>,
    labels: Labels<'_>,
    kept: &dyn Fn(Membership) -> bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let touches = ff.touches.iter().map(|t| (t.faces, t.at, Asked::Point));
    let tangents = ff
        .sections
        .iter()
        .filter(|s| s.contact == Contact::Tangent)
        .map(|s| (s.faces, s.curve.point(s.t.mid()), Asked::Section));
    // An edge lying on a face of the other side (a cylinder's seam on the ruling where a
    // bore touches the wall) is a tangent line where a face beside it is tangent to that
    // face there, which `lost_sliver` reads off their normals.
    let lying = ff.lying.iter().flat_map(|l| {
        let edge = ops.of(l.side).edge(l.edge);
        let line = edge.and_then(|e| match e.shape() {
            scx_brep::EdgeShape::Curve { curve, .. } => {
                let t = l.t.mid();
                Some((
                    curve.point(t),
                    curve.tangent_dir(t, Approach::Above)?.as_vec(),
                ))
            }
            scx_brep::EdgeShape::Collapsed => None,
        });
        let beside: BTreeSet<FaceId> =
            edge.map_or_else(BTreeSet::new, |e| e.fins().map(|f| f.face).collect());
        beside.into_iter().filter_map(move |own| {
            let (at, tangent) = line?;
            let faces = match l.side {
                Side::A => [own, l.face],
                Side::B => [l.face, own],
            };
            Some((faces, at, Asked::Lying(tangent)))
        })
    });
    // A coincident pair is asked at its first polygon's centroid and halfway from it to each
    // of the corners: two planes within coincidence that cross under the piece
    // (a wedge a millionth steep, research 88 `BB1`) stand apart nowhere near a centroid on
    // their crossing line, and furthest apart at the piece's corners. Two faces on one
    // surface stand apart nowhere: the centroid alone is asked (a part less itself). A region
    // that has no outline of its own is asked at the points beside it that are known.
    let coincident = ff.coincident.iter().flat_map(|c| {
        let surface = ops.a.face(c.faces[0]).map(scx_brep::Face::surface);
        let same =
            surface.is_some_and(|s| ops.b.face(c.faces[1]).is_some_and(|f| f.surface() == s));
        let at = match c.shared.first() {
            Some(SharedRegion::Polygon(o)) => across(&o.on_a, same),
            Some(SharedRegion::InBothFaces(at)) => at.iter().map(|[a, _]| *a).collect(),
            None => Vec::new(),
        };
        at.into_iter()
            .filter_map(move |uv| Some((c.faces, surface?.point(uv), Asked::Point)))
    });
    let films: BTreeMap<[FaceId; 2], f64> =
        ff.coincident.iter().map(|c| (c.faces, c.film)).collect();
    for (faces, at, asked) in touches.chain(tangents).chain(lying).chain(coincident) {
        stop.check()?;
        let film = films.get(&faces).copied().unwrap_or(0.0);
        let kept = |m| matches!(asked, Asked::Point) && kept(m);
        if lost_sliver(
            ops, faces, at, asked, film, rule, labels, &kept, budget, stop,
        )? {
            return Err(BooleanError::Refused(
                BooleanRefusal::ThinnerThanResolution { faces },
            ));
        }
    }
    Ok(())
}

/// Where in the convex polygon `poly` a coincident pair is asked: its centroid, and unless the
/// two faces are the `same` surface, halfway from there to each corner.
fn across(poly: &[Point2], same: bool) -> Vec<Point2> {
    let Some(mid) = crate::faceface::centroid(poly) else {
        return Vec::new();
    };
    let corners = if same { &[][..] } else { poly };
    let toward = corners
        .iter()
        .map(|q| Point2::new(0.5 * (mid.x + q.x), 0.5 * (mid.y + q.y)));
    core::iter::once(mid).chain(toward).collect()
}

/// What a point [`thin_at_contacts`] asks stands for.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Asked {
    /// A touch point, or a point of a coincident pair: a sliver whose solid is kept
    /// elsewhere passes.
    Point,
    /// The middle of a tangent section: a wall between two voids is pinched to an edge.
    Section,
    /// The middle of an edge lying on a face of the other side, the edge's unit tangent
    /// there: as a section where the faces are tangent at the feet.
    Lying(Vec3),
}

/// Whether two surfaces an edge lies on could be tangent along it by the test the feet
/// would make, read exactly and before any foot (`PF506b`), so that flush and crossing
/// pairs take none. One surface on both sides stands apart nowhere (a part less itself).
/// A plane's normal is its frame's axis and turns by nothing; a cylinder's is square to its
/// axis everywhere and turns by at most the zone over its radius: two planes whose normals
/// disagree, or a plane whose normal leans off square to a cylinder's axis by more than
/// that, cross at an angle wherever the feet would fall. `true` otherwise, for the feet to
/// settle.
fn may_be_tangent(a: &Surface, b: &Surface, zone: f64) -> bool {
    if a == b {
        return false;
    }
    let plane_cylinder = |p: &scx_surface::Plane, c: &scx_surface::Cylinder| {
        p.frame().z().as_vec().dot(c.frame().z().as_vec()).abs()
            <= zone / c.radius().mm() + NORMAL_ROUNDING
    };
    match (a, b) {
        (Surface::Plane(pa), Surface::Plane(pb)) => {
            pa.frame()
                .z()
                .as_vec()
                .cross(pb.frame().z().as_vec())
                .length()
                <= NORMAL_ROUNDING
        }
        (Surface::Plane(p), Surface::Cylinder(c)) | (Surface::Cylinder(c), Surface::Plane(p)) => {
            plane_cylinder(p, c)
        }
        _ => true,
    }
}

/// Whether the selection would lose a solid sliver at `at` between `faces`. The cells
/// are read first for each way the surfaces could lie (which crosses which, normals with or
/// against each other): where none loses a solid (a union, or a subtraction that keeps the
/// rest of the wall, `kept` answering so; at a tangent section it never does) the feet are
/// not taken. Surfaces no farther apart than `film` (beyond rounding) have no sliver between
/// them: the proved distance of the faces from the surfaces they were read as, 0 for faces
/// compared as they are.
#[expect(clippy::too_many_arguments, reason = "the build's read-only context")]
fn lost_sliver(
    ops: Operands<'_>,
    [fa, fb]: [FaceId; 2],
    at: Point3,
    asked: Asked,
    film: f64,
    rule: &Rule<'_>,
    labels: Labels<'_>,
    kept: &dyn Fn(Membership) -> bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let [front, back] = labels.face_cells(ops.a, fa)?;
    let b_back = material_back(ops.b, fb)?;
    // With `a`'s surface at 0 and `b`'s at `s` along `a`'s normal, `b`'s normal with
    // (`toward`) or against it: whether the cell between is solid, those either side void,
    // and no kept face bounds a solid cell of the between cell's kind (a wall thinned to the
    // resolution at a contact is one solid with the rest of its cell, and kept).
    let lost = |s: f64, toward: bool| {
        // The cell at height `h`: `a`'s side of its face, `b` added where `h` is on `b`'s
        // material side.
        let cell = |h: f64| -> Membership {
            let m = if h > 0.0 { front } else { back };
            let in_front_of_b = ((h - s) > 0.0) == toward;
            if in_front_of_b == b_back {
                m
            } else {
                m.union(labels.tool)
            }
        };
        let (lo, hi) = (s.min(0.0), s.max(0.0));
        let width = hi - lo;
        let solid = |h: f64| (rule.solid)(cell(h));
        let between = cell(0.5 * (lo + hi));
        (rule.solid)(between) && !solid(lo - width) && !solid(hi + width) && !kept(between)
    };
    if ![(1.0, true), (1.0, false), (-1.0, true), (-1.0, false)]
        .into_iter()
        .any(|(s, toward)| lost(s, toward))
    {
        return Ok(false);
    }
    let defect = || BooleanError::Defect(BooleanDefect::Build);
    let (Some(face_a), Some(face_b)) = (ops.a.face(fa), ops.b.face(fb)) else {
        return Err(defect());
    };
    let zone = ops.a.resolution().zone().mm();
    if matches!(asked, Asked::Lying(_)) && !may_be_tangent(face_a.surface(), face_b.surface(), zone)
    {
        return Ok(false);
    }
    // Two planes an edge lies on (parallel, as `may_be_tangent` left them): their feet are
    // the point's projections and their normals their frames' axes, read exactly with no
    // inversion; a plane turns by nothing, so no bend is read.
    let planes = match (asked, face_a.surface(), face_b.surface()) {
        (Asked::Lying(_), Surface::Plane(pa), Surface::Plane(pb)) => Some((pa, pb)),
        _ => None,
    };
    let (na, nb, at_a, at_b) = if let Some((pa, pb)) = planes {
        let foot = |p: &scx_surface::Plane| {
            let n = p.frame().z().as_vec();
            (n, at - n * (at - p.frame().origin()).dot(n))
        };
        let ((na, at_a), (nb, at_b)) = (foot(pa), foot(pb));
        (na, nb, at_a, at_b)
    } else {
        // The surfaces' feet only: where they lie against their faces is not read.
        let (uv_a, at_a, _) = surface_foot(face_a, Side::A, at, budget, stop)?;
        let (uv_b, at_b, _) = surface_foot(face_b, Side::B, at, budget, stop)?;
        let normal = |face: scx_brep::Face<'_>, uv| {
            face.surface()
                .normal(uv, [Approach::Above; 2])
                .map(scx_num::math::UnitVec3::as_vec)
        };
        // No normal (a cone's apex): nothing to read, as stage 4 read nothing.
        let (Some(na), Some(nb)) = (normal(face_a, uv_a), normal(face_b, uv_b)) else {
            return Ok(false);
        };
        if let Asked::Lying(tangent) = asked {
            // Tangent where the normals at the feet agree within what the feet's distance
            // along the line, at most the zone, turns them by (each surface's largest
            // curvature times the zone), plus rounding: else the faces cross at an angle there
            // and stand as no sliver.
            let bend = |face: scx_brep::Face<'_>, uv| {
                face.surface()
                    .normal_curvature(uv, [Approach::Above; 2], tangent)
                    .map(|b| b.largest)
            };
            let (Some(ka), Some(kb)) = (bend(face_a, uv_a), bend(face_b, uv_b)) else {
                return Ok(false);
            };
            if na.cross(nb).length() > (ka + kb) * zone + NORMAL_ROUNDING {
                return Ok(false);
            }
        }
        (na, nb, at_a, at_b)
    };
    let s = (at_b - at_a).dot(na);
    // Below this `s` is the feet's rounding: relative to the faces' own size, plus a few
    // units in the last place of the coordinates the feet are written in. Not relative to
    // the distance from the origin, which read a lens 1e-6 thick a million out as rounding
    // and lost it (`MR1q`, 74 §106).
    let size = [face_a.bounding_box(), face_b.bounding_box()]
        .into_iter()
        .flatten()
        .map(|b| {
            let d = b.size();
            d.x.max(d.y).max(d.z)
        })
        .fold(1.0_f64, f64::max);
    let coords = [at.x, at.y, at.z]
        .into_iter()
        .fold(0.0_f64, |m, c| m.max(c.abs()));
    // What a net was proved within of the surface it was read as says no more than that of
    // a film beside it, so `film` (0 for surfaces compared as they are) passes too.
    if s.abs() <= film + EPS_REL * size + COORD_ROUNDINGS * f64::EPSILON * coords {
        return Ok(false);
    }
    Ok(lost(s, na.dot(nb) > 0.0))
}

/// The operands' faces stage 4 found coincident with a face of the other side over a patch,
/// `a`'s then `b`'s: the only faces a result cell of no volume can be bounded by (see
/// [`encloses_volume`]).
pub(crate) fn near_faces(ff: &FaceFace) -> BTreeSet<(Side, FaceId)> {
    ff.coincident
        .iter()
        .flat_map(|c| [(Side::A, c.faces[0]), (Side::B, c.faces[1])])
        .collect()
}

/// Defect unless every solid region of `body` encloses a certified volume above the cube of
/// its resolution: its shells' signed volumes, each refined until it excludes zero, sum above
/// it. A region whose shell scx-mass cannot read (a face with no series form) is passed: the
/// guard answers only where the enclosure does.
///
/// A closed shell encloses no volume only where its faces lie within coincidence of each
/// other over patches: faces that cross transversally, or meet tangentially along a curve or
/// at a point, bound a cell of some volume (a sliver at a tangent contact is
/// [`thin_at_contacts`]' to refuse). So a region is asked only where every face of its shells
/// is `near` (its draft face's operand face is one of [`near_faces`], or it has none); a
/// region with a face that is not is passed unasked, which keeps the guard's cost (a sign
/// enclosure per shell) off every Boolean but those whose result is all coincident faces.
///
/// # Errors
///
/// [`BooleanDefect::NoVolume`]; the budget and the stop flag.
pub(crate) fn encloses_volume(
    body: &Brep,
    near: impl Fn(FaceId) -> bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let zone = body.resolution().zone().mm();
    let floor = zone * zone * zone;
    let mut scratch = scx_brep::op::Scratch::new();
    for region in body.regions().filter(|r| r.is_solid()) {
        if !region
            .shells()
            .all(|s| s.faces().all(|(f, _)| near(f.id())))
        {
            continue;
        }
        let no_volume = || {
            BooleanError::Defect(BooleanDefect::NoVolume {
                region: region.id(),
            })
        };
        let mut hi = 0.0;
        for shell in region.shells() {
            match scx_mass::net_volume_signed(body, shell.id(), &mut scratch, budget, stop) {
                Ok(v) if v.sign == Sign::Zero => return Err(no_volume()),
                Ok(v) => hi += v.hi,
                Err(MassError::Unsupported(MassUnsupported::SignUndecided { .. })) => {
                    return Err(no_volume());
                }
                Err(MassError::Exhausted { limit }) => {
                    return Err(BooleanError::Exhausted { limit });
                }
                Err(MassError::Cancelled) => return Err(BooleanError::Cancelled),
                Err(_) => return Ok(()),
            }
        }
        if hi <= floor {
            return Err(no_volume());
        }
    }
    Ok(())
}
