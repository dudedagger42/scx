// Written for solidcorex. Apache-2.0.
//! Stage 6, second half: select and build (BO4, 72 §5.4 steps 6 and 7, §14.29).
//!
//! - **Select.** Each piece is kept or dropped by its class and the [`Rule`] (BO25: the
//!   cells' membership; [`cells::pick`]); a piece kept with its material on the wrong
//!   side is turned over (its sides swapped), and a wall or lamina the rule's faces keep
//!   has one kind on both sides.
//! - **Merge.** Two kept faces meeting at an edge only they bound are one face where they
//!   are pieces of one operand face (a cut the selection left with one face each side, or
//!   a seam the trace crossed), or lie on one surface with their material on one side
//!   (coplanar faces of the two operands, a flat NURBS face beside a plane it is proved to
//!   lie in among them, the plane staying). The edges inside a merged face go: its loops
//!   are walked across them. A merged face of one operand face keeps its pcurves; one of
//!   two surfaces has its loops written exact on the survivor's.
//! - **Vertices.** An edge no kept face bounds goes, and a vertex no edge ends at; a
//!   vertex left between two edges on one curve, bounding the same faces, goes too: the
//!   edges are one, whichever way each is stored (lines and circles; PF904). Two circles that
//!   are one circle in two frames are one curve.
//! - **Shells.** Each set of kept faces connected across edges two faces bound bounds one
//!   solid region, with a shell on each side: the shells of its lowest face of `a` where it
//!   has one, else new ones; the void one starts in the outside, whatever it bounded in `a`.
//!   An edge more than two bound (the result touching itself or
//!   another lump along a line) has its fins put in radial order, and the shells meeting
//!   across each of its sectors are one ([`pinch`]). With more than one set, each shell
//!   then goes to its region by its volume's sign and the shells holding it: a cavity's
//!   wall to the lump round it, a lump inside a cavity to that cavity's void. A result
//!   with walls or laminas has its shells from [`cells::shells`] instead.
//! - **Touches.** Where the operands touch at a point inside a face of each and both faces
//!   keep a piece there, each such piece gets a point loop at the touch's vertex
//!   ([`cells::touches`]).

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::pcurve::moved_by_periods;
use scx_brep::{
    Brep, Changes, Document, EdgeId, EdgeShape, EdgeUse, Entity, FaceId, FaceRecord, FaceSide,
    KeptUses, LoopRecord, Origin, PcurveWriteError, RegionId, ShellId, ShellRecord, UseGeom,
    UvSide, VertexId, turns_past_check,
};
use scx_curve::Curve;
use scx_mass::Sign;
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::units::Accuracy;
use scx_num::vector2d::Point2;
use scx_nurbs::Approach;
use scx_ssi::analytic::{self, Intersection};
use scx_surface::{Closed, Surface};

use crate::cells::{self, Labels, Membership, Rule, pick};
use crate::classify::{Classes, Joins, material_back};
use crate::error::{BooleanDefect, BooleanError, BooleanUnsupported};
use crate::faceface::{FaceFace, poles};
use crate::geom::{Operands, Side, recorded};
use crate::imprint::{Imprint, loops_error, on_loop, pole_use};
use crate::pinch;

/// Two uses' middles closer than this in uv are one place: a cut, not a seam.
const SAME_UV: f64 = 1e-7;

/// Faces whose normals at a shared edge are further apart than 60 degrees (or nearer than
/// 120) are not on one surface, which the merge then need not test.
const PARALLEL: f64 = 0.5;

/// A kept face: its operand face, whether its material is behind it, and, for a wall or a
/// lamina, the one kind both its sides are (solid for a wall, void for a lamina). A wall
/// or lamina is kept facing as its operand face did: `back` is that face's material side.
#[derive(Debug, Clone, Copy)]
struct Kept {
    side: Side,
    of: FaceId,
    back: bool,
    both: Option<bool>,
    /// The cells on its (front, back) sides.
    cells: [Membership; 2],
}

impl Kept {
    /// Whether its (front, back) sides are solid.
    const fn solid(self) -> [bool; 2] {
        match self.both {
            Some(s) => [s, s],
            None => [!self.back, self.back],
        }
    }
}

/// A built result, with the cell each region is when asked for.
pub(crate) struct Built {
    pub(crate) body: Brep,
    pub(crate) changes: Changes,
    pub(crate) cells: Option<BTreeMap<RegionId, Membership>>,
}

/// The kept piece of `side`'s face `of` that loses the tangent contact `e`, if one does:
/// no kept piece of `of` is cut by `e`, yet one runs across `e`'s midpoint (inside it, or
/// too near its boundary to tell). Where the pieces of `of` round `e` are all dropped (a
/// cell's wall, or a face coincident with a kept face of the other side, in a walls
/// build), the result has no face of `of` there to lose the contact in.
fn loses(
    m: &Imprint,
    e: EdgeId,
    side: Side,
    of: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<FaceId>, BooleanError> {
    let pieces: Vec<_> = m
        .pieces
        .get(&(side, of))
        .into_iter()
        .flatten()
        .filter_map(|&p| m.draft.face(p))
        .collect();
    if pieces
        .iter()
        .any(|f| f.uses().any(|u| u.record().edge == e))
    {
        return Ok(None);
    }
    let Some(EdgeShape::Curve { curve, interval }) =
        m.draft.edge(e).and_then(scx_brep::Edge::shape)
    else {
        return Err(defect());
    };
    let at = curve.point(0.5 * (interval.min() + interval.max()));
    for view in pieces {
        let domain = view.uv_box();
        let uv = view
            .surface()
            .invert(at, None, domain.as_ref(), budget, stop)
            .map_err(|_| defect())?
            .foot()
            .at;
        if !matches!(view.contains_uv(uv), Some(UvSide::Outside)) {
            return Ok(Some(view.id()));
        }
    }
    Ok(None)
}

/// Keeps the tangent contact `e` that piece `p` would lose (research 75, `BO31b`) as a slit in `p`: `e`
/// used both ways, either as a loop of its own (both ends inside `p`) or spliced into the
/// loop that passes its one end on `p`'s boundary. `e` then bounds `p` twice beside the
/// other side's two faces, the edge of four fins in radial order that D5 builds and the
/// seam case already gives (75 BO31 as built): where the line lies no longer decides the
/// outcome. `false` where the slit has no such place (both ends on `p`'s boundary, an end
/// it passes twice, a closed `e`) or no exact pcurve on `p`: the contact is then refused.
fn slit(
    m: &mut Imprint,
    e: EdgeId,
    p: FaceId,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let Some(edge) = m.draft.edge(e) else {
        return Err(defect());
    };
    let ends = edge.geometry().ends;
    let Some(EdgeShape::Curve { curve, interval }) = edge.shape() else {
        return Err(defect());
    };
    if ends[0] == ends[1] {
        return Ok(false);
    }
    let mid = curve.point(0.5 * (interval.min() + interval.max()));
    let face = m.draft.face(p).ok_or_else(defect)?;
    let surface = face.surface().clone();
    let periods = {
        let d = surface.domain();
        [d.u.period(), d.v.period()]
    };
    // The loops' uses passing each end: (loop, the use that arrives there).
    let mut arrive: [Vec<(usize, usize)>; 2] = [Vec::new(), Vec::new()];
    for (l, lp) in face.record().loops.iter().enumerate() {
        for (i, u) in lp.uses.iter().enumerate() {
            let g = m.draft.edge(u.edge).ok_or_else(defect)?.geometry();
            let to = g.end(u.sense);
            for (k, v) in ends.iter().enumerate() {
                if to == *v {
                    arrive.get_mut(k).ok_or_else(defect)?.push((l, i));
                }
            }
        }
    }
    let [a0, a1] = &arrive;
    // Out from the boundary end and back, or both ways from the start for a loop alone.
    let (seq, at) = match (a0.as_slice(), a1.as_slice()) {
        ([], []) => ([(e, Sense::Forward), (e, Sense::Reversed)], None),
        ([at], []) => ([(e, Sense::Forward), (e, Sense::Reversed)], Some(*at)),
        ([], [at]) => ([(e, Sense::Reversed), (e, Sense::Forward)], Some(*at)),
        _ => return Ok(false),
    };
    let Ok(mut written) = m.draft.exact_loops(&surface, &[seq.to_vec()], &doc) else {
        return Ok(false);
    };
    let Some(mut lr) = written.pop() else {
        return Err(defect());
    };
    // Where the slit's uv must start: the arriving use's end, or for a loop alone the
    // face's own uv of the contact's middle.
    let (want, got) = if let Some((l, i)) = at {
        let u = face
            .record()
            .loops
            .get(l)
            .and_then(|lp| lp.uses.get(i))
            .ok_or_else(defect)?;
        (use_end(u, true), lr.uses.first().map(|u| use_end(u, false)))
    } else {
        let domain = face.uv_box();
        let uv = surface
            .invert(mid, None, domain.as_ref(), budget, stop)
            .map_err(|_| defect())?
            .foot()
            .at;
        let half = lr.uses.first().and_then(|u| match &u.geom {
            UseGeom::Pcurve { curve, interval } => {
                Some(curve.point(0.5 * (interval.min() + interval.max())))
            }
            UseGeom::Point(_) => None,
        });
        (uv, half)
    };
    let got = got.ok_or_else(defect)?;
    let shift = [
        periods[0].map_or(0.0, |t| ((want.x - got.x) / t).round()),
        periods[1].map_or(0.0, |t| ((want.y - got.y) / t).round()),
    ];
    if shift != [0.0, 0.0] {
        for u in &mut lr.uses {
            let Some(g) = moved_by_periods(&surface, &u.geom, shift) else {
                return Ok(false);
            };
            u.geom = g;
        }
    }
    budget.charge(1)?;
    m.draft
        .edit_face(p, |r| match at {
            None => r.loops.push(lr),
            Some((l, i)) => {
                if let Some(lp) = r.loops.get_mut(l) {
                    let tail = lp.uses.split_off(i + 1);
                    lp.uses.append(&mut lr.uses);
                    lp.uses.extend(tail);
                }
            }
        })
        .ok_or_else(defect)?;
    Ok(true)
}

/// Selects, merges and finishes `m`'s draft for `rule`, `a`'s regions the cells `labels`
/// says; with the cell of each of the result's regions where `cells` (a selection whose
/// regions are each one cell: the merge's walls). A defect after a point was placed on a
/// curved NURBS edge through its foot is refused at that edge ([`FaceFace::after_feet`]).
#[allow(clippy::too_many_arguments)]
pub(crate) fn build(
    ops: Operands<'_>,
    m: Imprint,
    ff: &FaceFace,
    cls: &Classes,
    rule: &Rule<'_>,
    labels: Labels<'_>,
    cells: bool,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Built, BooleanError> {
    selected(ops, m, ff, cls, rule, labels, cells, doc, budget, stop).map_err(|e| ff.after_feet(e))
}

/// [`build`], a defect as it is.
#[allow(clippy::too_many_arguments)]
fn selected(
    ops: Operands<'_>,
    mut m: Imprint,
    ff: &FaceFace,
    cls: &Classes,
    rule: &Rule<'_>,
    labels: Labels<'_>,
    cells: bool,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Built, BooleanError> {
    let mut kept: BTreeMap<FaceId, Kept> = BTreeMap::new();
    for (&f, &(side, of)) in &cls.owner {
        let c = cls.class.get(&f).copied().ok_or_else(defect)?;
        let back = material_back(ops.of(side), of)?;
        let picked = labels
            .sides(ops, side, of, c, back)?
            .and_then(|sides| Some((sides, pick(rule, sides, back)?)));
        match picked {
            Some((sides, p)) => {
                kept.insert(
                    f,
                    Kept {
                        side,
                        of,
                        back: p.back,
                        both: p.both,
                        cells: sides,
                    },
                );
            }
            None => {
                m.draft.remove_face(f);
            }
        }
    }
    let solid_cell = |m: Membership| {
        kept.values().any(|k| {
            let [front, back] = k.solid();
            (front && k.cells[0] == m) || (back && k.cells[1] == m)
        })
    };
    crate::guard::thin_at_contacts(ops, ff, rule, labels, &solid_cell, budget, stop)?;
    let keeps = |faces: [FaceId; 2]| {
        [Side::A, Side::B]
            .into_iter()
            .zip(faces)
            .all(|(side, of)| kept.values().any(|k| (k.side, k.of) == (side, of)))
    };
    // A tangent line or circle that ends inside a face (BO22): a section, or an edge of
    // one side lying inside the other's face. That face's trace drops it as a cut that
    // dangles, so where both sides of it are kept the result would lose the contact: the
    // piece across it is slit along it (BO31b), and refused where it cannot be.
    let lost = |at: FaceId| {
        Err(BooleanError::Unsupported(BooleanUnsupported::NonManifold {
            at: Entity::Face(at),
        }))
    };
    let mut slits: Vec<(EdgeId, FaceId, FaceId)> = Vec::new();
    for (i, s) in ff.sections.iter().enumerate() {
        let e = *m.sections.get(i).ok_or_else(defect)?;
        if s.contact != analytic::Contact::Tangent || !keeps(s.faces) {
            continue;
        }
        for (k, (side, of)) in [Side::A, Side::B].into_iter().zip(s.faces).enumerate() {
            if let Some(p) = loses(&m, e, side, of, budget, stop)? {
                // The contact is in the result only where a kept piece of the other face
                // runs along the line: where every piece beside it was dropped (the line
                // lies under the other solid), the face passes over it and nothing is lost.
                let (other, other_of) = if k == 0 {
                    (Side::B, s.faces[1])
                } else {
                    (Side::A, s.faces[0])
                };
                let uses = kept.iter().any(|(f, kp)| {
                    (kp.side, kp.of) == (other, other_of)
                        && m.draft
                            .face(*f)
                            .is_some_and(|fc| fc.uses().any(|u| u.record().edge == e))
                });
                if !uses {
                    continue;
                }
                if !slit(&mut m, e, p, doc, budget, stop)? {
                    return lost(of);
                }
                slits.push((e, p, of));
            }
        }
    }
    for (i, l) in ff.lying.iter().enumerate() {
        let Some(e) = m.lying.get(i).copied().flatten() else {
            continue;
        };
        let other = l.side.other();
        let edge_kept = ops.of(l.side).edge(l.edge).is_some_and(|x| {
            x.fins()
                .any(|f| kept.values().any(|k| (k.side, k.of) == (l.side, f.face)))
        });
        let face_kept = kept.values().any(|k| (k.side, k.of) == (other, l.face));
        if !(edge_kept && face_kept) {
            continue;
        }
        // The edge is a contact in the result only where a kept piece of its own operand
        // runs along it; where the pieces beside it were all dropped, the other face
        // passes over it and nothing is lost.
        let along = kept.iter().any(|(f, kp)| {
            kp.side == l.side
                && m.draft
                    .face(*f)
                    .is_some_and(|fc| fc.uses().any(|u| u.record().edge == e))
        });
        if !along {
            continue;
        }
        if let Some(p) = loses(&m, e, other, l.face, budget, stop)? {
            if !slit(&mut m, e, p, doc, budget, stop)? {
                return lost(l.face);
            }
            slits.push((e, p, l.face));
        }
    }
    // A slit is a contact only beside two faces of the other side: else the line bounds
    // nothing kept there, and it stays refused as before.
    for &(e, p, of) in &slits {
        let fins: Vec<_> = m.draft.edge(e).ok_or_else(defect)?.fins().collect();
        if fins.len() != 4 || fins.iter().filter(|f| f.face == p).count() != 2 {
            return lost(of);
        }
    }
    stop.check()?;
    // A wall or a lamina: the result is not one manifold solid, and its shells are found
    // over cells.
    let cellular = kept.values().any(|k| k.both.is_some());
    let absorbed = merge(ops, &mut m, &mut kept, doc, budget, stop)?;
    edges(&mut m, cellular, ops.a.resolution().zone().mm())?;
    // A touch inside a face (stage 4 records no other) where both faces keep a piece: the
    // result meets itself at that point, a lone vertex in the face. Written before edges
    // are joined, so a vertex an edge was cut at for the touch stays.
    if !ff.touches.is_empty() {
        let live: Vec<(FaceId, Side, FaceId)> = kept
            .iter()
            .filter(|(f, _)| m.draft.face(**f).is_some())
            .map(|(&f, k)| (f, k.side, k.of))
            .collect();
        cells::touches(&mut m, &ff.touches, &live, budget, stop)?;
    }
    join_edges(ops, &mut m, doc)?;
    vertices(&mut m);
    stop.check()?;
    // Before the shells, whose nesting reads a finished copy of the draft: a face's loops
    // passing one vertex are one loop there already.
    one_loop(&mut m, &mut kept)?;
    if cellular {
        let solid: BTreeMap<FaceId, [bool; 2]> = kept
            .iter()
            .filter(|(f, _)| m.draft.face(**f).is_some())
            .map(|(&f, k)| (f, k.solid()))
            .collect();
        cells::shells(&mut m, &solid, doc, budget, stop)?;
    } else {
        shells(ops, &mut m, &kept, &absorbed, doc, budget, stop)?;
    }
    // The result's faces from an operand face with no contact stage 4 found (CO8's guard
    // passes a region with one); the draft's face ids are the body's.
    let near = crate::guard::near_faces(ff);
    let far: BTreeSet<FaceId> = kept
        .iter()
        .filter(|(_, k)| !near.contains(&(k.side, k.of)))
        .map(|(&f, _)| f)
        .collect();
    m.record_sampled();
    let (body, changes) = m.draft.finish(&doc).map_err(|_| defect())?;
    // A result that cannot be enclosed (a face or an edge with no box) is one its own
    // queries (classification, mass, the contract) cannot answer for: not a result.
    if body.bounding_box().is_none() && body.faces().next().is_some() {
        return Err(defect());
    }
    crate::guard::encloses_volume(&body, |f| !far.contains(&f), budget, stop)?;
    let cells = cells
        .then(|| region_cells(&body, &kept, rule))
        .transpose()?;
    Ok(Built {
        body,
        changes,
        cells,
    })
}

/// The cell of each of `body`'s regions, read from the kept faces bounding it: every face
/// of a solid region must say one cell. A void region is labelled no operand's cell: its
/// faces may face different void cells (outside both operands, or in an operand `rule`
/// leaves void), but each must be one `rule` leaves void.
fn region_cells(
    body: &Brep,
    kept: &BTreeMap<FaceId, Kept>,
    rule: &Rule<'_>,
) -> Result<BTreeMap<RegionId, Membership>, BooleanError> {
    let mut cells = BTreeMap::from([(body.outside().id(), Membership::NONE)]);
    for face in body.faces() {
        let k = kept.get(&face.id()).ok_or_else(defect)?;
        for (fs, m) in [FaceSide::Front, FaceSide::Back].into_iter().zip(k.cells) {
            let region = face.shell(fs).region();
            let solid = region.is_solid();
            if (rule.solid)(m) != solid {
                return Err(defect());
            }
            let label = if solid { m } else { Membership::NONE };
            if *cells.entry(region.id()).or_insert(label) != label {
                return Err(defect());
            }
        }
    }
    Ok(cells)
}

const fn defect() -> BooleanError {
    BooleanError::Defect(BooleanDefect::Build)
}

/// Each face a merge absorbed, to its survivor and the operand face it was a piece of.
type Absorbed = BTreeMap<FaceId, (FaceId, Side, FaceId)>;

/// Merges the kept faces that are one face, returning the faces absorbed.
fn merge(
    ops: Operands<'_>,
    m: &mut Imprint,
    kept: &mut BTreeMap<FaceId, Kept>,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Absorbed, BooleanError> {
    let mut set = Joins::new(kept.keys().copied());
    let mut same_surface: BTreeMap<(Side, FaceId, Side, FaceId), bool> = BTreeMap::new();
    let edges: Vec<EdgeId> = m.draft.edges().map(scx_brep::Edge::id).collect();
    for e in edges {
        let Some(view) = m.draft.edge(e) else {
            continue;
        };
        // A collapsed edge (a pole) is one point: faces meeting there alone stay apart.
        if matches!(view.shape(), Some(EdgeShape::Collapsed)) {
            continue;
        }
        let fins: Vec<_> = view.fins().collect();
        let (Some(f0), Some(f1), 2) = (fins.first(), fins.get(1), fins.len()) else {
            continue;
        };
        if f0.face == f1.face {
            continue;
        }
        let (Some(&k0), Some(&k1)) = (kept.get(&f0.face), kept.get(&f1.face)) else {
            continue;
        };
        if k0.both != k1.both {
            continue;
        }
        // Faces turned against each other (one material behind, the other's in front)
        // run their loops opposite ways about one normal, so they use the edge in one
        // sense; faces turned alike use it in opposite senses.
        let turned = k0.back != k1.back;
        if (f0.sense == f1.sense) != turned {
            continue;
        }
        let (Some(v0), Some(v1)) = (m.draft.face(f0.face), m.draft.face(f1.face)) else {
            continue;
        };
        let (s0, s1) = (v0.surface(), v1.surface());
        // Faces that meet only across their surface's seam are apart in uv: one face of them
        // would be two regions. Where they meet along other edges too, those join them.
        let seam = || {
            let place = |f: scx_brep::Face<'_, _>| {
                let u = f.uses().find(|u| u.record().edge == e)?;
                use_mid(u.geom())
            };
            place(v0)
                .zip(place(v1))
                .is_some_and(|(p, q)| on_seam(s0, p, q))
        };
        if (k0.side, k0.of) == (k1.side, k1.of) {
            if !seam() {
                set.join(f0.face, f1.face);
            }
            continue;
        }
        // On one surface, the material lies on one side where the natural normals agree and
        // the faces are turned alike, or they are opposite and the faces turned against each
        // other (a subtraction's turned piece beside a face of `a`, §14.35).
        let one_side = || {
            let normal = |f: scx_brep::Face<'_, _>| {
                let u = f.uses().find(|u| u.record().edge == e)?;
                let uv = use_mid(u.geom())?;
                f.surface().normal(uv, [Approach::Above, Approach::Above])
            };
            let (Some(n0), Some(n1)) = (normal(v0), normal(v1)) else {
                return false;
            };
            let dot = n0.as_vec().dot(n1.as_vec());
            dot.abs() >= PARALLEL && (dot < 0.0) == turned
        };
        let one = match (s0, s1) {
            // One surface, so one natural normal: turned faces have material either side.
            // Faces of two operand faces on one procedural surface (a screw wall's pieces)
            // stay as the operand had them: their joined loops would need pcurves no
            // closed form writes and the fitter has no chart for (BO32).
            _ if s0 == s1 => !turned && !matches!(s0, Surface::Procedural(_)) && !seam(),
            // A flat NURBS face beside a plane of the other operand it lies in (PF687). An
            // operand's own such edge stays, as the pin keeps every edge with no mate in the
            // other operand. The net's test comes first: it ends at the first control point
            // off the plane, so it costs a pair at an angle a few products.
            (Surface::Plane(plane), Surface::Nurbs(net))
            | (Surface::Nurbs(net), Surface::Plane(plane))
                if k0.side != k1.side =>
            {
                let (flat, on) = if matches!(s0, Surface::Plane(_)) {
                    (v1, s0)
                } else {
                    (v0, s1)
                };
                plane.holds(net, ops.a.resolution().zone()) && one_side() && {
                    stop.check()?;
                    budget.charge(1)?;
                    takes_boundary(m, flat, on, doc)
                }
            }
            // Coincident surfaces have parallel normals where they meet, so the normals, read
            // first, also spare the surface test for faces at an angle.
            _ if core::mem::discriminant(s0) == core::mem::discriminant(s1) => {
                one_side() && {
                    let key = (k0.side, k0.of, k1.side, k1.of);
                    if let Some(&on) = same_surface.get(&key) {
                        on
                    } else {
                        stop.check()?;
                        budget.charge(1)?;
                        let on = coincide(ops, k0, k1);
                        same_surface.insert(key, on);
                        on
                    }
                }
            }
            _ => false,
        };
        if one {
            set.join(f0.face, f1.face);
        }
    }
    let mut groups: BTreeMap<FaceId, Vec<FaceId>> = BTreeMap::new();
    for &f in kept.keys() {
        groups.entry(set.root(f)).or_default().push(f);
    }
    let mut absorbed = Absorbed::new();
    for faces in groups.into_values().filter(|g| g.len() > 1) {
        stop.check()?;
        // A plane before a NURBS face lying in it, then a face of `a`, then the first.
        let survivor = faces
            .iter()
            .copied()
            .min_by_key(|f| {
                let plane = m
                    .draft
                    .face(*f)
                    .is_some_and(|v| matches!(v.surface(), Surface::Plane(_)));
                let of_a = kept.get(f).is_some_and(|k| k.side == Side::A);
                (!plane, !of_a)
            })
            .ok_or_else(defect)?;
        let loops = splice(m, &faces, survivor, kept, doc, budget, stop)?;
        for &f in &faces {
            if f != survivor {
                m.draft.merge_face(f, survivor).ok_or_else(defect)?;
                let k = kept.remove(&f).ok_or_else(defect)?;
                absorbed.insert(f, (survivor, k.side, k.of));
            }
        }
        m.draft
            .edit_face(survivor, |r| r.loops = loops)
            .ok_or_else(defect)?;
    }
    Ok(absorbed)
}

/// Whether the surfaces of two kept faces' operand faces coincide over their uv boxes.
fn coincide(ops: Operands<'_>, k0: Kept, k1: Kept) -> bool {
    let (Some(f0), Some(f1)) = (ops.of(k0.side).face(k0.of), ops.of(k1.side).face(k1.of)) else {
        return false;
    };
    let (Some(u0), Some(u1)) = (f0.uv_box(), f1.uv_box()) else {
        return false;
    };
    let acc = [
        f0.accuracy().unwrap_or(Accuracy::ZERO),
        f1.accuracy().unwrap_or(Accuracy::ZERO),
    ];
    matches!(
        analytic::intersect(
            f0.surface(),
            &u0,
            f1.surface(),
            &u1,
            acc,
            ops.a.resolution()
        ),
        Closed::Solved(Intersection::Coincident(_))
    )
}

/// Whether the loops of the flat NURBS face `f` can be written on `plane`, without the
/// collapsed edges a plane has no pole for ([`spliced`] drops them too). An edge may stand
/// off the patch by its own accuracy, so past the plane's reach though the patch is not: the
/// faces then stay apart, as a face with a seam does (an edge used both ways, which would be
/// a slit in the plane).
fn takes_boundary(
    m: &Imprint,
    f: scx_brep::Face<'_, scx_brep::Drafting<'_>>,
    plane: &Surface,
    doc: Document,
) -> bool {
    let loops: Vec<Vec<(EdgeId, Sense)>> = f
        .record()
        .loops
        .iter()
        .map(|l| {
            l.uses
                .iter()
                .filter(|u| !is_collapsed(m, u.edge))
                .map(|u| (u.edge, u.sense))
                .collect()
        })
        .collect();
    let mut seen = BTreeSet::new();
    loops.iter().flatten().all(|&(e, _)| seen.insert(e))
        && m.draft.exact_loops(plane, &loops, &doc).is_ok()
}

/// The middle of a use's pcurve.
fn use_mid(g: &UseGeom) -> Option<Point2> {
    match g {
        UseGeom::Pcurve { curve, interval } => Some(curve.point(interval.mid())),
        UseGeom::Point(_) => None,
    }
}

/// Whether an edge whose two uses on `s` are at `p` and `q` at one parameter is a seam no period
/// takes away: the surface comes back to the edge's line from its other side, at another place
/// in a direction in which it records no period (a closed net, `BO23c`, `PF872b`). An analytic
/// surface comes back to a line only by a period.
fn on_seam(s: &Surface, p: Point2, q: Point2) -> bool {
    if !matches!(s, Surface::Nurbs(_) | Surface::Procedural(_)) {
        return false;
    }
    let d = s.domain();
    let apart = |x: &scx_num::domain::ParamDomain, a: f64, b: f64| {
        x.period().is_none() && (a - b).abs() > SAME_UV
    };
    apart(&d.u, p.x, q.x) || apart(&d.v, p.y, q.y)
}

/// A use, by (face, loop, position).
type At = (FaceId, usize, usize);

/// The loops of the face the group `faces` makes, walked across the edges inside it.
///
/// Pieces of one operand face meeting a period apart meet across its seam, and the seam
/// goes with the other edges inside, unless that leaves a loop winding round the surface
/// (BO22: a ruling cut through a periodic face rim to rim, the pieces joined again): then
/// the seam stays and the pieces' own pcurves are kept.
///
/// Where the edges inside close round the surface (two bands of a cylinder meeting along a
/// whole circle, their seams at different places), removing them all leaves each
/// band's loop winding alone. Edges inside then stay as slits, each used both ways, so the
/// bands' seams join through them into one: one edge, else two, the first set in edge
/// order whose loops close (at most [`SLIT_PAIRS`] edges inside are tried in pairs). The
/// face covers the same points, and every loop is still written and checked by the exact
/// writer, so slits that do not close them are refused like any other.
fn splice(
    m: &mut Imprint,
    faces: &[FaceId],
    survivor: FaceId,
    kept: &BTreeMap<FaceId, Kept>,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<LoopRecord>, BooleanError> {
    let side = kept.get(&survivor).map_or(Side::A, |k| k.side);
    let refused = |e: PcurveWriteError| loops_error(&e, side.operand(), survivor);
    let r = match spliced(m, faces, survivor, kept, doc, false, &[], budget, stop)? {
        Err(PcurveWriteError::Winds { .. }) => {
            spliced(m, faces, survivor, kept, doc, true, &[], budget, stop)?
        }
        r => r,
    };
    let Err(PcurveWriteError::Winds { .. }) = r else {
        return r.map_err(refused);
    };
    let edges = inside(m, faces);
    let singles = edges.iter().map(|&e| vec![e]);
    let pairs = edges
        .iter()
        .enumerate()
        .filter(|_| edges.len() <= SLIT_PAIRS)
        .flat_map(|(i, &e)| edges.iter().skip(i + 1).map(move |&d| vec![e, d]));
    for slits in singles.chain(pairs) {
        budget.charge(1)?;
        match spliced(m, faces, survivor, kept, doc, true, &slits, budget, stop)? {
            Err(PcurveWriteError::Winds { .. }) => {}
            r => return r.map_err(refused),
        }
    }
    r.map_err(refused)
}

/// The most edges inside a merged group whose pairs [`splice`] tries as slits.
const SLIT_PAIRS: usize = 16;

/// The edges each used once by two faces of the group `faces`, in edge order: the edges
/// inside the group a slit may keep ([`splice`]).
fn inside(m: &Imprint, faces: &[FaceId]) -> Vec<EdgeId> {
    let mut by_edge: BTreeMap<EdgeId, Vec<FaceId>> = BTreeMap::new();
    for &f in faces {
        let Some(view) = m.draft.face(f) else {
            continue;
        };
        for u in view.record().loops.iter().flat_map(|l| &l.uses) {
            by_edge.entry(u.edge).or_default().push(f);
        }
    }
    by_edge
        .into_iter()
        .filter(|(e, fs)| matches!(fs.as_slice(), [p, q] if p != q) && !is_collapsed(m, *e))
        .map(|(e, _)| e)
        .collect()
}

/// [`splice`], keeping the seam where `seams` and the edges `slits` as slits; the exact writer's refusal is returned for
/// [`splice`] to read.
/// A refused try may leave pole edges ([`pole_use`]) no face bounds; [`edges`] sweeps them.
#[expect(clippy::too_many_lines, reason = "one walk over the group's loops")]
#[allow(clippy::too_many_arguments)]
fn spliced(
    m: &mut Imprint,
    faces: &[FaceId],
    survivor: FaceId,
    kept: &BTreeMap<FaceId, Kept>,
    doc: Document,
    seams: bool,
    slits: &[EdgeId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Result<Vec<LoopRecord>, PcurveWriteError>, BooleanError> {
    let members: BTreeSet<FaceId> = faces.iter().copied().collect();
    let one_face = {
        let mut owners = faces
            .iter()
            .filter_map(|f| kept.get(f).map(|k| (k.side, k.of)));
        let first = owners.next();
        owners.all(|o| Some(o) == first)
    };
    let mut lens: BTreeMap<(FaceId, usize), usize> = BTreeMap::new();
    let mut by_edge: BTreeMap<EdgeId, Vec<At>> = BTreeMap::new();
    for &f in faces {
        let view = m.draft.face(f).ok_or_else(defect)?;
        for (l, lp) in view.record().loops.iter().enumerate() {
            lens.insert((f, l), lp.uses.len());
            for (p, u) in lp.uses.iter().enumerate() {
                by_edge.entry(u.edge).or_default().push((f, l, p));
            }
        }
    }
    let record = |at: At| {
        m.draft
            .face(at.0)
            .and_then(|v| v.record().loops.get(at.1)?.uses.get(at.2).cloned())
    };
    let surface = m.draft.face(survivor).ok_or_else(defect)?.surface().clone();
    // Faces of one surface, turned alike, share their uv: a kept seam's two uses stay at their
    // places, which no writer could tell apart from the edge alone.
    let one_net = one_face
        || matches!(surface, Surface::Nurbs(_))
            && faces.iter().all(|&f| {
                kept.get(&f).map(|k| k.back) == kept.get(&survivor).map(|k| k.back)
                    && m.draft.face(f).is_some_and(|v| *v.surface() == surface)
            });
    let mut seam_kept = false;
    // The edges inside: both uses in the group, on two faces, at one place.
    let mut twin: BTreeMap<At, At> = BTreeMap::new();
    // A twin a period apart: the pieces meet across the face's seam, so the
    // records cannot be kept and the loops are made again from the edges.
    let mut shifted = false;
    // The uses of collapsed edges among the twins.
    let mut poles: BTreeSet<At> = BTreeSet::new();
    for (&e, at) in &by_edge {
        let (Some(&p), Some(&q), 2) = (at.first(), at.get(1), at.len()) else {
            continue;
        };
        // A pole is no edge inside: the pieces meet there at a point, and the face goes on
        // passing it (each pass its own collapsed edge, [`pole_use`]).
        if p.0 == q.0 || is_collapsed(m, e) || slits.contains(&e) {
            continue;
        }
        let fins_inside = m
            .draft
            .edge(e)
            .is_some_and(|v| v.fins().all(|f| members.contains(&f.face)));
        if !fins_inside {
            continue;
        }
        // A collapsed edge (a sphere's pole) inside: the two pieces' uses are parts of
        // the pole's line in uv, which the merged face keeps as one use, so its loops are
        // made again with the edge once where the walk crosses it.
        if m.draft
            .edge(e)
            .is_some_and(|v| matches!(v.shape(), Some(EdgeShape::Collapsed)))
        {
            poles.insert(p);
            poles.insert(q);
            shifted = true;
        } else if one_net {
            let (Some(rp), Some(rq)) = (record(p), record(q)) else {
                return Err(defect());
            };
            let (Some(mp), Some(mq)) = (use_mid(&rp.geom), use_mid(&rq.geom)) else {
                continue;
            };
            if mp.distance(mq) > SAME_UV {
                if on_seam(&surface, mp, mq) {
                    seam_kept = true;
                    continue;
                }
                if seams && one_face {
                    continue;
                }
                shifted = true;
            }
        }
        twin.insert(p, q);
        twin.insert(q, p);
    }
    // A face turned against the survivor (§14.35) runs its loops the other way about the
    // survivor's normal: it is walked backwards, each use against its own sense.
    let back = |f: FaceId| kept.get(&f).map(|k| k.back);
    let turned: BTreeSet<FaceId> = faces
        .iter()
        .copied()
        .filter(|&f| back(f) != back(survivor))
        .collect();
    let next = |at: At| -> At {
        let n = lens.get(&(at.0, at.1)).copied().unwrap_or(1);
        let step = if turned.contains(&at.0) { n - 1 } else { 1 };
        (at.0, at.1, (at.2 + step) % n)
    };
    let total: usize = lens.values().sum();
    let mut seen: BTreeSet<At> = BTreeSet::new();
    let mut cycles: Vec<Vec<At>> = Vec::new();
    for (&(f, l), &n) in &lens {
        for p in 0..n {
            let start = (f, l, p);
            if twin.contains_key(&start) || seen.contains(&start) {
                continue;
            }
            let mut cycle = Vec::new();
            let mut cur = start;
            loop {
                if !seen.insert(cur) {
                    return Err(defect());
                }
                cycle.push(cur);
                let mut nx = next(cur);
                let mut steps = 0;
                while let Some(&t) = twin.get(&nx) {
                    if poles.contains(&nx) {
                        cycle.push(nx);
                    }
                    nx = next(t);
                    steps += 1;
                    if steps > total {
                        return Err(defect());
                    }
                }
                if nx == start {
                    break;
                }
                cur = nx;
            }
            cycles.push(cycle);
        }
    }
    if (one_face || seam_kept) && !shifted && slits.is_empty() {
        let mut loops = cycles
            .into_iter()
            .map(|c| {
                c.into_iter()
                    .map(|at| record(at).ok_or_else(defect))
                    .collect::<Result<Vec<_>, _>>()
                    .map(LoopRecord::new)
            })
            .collect::<Result<Vec<_>, _>>()?;
        let mut seen = BTreeSet::new();
        for u in loops.iter_mut().flat_map(|l| l.uses.iter_mut()) {
            if is_collapsed(m, u.edge) {
                u.edge = pole_use(&mut m.draft, &mut seen, u.edge, u.sense)?;
            }
        }
        // The outer loop first: a loop proved counter-clockwise in uv before the others,
        // which keep the walk's order (EC2: a sampled polygon's area turns on a thin loop).
        let mut keyed: Vec<(bool, LoopRecord)> = loops
            .into_iter()
            .map(|lp| (lp.is_outer(&surface) == Some(true), lp))
            .collect();
        keyed.sort_by_key(|(outer, _)| !outer);
        return Ok(Ok(keyed.into_iter().map(|(_, lp)| lp).collect()));
    }
    let mut seqs: Vec<Vec<(EdgeId, Sense)>> = cycles
        .into_iter()
        .map(|c| {
            c.into_iter()
                .map(|at| {
                    let u = record(at).ok_or_else(defect)?;
                    let sense = if turned.contains(&at.0) {
                        u.sense.reversed()
                    } else {
                        u.sense
                    };
                    Ok::<_, BooleanError>((u.edge, sense))
                })
                .collect::<Result<Vec<_>, _>>()
        })
        .collect::<Result<_, _>>()?;
    // A plane has no pole: a collapsed edge a NURBS face merged into it brought (a side of its
    // net that is one point) goes. A lone vertex's loop is its one collapsed use, and stays.
    if matches!(surface, Surface::Plane(_)) {
        for seq in seqs.iter_mut().filter(|s| s.len() > 1) {
            seq.retain(|&(e, _)| !is_collapsed(m, e));
        }
    }
    let mut seen = BTreeSet::new();
    for (edge, sense) in seqs.iter_mut().flatten() {
        if is_collapsed(m, *edge) {
            *edge = pole_use(&mut m.draft, &mut seen, *edge, *sense)?;
        }
    }
    let loops = match m.draft.exact_loops(&surface, &seqs, &doc) {
        Ok(loops) => loops,
        // An edge with no exact pcurve on the survivor's surface (a section of two curved
        // surfaces) where faces of the two operands are joined: fitted, each span accepted
        // by its certified gap as imprint's are (BO24); the pin fits it as it fits any loop's
        // edge. Pieces of one operand face joined across its seam (a cut the other solid
        // only touches) keep the pcurves imprint wrote and certified for them, as given,
        // moved by whole periods (PF46: two cylinders overlapping by the tolerance), on an
        // analytic surface, whose seam and periods are exact, and on a spline surface that
        // records a period, which takes a place a period away to itself by definition
        // (PF717). Pieces of one spline face without one, or of one procedural face, stay
        // refused (the coil's common part, `scx-make`'s `screw_boolean`). What the fit does
        // not prove is refused as before.
        Err(PcurveWriteError::NeedsFit { .. })
            if !one_face
                || match surface {
                    Surface::Nurbs(_) => {
                        let d = surface.domain();
                        d.u.period().is_some() || d.v.period().is_some()
                    }
                    Surface::Procedural(_) => false,
                    _ => true,
                } =>
        {
            let mut given: Vec<scx_brep::Given> = Vec::new();
            for &f in faces.iter().filter(|&&f| one_face || f == survivor) {
                let view = m.draft.face(f).ok_or_else(defect)?;
                for u in view.record().loops.iter().flat_map(|l| &l.uses) {
                    if let UseGeom::Pcurve { curve, interval } = &u.geom {
                        given.push(scx_brep::Given {
                            edge: u.edge,
                            sense: u.sense,
                            pcurve: curve.clone(),
                            interval: *interval,
                            bound: u.bound.clone(),
                        });
                    }
                }
            }
            let operand = kept.get(&survivor).map_or(Side::A, |k| k.side).operand();
            return match m
                .draft
                .fitted_loops(&surface, &seqs, &given, &doc, budget, stop)
            {
                Ok((loops, fitted)) => {
                    crate::imprint::certified(&fitted, operand, survivor)?;
                    Ok(Ok(loops))
                }
                Err(e) => Ok(Err(e)),
            };
        }
        Err(e) => return Ok(Err(e)),
    };
    // The walk finds the loops in the order of the uses it starts from, so where the
    // pieces close round a hole (faces of the two operands joined along two separate
    // edges, a ring closed by a union) the hole's loop may come first. The outer loop
    // runs counter-clockwise in uv and goes first: where the first loop is proved a hole,
    // the first loop proved counter-clockwise (EC2: not by a sampled polygon's area),
    // written again with the others after it so their periods are placed from it.
    let outer = |lp: &LoopRecord| lp.is_outer(&surface);
    if loops.len() < 2 || loops.first().is_none_or(|lp| outer(lp) != Some(false)) {
        return Ok(Ok(loops));
    }
    let Some(k) = (1..loops.len()).find(|&k| loops.get(k).and_then(outer) == Some(true)) else {
        return Ok(Ok(loops));
    };
    let Some(head) = seqs.get_mut(..=k) else {
        return Ok(Ok(loops));
    };
    head.rotate_right(1);
    Ok(m.draft.exact_loops(&surface, &seqs, &doc))
}

/// Joins a face's loops that pass one vertex into one loop: the face's boundary there
/// touches itself, so it is one walk passing the vertex twice (the loop that runs to the
/// vertex, round the other loop from it, and on). The first loop stays first; a lone
/// vertex's loop (one collapsed use) is left as it is. Two loops that meet at the vertex
/// only in space, a gap in uv that whole periods do not close, are two faces: the other
/// loop, with the holes inside it, goes to a new face on the surface, kept as `f` was.
fn one_loop(m: &mut Imprint, kept: &mut BTreeMap<FaceId, Kept>) -> Result<(), BooleanError> {
    let faces: Vec<FaceId> = m.draft.faces().map(scx_brep::Face::id).collect();
    for f in faces {
        loop {
            let view = m.draft.face(f).ok_or_else(defect)?;
            let mut on: Vec<(VertexId, usize, usize)> = Vec::new();
            for (l, lp) in view.loops().enumerate() {
                if lp.uses().len() == 1 && lp.uses().all(|u| is_collapsed(m, u.record().edge)) {
                    continue;
                }
                for (p, u) in lp.uses().enumerate() {
                    if let Some(v) = u.start() {
                        on.push((v.id(), l, p));
                    }
                }
            }
            on.sort_unstable();
            let Some(((l, p), (k, q))) = on.windows(2).find_map(|w| match *w {
                [(a, l, p), (b, k, q)] if a == b && l != k => Some(((l, p), (k, q))),
                _ => None,
            }) else {
                break;
            };
            let surface = view.surface().clone();
            let domain = surface.domain();
            let periods = [domain.u.period(), domain.v.period()];
            let operand = kept.get(&f).map(|k| k.side.operand());
            let split = m
                .draft
                .edit_face(f, |r| {
                    let mut other = r.loops.remove(k);
                    let lp = r.loops.get_mut(l)?;
                    lp.uses.rotate_left(p);
                    other.uses.rotate_left(q);
                    // The other loop's images moved by the whole periods between them at
                    // the vertex, so the joined loop runs on in uv (a loop placed a turn
                    // round a torus from the first).
                    let gap = use_end(lp.uses.last()?, true) - use_end(other.uses.first()?, false);
                    let [pu, pv] = periods;
                    let whole = |g: f64, p: Option<f64>| p.map_or(0.0, |p| (g / p).round());
                    let m = [whole(gap.x, pu), whole(gap.y, pv)];
                    // Where whole periods do not close the gap, the loops only meet at the
                    // vertex in space: on a closed surface with a bounded parameter (a
                    // sphere's or a pipe's spline twin) a piece crossed by its seam is two
                    // loops at its two ends in uv, each closed there. Joined they would jump
                    // the whole range, so the other loop bounds a face of its own.
                    let left = |g: f64, n: f64, p: Option<f64>| (g - n * p.unwrap_or(0.0)).abs();
                    let [mu, mv] = m;
                    if left(gap.x, mu, pu) > SAME_UV || left(gap.y, mv, pv) > SAME_UV {
                        // The loop alone bounds its inside (a counter-clockwise loop) or
                        // all but it (a clockwise one), its turn proved by the certified
                        // area (EC2: a sampled polygon's area turns on a thin loop).
                        let refuse = || {
                            operand.map_or_else(defect, |operand| {
                                BooleanError::Unsupported(BooleanUnsupported::LoopSense {
                                    operand,
                                    face: f,
                                })
                            })
                        };
                        let alone = FaceRecord::new(surface.clone(), r.sides, vec![other]);
                        let Some(turn) = alone.is_bounded_region() else {
                            return Some(Err(refuse()));
                        };
                        let within = if turn {
                            UvSide::Inside
                        } else {
                            UvSide::Outside
                        };
                        // The holes inside the loop go with it: a hole, turned the other
                        // way, is placed by points on its own exact pcurves, tested exactly
                        // against the loop.
                        let mut held = Vec::new();
                        let mut kk = 0;
                        while let Some(h) = r.loops.get(kk) {
                            let Some(h_turn) = h.is_outer(&surface) else {
                                return Some(Err(refuse()));
                            };
                            let mut inside = false;
                            if h_turn != turn {
                                let side = on_loop(h).into_iter().find_map(|q| {
                                    match alone.contains_uv(q) {
                                        Some(s @ (UvSide::Inside | UvSide::Outside)) => Some(s),
                                        _ => None,
                                    }
                                });
                                let Some(side) = side else {
                                    return Some(Err(refuse()));
                                };
                                inside = side == within;
                            }
                            if inside {
                                held.push(r.loops.remove(kk));
                            } else {
                                kk += 1;
                            }
                        }
                        let mut moved = alone.loops;
                        moved.extend(held);
                        return Some(Ok(Some((r.sides, moved))));
                    }
                    if m != [0.0, 0.0] {
                        for u in &mut other.uses {
                            u.geom = moved_by_periods(&surface, &u.geom, m)?;
                        }
                    }
                    lp.uses.append(&mut other.uses);
                    Some(Ok(None))
                })
                .flatten()
                .ok_or_else(defect)??;
            if let Some((sides, loops)) = split {
                let k = *kept.get(&f).ok_or_else(defect)?;
                let new = m
                    .draft
                    .add_face(FaceRecord::new(surface, sides, loops))
                    .map_err(|_| defect())?;
                m.draft
                    .derive(new, Origin::Operand(k.side.operand(), Entity::Face(k.of)))
                    .map_err(|_| defect())?;
                kept.insert(new, k);
            }
        }
    }
    Ok(())
}

/// Where a use's image in uv ends (`end`) or starts, in the use's own sense.
fn use_end(u: &EdgeUse, end: bool) -> Point2 {
    match &u.geom {
        UseGeom::Pcurve { curve, interval } => {
            let last = end == (u.sense == Sense::Forward);
            curve.point(if last { interval.max() } else { interval.min() })
        }
        UseGeom::Point(p) => *p,
    }
}

/// Whether draft edge `e` is collapsed (a pole, or a lone vertex's).
fn is_collapsed(m: &Imprint, e: EdgeId) -> bool {
    m.draft
        .edge(e)
        .is_some_and(|v| matches!(v.shape(), Some(EdgeShape::Collapsed)))
}

/// Removes the edges no face bounds and refuses an edge one face bounds, unless `free`
/// (a lamina's or a sheet's edge); puts the fins of an edge more than two bound in radial
/// order ([`pinch::order_fins`]), `zone` the body's resolution.
fn edges(m: &mut Imprint, free: bool, zone: f64) -> Result<(), BooleanError> {
    let mut gone = Vec::new();
    let mut pinched = Vec::new();
    for e in m.draft.edges() {
        let fins: Vec<_> = e.fins().collect();
        let collapsed = matches!(e.shape(), Some(EdgeShape::Collapsed));
        match fins.as_slice() {
            [] => gone.push(e.id()),
            [_] if collapsed => {}
            [_, _] => {}
            [_] if free => {}
            [_] => return Err(defect()),
            _ => pinched.push(e.id()),
        }
    }
    for e in gone {
        m.draft.remove_edge(e);
    }
    for e in pinched {
        pinch::order_fins(&mut m.draft, e, free, zone)?;
    }
    Ok(())
}

/// Removes the vertices no edge ends at, and no shell holds.
fn vertices(m: &mut Imprint) {
    let mut used: BTreeSet<VertexId> = BTreeSet::new();
    for e in m.draft.edges() {
        used.extend(e.ends());
    }
    for s in m.draft.shells() {
        used.extend(s.record().lone_vertices.iter().copied());
    }
    let gone: Vec<VertexId> = m
        .draft
        .vertices()
        .map(scx_brep::Vertex::id)
        .filter(|v| !used.contains(v))
        .collect();
    for v in gone {
        m.draft.remove_vertex(v);
    }
}

/// Joins two edges that meet at a vertex no other edge ends at, run on along one curve and
/// bound the same faces the same way, whichever way each line is stored: the vertex goes.
///
/// Each join rewrites its faces' loops, resolving only the joined edge's uses: the others
/// keep the pcurves and bounds the face holds ([`KeptUses`]). A face of `n` joins so writes
/// each use about once rather than `n` times (PF34: a helix wall's joins made the union
/// quadratic in the turns), and a joined top, with edges up to a zone off it and so without
/// an exact pcurve, still loses the vertices on its straight runs (PF605).
fn join_edges(ops: Operands<'_>, m: &mut Imprint, doc: Document) -> Result<(), BooleanError> {
    let mut kept = BTreeSet::new();
    let mut uses: BTreeMap<FaceId, KeptUses> = BTreeMap::new();
    loop {
        let mut ends: BTreeMap<VertexId, Vec<EdgeId>> = BTreeMap::new();
        for e in m.draft.edges() {
            for v in e.ends() {
                ends.entry(v).or_default().push(e.id());
            }
        }
        let mut joined = false;
        for (v, es) in ends {
            let (Some(&e0), Some(&e1), 2) = (es.first(), es.get(1), es.len()) else {
                continue;
            };
            if e0 == e1 || kept.contains(&v) {
                continue;
            }
            if let Some(plan) = join_plan(ops, m, v, e0, e1) {
                if apply_join(m, v, &plan, doc, &mut uses)? {
                    joined = true;
                    break;
                }
                kept.insert(v);
            }
        }
        if !joined {
            return Ok(());
        }
    }
}

/// A closed curve's period.
const fn period(c: &Curve) -> Option<f64> {
    match c {
        Curve::Circle(_) | Curve::Ellipse(_) => Some(core::f64::consts::TAU),
        _ => None,
    }
}

/// The interval of `curve` from `i0`'s start running on through `i1`, when `i1` starts where
/// `i0` ends, up to a whole period and `slack` (radians or the curve's parameter) besides
/// rounding; `None` if it does not, or if the two pass more than a period.
fn run_on(curve: &Curve, i0: Extent1d, i1: Extent1d, slack: f64) -> Option<Extent1d> {
    let shift = i0.max() - i1.min();
    let period = period(curve);
    let fits = shift.abs() <= 1e-12 * (1.0 + i0.max().abs()) + slack
        || period.is_some_and(|p| {
            let k = (shift / p).round();
            k != 0.0 && (shift - k * p).abs() <= 1e-12 * (1.0 + p) + slack
        });
    if !fits {
        return None;
    }
    let end = i1.max() + shift;
    if period.is_some_and(|p| end - i0.min() > p * (1.0 + 1e-12)) {
        return None;
    }
    Extent1d::new(i0.min(), end)
}

/// A bound on how far any point of `b` is from `a`'s point at the same place, `b`'s normal
/// taken times `flip` (1: the circles run the same way about one axis; -1: opposite ways):
/// the centres' distance, the radii's difference and `b`'s radius times twice the normals'
/// distance (the tilt carrying `b`'s plane onto `a`'s moves no point further), plus the
/// rounding of that sum (a few units of the largest magnitude it reads).
pub(crate) fn circle_gap(a: &scx_curve::Circle, b: &scx_curve::Circle, flip: f64) -> f64 {
    let (fa, fb) = (a.frame(), b.frame());
    let (sa, sb) = (a.sense().sign(), b.sense().sign());
    let (ra, rb) = (a.radius().mm(), b.radius().mm());
    let tilt = (fa.z().as_vec() * sa - fb.z().as_vec() * (sb * flip)).length();
    let off = (fa.origin() - fb.origin()).length() + (ra - rb).abs() + 2.0 * rb * tilt;
    let o = |f: &scx_num::frame::Frame| {
        let p = f.origin();
        p.x.abs() + p.y.abs() + p.z.abs()
    };
    off + 16.0 * f64::EPSILON * (o(fa) + o(fb) + ra + rb)
}

/// Whether `b` is the circle `a` written in another frame, every point of `b` within
/// `reach` of `a`'s point at the same place: `Some((at, slack))`, `b`'s parameter `t` being
/// `a`'s `t + at`, and `slack` the angle `reach` spans on `a`. Both must run the same way
/// about one axis (their normals by sense within `reach` over the radius). The bound: the
/// centres' distance, the radii's difference and the radius times twice the normals'
/// distance (the tilt carrying `b`'s plane onto `a`'s moves no point further) sum to at
/// most `reach`.
fn one_circle(a: &scx_curve::Circle, b: &scx_curve::Circle, reach: f64) -> Option<(f64, f64)> {
    let (fa, fb) = (a.frame(), b.frame());
    let (sa, sb) = (a.sense().sign(), b.sense().sign());
    let ra = a.radius().mm();
    let near = circle_gap(a, b, sa * sb) <= reach && ra > reach;
    if !near {
        return None;
    }
    // `b`'s start on `a`: its x axis in `a`'s (x, sense y).
    let x = fb.x().as_vec();
    let at = scx_num::fmath::atan2(x.dot(fa.y().as_vec()) * sa, x.dot(fa.x().as_vec()));
    Some((at, reach / ra))
}

/// How two edges become one: `keep` absorbs `gone`, over `interval` from `ends[0]` to
/// `ends[1]`.
struct Join {
    keep: EdgeId,
    gone: EdgeId,
    curve: Curve,
    interval: Extent1d,
    ends: [VertexId; 2],
    faces: Vec<FaceId>,
}

/// The one line two pieces of line lie on, `a` running into their vertex and `b` out of it,
/// and its interval from `a`'s start to `b`'s end: `a`'s line if `keep_a`, else `b`'s. Both
/// must run the same way, and every end of both lie within `reach` of that line.
pub(crate) fn lines_run_on(
    (l0, i0): (&scx_curve::Line, Extent1d),
    (l1, i1): (&scx_curve::Line, Extent1d),
    keep_a: bool,
    reach: f64,
) -> Option<(scx_curve::Line, Extent1d)> {
    if l0.direction().dot(l1.direction()) <= 0.0 {
        return None;
    }
    let line = if keep_a { l0 } else { l1 };
    let ends = [
        l0.point(i0.min()),
        l0.point(i0.max()),
        l1.point(i1.min()),
        l1.point(i1.max()),
    ];
    let off = |p: scx_num::vector3d::Point3| {
        (p - line.origin()).cross(line.direction()).length() / line.direction().length()
    };
    if ends.into_iter().any(|p| off(p) > reach) {
        return None;
    }
    // On the kept line: its parameter at the far end of the other.
    let t = |p: scx_num::vector3d::Point3| {
        (p - line.origin()).dot(line.direction()) / line.direction().length_squared()
    };
    let (s, e) = (t(l0.point(i0.min())), t(l1.point(i1.max())));
    Some((*line, Extent1d::new(s, e)?))
}

/// The edge run the other way, `C'(t) = C(-t)`, its interval negated: exact for a line and a
/// circle (the same points to the bit). `None` for every other curve.
pub(crate) fn backwards(curve: &Curve, i: Extent1d) -> Option<(Curve, Extent1d)> {
    let back = match curve {
        Curve::Line(l) => Curve::Line(l.reversed()),
        Curve::Circle(c) => Curve::Circle(c.reversed()),
        _ => return None,
    };
    Some((back, Extent1d::new(-i.max(), -i.min())?))
}

/// How `e0` and `e1` become one at `v`, if they run on there.
///
/// Which way an edge is stored says nothing about the solid: a section line runs along the
/// cross product of its planes' normals, which a mirror turns over against the operands' own
/// edges. So where both run into `v`, or both out of it, the edge that goes is read
/// [`backwards`] (PF904), its ends swapped and its fins' senses turned, and then tested as
/// any other; the edge kept is never turned, so its uses' senses stand. Two pieces that fold
/// back on each other have opposite directions once one is turned, and stay apart.
fn join_plan(ops: Operands<'_>, m: &Imprint, v: VertexId, e0: EdgeId, e1: EdgeId) -> Option<Join> {
    let (keep, gone) = (m.draft.edge(e0.min(e1))?, m.draft.edge(e0.max(e1))?);
    let closed = |e: [VertexId; 2]| e[0] == e[1];
    if closed(keep.ends()) || closed(gone.ends()) {
        return None;
    }
    let runs_in = keep.ends()[1] == v;
    let turned = runs_in == (gone.ends()[1] == v);
    let (
        Some(EdgeShape::Curve {
            curve: ck,
            interval: ik,
        }),
        Some(EdgeShape::Curve {
            curve: cg,
            interval: ig,
        }),
    ) = (keep.shape(), gone.shape())
    else {
        return None;
    };
    let (back, gone_ends);
    let (cg, ig) = if turned {
        back = backwards(cg, *ig)?;
        gone_ends = [gone.ends()[1], gone.ends()[0]];
        (&back.0, &back.1)
    } else {
        gone_ends = gone.ends();
        (cg, ig)
    };
    let mut fa: Vec<_> = keep
        .fins()
        .map(|f| (f.face, f.sense == Sense::Forward))
        .collect();
    let mut fb: Vec<_> = gone
        .fins()
        .map(|f| (f.face, (f.sense == Sense::Forward) != turned))
        .collect();
    fa.sort();
    fb.sort();
    if fa != fb || fa.is_empty() {
        return None;
    }
    // `first` runs into `v`, `second` out of it.
    let (first, second) = if runs_in { (keep, gone) } else { (gone, keep) };
    let ((c0, i0), (c1, i1), ends) = if runs_in {
        ((ck, ik), (cg, ig), [keep.ends()[0], gone_ends[1]])
    } else {
        ((cg, ig), (ck, ik), [gone_ends[0], keep.ends()[1]])
    };
    // A vertex in a pole zone of a face the edges bound stays (BO33b): it is the end a use
    // passing that near the pole needs, the joined edge would pass the pole without one.
    let at = m.draft.vertex(v)?.point();
    let zone = ops.a.resolution().zone().mm()
        + ops.coincidence(recorded(first.accuracy()), recorded(second.accuracy()));
    let beside = fa.iter().any(|&(f, _)| {
        m.draft
            .face(f)
            .is_some_and(|g| poles(g.surface()).iter().any(|p| p.distance(at) <= zone))
    });
    if beside {
        return None;
    }
    let (curve, interval) = if c0 == c1 {
        (c0.clone(), run_on(c0, *i0, *i1, 0.0)?)
    } else if let (Curve::Circle(k0), Curve::Circle(k1)) = (c0, c1) {
        // One circle written in two frames (a profile's two arcs, each turned or cut with
        // its own start; MR1r): the second's interval read in the first's frame runs on.
        if first.accuracy() != second.accuracy() {
            return None;
        }
        let reach = ops.coincidence(recorded(first.accuracy()), recorded(second.accuracy()));
        let (at, slack) = one_circle(k0, k1, reach)?;
        let i1 = Extent1d::new(i1.min() + at, i1.max() + at)?;
        (c0.clone(), run_on(c0, *i0, i1, slack)?)
    } else if let (Curve::Line(l0), Curve::Line(l1)) = (c0, c1) {
        // One line within the edges' coincidence: every end of both pieces lies that near
        // the kept line, so the absorbed piece runs along it nowhere farther (a near-coplanar
        // front merged across its jog, §14.42). Both edges must record the same accuracy,
        // so the joined edge claims what each did.
        if first.accuracy() != second.accuracy() {
            return None;
        }
        let reach = ops.coincidence(recorded(first.accuracy()), recorded(second.accuracy()));
        let (line, i) = lines_run_on((l0, *i0), (l1, *i1), runs_in, reach)?;
        (Curve::Line(line), i)
    } else {
        return None;
    };
    Some(Join {
        keep: keep.id(),
        gone: gone.id(),
        curve,
        interval,
        ends,
        faces: fa.into_iter().map(|f| f.0).collect(),
    })
}

/// Joins `j` at `v`, or leaves both edges (`false`) when a face has no exact pcurve for
/// the joined curve (BO24: two pieces of a traced section, each with its own pcurve, can
/// join into a curve neither the closed forms nor the fitter take). It leaves them too, before
/// touching either, when the joined curve turns round a face's surface further than a
/// body's edge may ([`turns_past_check`]: a thread's crest, cut by the rod's seam once a
/// turn, would run on across it). The pieces keep their pcurves then.
fn apply_join(
    m: &mut Imprint,
    v: VertexId,
    j: &Join,
    doc: Document,
    uses: &mut BTreeMap<FaceId, KeptUses>,
) -> Result<bool, BooleanError> {
    let mut faces = j.faces.clone();
    faces.dedup();
    for &f in &faces {
        let view = m.draft.face(f).ok_or_else(defect)?;
        if turns_past_check(view.surface(), &j.curve, j.interval, doc.resolution()) {
            return Ok(false);
        }
    }
    // Seeded from the faces as they stand, before the kept edge takes the joined curve.
    for &f in &faces {
        if let Entry::Vacant(e) = uses.entry(f) {
            e.insert(m.draft.kept_uses(f, &doc).ok_or_else(defect)?);
        }
    }
    let (shape, ends) = {
        let g = m.draft.edge_mut(j.keep).ok_or_else(defect)?;
        let old = (g.shape.clone(), g.ends);
        g.shape = EdgeShape::Curve {
            curve: j.curve.clone(),
            interval: j.interval,
        };
        g.ends = j.ends;
        old
    };
    let mut written = Vec::with_capacity(faces.len());
    let mut taken = Vec::with_capacity(faces.len());
    for &f in &faces {
        let view = m.draft.face(f).ok_or_else(defect)?;
        let loops: Vec<Vec<(EdgeId, Sense)>> = view
            .record()
            .loops
            .iter()
            .map(|l| {
                l.uses
                    .iter()
                    .filter(|u| u.edge != j.gone)
                    .map(|u| (u.edge, u.sense))
                    .collect()
            })
            .collect();
        let kept = uses.get_mut(&f).ok_or_else(defect)?;
        taken.push((f, kept.take(j.keep)));
        match m.draft.exact_loops_kept(view.surface(), &loops, &doc, kept) {
            Ok(w) => written.push(w),
            Err(e) if e.kind() == ErrorKind::Unsupported => {
                let g = m.draft.edge_mut(j.keep).ok_or_else(defect)?;
                g.shape = shape;
                g.ends = ends;
                // The edge's uses are the piece's again: a joined top's may have no exact
                // pcurve to resolve them from.
                for (f, was) in taken {
                    if let Some(k) = uses.get_mut(&f) {
                        k.put_back(was);
                    }
                }
                return Ok(false);
            }
            Err(e) => return Err(loops_error(&e, Side::A.operand(), f)),
        }
    }
    m.draft.merge_edge(j.gone, j.keep).ok_or_else(defect)?;
    for (f, w) in faces.into_iter().zip(written) {
        m.draft
            .edit_face(f, |r| {
                for (lp, w) in r.loops.iter_mut().zip(w) {
                    lp.uses.retain(|u| u.edge != j.gone);
                    for (u, w) in lp.uses.iter_mut().zip(w.uses) {
                        u.geom = w.geom;
                        u.bound = w.bound;
                    }
                }
            })
            .ok_or_else(defect)?;
    }
    m.draft.remove_vertex(v);
    Ok(true)
}

/// Gives each connected set of kept faces its region and shells.
fn shells(
    ops: Operands<'_>,
    m: &mut Imprint,
    kept: &BTreeMap<FaceId, Kept>,
    absorbed: &Absorbed,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let live: Vec<FaceId> = kept
        .keys()
        .copied()
        .filter(|f| m.draft.face(*f).is_some())
        .collect();
    let mut set = Joins::new(live.iter().copied());
    for e in m.draft.edges() {
        let fins: Vec<_> = e.fins().collect();
        if let [f, g] = fins.as_slice() {
            set.join(f.face, g.face);
        }
    }
    let mut comps: BTreeMap<FaceId, Vec<FaceId>> = BTreeMap::new();
    for &f in &live {
        comps.entry(set.root(f)).or_default().push(f);
    }
    let mut claimed: BTreeSet<ShellId> = BTreeSet::new();
    // Each set's material shell and void shell.
    let mut pairs: Vec<(ShellId, ShellId)> = Vec::new();
    for faces in comps.values() {
        let reuse = faces
            .iter()
            .find(|f| kept.get(f).is_some_and(|k| k.side == Side::A))
            .and_then(|&f| {
                let k = kept.get(&f)?;
                let sides = m.draft.face(f)?.record().sides;
                let (mat, void) = if k.back {
                    (sides[1], sides[0])
                } else {
                    (sides[0], sides[1])
                };
                let solid = |s: ShellId| {
                    m.draft
                        .shell(s)
                        .and_then(scx_brep::Shell::region)
                        .map(scx_brep::Region::is_solid)
                };
                let ok = mat != void
                    && !claimed.contains(&mat)
                    && !claimed.contains(&void)
                    && solid(mat) == Some(true)
                    && solid(void) == Some(false);
                ok.then_some((mat, void))
            });
        let (mat, void) = if let Some(p) = reuse {
            p
        } else {
            let r = m.draft.add_region(true).map_err(|_| defect())?;
            let mat = m
                .draft
                .add_shell(ShellRecord::new(r))
                .map_err(|_| defect())?;
            let void = m
                .draft
                .add_shell(ShellRecord::new(RegionId::OUTSIDE))
                .map_err(|_| defect())?;
            (mat, void)
        };
        claimed.insert(mat);
        claimed.insert(void);
        pairs.push((mat, void));
        for &f in faces {
            let back = kept.get(&f).is_some_and(|k| k.back);
            let want = if back { [void, mat] } else { [mat, void] };
            if m.draft.face(f).is_some_and(|v| v.record().sides != want) {
                m.draft.face_mut(f).ok_or_else(defect)?.sides = want;
            }
        }
    }
    // Every void starts in the outside, and [`pinch::nest`] finds which of several is a cavity's.
    // A shell reused from `a` may have been a cavity's while the set it now bounds is a lump's: a
    // piece cut out of `a` beside its cavity keeps faces of the cavity and none of `a`'s outside
    // (PF940).
    for &(_, void) in &pairs {
        let record = m.draft.shell(void).ok_or_else(defect)?.record();
        if record.region != RegionId::OUTSIDE {
            m.draft.shell_mut(void).ok_or_else(defect)?.region = RegionId::OUTSIDE;
        }
    }
    let moved = pinch::link(&mut m.draft, &mut claimed)?;
    unused(m, &claimed);
    if pairs.len() > 1 {
        let to = |s: ShellId| moved.get(&s).copied().unwrap_or(s);
        let mirrored: Vec<(ShellId, ShellId)> = pairs
            .iter()
            .copied()
            .filter(|(mat, void)| !moved.contains_key(mat) && !moved.contains_key(void))
            .filter(|(mat, void)| !moved.values().any(|r| r == mat || r == void))
            .collect();
        let mut all: Vec<ShellId> = pairs.iter().flat_map(|&(a, b)| [to(a), to(b)]).collect();
        all.sort_unstable();
        all.dedup();
        // `pairs` is in `comps`' order: each set beside its shells.
        let whole: Vec<Option<Sign>> = pairs
            .iter()
            .zip(comps.values())
            .map(|(_, faces)| whole_shell(ops, m, kept, absorbed, faces))
            .collect();
        let mut known: BTreeMap<ShellId, Sign> = BTreeMap::new();
        // A shell is made of the sets of the pairs it holds (one when no link joined it).
        // Signed volume adds over closed sets, so where every set is an operand shell whole
        // and all are of one sign, the shell has it (a void shell the opposite). Anything
        // else is measured.
        let mut joined: BTreeMap<ShellId, Vec<Option<Sign>>> = BTreeMap::new();
        let mut voids: BTreeMap<ShellId, Vec<Option<Sign>>> = BTreeMap::new();
        for (&(mat, void), &s) in pairs.iter().zip(&whole) {
            joined.entry(to(mat)).or_default().push(s);
            voids.entry(to(void)).or_default().push(s);
        }
        let all_of = |v: &[Option<Sign>]| match v.first().copied().flatten() {
            Some(first) if v.iter().all(|&s| s == Some(first)) => Some(first),
            _ => None,
        };
        for (root, v) in &joined {
            if let Some(s) = all_of(v) {
                known.insert(*root, s);
            }
        }
        for (root, v) in &voids {
            if let Some(s) = all_of(v) {
                known.insert(*root, flip(s));
            }
        }
        pinch::nest(&mut m.draft, &all, &mirrored, &known, doc, budget, stop)?;
        unused(m, &claimed);
    }
    Ok(())
}

/// The sign of the volume a set of kept faces bounds from its material side, where the set
/// is one operand shell whole: each face with all the pieces of its operand face (a piece
/// merged away is in its survivor, which took nothing of another face), all of one operand,
/// all the shell's faces, each once (no sheet), its material on one side of that
/// shell. Its surface is the operand shell's, so its sign is the operand's: a shell of
/// the outside is negative, the one shell of a region positive (a valid operand's, as
/// classification already trusts). `None` where that does not settle it (a region with a
/// cavity), and nesting measures the sign (§14.42).
fn whole_shell(
    ops: Operands<'_>,
    m: &Imprint,
    kept: &BTreeMap<FaceId, Kept>,
    absorbed: &Absorbed,
    faces: &[FaceId],
) -> Option<Sign> {
    let first = kept.get(faces.first()?)?;
    let body = ops.of(first.side);
    // The operand side the draft's material is on: the back where the face is kept with
    // its material behind it.
    let at = |k: &Kept| {
        if k.back {
            FaceSide::Back
        } else {
            FaceSide::Front
        }
    };
    let shell = body.face(first.of)?.shell(at(first));
    let set: BTreeSet<FaceId> = faces.iter().copied().collect();
    // A piece merged away is covered by its survivor.
    let live = |p: FaceId| absorbed.get(&p).map_or(p, |&(s, _, _)| s);
    let mut ofs = BTreeSet::new();
    let mut covered = BTreeSet::new();
    for f in faces {
        let k = kept.get(f)?;
        // Every piece of its operand face is in the set (a face cut by a contact edge still
        // covers its surface).
        let all = m.pieces.get(&(k.side, k.of))?;
        if k.side != first.side
            || !all.iter().all(|&p| set.contains(&live(p)))
            || body.face(k.of)?.shell(at(k)).id() != shell.id()
        {
            return None;
        }
        if ofs.insert(k.of) {
            covered.extend(all.iter().map(|&p| live(p)));
        }
    }
    // Nothing of another operand face was merged into the set.
    if absorbed
        .values()
        .any(|&(s, side, of)| set.contains(&s) && (side != first.side || !ofs.contains(&of)))
    {
        return None;
    }
    let mut sides = 0;
    for (f, _) in shell.faces() {
        sides += 1;
        if !ofs.contains(&f.id()) {
            return None;
        }
    }
    if sides != ofs.len() || covered.len() != faces.len() {
        return None;
    }
    let region = shell.region();
    if region.is_outside() {
        Some(Sign::Negative)
    } else if region.shells().count() == 1 {
        Some(Sign::Positive)
    } else {
        None
    }
}

/// The opposite sign.
const fn flip(s: Sign) -> Sign {
    match s {
        Sign::Positive => Sign::Negative,
        Sign::Negative => Sign::Positive,
        Sign::Zero => Sign::Zero,
    }
}

/// Removes the shells no face bounds, and the regions no shell bounds.
pub(crate) fn unused(m: &mut Imprint, claimed: &BTreeSet<ShellId>) {
    let gone: Vec<ShellId> = m
        .draft
        .shells()
        .filter(|s| {
            !claimed.contains(&s.id())
                && s.record().wires.is_empty()
                && s.record().lone_vertices.is_empty()
        })
        .map(scx_brep::Shell::id)
        .collect();
    for s in gone {
        m.draft.remove_shell(s);
    }
    let used: BTreeSet<RegionId> = m.draft.shells().map(|s| s.record().region).collect();
    let gone: Vec<RegionId> = m
        .draft
        .regions()
        .map(scx_brep::Region::id)
        .filter(|r| *r != RegionId::OUTSIDE && !used.contains(r))
        .collect();
    for r in gone {
        m.draft.remove_region(r);
    }
}
