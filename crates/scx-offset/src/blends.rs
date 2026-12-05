// Written for solidcorex. Apache-2.0.
//! Offset with blends (research 80 §6g, row `OF6`): a blend touched by the offset is carried
//! with its recorded [`Size`] and [`Section`], never pushed to a circle.
//!
//! **Which faces are blends.** A face whose surface is a stored blend definition
//! ([`Definition::Blend`]), its supports the faces across its edges that lie on the
//! definition's two support surfaces; and an analytic round (a cylinder between two faces it is
//! tangent to along its rulings, or a torus between two faces it is tangent to along its
//! circles, `scx_local`'s `LO6` predicate, alone or in a chain of rounds), a circle of the cylinder's
//! radius or the torus's minor radius, when one of its supports is asked (the torus since the
//! pin's #22859, and only when the torus is not asked itself, its offset being a torus: the
//! rounded flat of a ball moves, its round made again on the moved flat and the ball). Every other face is offset as
//! an ordinary face (and a procedural one stays the executive's
//! [`OffsetUnsupported::Kind`]).
//!
//! **The route, by case** (80 Q5). With `d1`, `d2` the supports' distances (zero for an
//! unasked one):
//!
//! - `d1 = d2 = d ≠ 0`: the blend face is offset by `d`. A cylinder round asked itself at
//!   `d` whose offset radius `r'` is above zero is offset in place as an ordinary face, as the
//!   pin's extended offset offsets every face of a shell: its offset is the cylinder at `r'`,
//!   the same round the exact route below makes. Otherwise a constant circle is the exact
//!   route: the ball of the offset radius `r'` rolling on the moved supports with the old
//!   spine has, as its feet, the old feet moved by `d` along the normals, so it *is* the
//!   offset of the round; it is made again on the moved supports at `r'` (zero or less
//!   leaves the edge sharp, the extended join's truth). A stored round's `r'` is the
//!   identity `r - s_0 d` of [`scx_surface::blend::Blend::offset`], read off its definition,
//!   never by offsetting its surface: a round whose net is not rebuilt (a plane and a
//!   cylinder at a slant, the pin's #22985) would offset to a procedural offset whose
//!   certification costs minutes and is no blend. Any other round (a chord's width or a
//!   conic section) is moved in place, its points along its normals, on a fitted net
//!   ([`crate::moved_round`]). A stored chamfer and a smooth round are not:
//!   [`BlendWhy::NotExact`].
//! - Otherwise (one support moves, or neither and an end face does): the blend is removed
//!   ([`scx_local::delete_faces`], `LO5`), the other faces are offset as without blends, and
//!   the blend is made again on the supports' new edge at its recorded size and section
//!   ([`scx_blend::blend`]): a G2 round stays G2, a conic keeps its `ρ`.
//!
//! A blend face asked with a distance other than both its supports' is
//! [`BlendWhy::Distance`]: its offset alone is no blend of its supports.
//!
//! **Cost.** The scan for stored blends reads each asked face's neighbours' surface kinds; an
//! analytic round adds `LO6`'s tangency proofs only when one of its rulings' (or circles')
//! faces is asked.
//! A body with neither does no more work than before.

use std::collections::{BTreeMap, BTreeSet};

use scx_blend::{BlendAsk, Size as AskSize};
use scx_brep::Changes;
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, Origin, VertexId};
use scx_curve::Curve;
use scx_local::blend::{Identified, Recognised, RoundKind};
use scx_num::units::Length;
use scx_surface::blend::{Blend, Section, Size};
use scx_surface::{Definition, Surface, same_surface};

use crate::error::{
    BlendWhy, OffsetError, OffsetFacesError, OffsetSurfaceError, OffsetUnsupported,
};
use crate::faces::{offset_surfaces, offsets_by};
use crate::join::{Offset, extend_resolved, gate};

/// A blend face the offset carries, and how.
#[derive(Debug, Clone)]
struct Carried {
    face: FaceId,
    supports: [FaceId; 2],
    /// The recorded size, as the blend asks it.
    size: AskSize,
    section: Section,
    route: Route,
    /// One of a chain of rounds, made again in one ask with the others.
    linked: bool,
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum Route {
    /// Made again on the supports' new edge at the recorded size and section.
    Reblend,
    /// A constant circle made again at the offset radius; `None` where it collapses.
    Exact(Option<Length>),
    /// Any other round, moved in place along its normals ([`crate::moved_round`]).
    Moved(Length),
}

/// How the asked faces move, for the blends that follow them.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Moves {
    /// Each offset by its distance (module docs' routes).
    Offset,
    /// Each turned onto a new surface (a draft): a blend beside one, rolled on the old surface,
    /// lies off the new one, so every blend that follows is made again.
    Turned,
}

/// The blends `asks` touch, routed (module docs); empty where there are none, so the
/// executive runs as without blends. Under [`Moves::Turned`] the distances are not read and
/// an asked face is never carried.
fn found(
    body: &Brep,
    asks: &[(FaceId, Length)],
    moves: Moves,
    cx: &mut Cx<'_>,
) -> Result<Vec<Carried>, OffsetError> {
    let asked: BTreeMap<FaceId, Length> = asks.iter().copied().collect();
    let mut near: BTreeSet<FaceId> = BTreeSet::new();
    for &(id, _) in asks {
        let Some(face) = body.face(id) else { continue };
        near.insert(id);
        for u in face.uses() {
            near.extend(u.edge().fins().map(|f| f.face));
        }
    }
    let mut out: Vec<Carried> = Vec::new();
    // The rounds of chains, carried together.
    let mut linked: BTreeSet<FaceId> = BTreeSet::new();
    for f in near {
        let Some(face) = body.face(f) else { continue };
        if moves == Moves::Turned && asked.contains_key(&f) {
            continue;
        }
        let read = match face.surface() {
            Surface::Procedural(p) => match p.definition() {
                Definition::Blend(b) => stored(body, f, b.base().blend())?,
                _ => None,
            },
            Surface::Cylinder(c) => {
                analytic(body, f, c.radius(), (&asked, moves, &mut linked), cx)?
            }
            // An asked torus is offset as itself (its offset is a torus), as before #22859.
            Surface::Torus(t) if !asked.contains_key(&f) => {
                analytic(body, f, t.minor(), (&asked, moves, &mut linked), cx)?
            }
            _ => None,
        };
        let Some((supports, size, section)) = read else {
            continue;
        };
        let d = |g: FaceId| asked.get(&g).map_or(0.0, |l| l.mm());
        let (d1, d2) = (d(supports[0]), d(supports[1]));
        if let Some(db) = asked.get(&f)
            && (db.mm() != d1 || db.mm() != d2)
        {
            return Err(unsupported(f, BlendWhy::Distance));
        }
        let route = if moves == Moves::Offset && d1 == d2 && d1 != 0.0 {
            // A chain is made again whole, at one size.
            if linked.contains(&f) {
                return Err(unsupported(f, BlendWhy::Chain));
            }
            let d = Length::from_mm(d1);
            match (section, &size) {
                (Section::Circle, AskSize::Radius(_)) => {
                    Route::Exact(exact_radius(body, f, d, cx)?)
                }
                (Section::Chord | Section::Smooth { .. }, _) => {
                    return Err(unsupported(f, BlendWhy::NotExact));
                }
                _ => Route::Moved(d),
            }
        } else {
            Route::Reblend
        };
        // An asked analytic round whose offset is a round (`r' > 0`) is offset in place as an
        // ordinary face, as the pin's extended offset offsets it (its offset is the cylinder
        // at `r'`); only a collapsing one is taken off. A stored blend has no offset surface
        // of its own and is made again.
        if let Route::Exact(Some(_)) = route
            && asked.contains_key(&f)
            && matches!(face.surface(), Surface::Cylinder(_))
        {
            continue;
        }
        out.push(Carried {
            face: f,
            supports,
            size,
            section,
            route,
            linked: linked.contains(&f),
        });
    }
    if let Some(&left) = linked.iter().find(|l| out.iter().all(|c| c.face != **l)) {
        return Err(unsupported(left, BlendWhy::Chain));
    }
    // Blends that meet each other are carried as one only as a chain of rounds.
    let faces: BTreeSet<FaceId> = out.iter().map(|c| c.face).collect();
    for c in &out {
        let Some(face) = body.face(c.face) else {
            continue;
        };
        for u in face.uses() {
            if u.edge().fins().any(|n| {
                n.face != c.face
                    && faces.contains(&n.face)
                    && !(linked.contains(&c.face) && linked.contains(&n.face))
            }) {
                return Err(unsupported(c.face, BlendWhy::Chain));
            }
        }
    }
    Ok(out)
}

fn unsupported(face: FaceId, why: BlendWhy) -> OffsetError {
    OffsetError::Unsupported(OffsetUnsupported::Blend { face, why })
}

type Read = Option<([FaceId; 2], AskSize, Section)>;

/// A stored blend's supports (the faces across its edges on the definition's support
/// surfaces, one face each) and its size as the blend asks it.
fn stored(body: &Brep, f: FaceId, blend: &Blend) -> Result<Read, OffsetError> {
    let Some(face) = body.face(f) else {
        return Ok(None);
    };
    let mut on: [BTreeSet<FaceId>; 2] = [BTreeSet::new(), BTreeSet::new()];
    let res = body.resolution();
    let own = face.bounding_box();
    for u in face.uses() {
        for n in u.edge().fins().filter(|n| n.face != f) {
            let Some(g) = body.face(n.face) else { continue };
            // The two faces' reach: where a support's surface must agree with the face's.
            // Without a box only the same record is the same surface.
            let over = g.bounding_box().zip(own).map(|(a, b)| a.union(b));
            for (k, s) in blend.supports().iter().enumerate() {
                // One point set, whatever frame: a support whose face had its seam turned
                // about its axis (the shell's seam step) is the same cylinder on another
                // frame, so its round is still this body's.
                if over.as_ref().map_or_else(
                    || g.surface() == s.surface(),
                    |o| same_surface(g.surface(), s.surface(), o, res),
                ) && let Some(set) = on.get_mut(k)
                {
                    set.insert(n.face);
                }
            }
        }
    }
    let [a, b] = on;
    let (Some(&s1), Some(&s2)) = (a.first(), b.first()) else {
        // Its supports are not beside it: not this body's blend; an ordinary face.
        return Ok(None);
    };
    if a.len() != 1 || b.len() != 1 || s1 == s2 {
        return Err(unsupported(f, BlendWhy::Supports));
    }
    let size = match blend.size() {
        Size::Constant(r) => AskSize::Radius(r),
        Size::ChordWidth(w) => AskSize::ChordWidth(w),
        _ => return Err(unsupported(f, BlendWhy::Size)),
    };
    Ok(Some(([s1, s2], size, blend.section())))
}

/// An analytic round (`LO6`, a chain of this one cylinder or torus) when a face across one of
/// its rulings (a cylinder's lines, a torus's circles) is asked; its supports are those
/// faces, its size the radius of its section. The chain may be of several rounds (put in
/// `linked`), none asked, each on an asked face. Under [`Moves::Turned`] they also lie on one
/// flat that stays, every other support asked: where one side alone turns, the rounds' contacts
/// end apart on the edge between the sides, and no mitre is made there.
fn analytic(
    body: &Brep,
    f: FaceId,
    radius: Length,
    (asked, moves, linked): (&BTreeMap<FaceId, Length>, Moves, &mut BTreeSet<FaceId>),
    cx: &mut Cx<'_>,
) -> Result<Read, OffsetError> {
    let Some(face) = body.face(f) else {
        return Ok(None);
    };
    let surface = face.surface();
    let mut across: BTreeSet<FaceId> = BTreeSet::new();
    for u in face.uses().filter(|u| rules(surface, u.edge().shape())) {
        for n in u.edge().fins().filter(|n| n.face != f) {
            if body.face(n.face).is_some_and(|g| g.surface() != surface) {
                across.insert(n.face);
            }
        }
    }
    if !across.iter().any(|g| asked.contains_key(g)) {
        return Ok(None);
    }
    // A round of a chain read from another of its rounds is proved already.
    if linked.contains(&f) {
        across.retain(|g| !linked.contains(g));
    } else {
        let chain = match scx_local::blend::identify(body, f, cx) {
            // A NURBS round read from samples is not offset as a round (yet): offset it as
            // the face it is, as before NURBS rounds were read.
            Ok(Recognised::Found(chain)) if !matches!(chain.how(), Identified::Sampled) => chain,
            Ok(_) => return Ok(None),
            Err(e) => return Err(OffsetError::Local(e)),
        };
        debug_assert!(matches!(
            chain.how(),
            Identified::ByPredicate | Identified::Certified
        ));
        let rounds = chain
            .kinds()
            .iter()
            .all(|k| matches!(k, RoundKind::Cylinder | RoundKind::Torus));
        let alone = chain.faces() == [f];
        if !rounds
            || chain
                .faces()
                .iter()
                .any(|g| *g != f && asked.contains_key(g))
        {
            return Err(unsupported(f, BlendWhy::Chain));
        }
        if !alone {
            across.retain(|g| !chain.faces().contains(g));
            let stays = across.iter().find(|g| !asked.contains_key(g));
            // Each of the chain's rounds lies on an asked face; under a turn also on the one
            // that stays, which the others lean against. The rounds end on two faces, or on none
            // in a ring: a further one is a hole's or a pocket's in the rounds, which the heal
            // does not close. Nor does it where they end on a round that is none of the chain's,
            // a cut in its contacts. It is not asked to.
            let mut sides: BTreeSet<FaceId> = BTreeSet::new();
            let mut ends: BTreeSet<FaceId> = BTreeSet::new();
            let mut ring = true;
            for g in chain.faces().iter().filter_map(|g| body.face(*g)) {
                let mut near: BTreeSet<FaceId> = BTreeSet::new();
                for u in g.uses() {
                    let on = if rules(g.surface(), u.edge().shape()) {
                        &mut sides
                    } else {
                        &mut ends
                    };
                    for n in u.edge().fins().filter(|n| n.face != g.id()) {
                        near.insert(n.face);
                        on.insert(n.face);
                    }
                }
                let follows = near.iter().any(|n| asked.contains_key(n))
                    && (moves == Moves::Offset || stays.is_some_and(|s| near.contains(s)));
                if !follows {
                    return Err(unsupported(f, BlendWhy::Chain));
                }
                ring &= near.iter().filter(|n| chain.faces().contains(n)).count() > 1;
            }
            ends.retain(|n| !sides.contains(n) && !chain.faces().contains(n));
            let cut = |n: &FaceId| {
                body.face(*n).is_some_and(|g| {
                    g.uses().any(|u| {
                        rules(g.surface(), u.edge().shape())
                            && u.edge().fins().any(|o| asked.contains_key(&o.face))
                    })
                })
            };
            if moves == Moves::Offset
                && (ends.len() > if ring { 0 } else { 2 } || ends.iter().any(cut))
            {
                return Err(unsupported(f, BlendWhy::Chain));
            }
            linked.extend(chain.faces());
        }
    }
    let mut it = across.iter().copied();
    let (Some(s1), Some(s2), None) = (it.next(), it.next(), it.next()) else {
        return Err(unsupported(f, BlendWhy::Supports));
    };
    Ok(Some(([s1, s2], AskSize::Radius(radius), Section::Circle)))
}

/// Whether an edge of a round runs along it, as its contacts do: a line of a cylinder, a circle
/// of a torus.
fn rules(round: &Surface, edge: &EdgeShape) -> bool {
    match (round, edge) {
        (Surface::Cylinder(_), EdgeShape::Curve { curve, .. }) => matches!(curve, Curve::Line(_)),
        (Surface::Torus(_), EdgeShape::Curve { curve, .. }) => matches!(curve, Curve::Circle(_)),
        _ => false,
    }
}

/// A constant round's radius offset by `along` along its own normal: `r - s_0 along`, the
/// first support's side `s_0` (module docs); `None` for a round whose size varies.
pub(crate) fn round_radius(blend: &Blend, along: f64) -> Option<f64> {
    let Size::Constant(r) = blend.size() else {
        return None;
    };
    let [s0, _] = blend.supports();
    Some(r.mm() - s0.side().sign() * along)
}

/// The radius of a constant circular round offset by `d` away from the material, `None`
/// where it collapses.
fn exact_radius(
    body: &Brep,
    f: FaceId,
    d: Length,
    cx: &mut Cx<'_>,
) -> Result<Option<Length>, OffsetError> {
    // A stored constant circle: `r - s_0 d`, `d` along the round's own normal (module docs).
    if let Some(Surface::Procedural(p)) = body.face(f).map(scx_brep::Face::surface)
        && let Definition::Blend(b) = p.definition()
    {
        let blend = b.base().blend();
        if !matches!(blend.size(), Size::Constant(_)) {
            return Err(unsupported(f, BlendWhy::NotExact));
        }
        let along = offsets_by(body, &[(f, d)], cx.stop, |_, along| Ok(along))
            .map_err(OffsetError::Faces)?
            .first()
            .map_or(d, |m| m.2);
        let r1 = round_radius(blend, along.mm()).unwrap_or(0.0);
        return Ok((r1 > 0.0).then(|| Length::from_mm(r1)));
    }
    let aim = body.resolution().xsect().mm();
    let mut budget = cx.budget();
    let made = match offset_surfaces(body, &[(f, d)], aim, &mut budget, cx.stop) {
        Ok(made) => made,
        Err(OffsetFacesError::Face {
            cause: OffsetSurfaceError::Collapses { .. },
            ..
        }) => return Ok(None),
        Err(e) => return Err(OffsetError::Faces(e)),
    };
    let r = match made.first().map(|m| &m.offset.surface) {
        Some(Surface::Cylinder(c)) => c.radius(),
        Some(Surface::Torus(t)) => t.minor(),
        _ => return Err(unsupported(f, BlendWhy::NotExact)),
    };
    Ok(Some(r))
}

/// The offset of `asks` with the blends they touch carried (module docs), or `None` where
/// they touch none.
pub(crate) fn with_blends(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let mut carried = found(body, asks, Moves::Offset, cx)?;
    if carried.is_empty() {
        return Ok(None);
    }
    // The rounds moved in place are asked with their supports, not taken off.
    let mut rounds: Vec<(FaceId, Length)> = Vec::new();
    carried.retain(|c| match c.route {
        Route::Moved(d) => {
            rounds.push((c.face, d));
            false
        }
        _ => true,
    });
    let gone: Vec<FaceId> = carried.iter().map(|c| c.face).collect();
    let mut rest: Vec<(FaceId, Length)> = asks
        .iter()
        .copied()
        .filter(|(f, _)| !gone.contains(f))
        .collect();
    for &(f, d) in &rounds {
        if asks.iter().all(|&(a, _)| a != f) {
            rest.push((f, d));
        }
    }
    let rounds: Vec<FaceId> = rounds.into_iter().map(|(f, _)| f).collect();
    if carried.is_empty() {
        return extend_resolved(body, &rest, &rounds, cx).map(Some);
    }
    follow(body, &carried, cx, |removed, cx| {
        if rest.is_empty() {
            return Ok(None);
        }
        let off = extend_resolved(removed, &rest, &rounds, cx)?;
        Ok(Some((off.body, off.changes, off.report.work)))
    })
    .map(Some)
}

/// `body` with the faces `faces` turned by `turn` (a draft onto new surfaces), the blends on
/// them following as they follow an offset (module docs, [`Moves::Turned`]): taken off, the
/// faces turned, each blend made again on its supports' new edge at its recorded size and
/// section. `None` where the faces carry no blend, so the turn runs alone.
pub(crate) fn turned_with_blends<K>(
    body: &Brep,
    faces: &[FaceId],
    cx: &mut Cx<'_>,
    turn: impl FnOnce(&Brep, &mut Cx<'_>) -> Result<Done<K>, OffsetError>,
) -> Result<Option<Done<K>>, OffsetError> {
    let asks: Vec<(FaceId, Length)> = faces.iter().map(|&f| (f, Length::ZERO)).collect();
    let carried = found(body, &asks, Moves::Turned, cx)?;
    if carried.is_empty() {
        return Ok(None);
    }
    follow(body, &carried, cx, |removed, cx| {
        let t = turn(removed, cx)?;
        Ok(Some((t.body, t.changes, t.report.work)))
    })
    .map(Some)
}

/// The blends `carried` taken off `body`, the rest moved by `step` (`None`: nothing else
/// moves) and the blends made again on their supports' new edges; gated.
fn follow<K>(
    body: &Brep,
    carried: &[Carried],
    cx: &mut Cx<'_>,
    step: impl FnOnce(&Brep, &mut Cx<'_>) -> Result<Option<(Brep, Changes, u64)>, OffsetError>,
) -> Result<Done<K>, OffsetError> {
    let gone: Vec<FaceId> = carried.iter().map(|c| c.face).collect();
    let removed = scx_local::delete_faces(body, &gone, cx).map_err(OffsetError::Local)?;
    let mut work = removed.report.work;
    let (moved, changes) = match step(&removed.body, cx)? {
        None => (removed.body, removed.changes),
        Some((b, c, w)) => {
            work = work.saturating_add(w);
            let changes = removed.changes.then(c, &b, |o| o);
            (b, changes)
        }
    };
    let mut blend_asks: Vec<BlendAsk> = Vec::with_capacity(carried.len());
    let mut asks_linked: Vec<bool> = Vec::with_capacity(carried.len());
    for (i, c) in carried.iter().enumerate() {
        let no_edge = || unsupported(c.face, BlendWhy::NoEdge);
        // Blends between the same two faces left their edges there together: alike, one blend
        // goes on all of them; else each goes on its own piece.
        let mut beside = carried.iter().enumerate().filter(|(_, o)| {
            o.supports == c.supports || o.supports == [c.supports[1], c.supports[0]]
        });
        let alike = beside
            .clone()
            .all(|(_, o)| o.size == c.size && o.section == c.section && o.route == c.route);
        // One piece of a cut round in a chain puts every edge of its ask in the chain.
        let linked = c.linked || (alike && beside.clone().any(|(_, o)| o.linked));
        if alike && beside.next().is_some_and(|(first, _)| first != i) {
            continue;
        }
        let size = match c.route {
            Route::Reblend => c.size.clone(),
            Route::Exact(Some(r)) => AskSize::Radius(r),
            // The round collapses and the edge stays sharp; `with_blends` keeps a round that
            // moves in place out.
            Route::Exact(None) | Route::Moved(_) => continue,
        };
        let mut edges = made_between(body, &moved, &changes, c.supports);
        if !alike {
            let rivals: Vec<FaceId> = carried
                .iter()
                .filter(|o| o.supports.iter().all(|s| c.supports.contains(s)))
                .map(|o| o.face)
                .collect();
            edges = own_piece(body, &moved, (c, &rivals), &gone, &edges).ok_or_else(no_edge)?;
        }
        // A law runs along one edge.
        if edges.is_empty() || (edges.len() > 1 && matches!(size, AskSize::Law(_))) {
            return Err(no_edge());
        }
        // The rounds of a chain are one ask, so that they are mitred where they meet.
        let chained = blend_asks
            .iter_mut()
            .zip(&asks_linked)
            .find(|(a, l)| linked && **l && a.size == size && a.section == c.section);
        if let Some((ask, _)) = chained {
            ask.edges.extend(edges);
            continue;
        }
        asks_linked.push(linked);
        blend_asks.push(BlendAsk {
            edges,
            size,
            section: c.section,
        });
    }
    if blend_asks.is_empty() {
        gate(&moved, cx)?;
        return Ok(Done::new(moved, changes, Report::empty(work)));
    }
    let made = scx_blend::blend(&moved, &blend_asks, cx).map_err(OffsetError::Reblend)?;
    let done = made.done;
    gate(&done.body, cx)?;
    let work = work.saturating_add(done.report.work);
    let changes = changes.then(done.changes, &done.body, |o| o);
    Ok(Done::new(done.body, changes, Report::empty(work)))
}

/// The edges of `moved` between the two faces that taking the blends off `body` made: several
/// where a cut or a carried seam leaves the meeting in pieces (#23106 marks each sharp). An edge
/// the faces already met in, or one that came from such an edge, had no blend and is left out.
fn made_between(body: &Brep, moved: &Brep, changes: &Changes, [a, b]: [FaceId; 2]) -> Vec<EdgeId> {
    let was = |e: EdgeId| {
        body.edge(e)
            .is_some_and(|e| e.fins().any(|n| n.face == a) && e.fins().any(|n| n.face == b))
    };
    // A support is itself in `moved`, or the faces made from it where the move built it
    // anew (a contracting draft's sweep, whose inner wall is the drafted face by lineage).
    let now = |f: FaceId| -> Vec<FaceId> {
        if moved.face(f).is_some() {
            return vec![f];
        }
        moved
            .faces()
            .map(scx_brep::Face::id)
            .filter(|&g| {
                changes
                    .faces
                    .origins(g)
                    .is_some_and(|o| o.iter().any(|o| matches!(o, Origin::Face(x) if *x == f)))
            })
            .collect()
    };
    let (a_now, b_now) = (now(a), now(b));
    let mut found = Vec::new();
    for u in a_now
        .iter()
        .filter_map(|&f| moved.face(f))
        .flat_map(scx_brep::Face::uses)
    {
        let e = u.edge();
        let old = was(e.id())
            || changes
                .edges
                .origins(e.id())
                .is_some_and(|o| o.iter().any(|o| matches!(o, Origin::Edge(x) if was(*x))));
        if !old && e.fins().any(|n| b_now.contains(&n.face)) && !found.contains(&e.id()) {
            found.push(e.id());
        }
    }
    found
}

/// Of `edges`, the pieces of a parted edge of `moved` that the rounds `rivals` of `body` left,
/// the one that the round `c` left: the piece ending on the faces that cap `c`, which the heal
/// and the move keep. `None` unless that pairs every round with one piece and every piece with
/// one round.
fn own_piece(
    body: &Brep,
    moved: &Brep,
    (c, rivals): (&Carried, &[FaceId]),
    gone: &[FaceId],
    edges: &[EdgeId],
) -> Option<Vec<EdgeId>> {
    // Edges end to end (a seam of a support parts them) are one piece.
    let mut pieces: Vec<(Vec<EdgeId>, BTreeSet<VertexId>)> = Vec::new();
    for &e in edges {
        let mut piece = (vec![e], BTreeSet::from(moved.edge(e)?.ends()));
        pieces.retain(|(of, ends)| {
            let apart = ends.is_disjoint(&piece.1);
            if !apart {
                piece.0.extend(of);
                piece.1.extend(ends);
            }
            apart
        });
        pieces.push(piece);
    }
    if pieces.len() != rivals.len() {
        return None;
    }
    let ends: Vec<BTreeSet<FaceId>> = pieces
        .iter()
        .map(|(_, ends)| {
            ends.iter()
                .filter_map(|&v| moved.vertex(v))
                .flat_map(|v| v.edges().flat_map(|e| e.fins().map(|f| f.face)))
                .collect()
        })
        .collect();
    let left = |round: FaceId| -> Option<usize> {
        let caps: BTreeSet<FaceId> = body
            .face(round)?
            .uses()
            .flat_map(|u| u.edge().fins().map(|f| f.face))
            .filter(|f| !c.supports.contains(f) && !gone.contains(f))
            .collect();
        let mut on = (0..ends.len()).filter(|&i| {
            !caps.is_empty() && ends.get(i).is_some_and(|faces| caps.is_subset(faces))
        });
        on.next().filter(|_| on.next().is_none())
    };
    let mine = left(c.face)?;
    let paired = rivals
        .iter()
        .all(|&r| left(r).is_some_and(|i| (i == mine) == (r == c.face)));
    paired.then(|| pieces.swap_remove(mine).0)
}
