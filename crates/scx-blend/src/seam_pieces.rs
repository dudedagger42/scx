// Written for solidcorex. Apache-2.0.
//! A blend's chain taken off the seam of a closed face where the chain splits the seam
//! (pin #24554, `blend/seam_pieces.rs`): a hole whose opening crosses a cylinder's seam
//! leaves the seam in pieces, the opening's edges between them, and where a piece of the
//! chain there is no longer than the blend reaches, or the chain is one closed edge that
//! the seam only touches, the blend's solvers either side of the seam vertex cannot meet
//! (a fold, or a loop on the face).
//!
//! The face's seam is turned into the middle of the widest gap its loops leave
//! ([`seam_room`] with [`Region::Loops`]) by [`turn_seam`], which carries the split seam
//! whole and joins the chain's edges at the old seam's vertices where they run on. The
//! asks are mapped onto the joined edges and blended on the turned body. The seam is not
//! put back, as in the pin: put back, it would split the blend's rail at the old seam's
//! line, as close to the corner as the piece was.
//!
//! **Which faces.** A face of an asked edge, on a surface with a seam, whose seam is in
//! two or more pieces of one curve, where an asked edge ends at a piece's end other than
//! the seam's two ends, and an asked edge there is closed or no longer than its ask's
//! largest size (proved: an upper bound on its length from its derivative's enclosure). Edges
//! joined are in one ask; a join that would run an asked edge on into one not asked, or
//! join two asks, leaves the body as it was and the blend runs as before.
//!
//! Asks on faces with no split seam cost one look at each asked edge's faces' surfaces.
//!
//! **A seam that ends where an asked edge ends** (row `PF915`, [`off_crowded_ends`]). The
//! vertex then has one edge more than the solid needs there, and the blend's end may be
//! refused as crowded or as running out. The turn is tried only after such a refusal, and only
//! for the vertex it names: the seams that end there, and at the other such ends of the asks,
//! are turned clear of their faces' features ([`Region::Features`]) and the asks are blended
//! once more. The seam stays turned here too. The pin builds a corner with the seam in it.
//!
//! **A seam that ends near a chain's end** (row `PF39`, [`off_near_ends`]): a closed face
//! round an end of the chain whose own seam ends within the ask's reach of it, not at an
//! asked edge's end (a notch cut down from a sphere's flat rim at its seam). The pin's band
//! runs across that seam, its section's parameter wrapped across it (#23810); scx turns the
//! seam into the widest gap of its face's features first, decided before the blend, and a
//! seam ending on the notch's wall moves off it onto the rim's arc.

use std::collections::BTreeMap;

use scx_brep::op::Cx;
use scx_brep::seam::{
    Hull, Region, SeamRoom, Turned, seam_frame, seam_room, seam_room_beside, turn_back, turn_seam,
};
use scx_brep::{Brep, Changes, Draft, Edge, EdgeId, EdgeJoin, EdgeShape, FaceId, VertexId};
use scx_num::fmath;
use scx_num::units::Length;
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::corner::BlendOptions;
use crate::plan::BlendAsk;

/// The body with the seams taken off the chains, its changes, and the asks on it.
pub(crate) struct Off {
    /// The turned body.
    pub body: Brep,
    /// What the turns changed.
    pub changes: Changes,
    /// The asks with each joined edge's survivor in place of its pieces.
    pub asks: Vec<BlendAsk>,
}

/// The parameter steps a piece's length is bounded over.
const PIECES: u32 = 16;

/// The relative margin on the length bound for the rounding of its sum.
const MARGIN: f64 = 1e-12;

/// [`Off`] for `asks` on `body`; `None` where no face's split seam meets a short piece of
/// the chain (module docs), no turn joined anything the asks can use, or the turned draft
/// does not finish: the blend then runs on the body as given.
pub(crate) fn off_split_seams(body: &Brep, asks: &[BlendAsk], cx: &mut Cx<'_>) -> Option<Off> {
    let faces = split_seam_faces(body, asks);
    if faces.is_empty() {
        return None;
    }
    let mut draft = body.edit();
    let mut turned = false;
    let mut joins: Vec<EdgeJoin> = Vec::new();
    for f in faces {
        let Ok(room) = seam_room(body, f, &Region::Loops) else {
            continue;
        };
        let Ok(t) = turn_seam(&mut draft, f, &room, cx.doc) else {
            continue;
        };
        turned |= t.carried_whole();
        joins.extend(t.joins());
    }
    if !turned {
        return None;
    }
    mapped(draft, &joins, asks, cx)
}

/// `draft` finished, and `asks` on it with the edges `joins` joined; `None` where a join
/// would change what is asked (module docs) or the draft does not finish.
fn mapped(draft: Draft, joins: &[EdgeJoin], asks: &[BlendAsk], cx: &Cx<'_>) -> Option<Off> {
    let back: BTreeMap<EdgeId, EdgeId> = joins.iter().map(|j| (j.absorbed, j.survivor)).collect();
    let survivor = |mut e: EdgeId| {
        while let Some(&s) = back.get(&e) {
            e = s;
        }
        e
    };
    // Which ask each edge is in, after the joins: one ask an edge, and no asked edge run on
    // into one not asked.
    let mut owner: BTreeMap<EdgeId, usize> = BTreeMap::new();
    for (i, a) in asks.iter().enumerate() {
        for &e in &a.edges {
            if *owner.entry(survivor(e)).or_insert(i) != i {
                return None;
            }
        }
    }
    let asked = |e: EdgeId| asks.iter().any(|a| a.edges.contains(&e));
    if back.iter().any(|(&gone, &kept)| asked(gone) != asked(kept)) {
        return None;
    }
    let out: Vec<BlendAsk> = asks
        .iter()
        .map(|a| {
            let mut edges: Vec<EdgeId> = Vec::with_capacity(a.edges.len());
            for &e in &a.edges {
                let s = survivor(e);
                if !edges.contains(&s) {
                    edges.push(s);
                }
            }
            BlendAsk {
                edges,
                size: a.size.clone(),
                section: a.section,
            }
        })
        .collect();
    let (body, changes) = draft.finish(cx.doc).ok()?;
    Some(Off {
        body,
        changes,
        asks: out,
    })
}

/// [`Off`] for `asks` on `body`, refused at its end `vertex`: the own seam of each closed
/// face that ends there, and at every other crowded vertex where an asked edge ends, turned
/// clear of its face's features. `None` where no seam ends at `vertex` or it has nowhere to go:
///
/// - no gap that clears both the features of its face and the blend's own band, or an end the
///   turn cannot carry (its new place is another vertex's too), as [`seam_room_beside`] and
///   [`turn_seam`] refuse them. The band is what is within an ask's largest size, in angle
///   about the face's axis, of an asked edge that bounds the face, or of the end of one that
///   only ends on its boundary. A closed edge is left out, since the seam crosses it wherever
///   it is;
/// - a join that would change what is asked, or take an edge a setback of `opts` names.
pub(crate) fn off_crowded_ends(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    vertex: VertexId,
    cx: &Cx<'_>,
) -> Option<Off> {
    let mut seams = own_seams(body, vertex);
    if seams.is_empty() {
        return None;
    }
    let ends = asks
        .iter()
        .flat_map(|a| &a.edges)
        .filter_map(|&e| body.edge(e));
    for v in ends.flat_map(Edge::ends) {
        // an end that has no seam has three edges
        if v != vertex && body.vertex(v).is_some_and(|v| v.edges().count() > 3) {
            for f in own_seams(body, v) {
                if !seams.contains(&f) {
                    seams.push(f);
                }
            }
        }
    }
    let mut draft = body.edit();
    let mut joins: Vec<EdgeJoin> = Vec::new();
    let mut turned: Vec<FaceId> = Vec::new();
    for f in seams {
        let Some(band) = band(body, f, asks) else {
            continue;
        };
        let Ok(room @ SeamRoom::Turn { .. }) = seam_room_beside(body, f, &band) else {
            continue;
        };
        // a refused turn leaves the draft as it was
        if let Ok(t) = turn_seam(&mut draft, f, &room, cx.doc) {
            turned.push(f);
            joins.extend(t.joins());
        }
    }
    if !own_seams(body, vertex).iter().any(|f| turned.contains(f))
        || joins
            .iter()
            .any(|j| opts.setbacks.iter().any(|s| s.edge == j.absorbed))
    {
        return None;
    }
    mapped(draft, &joins, asks, cx)
}

/// [`Off`] for `asks` on `body` where a closed face at the chain has its own seam end
/// near an end of the chain, before the blend (row `PF39`, the pin's #23810 case: a notch
/// cut down from a sphere's flat rim at its seam). A seam ends near an end where its
/// vertex, not itself an end of an asked edge, is within the ask's reach (the zone and its
/// largest size) of an asked edge's end, on a face round that end (the edge's own, or an
/// end face, as the notch's wall whose own seam stands beside the end): the blend's band would cross the seam
/// there, past the chain's end, where the pin wraps its section's parameter across the seam
/// and scx's trim of the edge beside the end meets the seam's vertex instead of the rail.
///
/// Each such seam is turned into the widest gap its face's features leave
/// ([`Region::Features`]): a seam ending on a notch's wall moves off it onto the rim's arc
/// there, splitting the arc, so the chain's ends keep only the notch's edges and the seam
/// meets the chain where a rim's seam always does. An asked arc's ask takes both its
/// pieces. The seam stays turned, as [`off_crowded_ends`] leaves it. `None` where no seam
/// ends so, none has room to go, a join would change what is asked or take an edge a
/// setback of `opts` names, or the draft does not finish: the blend then runs on the body as
/// given.
pub(crate) fn off_near_ends(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &Cx<'_>,
) -> Option<Off> {
    let zone = body.resolution().zone().mm();
    let ends: Vec<VertexId> = asks
        .iter()
        .flat_map(|a| &a.edges)
        .filter_map(|&e| body.edge(e))
        .flat_map(Edge::ends)
        .collect();
    let mut seams: Vec<FaceId> = Vec::new();
    for a in asks {
        let reach = zone + a.size.scale().mm();
        for edge in a.edges.iter().filter_map(|&e| body.edge(e)) {
            for v in edge.ends().iter().filter_map(|&v| body.vertex(v)) {
                let p = v.point();
                // the faces round the end: the edge's own and its end faces
                for f in v.edges().flat_map(|x| x.fins().map(|fin| fin.face)) {
                    if seams.contains(&f) {
                        continue;
                    }
                    let near = seam_ends(body, f).into_iter().any(|w| {
                        !ends.contains(&w)
                            && body
                                .vertex(w)
                                .is_some_and(|w| (w.point() - p).length() <= reach)
                    });
                    if near {
                        seams.push(f);
                    }
                }
            }
        }
    }
    if seams.is_empty() {
        return None;
    }
    let mut draft = body.edit();
    let mut joins: Vec<EdgeJoin> = Vec::new();
    let mut asks = asks.to_vec();
    let mut turned = false;
    for f in seams {
        let Ok(room @ SeamRoom::Turn { .. }) = seam_room(body, f, &Region::Features) else {
            continue;
        };
        // a refused turn leaves the draft as it was
        let Ok(t) = turn_seam(&mut draft, f, &room, cx.doc) else {
            continue;
        };
        turned = true;
        joins.extend(t.joins());
        if let Some([arc, piece]) = t.split_arc() {
            for a in &mut asks {
                if let Some(i) = a.edges.iter().position(|&e| e == arc) {
                    a.edges.insert(i + 1, piece);
                }
            }
        }
    }
    if !turned
        || joins
            .iter()
            .any(|j| opts.setbacks.iter().any(|s| s.edge == j.absorbed))
    {
        return None;
    }
    mapped(draft, &joins, &asks, cx)
}

/// [`Off`] for `asks` on `body` where a closed face's own seam ends between two pieces of
/// the chain, one of them no longer than its ask reaches (the pin's
/// `seam_pieces::chain_off_short_seam_pieces`, SolidCraft #19691: a notch cut 0.0001 mm past
/// the seam of an extruded spline outline leaves a 0.0001 mm piece of the rim between the
/// seam and the notch, and the corner at the piece's other end cannot be built). The pieces
/// are taken as the pin's `pieces` takes them: an asked edge ending at a vertex of three
/// edges, the face's own seam and the next piece, the two pieces between the same two
/// faces (one rim, which only the seam splits) and asked at one size and section, and one
/// of them proved no longer than the ask's largest size.
///
/// Each such face's seam is turned into the widest gap its face's features leave
/// ([`Region::Features`]), its end sliding along the two pieces, which keep their ids:
/// neither is short after. The pin moves the seam into the widest gap the chain leaves on
/// the face instead (for #19691 the notch, the seam then ending on the notch's floor and
/// the two pieces joined), which a closed B-spline's turn does not carry (its seam ends on
/// the rims it ended on); the point set and the blend are the same. The seam stays turned,
/// as the pin leaves it. `None` where no piece is short, no seam has room to go, a join
/// would change what is asked or take an edge a setback of `opts` names, or the draft does
/// not finish: the blend then runs on the body as given.
pub(crate) fn off_short_pieces(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &Cx<'_>,
) -> Option<Off> {
    let faces = short_piece_faces(body, asks);
    if faces.is_empty() {
        return None;
    }
    let mut draft = body.edit();
    let mut joins: Vec<EdgeJoin> = Vec::new();
    let mut asks = asks.to_vec();
    let mut turned = false;
    for f in faces {
        let Ok(room @ SeamRoom::Turn { .. }) = seam_room(body, f, &Region::Features) else {
            continue;
        };
        // a refused turn leaves the draft as it was
        let Ok(t) = turn_seam(&mut draft, f, &room, cx.doc) else {
            continue;
        };
        turned = true;
        joins.extend(t.joins());
        if let Some([arc, piece]) = t.split_arc() {
            for a in &mut asks {
                if let Some(i) = a.edges.iter().position(|&e| e == arc) {
                    a.edges.insert(i + 1, piece);
                }
            }
        }
    }
    if !turned
        || joins
            .iter()
            .any(|j| opts.setbacks.iter().any(|s| s.edge == j.absorbed))
    {
        return None;
    }
    mapped(draft, &joins, &asks, cx)
}

/// The faces whose own seam cuts off a short piece of the chain ([`off_short_pieces`]), in
/// order.
fn short_piece_faces(body: &Brep, asks: &[BlendAsk]) -> Vec<FaceId> {
    let mut faces: Vec<FaceId> = Vec::new();
    let faces_of = |e: &Edge| {
        let mut on: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        on.sort_unstable();
        on
    };
    for a in asks {
        let reach = a.size.scale().mm();
        for edge in a.edges.iter().filter_map(|&e| body.edge(e)) {
            for v in edge.ends().iter().filter_map(|&v| body.vertex(v)) {
                let at: Vec<Edge> = v.edges().collect();
                if at.len() != 3 {
                    continue;
                }
                let own = |x: &Edge| {
                    let mut fins = x.fins();
                    match (fins.next(), fins.next()) {
                        (Some(p), Some(q)) if p.face == q.face => Some(p.face),
                        _ => None,
                    }
                };
                let Some(f) = at.iter().find_map(own) else {
                    continue;
                };
                let Some(next) = at.iter().find(|x| x.id() != edge.id() && own(x).is_none()) else {
                    continue;
                };
                // the next piece asked at the same size and section: joined, they are one edge
                let alike = asks.iter().any(|b| {
                    b.edges.contains(&next.id()) && b.size == a.size && b.section == a.section
                });
                let one_rim = faces_of(&edge) == faces_of(next) && faces_of(&edge).contains(&f);
                if alike
                    && one_rim
                    && !faces.contains(&f)
                    && (no_longer_than(edge.shape(), reach) || no_longer_than(next.shape(), reach))
                {
                    faces.push(f);
                }
            }
        }
    }
    faces
}

/// The ends of `face`'s own seam edges (each with the face on both its sides), in order.
fn seam_ends(body: &Brep, face: FaceId) -> Vec<VertexId> {
    let Some(f) = body.face(face) else {
        return Vec::new();
    };
    let mut out: Vec<VertexId> = Vec::new();
    for u in f.record().loops.iter().flat_map(|l| &l.uses) {
        let Some(x) = body.edge(u.edge) else { continue };
        if !x.fins().all(|fin| fin.face == face) {
            continue;
        }
        for v in x.ends() {
            if !out.contains(&v) {
                out.push(v);
            }
        }
    }
    out
}

/// The turns a single open round takes before it is blended (pin #24782,
/// `chain_seams::seam_turns_for_open_round`): an End can carry the round's contact past the
/// boundary that meets its end, so each cylinder beside the round whose seam meets neither
/// the round's edge nor its ends has its seam turned into the widest gap the round's edge
/// leaves on it ([`Region::Band`] of that edge), unless the seam already lies in that gap's
/// middle ([`SeamRoom::Clear`]). The asks are those given: the turn joins nothing on the
/// chain. `None` for anything but one ask of one open edge, a circle section of a constant
/// radius and no setback, where no face is turned, or where the draft does not finish.
pub(crate) fn off_open_round(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &Cx<'_>,
) -> Option<(Off, Vec<Turned>)> {
    let [ask] = asks else { return None };
    let [e] = ask.edges[..] else { return None };
    if ask.section != Section::Circle
        || !matches!(ask.size, crate::Size::Radius(_))
        || !opts.setbacks.is_empty()
    {
        return None;
    }
    let edge = body.edge(e)?;
    let ends = edge.ends();
    if ends[0] == ends[1] {
        return None;
    }
    let mut faces: Vec<FaceId> = Vec::new();
    for fin in edge.fins() {
        if !faces.contains(&fin.face) {
            faces.push(fin.face);
        }
    }
    let mut draft: Option<Draft> = None;
    let mut turned: Vec<Turned> = Vec::new();
    for f in faces {
        let face = body.face(f)?;
        if !matches!(face.surface(), Surface::Cylinder(_)) {
            continue;
        }
        let (mut seamed, mut seam_meets) = (false, false);
        for u in face.record().loops.iter().flat_map(|l| &l.uses) {
            let Some(x) = body.edge(u.edge) else { continue };
            if !x.fins().all(|fin| fin.face == f) {
                continue;
            }
            seamed = true;
            seam_meets |= u.edge == e || x.ends().iter().any(|v| ends.contains(v));
        }
        if !seamed || seam_meets {
            continue;
        }
        let band = Region::Band {
            edges: vec![e],
            margin: Length::ZERO,
        };
        let Ok(room @ SeamRoom::Turn { .. }) = seam_room(body, f, &band) else {
            continue;
        };
        let d = draft.get_or_insert_with(|| body.edit());
        // a refused turn leaves the draft as it was
        if let Ok(t) = turn_seam(d, f, &room, cx.doc) {
            turned.push(t);
        }
    }
    if turned.is_empty() {
        return None;
    }
    let (body, changes) = draft?.finish(cx.doc).ok()?;
    Some((
        Off {
            body,
            changes,
            asks: asks.to_vec(),
        },
        turned,
    ))
}

/// The seams `turned` ([`off_open_round`]) put back on the blended `body`, as the pin's
/// `chain_seams::seams_back` puts them back: each where [`turn_back`] finds it as the turn
/// left it (the blend moved none of its edges or vertices, and the input seam crosses no edge
/// of the face now), or, on a cylinder, across the holes its input ruling crosses now (the
/// cut's window, the round's rail on it), cut there as the pin's `turn_seam` back cuts it. A
/// seam whose rim the round's End took a piece of stays turned, as #24554's does: the pin
/// carries it back across the round's rail, which scx's turn does not.
/// `None` where none is put back, or the draft does not finish.
pub(crate) fn seams_back(body: &Brep, turned: &[Turned], cx: &Cx<'_>) -> Option<(Brep, Changes)> {
    let mut draft = body.edit();
    let back = turn_back(&mut draft, turned, cx.doc).ok()?;
    if back.back.is_empty() {
        return None;
    }
    draft.finish(cx.doc).ok()
}

/// The faces whose own seam (an edge with the face on both its sides) ends at `v`, in order.
fn own_seams(body: &Brep, v: VertexId) -> Vec<FaceId> {
    let mut out: Vec<FaceId> = Vec::new();
    for e in body.vertex(v).into_iter().flat_map(scx_brep::Vertex::edges) {
        let mut fins = e.fins();
        if let (Some(a), Some(b)) = (fins.next(), fins.next())
            && a.face == b.face
            && !out.contains(&a.face)
        {
            out.push(a.face);
        }
    }
    out
}

/// The hull on `face`'s [`seam_frame`] of the band of `asks` ([`off_crowded_ends`]).
fn band(body: &Brep, face: FaceId, asks: &[BlendAsk]) -> Option<Hull> {
    let f = body.face(face)?;
    let frame = seam_frame(f.surface(), face).ok()?;
    let uses = || f.record().loops.iter().flat_map(|l| &l.uses);
    let corners: Vec<VertexId> = uses()
        .filter_map(|u| body.edge(u.edge))
        .flat_map(Edge::ends)
        .collect();
    let zone = body.resolution().zone().mm();
    let mut hull = Hull::new();
    for a in asks {
        let reach = zone + a.size.scale().mm();
        for e in a.edges.iter().filter_map(|&e| body.edge(e)) {
            let ends = e.ends();
            if uses().any(|u| u.edge == e.id()) {
                if ends[0] != ends[1]
                    && let EdgeShape::Curve { curve, interval } = e.shape()
                {
                    hull.add_curve(&frame, curve, *interval, reach);
                }
                continue;
            }
            for v in ends.iter().filter(|v| corners.contains(v)) {
                hull.add_points(&frame, &[body.vertex(*v)?.point()], reach);
            }
        }
    }
    Some(hull)
}

/// The faces whose split seam meets a short piece of the chain (module docs), in order.
fn split_seam_faces(body: &Brep, asks: &[BlendAsk]) -> Vec<FaceId> {
    let mut faces: Vec<FaceId> = Vec::new();
    for a in asks {
        let reach = a.size.scale().mm();
        for &e in &a.edges {
            let Some(edge) = body.edge(e) else {
                continue;
            };
            for fin in edge.fins() {
                if faces.contains(&fin.face) {
                    continue;
                }
                let Some(face) = body.face(fin.face) else {
                    continue;
                };
                if !matches!(
                    face.surface(),
                    Surface::Cylinder(_)
                        | Surface::Cone(_)
                        | Surface::Sphere(_)
                        | Surface::Torus(_)
                ) {
                    continue;
                }
                let inner = inner_seam_vertices(body, fin.face);
                let short = edge.ends().iter().any(|v| {
                    inner.contains(v)
                        && asks.iter().flat_map(|b| &b.edges).any(|&n| {
                            body.edge(n).is_some_and(|g| {
                                g.ends().contains(v)
                                    && (g.ends()[0] == g.ends()[1] || {
                                        no_longer_than(g.shape(), reach)
                                    })
                            })
                        })
                });
                if short {
                    faces.push(fin.face);
                }
            }
        }
    }
    faces
}

/// The ends of `face`'s seam pieces other than the seam's own two ends, where its seam is
/// in two or more pieces of one curve; empty otherwise.
fn inner_seam_vertices(body: &Brep, face: FaceId) -> Vec<VertexId> {
    let Some(f) = body.face(face) else {
        return Vec::new();
    };
    let uses: Vec<EdgeId> = f
        .record()
        .loops
        .iter()
        .flat_map(|l| l.uses.iter().map(|u| u.edge))
        .collect();
    let mut pieces: Vec<(f64, f64, [VertexId; 2])> = Vec::new();
    let mut curve = None;
    let mut seen: Vec<EdgeId> = Vec::new();
    for &e in &uses {
        if seen.contains(&e) || uses.iter().filter(|&&x| x == e).count() != 2 {
            continue;
        }
        seen.push(e);
        let Some(g) = body.edge(e) else {
            return Vec::new();
        };
        let EdgeShape::Curve { curve: c, interval } = g.shape() else {
            continue;
        };
        if g.ends()[0] == g.ends()[1] {
            continue;
        }
        match curve {
            None => curve = Some(c),
            Some(k) if k == c => {}
            Some(_) => return Vec::new(),
        }
        pieces.push((interval.min(), interval.max(), g.ends()));
    }
    if pieces.len() < 2 {
        return Vec::new();
    }
    pieces.sort_by(|a, b| a.0.total_cmp(&b.0));
    let (Some(first), Some(last)) = (pieces.first(), pieces.last()) else {
        return Vec::new();
    };
    let ends = [first.2[0], last.2[1]];
    let mut inner: Vec<VertexId> = pieces
        .iter()
        .flat_map(|p| p.2)
        .filter(|v| !ends.contains(v))
        .collect();
    inner.sort_unstable();
    inner.dedup();
    inner
}

/// Whether the edge is proved no longer than `reach` (mm): over each of [`PIECES`] equal
/// parameter steps, the step times the largest speed the curve's derivative enclosure
/// allows there, summed with a margin for the rounding, is at most `reach`. A collapsed
/// edge has no length.
fn no_longer_than(shape: &EdgeShape, reach: f64) -> bool {
    let EdgeShape::Curve { curve, interval } = shape else {
        return true;
    };
    let (lo, hi) = (interval.min(), interval.max());
    let at = |k: u32| lo + (hi - lo) * f64::from(k) / f64::from(PIECES);
    let mut bound = 0.0;
    for k in 0..PIECES {
        let (a, b) = (at(k), at(k + 1));
        if b <= a {
            continue;
        }
        let d = curve.enclose_jet_over(a, b).d;
        let [v] = d;
        let speed = fmath::hypot(fmath::hypot(v.x.mag(), v.y.mag()), v.z.mag());
        bound += (b - a) * speed;
    }
    bound.is_finite() && bound * (1.0 + MARGIN) <= reach
}
