// Written for solidcorex. Apache-2.0.
//! A plane face whose loops cross once its walls have moved, rebuilt from the stretches of its
//! loops that bound it (the pin's `offset_executive::crossing_loops`,
//! `resolve_crossing_loops_of_face`; fork WR-345, solidcore#854).
//!
//! [`replace_faces`](crate::replace_faces) keeps the topology: each face on its new surface,
//! each edge where its faces' new surfaces meet. Its result is the pin's offset temporary
//! (the offset faces built one by one, each trimmed by its own loops) joined as one body, and
//! where an inner loop's wall moves past the outer loop's, the plane face between them has
//! loops that cross, as the pin's temporary face has. [`resolve_crossing_loops`] is the pin's
//! step on that face, in the pin's order: the faces are built, the crossings are classified,
//! the walls are cut, and the pieces are joined (the pin's merge; here the body is already
//! one, so the join is the edges the cut makes).
//!
//! 1. **Crossings.** A plane face whose loops of lines and circles are proved to cross
//!    (`scx_planar::Region::new`'s [`PlanarError::Crossing`] between two loops) has every
//!    meet of its loops' carriers found in closed form, a line or a circle against a line or
//!    a circle in the plane's frame, and kept where it lies inside both edges (the pin's
//!    `crossings_of`). Each edge is cut there and the two loops share one vertex.
//! 2. **Stretches.** Each use, cut so, is a stretch (`LoopStretch`). Seen from the face's
//!    front its loops wind: each loop alone `+1` inside when counter-clockwise (an outer
//!    loop), `-1` when clockwise (a hole). The winding just left of a stretch is the other
//!    loops' winding at its middle plus 1 for a counter-clockwise loop of its own. Where it is
//!    1 the stretch bounds the face (`classify_loops`); where it is 0, the region on its right
//!    winds `-1`: a lens, round which the loops wind the other way. Any other winding is not
//!    built.
//! 3. **Lenses.** Each lens is a loop of two stretches, one of each loop. The walls across
//!    them (the face across each edge) leave the face on the side of its outward normal or
//!    the other (the pin's `walls_part_at_crossings`), read from each wall's normal and its
//!    use's direction at the stretch's middle:
//!    - **opposite sides** (solidcraft#18374: a boss whose foot the drafted side now runs
//!      inside): the walls meet only at the crossings, and the lens is the underside of what
//!      the inner loop's wall stands on, past the outer loop's wall. It is kept, reversed:
//!      a face on the same plane facing the other way, bounded by the lens's stretches
//!      (`split_walls_at_crossings`; the pin keeps it as the cut-out region turned over);
//!    - **one side** (solidcraft#18301: a hole's wall carried up with a moved top, out
//!      through the side that narrows as it goes up): the two walls pass through each other
//!      between the two crossings. Each wall is cut along the curve where their surfaces meet,
//!      between the crossings, and its piece over the lens goes (`cut_passing_walls`,
//!      `cut_wall`). The curve is the replacement's own section of the two surfaces
//!      (`Work::section`: the closed form, or the general method's trace held to the
//!      approximation tolerance), the piece through both crossings on the walls' side.
//! 4. **Join.** The face keeps the stretches of winding 1 (one outer loop and its holes), the
//!    lens's stretches go with the walls' pieces, and the pcurves are written again.
//!
//! **Not built yet** (the face is left as it is, and the caller's check of the loops refuses
//! it as before): a loop that crosses itself (the pin's `classify_one_loop`), a face that comes
//! apart into several (the pin's one face per outer loop), loops that cross at a vertex or
//! touch (the pin's `walls_touch`, `loop_touches_at`), a lens of more than two stretches or
//! whose walls part on both sides, a lens whose walls pass through each other along more than
//! one face, a curve other than a line or a circle in the face, and the cavity's floor under an
//! opening (fork 1b016ca's `floor_is_cavity`, solidcore#3329's `extend_walls_across`).

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done, Report};
use scx_brep::{
    Brep, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, FaceRecord, LoopRecord, Origin,
    UseGeom, VertexId,
};
use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::invert::Inversion;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_planar::{Place, PlanarError, Region, Segment};
use scx_surface::{Plane, Surface};

use crate::draft::out_side;
use crate::error::{LocalDefect, LocalError};
use crate::loops::{plane_loops, plane_point, use_segment};
use crate::replace::{NewCurve, Work};

/// The result kind of [`resolve_crossing_loops`]: its report has nothing besides its work.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Resolved {}

/// `body` with each plane face of `faces` whose loops cross rebuilt from the stretches that
/// bound it (module docs), one face at a time; `None` when no such face is rebuilt. A face
/// whose crossing is of a kind not built is left as it is, for the caller's check of the
/// loops to refuse. The work is the sections traced.
///
/// # Errors
///
/// [`LocalError`]: the stop flag and the draft's defects. A meet the section does not
/// certify leaves its face as it was.
pub fn resolve_crossing_loops(
    body: &Brep,
    faces: &BTreeSet<FaceId>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Resolved>>, LocalError> {
    let mut made: Option<Done<Resolved>> = None;
    let mut seen: BTreeSet<FaceId> = BTreeSet::new();
    loop {
        let now = made.as_ref().map_or(body, |d| &d.body);
        let Some(f) = faces
            .iter()
            .copied()
            .find(|&f| !seen.contains(&f) && loops_cross(now, f))
        else {
            break;
        };
        seen.insert(f);
        let Some(next) = resolve_face(now, f, cx)? else {
            continue;
        };
        made = Some(match made {
            None => next,
            Some(was) => {
                let changes = was.changes.then(next.changes, &next.body, |o| o);
                let work = was.report.work.saturating_add(next.report.work);
                Done::new(next.body, changes, Report::empty(work))
            }
        });
    }
    Ok(made)
}

/// Whether plane face `f`'s loops are proved to cross one another (not one loop itself).
pub(crate) fn loops_cross(body: &Brep, f: FaceId) -> bool {
    let Some(face) = body.face(f) else {
        return false;
    };
    if face.loops().len() < 2 {
        return false;
    }
    let Some(mut loops) = plane_loops(face) else {
        return false;
    };
    let outer = loops.remove(0);
    matches!(
        Region::new(outer, loops, body.resolution()),
        Err(PlanarError::Crossing { a, b }) if a.in_loop != b.in_loop
    )
}

/// Where two edges of the face cross: the point, and each edge with its parameter there.
struct Crossing {
    at: Point3,
    cuts: [(EdgeId, f64); 2],
}

/// A use of the face once its edges are cut at the crossings.
#[derive(Clone)]
struct Stretch {
    /// The loop of the face it came from.
    from: usize,
    edge: EdgeId,
    sense: Sense,
    start: VertexId,
    end: VertexId,
}

/// How the walls of a lens leave the face.
enum Lens {
    /// On opposite sides: the lens is kept, turned over.
    Turned,
    /// On one side: the walls are cut along their meet. The two stretches, each with its
    /// wall, in the face's loop order (the first runs from `ends[0]` to `ends[1]`).
    Cut {
        walls: [FaceId; 2],
        stretches: [Vec<EdgeId>; 2],
        ends: [VertexId; 2],
        side: f64,
    },
}

/// One face's crossing loops rebuilt, or `None` for a kind not built (module docs).
#[allow(clippy::too_many_lines)]
fn resolve_face(
    body: &Brep,
    f: FaceId,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Resolved>>, LocalError> {
    let res = body.resolution();
    let zone = res.zone().mm();
    let face = body.face(f).ok_or_else(|| absent(f.into()))?;
    let Surface::Plane(plane) = face.surface() else {
        return Ok(None);
    };
    let fr = *plane.frame();
    let Some(out) = out_side(body, f)? else {
        return Ok(None);
    };
    let outward = fr.z().as_vec() * out;
    let Some(segs) = plane_loops(face) else {
        return Ok(None);
    };
    // Each loop alone, for its winding: `+1` inside a counter-clockwise loop, `-1` a clockwise.
    let mut alone: Vec<(Region, i32)> = Vec::with_capacity(segs.len());
    for l in &segs {
        let Ok(r) = Region::new(l.clone(), Vec::new(), res) else {
            return Ok(None);
        };
        let turn = if r.outer_reversed() { -1 } else { 1 };
        alone.push((r, turn));
    }
    let uses: Vec<Vec<EdgeId>> = face
        .loops()
        .map(|l| l.uses().map(|u| u.edge().id()).collect())
        .collect();
    let mut budget = cx.budget();
    let stop = cx.stop;

    // 1. Crossings.
    let mut found: Vec<Crossing> = Vec::new();
    for (i, li) in segs.iter().enumerate() {
        for (j, lj) in segs.iter().enumerate().skip(i + 1) {
            for (si, a) in li.iter().enumerate() {
                for (sj, b) in lj.iter().enumerate() {
                    let (Some(&ea), Some(&eb)) = (
                        uses.get(i).and_then(|u| u.get(si)),
                        uses.get(j).and_then(|u| u.get(sj)),
                    ) else {
                        return Ok(None);
                    };
                    let Some(meets) = carrier_meets(a, b, zone) else {
                        return Ok(None);
                    };
                    for p in meets {
                        let at = fr.origin() + fr.x().as_vec() * p.x + fr.y().as_vec() * p.y;
                        let on = |e: EdgeId, budget: &mut _| -> Result<On, LocalError> {
                            on_edge(body, e, at, zone, budget, stop)
                        };
                        match (on(ea, &mut budget)?, on(eb, &mut budget)?) {
                            (On::Inside(ta), On::Inside(tb)) => found.push(Crossing {
                                at,
                                cuts: [(ea, ta), (eb, tb)],
                            }),
                            (On::Off, _) | (_, On::Off) => {}
                            _ => return Ok(None),
                        }
                    }
                }
            }
        }
    }
    if found.len() < 2 {
        return Ok(None);
    }

    // The cuts, each edge's in rising order: the edge keeps its first piece and each cut
    // makes a new edge of the rest.
    let mut draft = body.edit();
    let mut per_edge: BTreeMap<EdgeId, Vec<(f64, usize, usize)>> = BTreeMap::new();
    for (k, c) in found.iter().enumerate() {
        for (side, &(e, t)) in c.cuts.iter().enumerate() {
            per_edge.entry(e).or_default().push((t, k, side));
        }
    }
    let mut at_crossing: Vec<[Option<VertexId>; 2]> = vec![[None; 2]; found.len()];
    for (&e, cuts) in &mut per_edge {
        cuts.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut rest = e;
        for &(t, k, side) in cuts.iter() {
            let Ok((v, next)) = draft.split_edge(rest, t) else {
                return Ok(None);
            };
            if let Some(slot) = at_crossing.get_mut(k).and_then(|s| s.get_mut(side)) {
                *slot = Some(v);
            }
            rest = next;
        }
    }
    // Each crossing one vertex of both loops.
    let mut crossing_vertices: Vec<VertexId> = Vec::with_capacity(found.len());
    for (c, vs) in found.iter().zip(&at_crossing) {
        let [Some(keep), Some(gone)] = *vs else {
            return Ok(None);
        };
        merge_into(&mut draft, gone, keep)?;
        let v = draft.vertex_mut(keep).ok_or_else(|| absent(keep.into()))?;
        v.point = c.at;
        crossing_vertices.push(keep);
    }

    // 2. Stretches, by the winding just left of each.
    let record = draft
        .face(f)
        .ok_or_else(|| absent(f.into()))?
        .record()
        .clone();
    let mut bounding: Vec<Stretch> = Vec::new();
    let mut lens: Vec<Stretch> = Vec::new();
    for (from, lp) in record.loops.iter().enumerate() {
        for u in &lp.uses {
            let g = draft
                .edge(u.edge)
                .ok_or_else(|| absent(u.edge.into()))?
                .geometry();
            let EdgeShape::Curve { curve, interval } = &g.shape else {
                return Ok(None);
            };
            let mid = plane_point(&fr, curve.point(interval.mid()));
            let mut wind = alone.get(from).map_or(0, |(_, turn)| i32::from(*turn > 0));
            for (j, (r, turn)) in alone.iter().enumerate() {
                if j == from {
                    continue;
                }
                // At a crossing with loop `j`, the side the use leaves it on (or comes into it
                // from) decides, as the pin's `side_left_at_crossing` reads it: a stretch a
                // hair from the other loop has no middle its region places (#18301's rim).
                let inside = match crossing_side(&draft, &fr, &record, &crossing_vertices, u, j)? {
                    Some(left) => left == (*turn > 0),
                    None => match r.classify(mid) {
                        Ok(Place::Inside) => true,
                        Ok(Place::Outside) => false,
                        _ => return Ok(None),
                    },
                };
                if inside {
                    wind += turn;
                }
            }
            let s = Stretch {
                from,
                edge: u.edge,
                sense: u.sense,
                start: g.start(u.sense),
                end: g.end(u.sense),
            };
            match wind {
                1 => bounding.push(s),
                0 => lens.push(s),
                _ => return Ok(None),
            }
        }
    }
    let (Some(kept), Some(lenses)) = (chained(&bounding), chained(&lens)) else {
        return Ok(None);
    };
    // The face's loops: one counter-clockwise loop and its holes.
    let mut outer: Option<Vec<Stretch>> = None;
    let mut holes: Vec<Vec<Stretch>> = Vec::new();
    let mut outer_segs: Vec<Segment> = Vec::new();
    let mut hole_segs: Vec<Vec<Segment>> = Vec::new();
    for lp in kept {
        let Some(s) = segments(&draft, &fr, &lp) else {
            return Ok(None);
        };
        let Ok(r) = Region::new(s.clone(), Vec::new(), res) else {
            return Ok(None);
        };
        if r.outer_reversed() {
            holes.push(lp);
            hole_segs.push(s);
        } else if outer.is_none() {
            outer = Some(lp);
            outer_segs = s;
        } else {
            return Ok(None);
        }
    }
    let Some(outer) = outer else {
        return Ok(None);
    };
    if Region::new(outer_segs, hole_segs, res).is_err() {
        return Ok(None);
    }

    // 3. Lenses, by how their walls leave the face.
    let mut kinds: Vec<(Vec<Stretch>, Lens)> = Vec::with_capacity(lenses.len());
    for lp in lenses {
        let Some(kind) = lens_kind(&draft, f, &lp, outward, &mut budget, stop)? else {
            return Ok(None);
        };
        kinds.push((lp, kind));
    }

    // 4. Join.
    let to_use = |s: &Stretch| EdgeUse::new(s.edge, s.sense, unwritten());
    let mut loops = vec![LoopRecord::new(outer.iter().map(to_use).collect())];
    loops.extend(
        holes
            .iter()
            .map(|h| LoopRecord::new(h.iter().map(to_use).collect())),
    );
    draft
        .edit_face(f, |rec| rec.loops = loops)
        .ok_or_else(|| absent(f.into()))?;
    let mut written: BTreeSet<FaceId> = BTreeSet::from([f]);
    let mut fitted: BTreeSet<FaceId> = BTreeSet::new();
    let mut calls = 0;
    for (lp, kind) in kinds {
        match kind {
            Lens::Turned => {
                let Some(turned) = Frame::new(fr.origin(), -fr.z().as_vec(), fr.x().as_vec())
                else {
                    return Ok(None);
                };
                let rec = FaceRecord::new(
                    Surface::Plane(Plane::new(turned)),
                    record.sides,
                    vec![LoopRecord::new(lp.iter().map(to_use).collect())],
                );
                let new = draft.add_face(rec)?;
                if draft.derive(new, Origin::Face(f)).is_err() {
                    return Ok(None);
                }
                written.insert(new);
            }
            Lens::Cut {
                walls,
                stretches,
                ends,
                side,
            } => {
                let mut work = Work {
                    body,
                    new: BTreeMap::new(),
                    res,
                    tol: res.xsect().mm(),
                    budget: &mut budget,
                    stop,
                    calls: 0,
                    carry: None,
                    given: BTreeMap::new(),
                    wide: BTreeMap::new(),
                    no_wide: false,
                    feet: crate::feet::Feet::default(),
                    sampled: None,
                    noded: Vec::new(),
                };
                let Some(&named) = stretches.first().and_then(|s| s.first()) else {
                    return Ok(None);
                };
                let Some(path) = meet(&mut work, &draft, walls, named, ends, side, outward)? else {
                    return Ok(None);
                };
                calls += work.calls;
                // Edges hanging into the lens from a vertex inside its stretches (a wall's
                // seam ending on the cut-off rim): the meet must cross each at a junction of
                // its pieces, where the edge is cut and its far part goes with the lens.
                let lens: BTreeSet<EdgeId> = lp.iter().map(|s| s.edge).collect();
                let inner: BTreeSet<VertexId> = lp
                    .iter()
                    .flat_map(|s| [s.start, s.end])
                    .filter(|v| !ends.contains(v))
                    .collect();
                let mut hanging: Vec<(EdgeId, VertexId)> = Vec::new();
                for &v in &inner {
                    let vx = draft.vertex(v).ok_or_else(|| absent(v.into()))?;
                    for e in vx.edges() {
                        if !lens.contains(&e.id()) && !hanging.iter().any(|h| h.0 == e.id()) {
                            hanging.push((e.id(), v));
                        }
                    }
                }
                // The meet's pieces as edges along the chain `ends[0]`, junctions, `ends[1]`.
                let count = path.len();
                let mut chain: Vec<VertexId> = vec![ends[0]];
                let mut cut_off: BTreeSet<EdgeId> = BTreeSet::new();
                for (curve, interval, forward) in path.iter().take(count.saturating_sub(1)) {
                    let p = curve.point(if *forward {
                        interval.max()
                    } else {
                        interval.min()
                    });
                    let mut at = None;
                    for &(e, v) in &hanging {
                        let g = draft.edge(e).ok_or_else(|| absent(e.into()))?;
                        let EdgeShape::Curve {
                            curve: c,
                            interval: iv,
                        } = &g.geometry().shape
                        else {
                            continue;
                        };
                        let ends_e = g.geometry().ends;
                        let Inversion::Inside(foot) =
                            work.feet.invert(c, p, Some(iv), work.budget, work.stop)?
                        else {
                            continue;
                        };
                        if foot.distance > work.tol {
                            continue;
                        }
                        // The far end of the edge at the junction (the pin's `vertex_on`, a
                        // vertex of the walls at the point): the whole edge goes, and the
                        // junction is that vertex.
                        let far = if ends_e[0] == v { ends_e[1] } else { ends_e[0] };
                        let j = match draft.vertex(far) {
                            Some(x) if far != v && (x.record().point - p).length() <= work.tol => {
                                cut_off.insert(e);
                                far
                            }
                            _ => {
                                let Ok((j, rest)) = draft.split_edge(e, foot.at) else {
                                    return Ok(None);
                                };
                                // The part reaching `v` goes; seams of both walls may meet
                                // there.
                                cut_off.insert(if ends_e[0] == v { e } else { rest });
                                j
                            }
                        };
                        match at {
                            None => at = Some(j),
                            Some(keep) => merge_into(&mut draft, j, keep)?,
                        }
                    }
                    let j = if let Some(j) = at {
                        j
                    } else {
                        let j = draft.add_vertex(scx_brep::VertexRecord::new(p))?;
                        if draft.derive(j, Origin::Free).is_err() {
                            return Ok(None);
                        }
                        j
                    };
                    chain.push(j);
                }
                chain.push(ends[1]);
                if cut_off.len() != hanging.len() {
                    return Ok(None);
                }
                let mut along: Vec<(EdgeId, bool)> = Vec::with_capacity(count);
                for (k, (curve, interval, forward)) in path.into_iter().enumerate() {
                    let (Some(&a), Some(&b)) = (chain.get(k), chain.get(k + 1)) else {
                        return Ok(None);
                    };
                    let m = draft.add_edge(EdgeGeom::new(
                        EdgeShape::Curve { curve, interval },
                        if forward { [a, b] } else { [b, a] },
                    ))?;
                    if draft.derive(m, Origin::Free).is_err() {
                        return Ok(None);
                    }
                    along.push((m, forward));
                }
                // Each wall's runs through the lens now run along the meet.
                let gone: BTreeSet<EdgeId> = lens.iter().chain(&cut_off).copied().collect();
                for wall in walls {
                    let rec = draft.face(wall).ok_or_else(|| absent(wall.into()))?;
                    let Some(loops) = rerouted(&draft, &rec.record().loops, &gone, &chain, &along)
                    else {
                        return Ok(None);
                    };
                    draft
                        .edit_face(wall, |rec| rec.loops = loops)
                        .ok_or_else(|| absent(wall.into()))?;
                    fitted.insert(wall);
                }
                // The lens's edges, the cut-off parts and the vertices inside the stretches go.
                for e in &gone {
                    if draft.edge(*e).is_some_and(|x| !x.is_wire()) {
                        return Ok(None);
                    }
                    draft.remove_edge(*e);
                }
                for v in inner {
                    if draft.vertex(v).is_some_and(|x| x.edges().next().is_none()) {
                        draft.remove_vertex(v);
                    }
                }
            }
        }
    }
    for g in &written {
        draft
            .write_pcurves(*g, cx.doc)
            .map_err(LocalDefect::Pcurves)?;
    }
    for g in &fitted {
        draft
            .write_pcurves_fitting(*g, cx.doc, &mut budget, stop)
            .map_err(|e| match stop.check() {
                Err(_) => LocalError::Stopped,
                Ok(()) => LocalDefect::Pcurves(e).into(),
            })?;
    }
    let (made, changes) = draft
        .finish(cx.doc)
        .map_err(|u| LocalDefect::Finish(u.cause))?;
    Ok(Some(Done::new(made, changes, Report::empty(calls))))
}

/// The direction loop `lp`'s use `u` runs at its vertex `at` (its start when `leaving`, its
/// end otherwise), along its sense, in the plane's frame `fr`.
fn use_direction(draft: &Draft, fr: &Frame, u: &EdgeUse, leaving: bool) -> Option<Vec2> {
    let g = draft.edge(u.edge)?.geometry();
    let EdgeShape::Curve { curve, interval } = &g.shape else {
        return None;
    };
    let forward = u.sense == Sense::Forward;
    let (t, from) = if forward == leaving {
        (interval.min(), Approach::Above)
    } else {
        (interval.max(), Approach::Below)
    };
    let d = curve.jet::<1>(t, from).d[0] * u.sense.sign();
    Some(Vec2::new(d.dot(fr.x().as_vec()), d.dot(fr.y().as_vec())))
}

/// Whether use `u` lies left of loop `j` where they cross: at its start, the side it leaves
/// the crossing on; else at its end, the side it comes from. `None` where `u` touches no
/// crossing with `j`, or the two run too nearly along each other there to tell.
fn crossing_side(
    draft: &Draft,
    fr: &Frame,
    record: &FaceRecord,
    crossings: &[VertexId],
    u: &EdgeUse,
    j: usize,
) -> Result<Option<bool>, LocalError> {
    let g = draft
        .edge(u.edge)
        .ok_or_else(|| absent(u.edge.into()))?
        .geometry();
    let Some(other) = record.loops.get(j) else {
        return Ok(None);
    };
    for leaving in [true, false] {
        let v = if leaving {
            g.start(u.sense)
        } else {
            g.end(u.sense)
        };
        if !crossings.contains(&v) {
            continue;
        }
        // Loop `j`'s use leaving `v`.
        let Some(w) = other.uses.iter().find(|w| {
            draft
                .edge(w.edge)
                .is_some_and(|e| e.geometry().start(w.sense) == v)
        }) else {
            continue;
        };
        let (Some(tj), Some(tu)) = (
            use_direction(draft, fr, w, true),
            use_direction(draft, fr, u, leaving),
        ) else {
            continue;
        };
        // Coming in, the use lies on the side its reversed direction points to.
        let tu = if leaving { tu } else { -tu };
        let cross = tj.x * tu.y - tj.y * tu.x;
        // The product's rounding is within a few units in the last place of the lengths'
        // product; the pin's `side_left_at_crossing` asks 64 of them.
        if cross.abs() > 64.0 * f64::EPSILON * tj.length() * tu.length() {
            return Ok(Some(cross > 0.0));
        }
    }
    Ok(None)
}

/// Merges vertex `gone` into `keep`, the edges ending at `gone` ending at `keep` instead.
fn merge_into(draft: &mut Draft, gone: VertexId, keep: VertexId) -> Result<(), LocalError> {
    let ends: Vec<EdgeId> = draft
        .vertex(gone)
        .map_or_else(Vec::new, |v| v.edges().map(scx_brep::Edge::id).collect());
    for e in ends {
        let g = draft.edge_mut(e).ok_or_else(|| absent(e.into()))?;
        for end in &mut g.ends {
            if *end == gone {
                *end = keep;
            }
        }
    }
    draft.merge_vertex(gone, keep);
    Ok(())
}

fn absent(entity: scx_brep::Entity) -> LocalError {
    LocalDefect::Absent(scx_brep::Absent { entity }).into()
}

/// Where a point lies on an edge.
enum On {
    /// Strictly inside, at this parameter.
    Inside(f64),
    /// Within the zone of an end.
    AtEnd,
    /// Not on it.
    Off,
}

/// Where `p` (a point of the edge's carrier) lies on edge `e`.
fn on_edge(
    body: &Brep,
    e: EdgeId,
    p: Point3,
    zone: f64,
    budget: &mut scx_num::budget::Budget,
    stop: &scx_num::budget::Stop,
) -> Result<On, LocalError> {
    let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(On::Off);
    };
    if [edge.start().point(), edge.end().point()]
        .iter()
        .any(|q| q.distance(p) <= zone)
    {
        return Ok(On::AtEnd);
    }
    Ok(
        match curve.invert_within(p, Some(interval), budget, stop)? {
            Inversion::Inside(foot) if foot.distance <= zone => On::Inside(foot.at),
            _ => On::Off,
        },
    )
}

/// Where the carriers of two plane segments (lines and circles) meet, transversally: `None`
/// for a pair that touches, runs along each other within `zone`, or is of another kind.
fn carrier_meets(a: &Segment, b: &Segment, zone: f64) -> Option<Vec<Point2>> {
    enum Carrier {
        Line(Point2, Vec2),
        Circle(Point2, f64),
    }
    let carrier = |s: &Segment| match *s {
        Segment::Line { start, end } => Some(Carrier::Line(start, end - start)),
        Segment::Arc { centre, start, .. } => {
            Some(Carrier::Circle(centre, (start - centre).length()))
        }
        Segment::Circle { centre, radius, .. } => Some(Carrier::Circle(centre, radius)),
        _ => None,
    };
    let line_circle = |p: Point2, d: Vec2, c: Point2, r: f64| {
        let u = d * (1.0 / d.length());
        let foot = p + u * (c - p).dot(u);
        let h = foot.distance(c);
        if h > r + zone {
            return Some(Vec::new());
        }
        if (h - r).abs() <= zone {
            return None;
        }
        let s = (r * r - h * h).sqrt();
        Some(vec![foot - u * s, foot + u * s])
    };
    match (carrier(a)?, carrier(b)?) {
        (Carrier::Line(p, d), Carrier::Line(q, e)) => {
            let cross = d.x * e.y - d.y * e.x;
            if cross == 0.0 {
                let n = d.length();
                let off = ((q - p).x * d.y - (q - p).y * d.x).abs() / n;
                return (off > zone).then(Vec::new);
            }
            let t = ((q - p).x * e.y - (q - p).y * e.x) / cross;
            Some(vec![p + d * t])
        }
        (Carrier::Line(p, d), Carrier::Circle(c, r))
        | (Carrier::Circle(c, r), Carrier::Line(p, d)) => line_circle(p, d, c, r),
        (Carrier::Circle(c, r), Carrier::Circle(k, s)) => {
            let d = c.distance(k);
            if d <= zone && (r - s).abs() <= zone {
                return None;
            }
            if d > r + s + zone || d < (r - s).abs() - zone {
                return Some(Vec::new());
            }
            if (d - (r + s)).abs() <= zone || (d - (r - s).abs()).abs() <= zone {
                return None;
            }
            let a = (d * d + r * r - s * s) / (2.0 * d);
            let h = (r * r - a * a).sqrt();
            let u = (k - c) * (1.0 / d);
            let w = Vec2::new(-u.y, u.x);
            let m = c + u * a;
            Some(vec![m + w * h, m - w * h])
        }
    }
}

/// The stretches joined end to start into loops: `None` where two start at one vertex or one
/// is left open.
fn chained(stretches: &[Stretch]) -> Option<Vec<Vec<Stretch>>> {
    let mut by_start: BTreeMap<VertexId, usize> = BTreeMap::new();
    for (i, s) in stretches.iter().enumerate() {
        if by_start.insert(s.start, i).is_some() {
            return None;
        }
    }
    let mut used = vec![false; stretches.len()];
    let mut loops = Vec::new();
    for first in 0..stretches.len() {
        if used.get(first).copied().unwrap_or(true) {
            continue;
        }
        let mut lp = Vec::new();
        let mut i = first;
        loop {
            let slot = used.get_mut(i)?;
            if *slot {
                return None;
            }
            *slot = true;
            let s = stretches.get(i)?;
            lp.push(s.clone());
            i = *by_start.get(&s.end)?;
            if i == first {
                break;
            }
        }
        loops.push(lp);
    }
    Some(loops)
}

/// A loop of stretches as plane segments.
fn segments(draft: &Draft, fr: &Frame, lp: &[Stretch]) -> Option<Vec<Segment>> {
    lp.iter()
        .map(|s| {
            let g = draft.edge(s.edge)?.geometry();
            let EdgeShape::Curve { curve, .. } = &g.shape else {
                return None;
            };
            let ends = [
                draft.vertex(s.start)?.record().point,
                draft.vertex(s.end)?.record().point,
            ];
            use_segment(curve, s.sense, ends, s.start == s.end, fr)
        })
        .collect()
}

/// How the walls of lens `lp` (of face `f`, whose outward normal is `outward`) leave it, or
/// `None` for a lens of a kind not built.
fn lens_kind(
    draft: &Draft,
    f: FaceId,
    lp: &[Stretch],
    outward: scx_num::vector3d::Vec3,
    budget: &mut scx_num::budget::Budget,
    stop: &scx_num::budget::Stop,
) -> Result<Option<Lens>, LocalError> {
    // The lens's two stretches, each a run of uses from one loop: turned to start where the
    // loop changes.
    let n = lp.len();
    let Some(start) = (0..n).find(|&i| {
        let prev = lp.get((i + n - 1) % n).map(|s| s.from);
        lp.get(i).map(|s| s.from) != prev
    }) else {
        return Ok(None);
    };
    let turned: Vec<&Stretch> = lp.iter().cycle().skip(start).take(n).collect();
    let Some(head) = turned.first().map(|s| s.from) else {
        return Ok(None);
    };
    let split = turned.iter().position(|s| s.from != head).unwrap_or(n);
    let (one, two) = turned.split_at(split);
    if two.is_empty()
        || two
            .iter()
            .any(|s| s.from == head || Some(s.from) != two.first().map(|t| t.from))
    {
        return Ok(None);
    }
    let runs = [one, two];
    let mut walls: [BTreeSet<FaceId>; 2] = [BTreeSet::new(), BTreeSet::new()];
    let mut sides: [Option<f64>; 2] = [None; 2];
    for (r, run) in runs.iter().enumerate() {
        for s in *run {
            let edge = draft.edge(s.edge).ok_or_else(|| absent(s.edge.into()))?;
            if edge.fins().len() != 2 {
                return Ok(None);
            }
            let Some(fin) = edge.fins().find(|x| x.face != f) else {
                return Ok(None);
            };
            let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
                return Ok(None);
            };
            let wall = draft
                .face(fin.face)
                .ok_or_else(|| absent(fin.face.into()))?;
            let t = interval.mid();
            let p = curve.point(t);
            let along = curve.jet::<1>(t, Approach::Above).d[0] * fin.sense.sign();
            let surface = wall.surface();
            let uv = surface.invert(p, None, None, budget, stop)?.foot().at;
            let Some(n) = surface.normal(uv, [Approach::Above; 2]) else {
                return Ok(None);
            };
            // Into the wall from the edge: a face lies left of its use seen from its front.
            let into = n.as_vec().cross(along);
            let lean = into.dot(outward);
            if lean.abs() <= f64::EPSILON * into.length() {
                return Ok(None);
            }
            let side = lean.signum();
            if sides.get(r).copied().flatten().is_some_and(|x| x != side) {
                return Ok(None);
            }
            if let (Some(sd), Some(w)) = (sides.get_mut(r), walls.get_mut(r)) {
                *sd = Some(side);
                w.insert(fin.face);
            }
        }
    }
    let [Some(a), Some(b)] = sides else {
        return Ok(None);
    };
    if a != b {
        return Ok(Some(Lens::Turned));
    }
    // One side: each stretch along one wall, the two walls apart.
    let pick = |w: &BTreeSet<FaceId>| (w.len() == 1).then(|| w.first().copied()).flatten();
    let (Some(wa), Some(wb)) = (pick(&walls[0]), pick(&walls[1])) else {
        return Ok(None);
    };
    let (Some(s0), Some(s1)) = (one.first(), two.first()) else {
        return Ok(None);
    };
    if wa == wb {
        return Ok(None);
    }
    Ok(Some(Lens::Cut {
        walls: [wa, wb],
        stretches: [
            one.iter().map(|s| s.edge).collect(),
            two.iter().map(|s| s.edge).collect(),
        ],
        ends: [s0.start, s1.start],
        side: a,
    }))
}

/// A piece of a section taken along a path: its curve, its interval, and whether the path
/// runs with the curve's parameter.
type Piece = (Curve, Extent1d, bool);

/// The meet of the two walls' surfaces between the lens's crossings, on the walls' `side` of
/// the face: the pieces of the section from `ends[0]` to `ends[1]`, in order (more than one
/// where a branch the section traces ends at a surface's seam and the next begins there).
/// `None` where no run of pieces joins the two on that side.
#[allow(clippy::too_many_arguments)]
fn meet(
    work: &mut Work<'_, '_>,
    draft: &Draft,
    walls: [FaceId; 2],
    named: EdgeId,
    ends: [VertexId; 2],
    side: f64,
    outward: scx_num::vector3d::Vec3,
) -> Result<Option<Vec<Piece>>, LocalError> {
    let corners = work.work_box(&BTreeSet::new())?;
    // A meet the section does not certify (walls all but tangent) is a lens not built: the
    // face is left for the caller's check, as the pin leaves a crossing it does not resolve
    // (`unresolved`). A defect or the stop flag is passed on.
    let pieces = match work.section(named, walls[0], walls[1], &corners) {
        Ok(NewCurve::Pieces(pieces, _)) => pieces,
        Ok(_) | Err(LocalError::Unsupported(_)) => return Ok(None),
        Err(e) => return Err(e),
    };
    let (Some(a), Some(b)) = (draft.vertex(ends[0]), draft.vertex(ends[1])) else {
        return Ok(None);
    };
    let (pa, pb) = (a.record().point, b.record().point);
    let tol = work.tol;
    // Where each piece holds a point, within the tolerance.
    let on = |i: usize, p: Point3, work: &mut Work<'_, '_>| -> Result<Option<f64>, LocalError> {
        let Some(c) = pieces.get(i) else {
            return Ok(None);
        };
        Ok(
            match work
                .feet
                .invert(&c.curve, p, Some(&c.span), work.budget, work.stop)?
            {
                Inversion::Inside(f) if f.distance <= tol => Some(f.at),
                _ => None,
            },
        )
    };
    for first in 0..pieces.len() {
        let Some(t0) = on(first, pa, work)? else {
            continue;
        };
        for up in [true, false] {
            let mut path: Vec<Piece> = Vec::new();
            let (mut i, mut t, mut up) = (first, t0, up);
            let mut done = false;
            // Each piece once, a closed one in its two parts.
            for _ in 0..=pieces.len() {
                let Some(c) = pieces.get(i) else { break };
                let end = if up { c.span.max() } else { c.span.min() };
                if let Some(tb) = on(i, pb, work)?
                    && (if up { tb > t } else { tb < t })
                {
                    let Some(iv) = Extent1d::new(t.min(tb), t.max(tb)) else {
                        break;
                    };
                    path.push((c.curve.clone(), iv, up));
                    done = true;
                    break;
                }
                let Some(iv) = Extent1d::new(t.min(end), t.max(end)) else {
                    break;
                };
                path.push((c.curve.clone(), iv, up));
                // The next piece begins or ends where this one ends.
                let q = c.curve.point(end);
                // A closed piece runs on from its own other end.
                let next = pieces.iter().enumerate().find_map(|(j, d)| {
                    let (lo, hi) = (d.span.min(), d.span.max());
                    let from_lo = j != i || up;
                    let from_hi = j != i || !up;
                    if from_lo && d.curve.point(lo).distance(q) <= tol {
                        Some((j, lo, true))
                    } else if from_hi && d.curve.point(hi).distance(q) <= tol {
                        Some((j, hi, false))
                    } else {
                        None
                    }
                });
                let Some((j, tj, uj)) = next else { break };
                (i, t, up) = (j, tj, uj);
            }
            let leaves = |(c, iv, _): &Piece| (c.point(iv.mid()) - pa).dot(outward) * side > 0.0;
            if done && path.iter().all(leaves) && on_walls(work, walls, &path)? {
                return Ok(Some(path));
            }
        }
    }
    Ok(None)
}

/// Whether each piece of `path` lies on both walls' regions at its middle (a run of the
/// section past a wall's other edges is not their meet).
fn on_walls(
    work: &mut Work<'_, '_>,
    walls: [FaceId; 2],
    path: &[Piece],
) -> Result<bool, LocalError> {
    let body = work.body;
    for (c, iv, _) in path {
        let p = c.point(iv.mid());
        for w in walls {
            let face = body.face(w).ok_or_else(|| absent(w.into()))?;
            let (uv, _) = work.foot(face.surface(), p)?;
            if !matches!(
                face.contains_uv(uv),
                Some(scx_brep::UvSide::Inside | scx_brep::UvSide::Near)
            ) {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// A use's image before the face's pcurves are written.
fn unwritten() -> UseGeom {
    UseGeom::Point(Point2::new(0.0, 0.0))
}

/// `loops` with each run of uses of `gone` replaced by the meet's edges `along` between the
/// run's first and last vertices, found on the meet's vertex `chain`: `None` where a run
/// does not start and end on the chain, or the runs do not use each meet edge once.
fn rerouted(
    draft: &Draft,
    loops: &[LoopRecord],
    gone: &BTreeSet<EdgeId>,
    chain: &[VertexId],
    along: &[(EdgeId, bool)],
) -> Option<Vec<LoopRecord>> {
    // A use's start and end vertices.
    let span = |u: &EdgeUse| -> Option<[VertexId; 2]> {
        let [a, b] = draft.edge(u.edge)?.geometry().ends;
        Some(if u.sense == Sense::Forward {
            [a, b]
        } else {
            [b, a]
        })
    };
    let mut used = 0;
    let mut out = Vec::with_capacity(loops.len());
    for lp in loops {
        let n = lp.uses.len();
        let hit = |u: &EdgeUse| gone.contains(&u.edge);
        if !lp.uses.iter().any(hit) {
            out.push(lp.clone());
            continue;
        }
        if lp.uses.iter().all(hit) {
            return None;
        }
        // Start at a run's first use so that no run wraps.
        let start = (0..n).find(|&i| {
            lp.uses.get(i).is_some_and(hit) && !lp.uses.get((i + n - 1) % n).is_some_and(hit)
        })?;
        let mut turned = lp.uses.clone();
        turned.rotate_left(start);
        let mut uses: Vec<EdgeUse> = Vec::with_capacity(n);
        let mut rest = turned.as_slice();
        while let Some(first) = rest.first() {
            if !hit(first) {
                uses.push(first.clone());
                rest = rest.get(1..)?;
                continue;
            }
            let len = rest.iter().take_while(|u| hit(u)).count();
            let [from, _] = span(first)?;
            let [_, to] = span(rest.get(len - 1)?)?;
            rest = rest.get(len..)?;
            let a = chain.iter().position(|&v| v == from)?;
            let b = chain.iter().position(|&v| v == to)?;
            if a == b {
                return None;
            }
            let (lo, hi) = (a.min(b), a.max(b));
            let mut run: Vec<EdgeUse> = along
                .get(lo..hi)?
                .iter()
                .map(|&(m, forward)| {
                    let sense = if (a < b) == forward {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    };
                    EdgeUse::new(m, sense, unwritten())
                })
                .collect();
            if b < a {
                run.reverse();
            }
            used += hi - lo;
            uses.extend(run);
        }
        out.push(LoopRecord::new(uses));
    }
    (used == along.len()).then_some(out)
}
