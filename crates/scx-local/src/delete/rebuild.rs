// Written for solidcorex. Apache-2.0.
//! A rebuild (the pin's offset executive mating neighbours across collapsed faces,
//! `mate_edges_across_with_marked`): a piece of rounds whose every cycle is the whole outer
//! loop of a plane neighbour, as when every edge and corner of a block is rounded. No
//! neighbour keeps an edge of its own, so each takes a new outer loop.
//!
//! **The closure.** Each run of a neighbour `n`'s cycle lies on one deleted face `g` (consecutive
//! uses on one face are one run). Each such `g` must carry runs of exactly two neighbours, `n`
//! and `m` (an edge round between them); `n` and `m` then meet on a new edge, the line
//! `n ∩ m`. A deleted face that carries no run (a ball corner between three rounds) only goes.
//! Each junction of two runs, with `m_1` and `m_2` the neighbours across them, becomes a new
//! vertex, the point of the three planes `n`, `m_1` and `m_2`, solved in closed form and
//! refused where the planes are near parallel. Each neighbour's loop is dropped and replaced by
//! its new edges in the same order.
//!
//! **Checked.** Every neighbour names the same three planes at each end of each shared edge,
//! the two neighbours of an edge use it in opposite senses read the way out, and each new edge
//! runs the way of the old run it stands for, so a round wider than its face (planes whose
//! meets cross over) is refused as [`DeleteRefusal::GapDoesNotClose`].
//!
//! **Not built.** A neighbour that is no plane, a deleted face with runs of one or of more than
//! two neighbours, and a piece with a cycle that is not a whole outer loop: `None`, and the
//! caller keeps its refusal.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{FaceId, FaceRecord, VertexId};
use scx_curve::Curve;
use scx_curve::Line;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Sense;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::{Bound, DeleteRefusal, DeleteUnsupported, NewLoop, NoClosure, Plan, gap_face, nth};
use crate::error::{LocalDefect, LocalError};
use crate::replace::{Work, absent};

/// One neighbour's outer loop `lp`, read the way out as a list of `R`: its runs by deleted
/// face (the face and the run's ends), then by neighbour across (the first deleted face, the
/// neighbour and the ends), then its new edges' uses.
struct Ring<R> {
    face: FaceId,
    lp: usize,
    runs: Vec<R>,
}

/// A new vertex: its point, and the new edges' ends it takes.
type Corner = (Point3, Vec<(usize, usize)>);

/// A new edge as first read: its index in `made`, and the plane triples at its two ends.
type Seen = (usize, [FaceId; 3], [FaceId; 3]);

/// Plans the rebuild of a piece (module docs); `None` where it does not apply.
pub(super) fn close(
    work: &Work<'_, '_>,
    faces: &[FaceId],
    cycles: &[Vec<Bound>],
    plan: &mut Plan,
) -> Result<Option<Extent3d>, LocalError> {
    let body = work.body;
    let gone: BTreeSet<FaceId> = faces.iter().copied().collect();
    let refuse = |why| -> LocalError {
        DeleteRefusal::GapDoesNotClose {
            faces: faces.to_vec(),
            why,
        }
        .into()
    };
    let point = |v: VertexId| -> Result<Point3, LocalError> {
        Ok(body.vertex(v).ok_or_else(|| absent(v.into()))?.point())
    };
    // Each cycle a plane's whole outer loop; its runs by deleted face, the way out.
    let mut planes: BTreeMap<FaceId, (Vec3, f64)> = BTreeMap::new();
    let mut rings: Vec<Ring<(FaceId, Point3, Point3)>> = Vec::new();
    for c in cycles {
        let b0 = *nth(c, 0)?;
        let face = body.face(b0.face).ok_or_else(|| absent(b0.face.into()))?;
        let rec = face.record();
        let Surface::Plane(p) = &rec.surface else {
            return Ok(None);
        };
        let lp = rec.loops.get(b0.lp).ok_or(LocalDefect::Boundary)?;
        let alone = FaceRecord::new(rec.surface.clone(), rec.sides, vec![lp.clone()]);
        if alone.is_bounded_region() != Some(true) || planes.contains_key(&b0.face) {
            return Ok(None);
        }
        let z = *p.frame().z();
        planes.insert(b0.face, (z, z.dot(p.frame().origin().to_vec())));
        // The cycle is chained end to start the way out, its bounds' ends read that way.
        let mut runs: Vec<(FaceId, Point3, Point3)> = Vec::new();
        for b in c {
            let g = gap_face(body, &gone, *b)?;
            let (from, to) = (point(b.from)?, point(b.to)?);
            match runs.last_mut() {
                Some(r) if r.0 == g => r.2 = to,
                _ => runs.push((g, from, to)),
            }
        }
        if runs.len() > 1
            && let (Some(first), Some(last)) = (runs.first().copied(), runs.last().copied())
            && first.0 == last.0
        {
            runs.pop();
            if let Some(f) = runs.first_mut() {
                f.1 = last.1;
            }
        }
        rings.push(Ring {
            face: b0.face,
            lp: b0.lp,
            runs,
        });
    }
    // Each deleted face's neighbours: exactly two.
    let mut on: BTreeMap<FaceId, BTreeSet<FaceId>> = BTreeMap::new();
    for ring in &rings {
        for r in &ring.runs {
            on.entry(r.0).or_default().insert(ring.face);
        }
    }
    if on.values().any(|s| s.len() != 2) {
        return Ok(None);
    }
    let mut read: Vec<Ring<(FaceId, FaceId, Point3, Point3)>> = Vec::with_capacity(rings.len());
    for Ring { face: n, lp, runs } in rings {
        let mut out: Vec<(FaceId, FaceId, Point3, Point3)> = Vec::with_capacity(runs.len());
        for (g, a, b) in runs {
            let m = on
                .get(&g)
                .and_then(|s| s.iter().copied().find(|&x| x != n))
                .ok_or(LocalDefect::Boundary)?;
            match out.last_mut() {
                Some(r) if r.1 == m => r.3 = b,
                _ => out.push((g, m, a, b)),
            }
        }
        if out.len() > 1
            && let (Some(first), Some(last)) = (out.first().copied(), out.last().copied())
            && first.1 == last.1
        {
            out.pop();
            if let Some(f) = out.first_mut() {
                f.2 = last.2;
            }
        }
        if out.len() < 3 {
            return Ok(None);
        }
        read.push(Ring {
            face: n,
            lp,
            runs: out,
        });
    }
    // The vertices: the points of three planes, by their sorted triple.
    let tol = work.tol;
    let mut verts: BTreeMap<[FaceId; 3], Corner> = BTreeMap::new();
    let triple = |a: FaceId, b: FaceId, c: FaceId| {
        let mut t = [a, b, c];
        t.sort();
        t
    };
    let meet = |t: [FaceId; 3]| -> Result<Option<Point3>, LocalError> {
        let plane = |f: FaceId| planes.get(&f).copied().ok_or(LocalDefect::Boundary);
        let [a, b, c] = t;
        let [(n1, d1), (n2, d2), (n3, d3)] = [plane(a)?, plane(b)?, plane(c)?];
        let det = n1.dot(n2.cross(n3));
        if det.abs() < 1e-6 {
            return Ok(None);
        }
        let v = (n2.cross(n3) * d1 + n3.cross(n1) * d2 + n1.cross(n2) * d3) / det;
        Ok(Some(Point3::ORIGIN + v))
    };
    // The edges: one per pair of neighbours, its ends as the first ring to reach it reads them.
    let base = plan.edges.len();
    let mut edges: BTreeMap<(FaceId, FaceId), Seen> = BTreeMap::new();
    let mut made: Vec<(Point3, Point3)> = Vec::new();
    let mut loops: Vec<Ring<(usize, Sense)>> = Vec::new();
    for ring in &read {
        let k = ring.runs.len();
        let mut uses = Vec::with_capacity(k);
        for i in 0..k {
            let (_, m, a, b) = *nth(&ring.runs, i)?;
            let before = nth(&ring.runs, (i + k - 1) % k)?.1;
            let after = nth(&ring.runs, (i + 1) % k)?.1;
            let (t0, t1) = (triple(ring.face, before, m), triple(ring.face, m, after));
            let key = if ring.face < m {
                (ring.face, m)
            } else {
                (m, ring.face)
            };
            let sense = match edges.get(&key) {
                None => {
                    let (Some(p0), Some(p1)) = (meet(t0)?, meet(t1)?) else {
                        return Err(refuse(NoClosure::NoMeet));
                    };
                    // The new edge runs as the old run did, and is no point.
                    if (p1 - p0).length() <= tol || (p1 - p0).dot(b - a) <= 0.0 {
                        return Err(refuse(NoClosure::NoMeet));
                    }
                    let idx = made.len();
                    made.push((p0, p1));
                    for (slot, (t, p)) in [(t0, p0), (t1, p1)].into_iter().enumerate() {
                        verts
                            .entry(t)
                            .or_insert_with(|| (p, Vec::new()))
                            .1
                            .push((base + idx, slot));
                    }
                    edges.insert(key, (idx, t0, t1));
                    Sense::Forward
                }
                Some(&(idx, s0, s1)) => {
                    // The other side runs it backwards, through the same triples.
                    if (s0, s1) != (t1, t0) {
                        return Err(DeleteUnsupported::Interacting { face: ring.face }.into());
                    }
                    let (p0, p1) = *nth(&made, idx)?;
                    if (p0 - p1).dot(b - a) <= 0.0 {
                        return Err(refuse(NoClosure::NoMeet));
                    }
                    Sense::Reversed
                }
            };
            let idx = edges.get(&key).map(|e| e.0).ok_or(LocalDefect::Boundary)?;
            uses.push((base + idx, sense));
        }
        loops.push(Ring {
            face: ring.face,
            lp: ring.lp,
            runs: uses,
        });
    }
    // Every edge used twice; every vertex one point.
    let mut count: BTreeMap<usize, usize> = BTreeMap::new();
    for ring in &loops {
        for (e, _) in &ring.runs {
            *count.entry(*e).or_default() += 1;
        }
    }
    if count.values().any(|&c| c != 2) {
        return Err(DeleteUnsupported::Interacting {
            face: *nth(faces, 0)?,
        }
        .into());
    }
    let first = nth(cycles, 0).and_then(|c| nth(c, 0)).map(|b| b.from)?;
    for (p0, p1) in made {
        let line = Line::through(p0, p1).map_err(|_| refuse(NoClosure::NoMeet))?;
        let ivl = Extent1d::new(0.0, 1.0).ok_or(LocalDefect::Boundary)?;
        plan.edges.push((Curve::Line(line), ivl, [first, first]));
    }
    let cover = Extent3d::hull(verts.values().map(|v| v.0)).ok_or(LocalDefect::Boundary)?;
    for (_, (p, ends)) in verts {
        plan.fresh.push((p, ends));
    }
    for Ring {
        face,
        lp,
        runs: uses,
    } in loops
    {
        if !plan.drops.entry(face).or_default().insert(lp) {
            return Err(DeleteUnsupported::Interacting { face }.into());
        }
        plan.touched.insert(face);
        plan.apart.insert(face, None);
        // The new outer loop takes the old one's place; `NewLoop` reads the way out, as
        // the uses are.
        plan.loops.push(NewLoop {
            face,
            first: true,
            uses,
        });
    }
    Ok(Some(cover))
}
