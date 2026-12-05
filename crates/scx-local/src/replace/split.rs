// Written for solidcorex. Apache-2.0.
//! The split of a vertex where four plane faces met and the moved ones leave no one point
//! (row `LO15`, the pin's extended offset rebuilding a pyramid's apex: `local_operation`'s
//! `a_pyramid_side_moved_past_its_apex_splits_it_on_the_planes_beside`, gen0091).
//!
//! Four faces `F0..F3` round the vertex in order, edge `e_i` between `F_i` and `F_{i+1}`,
//! all on planes once replaced (a kept net on a plane continues as it, [`super::continued`]).
//! The old edges span a cone at the vertex: each face's plane, its normal oriented as the
//! old face's, has the two edges off it on one side, its cone side (both far ends past the
//! tolerance from the old vertex along the normal, on the same side; else this is no such
//! vertex). Moved, the four planes meet in no
//! one point, and the cone they bound has an edge more: the vertex becomes two, joined by a
//! new straight edge on the planes of two opposite faces `F_k` and `F_{k+2}`. The edges of
//! `F_{k+1}` end at `A = F_k ∩ F_{k+1} ∩ F_{k+2}`, the vertex kept; those of `F_{k+3}` at
//! `B = F_{k+2} ∩ F_{k+3} ∩ F_k`, a new vertex. Of the two pairs `k`, the split is the
//! one whose `A` stands past the tolerance on the cone side of `F_{k+3}`'s new plane and
//! whose `B` on that of `F_{k+1}`'s: the corners of the new cone (whether the body is
//! inside it, a pyramid's apex, or outside, a pocket's floor). Neither or both, and the gap
//! goes on to the cap ([`super::cap`]) or its refusal.
//!
//! Every point is three planes' meet in closed form, held on each within the tolerance,
//! and the new edge is the line between them: nothing is sampled.

use scx_brep::{
    Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, Fin, Origin, UseGeom, VertexId,
    VertexRecord,
};
use scx_curve::{Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::{Work, absent};
use crate::error::{LocalDefect, LocalError};

/// A vertex split, planned.
pub(super) struct Split {
    /// The vertex; it is kept at `a`.
    pub(super) v: VertexId,
    pub(super) a: Point3,
    /// The new vertex's point.
    pub(super) b: Point3,
    /// The two edges that now end at `b`.
    pub(super) far: [EdgeId; 2],
    /// The two faces the new edge runs between, each with the use of its loop after which
    /// the new edge's use goes, and that use's sense.
    pub(super) ridge: [(FaceId, (EdgeId, Sense), Sense); 2],
}

/// A plane as a unit normal and its offset: `n · x = d`.
#[derive(Clone, Copy)]
struct Flat {
    n: Vec3,
    d: f64,
}

impl Flat {
    fn of(s: &Surface) -> Option<Self> {
        let Surface::Plane(p) = s else {
            return None;
        };
        let n = p.normal(Point2::new(0.0, 0.0)).as_vec();
        Some(Self {
            n,
            d: n.dot(p.frame().origin().to_vec()),
        })
    }

    /// How far `x` stands from the plane, along its normal.
    fn height(self, x: Point3) -> f64 {
        self.n.dot(x.to_vec()) - self.d
    }
}

/// Where three planes meet, by Cramer's rule, held on each within `tol`; `None` where they
/// share a direction.
fn meet([p, q, r]: [Flat; 3], tol: f64) -> Option<Point3> {
    let det = p.n.dot(q.n.cross(r.n));
    let x = (q.n.cross(r.n) * p.d + r.n.cross(p.n) * q.d + p.n.cross(q.n) * r.d) * (1.0 / det);
    let x = Point3::new(x.x, x.y, x.z);
    let finite = x.x.is_finite() && x.y.is_finite() && x.z.is_finite();
    (finite && [p, q, r].iter().all(|f| f.height(x).abs() <= tol)).then_some(x)
}

impl Work<'_, '_> {
    /// The split of vertex `v` (module docs), or `None` where it is not one.
    pub(super) fn split(&self, v: VertexId) -> Result<Option<Split>, LocalError> {
        let body = self.body;
        let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let old = vx.point();
        // The edges with their two faces and far points.
        let mut round: Vec<(EdgeId, [FaceId; 2], Point3)> = Vec::new();
        for e in vx.edges() {
            let [a, b] = e.geometry().ends;
            let [f, g] = self.fins(e.id())?;
            if a == b || f == g {
                return Ok(None);
            }
            let far = body
                .vertex(if a == v { b } else { a })
                .ok_or_else(|| absent(e.id().into()))?
                .point();
            round.push((e.id(), [f, g], far));
        }
        if round.len() != 4 {
            return Ok(None);
        }
        // The faces in order round the vertex, `edges[i]` between `faces[i]` and the next.
        let Some(&(e0, [f0, f1], _)) = round.first() else {
            return Ok(None);
        };
        let (mut faces, mut edges) = (vec![f0, f1], vec![e0]);
        while edges.len() < 4 {
            let (Some(&last), Some(&at)) = (edges.last(), faces.last()) else {
                return Ok(None);
            };
            let mut next = round
                .iter()
                .filter(|(e, fs, _)| *e != last && fs.contains(&at));
            let (Some(&(e, [f, g], _)), None) = (next.next(), next.next()) else {
                return Ok(None);
            };
            edges.push(e);
            faces.push(if f == at { g } else { f });
        }
        if faces.pop() != Some(f0) || {
            let mut sorted = faces.clone();
            sorted.sort_unstable();
            sorted.dedup();
            sorted.len() != 4
        } {
            return Ok(None);
        }
        let at = |i: usize| faces.get(i % 4).copied().ok_or_else(|| absent(v.into()));
        let edge = |i: usize| edges.get(i % 4).copied().ok_or_else(|| absent(v.into()));
        // Each face's new plane, and its cone side.
        let mut new: Vec<Flat> = Vec::new();
        let mut side: Vec<f64> = Vec::new();
        for i in 0..4 {
            let Some(now) = Flat::of(self.surface_of(at(i)?)?) else {
                return Ok(None);
            };
            // The edges off face `i`: `i + 1` and `i + 2`.
            let mut sign = 0.0;
            for j in [i + 1, i + 2] {
                let e = edge(j)?;
                let Some(&(_, _, far)) = round.iter().find(|r| r.0 == e) else {
                    return Ok(None);
                };
                let h = now.n.dot(far - old);
                if h.abs() <= self.tol || sign * h < 0.0 {
                    return Ok(None);
                }
                sign = h.signum();
            }
            new.push(now);
            side.push(sign);
        }
        let plane = |i: usize| new.get(i % 4).copied().ok_or_else(|| absent(v.into()));
        let inside = |i: usize, x: Point3| -> Result<bool, LocalError> {
            let s = side.get(i % 4).copied().ok_or_else(|| absent(v.into()))?;
            Ok(s * plane(i)?.height(x) > self.tol)
        };
        let mut found: Option<(usize, Point3, Point3)> = None;
        for k in 0..2 {
            let a = meet([plane(k)?, plane(k + 1)?, plane(k + 2)?], self.tol);
            let b = meet([plane(k + 2)?, plane(k + 3)?, plane(k)?], self.tol);
            let (Some(a), Some(b)) = (a, b) else {
                continue;
            };
            if inside(k + 3, a)? && inside(k + 1, b)? {
                if found.is_some() {
                    return Ok(None);
                }
                found = Some((k, a, b));
            }
        }
        let Some((k, a, b)) = found else {
            return Ok(None);
        };
        // `F_{k+1}`'s edges end at `a`, `F_{k+3}`'s at `b`.
        let far = [edge(k + 2)?, edge(k + 3)?];
        let mut ridge = Vec::new();
        for f in [at(k)?, at(k + 2)?] {
            let face = body.face(f).ok_or_else(|| absent(f.into()))?;
            let mut passage = None;
            for lp in &face.record().loops {
                for u in &lp.uses {
                    let g = body.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
                    if g.geometry().end(u.sense) == v && edges.contains(&u.edge) {
                        // The new edge runs from `a` to `b`: from the end of a use that now
                        // ends at `a`, forward.
                        let sense = if far.contains(&u.edge) {
                            Sense::Reversed
                        } else {
                            Sense::Forward
                        };
                        if passage.replace((u.edge, u.sense, sense)).is_some() {
                            return Ok(None);
                        }
                    }
                }
            }
            let Some((e, s, sense)) = passage else {
                return Ok(None);
            };
            ridge.push((f, (e, s), sense));
        }
        let [r0, r1]: [_; 2] = ridge.try_into().map_err(|_| absent(v.into()))?;
        Ok(Some(Split {
            v,
            a,
            b,
            far,
            ridge: [r0, r1],
        }))
    }
}

/// Builds `split` into `draft`: the new vertex, the far edges' ends at it, and the new edge
/// in its two faces' loops. The pcurves are the caller's.
///
/// # Errors
///
/// A [`LocalDefect`] when the draft lacks what the plan read, or its tables are full.
pub(super) fn build(draft: &mut Draft, split: &Split) -> Result<(), LocalError> {
    let v = split.v;
    let lineage = |_| absent(v.into());
    let w = draft.add_vertex(VertexRecord::new(split.b))?;
    draft.derive(w, Origin::Vertex(v)).map_err(lineage)?;
    for e in split.far {
        let geom = draft.edge_mut(e).ok_or_else(|| absent(e.into()))?;
        for end in &mut geom.ends {
            if *end == v {
                *end = w;
            }
        }
    }
    let line = Line::new(split.a, split.b - split.a).map_err(LocalDefect::Curve)?;
    let unit = Extent1d::new(0.0, 1.0).ok_or_else(|| absent(v.into()))?;
    let e = draft.add_edge(EdgeGeom::new(
        EdgeShape::Curve {
            curve: Curve::Line(line),
            interval: unit,
        },
        [v, w],
    ))?;
    draft.derive(e, Origin::Vertex(v)).map_err(lineage)?;
    let placeholder = UseGeom::Point(Point2::new(0.0, 0.0));
    for &(f, after, sense) in &split.ridge {
        let rec = draft.face_mut(f).ok_or_else(|| absent(f.into()))?;
        let mut placed = false;
        for lp in &mut rec.loops {
            if let Some(i) = lp.uses.iter().position(|u| (u.edge, u.sense) == after) {
                lp.uses
                    .insert(i + 1, EdgeUse::new(e, sense, placeholder.clone()));
                placed = true;
                break;
            }
        }
        if !placed {
            return Err(absent(after.0.into()));
        }
        draft
            .adjacency_mut(e)
            .ok_or_else(|| absent(e.into()))?
            .fins
            .push(Fin::new(f, sense));
    }
    Ok(())
}
