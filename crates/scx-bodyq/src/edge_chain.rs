// Written for solidcorex. Apache-2.0.
//! The edges a pick runs on into at its ends (the pin's ops `tangent::edge_walk`, behind
//! `blend::tangent_chain`, and `tangent::curve_chain_ordered`).
//!
//! - [`tangent_edge_chain`]: the edges to blend together. The picked edges, each once, in the
//!   order given; then every edge that continues one of them within the caller's angle at a
//!   shared vertex ([`turn_at`]), and so on. An edge does not join when it is passed over,
//!   when it is not between two faces, when it is smooth (its faces meet within the angle all
//!   along it, [`tangent_all_along`]: a seam among them), or when it turns over (proved convex
//!   at the vertex where the edge it continues is proved concave, or the reverse,
//!   [`convex_at`]).
//! - [`curve_chain`]: the curve chain a path, rail or boundary pick stands for. The faces play
//!   no part (a one-face edge or a smooth edge joins like any other); at a vertex where more
//!   than one edge continues the edge arriving there the chain does not go on (a branch:
//!   which way the path goes is not the walk's to choose), and a closed edge continues
//!   nothing.
//!
//! **The angle** (radians, strictly between 0 and a right angle, the pin's `angle_ok`) is the
//! one tolerance, and the caller's: SolidCraft passes its shaded view's half a degree.
//!
//! **An edge the proofs cannot settle joins nothing and is named** in
//! [`EdgeChain::undecided`], once: a smoothness that straddles the angle, and an edge whose
//! smoothness or convexity is not read yet (a NURBS face, or three faces at an edge). The pin
//! read a NURBS face's convexity in its kernel; here such an edge stops the chain and says
//! so, rather than joining an edge that may turn over.
//!
//! **Deterministic.** A vertex's edges are visited in id order (the pin's record order), and
//! each edge's smoothness is decided once under the one budget.
//!
//! **No edges** is an empty chain, as [`tangent_face_chain_ordered`](crate::tangent_face_chain_ordered)
//! answers no faces (the pin refused it as an argument error).

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, EdgeId, Entity, VertexId};
use scx_num::budget::{Budget, Stop};

use crate::error::{BodyqError, BodyqRefusal};
use crate::face_chain::{Doubt, Undecided};
use crate::joint::{Convexity, Turn, convex_at, turn_at};
use crate::tangent::{Tangency, tangent_all_along};

/// The edges of a tangent chain.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct EdgeChain {
    /// The picks (each once, in order), then the edges that joined, in the order they joined.
    pub edges: Vec<EdgeId>,
    /// The edges met that continue the chain but were neither smooth nor proved not (or
    /// whose convexity is not read), in the order met.
    pub undecided: Vec<Undecided>,
}

/// Refuses an angle outside `(0, pi / 2)` (the pin's `angle_ok`).
fn angle_ok(angle: f64) -> Result<(), BodyqError> {
    if angle > 0.0 && angle < core::f64::consts::FRAC_PI_2 {
        Ok(())
    } else {
        Err(BodyqError::Refused(BodyqRefusal::Tolerance))
    }
}

/// `ids`, each once in the order given, each refused when `body` does not have it.
fn picked(body: &Brep, ids: &[EdgeId]) -> Result<Vec<EdgeId>, BodyqError> {
    let mut out: Vec<EdgeId> = Vec::with_capacity(ids.len());
    for &e in ids {
        if body.edge(e).is_none() {
            return Err(BodyqError::Refused(BodyqRefusal::NoEntity {
                entity: Entity::Edge(e),
            }));
        }
        if !out.contains(&e) {
            out.push(e);
        }
    }
    Ok(out)
}

/// The distinct ends of `e`: one for a closed edge.
fn ends(body: &Brep, e: EdgeId) -> Vec<VertexId> {
    let Some(edge) = body.edge(e) else {
        return Vec::new();
    };
    let [s, t] = edge.ends();
    if s == t { vec![s] } else { vec![s, t] }
}

/// The edges at `v` in id order.
fn at_vertex(body: &Brep, v: VertexId) -> Vec<EdgeId> {
    body.vertex(v)
        .map_or_else(Vec::new, |x| x.edges().map(scx_brep::Edge::id).collect())
}

/// Whether `f` continues `e` at `v` within `angle` (an end with no direction does not).
fn continues(
    body: &Brep,
    e: EdgeId,
    f: EdgeId,
    v: VertexId,
    angle: f64,
) -> Result<bool, BodyqError> {
    Ok(matches!(turn_at(body, e, f, v)?, Turn::Angle(a) if a < angle))
}

/// An edge's convexity at a vertex as the walk reads it: `Ok(Some(convex))` proved,
/// `Ok(None)` no side to turn over from (tangent faces, undecided, no material, no end,
/// fewer than two faces), `Err(doubt)` not read.
fn side(
    body: &Brep,
    e: EdgeId,
    v: VertexId,
    angle: f64,
) -> Result<Result<Option<bool>, Doubt>, BodyqError> {
    Ok(Ok(match convex_at(body, e, v, angle) {
        Ok(Convexity::Convex) => Some(true),
        Ok(Convexity::Concave) => Some(false),
        Ok(_)
        | Err(BodyqError::Refused(
            BodyqRefusal::OneSided { .. } | BodyqRefusal::Collapsed { .. },
        )) => None,
        Err(BodyqError::Unsupported(u)) => return Ok(Err(Doubt::Unsupported(u))),
        Err(e) => return Err(e),
    }))
}

/// Edge `f`'s smoothness as the walk reads it: `Ok(Ok(true))` it joins (proved not smooth),
/// `Ok(Ok(false))` it does not (smooth, or not between two faces), `Ok(Err(doubt))` named.
fn joins(
    body: &Brep,
    f: EdgeId,
    angle: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Result<bool, Doubt>, BodyqError> {
    Ok(match tangent_all_along(body, f, angle, budget, stop) {
        Ok(Tangency::NotTangent { .. }) => Ok(true),
        Ok(Tangency::Tangent { .. })
        | Err(BodyqError::Refused(
            BodyqRefusal::OneSided { .. } | BodyqRefusal::Collapsed { .. },
        )) => Ok(false),
        Ok(Tangency::Undecided { at, angle }) => Err(Doubt::Straddles { at, angle }),
        Err(BodyqError::Unsupported(u)) => Err(Doubt::Unsupported(u)),
        Err(e) => return Err(e),
    })
}

/// `edges` of `body` and every edge that continues one of them, not passed over, not smooth
/// and not turning over, as the [module](self) says, at the caller's `angle`.
///
/// The work is one smoothness proof per edge met that continues the chain (charged to
/// `budget`), plus a turn and two convexity reads per such meeting.
///
/// # Errors
///
/// Refused for an edge, picked or passed over, the body does not have, and an angle not
/// strictly between 0 and a right angle ([`Tolerance`](BodyqRefusal::Tolerance)); Exhausted
/// or Cancelled.
pub fn tangent_edge_chain(
    body: &Brep,
    edges: &[EdgeId],
    passed_over: &[EdgeId],
    angle: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<EdgeChain, BodyqError> {
    angle_ok(angle)?;
    let mut out = EdgeChain {
        edges: picked(body, edges)?,
        undecided: Vec::new(),
    };
    let skip: BTreeSet<EdgeId> = picked(body, passed_over)?.into_iter().collect();
    let mut known: BTreeMap<EdgeId, Result<bool, Doubt>> = BTreeMap::new();
    let mut named: BTreeSet<EdgeId> = BTreeSet::new();
    let mut next = 0;
    while let Some(&e) = out.edges.get(next) {
        next += 1;
        for v in ends(body, e) {
            for f in at_vertex(body, v) {
                if out.edges.contains(&f) || skip.contains(&f) {
                    continue;
                }
                stop.check()?;
                // the cheap questions first: does it continue this edge, and on the same
                // side; only then is its smoothness proved
                if !continues(body, e, f, v, angle)? {
                    continue;
                }
                let verdict = match (side(body, e, v, angle)?, side(body, f, v, angle)?) {
                    (Ok(Some(a)), Ok(Some(c))) if a != c => continue,
                    (Err(d), _) | (_, Err(d)) => Err(d),
                    _ => {
                        if let Some(&k) = known.get(&f) {
                            k
                        } else {
                            let k = joins(body, f, angle, budget, stop)?;
                            known.insert(f, k);
                            k
                        }
                    }
                };
                match verdict {
                    Ok(true) => out.edges.push(f),
                    Ok(false) => {}
                    Err(why) => {
                        if named.insert(f) {
                            out.undecided.push(Undecided { edge: f, why });
                        }
                    }
                }
            }
        }
    }
    Ok(out)
}

/// `edges` of `body` and every edge that alone continues one of them within `angle`, as
/// curves, as the [module](self) says: the picks each once in order, then the edges reached.
/// The work is one turn read per edge at each end of an edge in the chain.
///
/// # Errors
///
/// Refused for an edge the body does not have and an angle not strictly between 0 and a
/// right angle ([`Tolerance`](BodyqRefusal::Tolerance)); Cancelled.
pub fn curve_chain(
    body: &Brep,
    edges: &[EdgeId],
    angle: f64,
    stop: &Stop,
) -> Result<Vec<EdgeId>, BodyqError> {
    angle_ok(angle)?;
    let mut chain = picked(body, edges)?;
    let mut next = 0;
    while let Some(&e) = chain.get(next) {
        next += 1;
        let vs = ends(body, e);
        if vs.len() == 1 {
            continue; // a closed edge: no end to run on from
        }
        for v in vs {
            stop.check()?;
            let mut onward = Vec::new();
            for f in at_vertex(body, v) {
                if f != e && continues(body, e, f, v, angle)? {
                    onward.push(f);
                }
            }
            if let [f] = onward[..]
                && !chain.contains(&f)
            {
                chain.push(f);
            }
        }
    }
    Ok(chain)
}
