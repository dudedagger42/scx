// Written for solidcorex. Apache-2.0.
//! Whether a rounded offset's tube about an edge is regular (the pin's
//! `query::tangent_edge::tube_regularity`, #13685).
//!
//! A rounded offset fills the gap where the faces' offsets part across a convex edge `c(t)`
//! with the tube of radius `d` about it: the points `c + d u` for `u` on the arc between the
//! two faces' unit normals, turned to the offset's side. That sweep is regular where
//! `1 - d (u . k) > 0`, `k = (c'' - (c'' . c') c' / |c'|^2) / |c'|^2` the curvature vector (no
//! Frenet frame: `k` is defined, and small, where the edge is straight), and folds over
//! itself past it.
//!
//! **One piece.** On a piece of `t`, `c'` and `c''` are enclosed from the edge's curve over
//! the piece, and the normals from the faces ([`Side::normal_over`]: a field's closed form,
//! a NURBS face's use). `max over the arc of u . k` is bounded:
//!
//! - from above by `|k|` (every unit `u` has `u . k <= |k|`), which needs no normals: a piece
//!   whose normals are not read keeps it, with no lower bound;
//! - where the normals are within rounding of one line (`1 - g^2`, `g = u_a . u_c`, not proved
//!   positive): if `g` is proved positive the arc is short, and its ends plus
//!   `|k| sqrt(1 - g^2)` bound it from above; else (the normals near opposite, the arc near a
//!   half circle) only `|k|` does; from below by the ends;
//! - otherwise `k`'s projection on the arc's plane is `alpha u_a + beta u_c`: where both are
//!   proved positive its direction is inside the arc, and `|k_p|` bounds the maximum from
//!   below; where one is proved negative it is outside, and the ends bound it from above;
//!   the ends always bound it from below.
//!
//! A piece whose lower bound times `d` is at least 1 folds; one whose upper bound times `d`
//! is below 1 is regular; any other is halved, at most [`MAX_TUBE_HALVINGS`] times and to at
//! most [`MAX_TUBE_PIECES`] pieces an edge (the pin's), and is undecided past them. A piece
//! whose speed is not proved non-zero has no bound and is halved likewise.
//!
//! **The largest regular radius.** With `L` the largest lower bound over the pieces proved
//! to fold, no radius past `U = 1 / L` is regular, and `U <= d`; the same decision is run at
//! `U (1 - 2^-j)` for `j` = 8 down to 1, and the first proved regular is named, none if none
//! is (the pin's sizing). It names only the tube: other defects can appear at or near it.
//!
//! **Not the pin's.** A blend face's normal is read on its exact placed net, so no margin
//! between a blend's definition and its net widens the bounds (the pin's `Margin`): scx's
//! blend surface is the net. The normals over a piece are a Taylor model's range, not an
//! interval evaluation at the piece's box.

use scx_brep::{Brep, EdgeId, Entity, FaceSide};
use scx_num::budget::{Budget, Stop};
use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;

use crate::along::{Edge, Faces, Field, Side};
use crate::error::{BodyqError, BodyqRefusal};

/// Halvings of one piece [`tube_regularity`] makes before leaving it undecided (the pin's).
pub const MAX_TUBE_HALVINGS: u32 = 16;

/// Pieces [`tube_regularity`] decides on one edge: past it the rest are undecided (the
/// pin's).
pub const MAX_TUBE_PIECES: usize = 4096;

/// The answer of [`tube_regularity`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum TubeRegularity {
    /// The tube is proved regular all along the edge.
    Regular,
    /// It folds over itself somewhere along the edge.
    Folds {
        /// The largest tube radius proved regular (module docs), `None` where none of the
        /// sizes tried is.
        largest: Option<f64>,
    },
    /// Neither proved regular nor proved to fold: a piece is undecided past the halvings,
    /// or the edge is not between two faces with a solid on one side.
    NotCertified,
}

/// What one run of the decision found.
enum Run {
    Regular,
    /// A fold, and the largest lower bound of `max u . k` over the pieces proved to fold.
    Folds(f64),
    Undecided,
}

/// Whether the tube of radius `d` a rounded offset caps `edge` with is regular (module
/// docs): the sweep of `c + d u`, `u` on the arc between the two faces' normals out of the
/// body's solid where `outward`, into it otherwise.
///
/// # Errors
///
/// [`BodyqRefusal::NoEntity`] for an edge the body does not hold, and
/// [`BodyqRefusal::BadOption`] for a `d` that is not finite and positive; the budget's and the stop's. An edge not between two
/// faces with a solid on exactly one side, or whose faces' normals cannot be read, is
/// [`TubeRegularity::NotCertified`], not an error.
pub fn tube_regularity(
    body: &Brep,
    edge: EdgeId,
    d: f64,
    outward: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<TubeRegularity, BodyqError> {
    if !(d.is_finite() && d > 0.0) {
        return Err(BodyqError::Refused(BodyqRefusal::BadOption { name: "d" }));
    }
    let Some(e) = body.edge(edge) else {
        return Err(BodyqError::Refused(BodyqRefusal::NoEntity {
            entity: Entity::Edge(edge),
        }));
    };
    let Some(first) = e.fins().next() else {
        return Ok(TubeRegularity::NotCertified);
    };
    // The normals are read coherent with the first face's natural normal, which points into
    // its front: out of the solid where the back is solid.
    let Some(face) = body.face(first.face) else {
        return Ok(TubeRegularity::NotCertified);
    };
    let solid = |side: FaceSide| {
        body.shell(face.record().side(side))
            .and_then(|s| body.region(s.record().region))
            .is_some_and(scx_brep::Region::is_solid)
    };
    let out = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
        (false, true) => 1.0,
        (true, false) => -1.0,
        _ => return Ok(TubeRegularity::NotCertified),
    };
    let sigma = if outward { out } else { -out };
    let Ok(along) = Edge::of(body, edge) else {
        return Ok(TubeRegularity::NotCertified);
    };
    let owned: [Side<'_>; 2];
    let sides: [&Side<'_>; 2] = match &along.faces {
        Faces::Same => {
            let Some(f) = Field::natural(face.surface()) else {
                return Ok(TubeRegularity::NotCertified);
            };
            owned = [Side::Field(f), Side::Field(f)];
            let [a, b] = &owned;
            [a, b]
        }
        Faces::Two(f) => {
            let [fa, fb] = **f;
            owned = [Side::Field(fa), Side::Field(fb)];
            let [a, b] = &owned;
            [a, b]
        }
        Faces::Uses { sides, .. } => {
            let [a, b] = &**sides;
            [a, b]
        }
    };
    let tube = Tube {
        edge: &along,
        sides,
        sigma,
        pieces: pieces(&along, sides),
    };
    let least = match tube.run(d, false, budget, stop)? {
        Run::Regular => return Ok(TubeRegularity::Regular),
        Run::Undecided => return Ok(TubeRegularity::NotCertified),
        Run::Folds(least) => least,
    };
    // `upper = 1 / least` bounds every regular radius from above, so the first of
    // `upper (1 - 2^-j)`, j = 8 down to 1, the decision proves regular is named.
    let upper = 1.0 / least;
    let mut largest = None;
    if upper.is_finite() && upper > 0.0 {
        for j in (1..=8u32).rev() {
            let r = upper * (1.0 - 1.0 / f64::from(1u32 << j));
            if r < d && matches!(tube.run(r, true, budget, stop)?, Run::Regular) {
                largest = Some(r);
                break;
            }
        }
    }
    Ok(TubeRegularity::Folds { largest })
}

/// The edge's first pieces: cut at its curve's knots and its faces' pcurves'.
fn pieces(edge: &Edge<'_>, sides: [&Side<'_>; 2]) -> Vec<(f64, f64)> {
    let mut cuts: Vec<f64> = edge.pieces().iter().map(|&(lo, _)| lo).collect();
    for s in sides {
        if let Side::Net(n) = s {
            cuts.extend(n.knots(edge.lo, edge.hi));
        }
    }
    cuts.push(edge.hi);
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    cuts.windows(2)
        .filter_map(|w| match w {
            [a, b] => Some((*a, *b)),
            _ => None,
        })
        .collect()
}

/// One edge's tube, read for the decision.
struct Tube<'e, 'a> {
    edge: &'e Edge<'a>,
    sides: [&'e Side<'a>; 2],
    /// The normals' sign to the tube's side.
    sigma: f64,
    pieces: Vec<(f64, f64)>,
}

impl Tube<'_, '_> {
    /// The decision at radius `d` (module docs). With `regular_only` it asks only whether
    /// the tube is proved regular, and stops at the first piece that folds or is undecided.
    fn run(
        &self,
        d: f64,
        regular_only: bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Run, BodyqError> {
        let di = Ivl::from(d);
        let (mut folds, mut undecided, mut count) = (false, false, 0usize);
        let mut least = f64::NEG_INFINITY;
        let mut stack: Vec<(f64, f64, u32)> =
            self.pieces.iter().rev().map(|&(a, z)| (a, z, 0)).collect();
        while let Some((a, z, depth)) = stack.pop() {
            stop.check()?;
            budget.charge(1)?;
            count += 1;
            match self.bounds(a, z) {
                Some((lo, _)) if (di * Ivl::from(lo)).lo >= 1.0 => {
                    if regular_only {
                        return Ok(Run::Undecided);
                    }
                    folds = true;
                    least = least.max(lo);
                }
                Some((_, hi)) if (di * Ivl::from(hi)).hi < 1.0 => {}
                _ => {
                    let m = 0.5 * (a + z);
                    if depth < MAX_TUBE_HALVINGS
                        && count + stack.len() + 2 <= MAX_TUBE_PIECES
                        && a < m
                        && m < z
                    {
                        stack.push((m, z, depth + 1));
                        stack.push((a, m, depth + 1));
                    } else if regular_only {
                        return Ok(Run::Undecided);
                    } else {
                        undecided = true;
                    }
                }
            }
        }
        Ok(if folds {
            Run::Folds(least)
        } else if undecided {
            Run::Undecided
        } else {
            Run::Regular
        })
    }

    /// `[lower, upper]` of `max over the arc of u . k` on `[a, z]` (module docs): `None`
    /// where the curve's derivatives are not enclosed or its speed is not proved non-zero;
    /// `(-inf, |k|)` where the normals are not read there.
    fn bounds(&self, a: f64, z: f64) -> Option<(f64, f64)> {
        let one = Ivl::from(1.0);
        let jet = self
            .edge
            .curve
            .jet_over::<Ivl, 2>(Ivl::new(a, z), Approach::Above);
        let [c1, c2] = jet.d;
        let speed2 = c1.dot(c1);
        if !speed2.is_positive() {
            return None;
        }
        // k = (c'' - (c'' . c') c' / |c'|^2) / |c'|^2
        let inv = one / speed2;
        let kv = (c2 - c1 * (c2.dot(c1) * inv)) * inv;
        let kmag = kv.dot(kv).sqrt();
        if !kmag.hi.is_finite() {
            return None;
        }
        let unbounded_below = Some((f64::NEG_INFINITY, kmag.hi));
        let pd = self.edge.piece(a, z);
        let [sa, sc] = self.sides;
        let (Some(na), Some(nc)) = (
            sa.normal_over(pd.as_ref(), a, z),
            sc.normal_over(pd.as_ref(), a, z),
        ) else {
            return unbounded_below;
        };
        let sigma = Ivl::from(self.sigma);
        let (ua, uc): (Vec3<Ivl>, Vec3<Ivl>) = (na * sigma, nc * sigma);
        let (ea, ec) = (ua.dot(kv), uc.dot(kv));
        let g = ua.dot(uc);
        let det = one - g * g;
        let ends_lo = ea.lo.max(ec.lo);
        let ends_hi = ea.hi.max(ec.hi);
        let capped = |lo: f64, hi: f64| Some((lo, hi.min(kmag.hi)));
        if !det.is_positive() {
            if g.lo > 0.0 {
                // The arc is within rounding of a point: its ends bound it, plus |k| for the
                // rest.
                let rest = Ivl::from(kmag.hi) * Ivl::from(det.hi.max(0.0)).sqrt();
                return capped(ends_lo, (Ivl::from(ends_hi.max(0.0)) + rest).hi);
            }
            // The normals near opposite: the arc is near a half circle, and may hold k's
            // direction.
            return capped(ends_lo, kmag.hi);
        }
        // k_p = alpha u_a + beta u_c, its direction inside the arc where both are positive.
        let alpha = (ea - g * ec) / det;
        let beta = (ec - g * ea) / det;
        if alpha.lo > 0.0 && beta.lo > 0.0 {
            let kp = Ivl::from((alpha * ea + beta * ec).lo.max(0.0)).sqrt();
            capped(kp.lo.max(ends_lo), kmag.hi)
        } else if alpha.hi < 0.0 || beta.hi < 0.0 {
            capped(ends_lo, ends_hi)
        } else {
            capped(ends_lo, kmag.hi)
        }
    }
}
