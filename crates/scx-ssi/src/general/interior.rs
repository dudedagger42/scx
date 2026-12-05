// Written for solidcorex. Apache-2.0.
//! The pin's interior start point (row PF1053 step 2): the local solve
//! `Surface::local_surface_intersect` from the middles of a pair of pieces, as
//! `find_interior_curves_from_node_pairs` runs it on each leaf pair away from the curves
//! found. Only the pairs the survey leaves undecided come here
//! ([`Survey::plans_beside`](super::loops::Survey::plans_beside)): a point that converges seeds
//! the march, and a pair where none does is passed over. Neither is a proof: an answer that
//! rests on this owes `Owed::InteriorStart`.
//!
//! The solve is the pin's: the two points on their surfaces and the plane through their
//! middle across both normals (`n_A x n_B`, none where the normals are parallel), by Newton's
//! method in the four parameters, held inside both extents, at most [`STEPS`] steps, until
//! the points are within a hundredth of the coincidence of each other (the pin's
//! `ssi_node_tol`).

use std::sync::Arc;

use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::math::EFF_ZERO_SQ;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use super::Branch;
use super::march::solve4;
use super::pieces::PiecePair;
use super::rim_curves::runs_through;

/// The pin's most Newton steps (`set_maximum_iterations(20)`, `surface/surface/p11.rs`).
const STEPS: usize = 20;

/// The pin's most times a step may stop at a side of an extent before the solve gives up
/// (`BoundaryHandler::TotalBoundaryHits`, 3).
const SIDE_HITS: usize = 3;

/// The pin's node tolerance as a part of the coincidence (`distance_tolerance / 100.0`).
const NODE_TOL: f64 = 0.01;

/// The point both surfaces reach from the middles of `pair`'s pieces, with its parameters,
/// within [`NODE_TOL`] of `tol`; `None` where the normals there are parallel, a step leaves
/// the extents more than [`SIDE_HITS`] times, or the solve does not converge.
pub(super) fn start(
    s: [&Surface; 2],
    e: [&Extent2d; 2],
    pair: &PiecePair,
    tol: f64,
) -> Option<(Point3, [Point2; 2])> {
    let [sa, sb] = s;
    let mut uv = [pair.a.uv.mid(), pair.b.uv.mid()];
    let frame = |s: &Surface, q: Point2| {
        let j = s.jet::<1>(q, [Approach::Above; 2]);
        Some((s.point(q), j.get(1, 0)?, j.get(0, 1)?))
    };
    let (pa, au, av) = frame(sa, uv[0])?;
    let (pb, bu, bv) = frame(sb, uv[1])?;
    let n = au.cross(av).cross(bu.cross(bv));
    if n.length_squared() < EFF_ZERO_SQ {
        return None;
    }
    let n: Vec3 = Vec3::from(n.normalized()?);
    let origin = pa + (pb - pa) * 0.5;
    let near = NODE_TOL * tol;
    let mut hits = 0;
    for _ in 0..STEPS {
        let (pa, au, av) = frame(sa, uv[0])?;
        let (pb, bu, bv) = frame(sb, uv[1])?;
        let gap = pa - pb;
        if gap.length() <= near {
            return Some((pa + gap * -0.5, uv));
        }
        let m = [
            [au.x, av.x, -bu.x, -bv.x, -gap.x],
            [au.y, av.y, -bu.y, -bv.y, -gap.y],
            [au.z, av.z, -bu.z, -bv.z, -gap.z],
            [n.dot(au), n.dot(av), 0.0, 0.0, -n.dot(pa - origin)],
        ];
        let [du, dv, ds, dt] = solve4(m)?;
        let next = [
            inside(e[0], Point2::new(uv[0].x + du, uv[0].y + dv)),
            inside(e[1], Point2::new(uv[1].x + ds, uv[1].y + dt)),
        ];
        if next[0].1 || next[1].1 {
            hits += 1;
            if hits > SIDE_HITS {
                return None;
            }
        }
        uv = [next[0].0, next[1].0];
    }
    let (pa, _, _) = frame(sa, uv[0])?;
    let gap = pa - sb.point(uv[1]);
    (gap.length() <= near).then(|| (pa + gap * -0.5, uv))
}

/// Whether the pin passes over `pair` as near a curve found: one of `branches` runs through
/// the meet of its boxes, the first grown by `tol` (`is_near_curve`, by the curve's tree of
/// boxes). Boxes that do not meet hold no point of the intersection: passed over too.
pub(super) fn passed(pair: &PiecePair, branches: &[Branch], tol: f64) -> bool {
    let Some(region) = pair
        .a
        .bbox
        .expanded(tol)
        .and_then(|a| a.intersect(pair.b.bbox))
    else {
        return true;
    };
    branches.iter().any(|b| {
        let (lo, hi) = b.curve.knot_vector().ends();
        let curve = Curve::Nurbs(Arc::clone(&b.curve));
        Extent1d::new(lo, hi).is_none_or(|over| runs_through(&curve, over, &region, 0.0))
    })
}

/// `p` held inside `e`, and whether it was moved.
fn inside(e: &Extent2d, p: Point2) -> (Point2, bool) {
    let q = Point2::new(
        p.x.clamp(e.x_min(), e.x_max()),
        p.y.clamp(e.y_min(), e.y_max()),
    );
    (q, q != p)
}
