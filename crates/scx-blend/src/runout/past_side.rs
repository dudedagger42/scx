// Written for solidcorex. Apache-2.0.
//! The pin's End refused where its rail runs past its side edge (`end.rs`'s
//! `radius_reaching_side_edge_end`, `ball_touching_on`, `max_ball_over_side_edge`).
//!
//! At a run-out vertex `v`, rail `k` on support `F` that crosses no point of its support's
//! edge `e_k = F ∩ end face` ([`super::Missed::NoCrossing`], or a crossing past the edge's
//! far end) runs past `e_k`'s far end `P` onto the faces beyond. The pin refuses that End
//! naming the radius whose rail still reaches `P`: the ball touching `F` at `P` and the
//! other support `G` (`G`'s surface continued as itself), the root of
//! `dist(P + ρ m_F, G) − ρ` on `(0, r]`, `m_F` `F`'s normal toward the ball and `r` the
//! round's radius at the vertex. Where `P` lies on `G` (the side edge starts and ends on
//! `G`), that ball is 0 at both ends of `e_k` and rises between: the rail misses `e_k`
//! altogether where every ball along it stays below `r`, and the largest of them, less the
//! fit margin, is the radius whose rail still reaches it.

use scx_brep::{Brep, EdgeShape, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::math::EFF_ZERO;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;
use scx_surface::blend::Support;

use super::Missed;
use crate::PlanError;
use crate::plan::Character;
use crate::{Bend, Run};

/// Samples along a side edge whose far end lies back on `G` in the search for the largest
/// ball over it (the pin's `SIDE_EDGE_BALL_SAMPLES`).
const SIDE_EDGE_BALL_SAMPLES: u32 = 48;

/// Golden-section steps for that largest ball (the pin's bound in
/// `max_ball_over_side_edge`).
const BALL_STEPS: usize = 200;

/// Bisection steps for one ball's radius (the pin's bound in `ball_touching_on`).
const RADIUS_STEPS: usize = 100;

/// How many of the blended edge's tolerances the largest ball over a side edge keeps short
/// of its bound (the pin's `FitMargin` in `max_ball_over_side_edge`).
pub(super) const FIT_MARGIN: f64 = 1000.0;

/// The ball touching support `F` at a point and the other support `G`.
#[derive(Debug, Clone, Copy)]
pub(super) struct Ball {
    /// The point lies on `G` (the ball is empty).
    pub(super) on_g: bool,
    /// The ball is smaller than the round's.
    pub(super) within: bool,
    /// Its radius: 0 on `G`, the round's where not within.
    pub(super) rho: f64,
}

/// The surfaces of the ball search: `F`'s (with the side the ball lies on), `G`'s and
/// the round's radius.
pub(super) struct Pair<'a> {
    pub(super) f: &'a Support,
    pub(super) g: &'a Surface,
    pub(super) radius: f64,
    pub(super) on_g_tol: f64,
}

impl Pair<'_> {
    /// The pin's `ball_touching_on`: the ball touching `F` at `p` and `G`.
    pub(super) fn ball(
        &self,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Ball>, Missed> {
        let Some(foot) = foot_on(self.f.surface(), p, budget, stop)? else {
            return Ok(None);
        };
        let Some(n) = self.f.surface().normal(foot.0, [Approach::Above; 2]) else {
            return Ok(None);
        };
        let m = Vec3::from(n) * self.f.side().sign();
        let gap = |rho: f64, budget: &mut Budget| -> Result<Option<f64>, Missed> {
            let c = p + m * rho;
            Ok(foot_on(self.g, c, budget, stop)?.map(|(_, q)| (c - q).length() - rho))
        };
        let (Some(at_lo), Some(at_hi)) = (gap(0.0, budget)?, gap(self.radius, budget)?) else {
            return Ok(None);
        };
        let on_g = at_lo <= self.on_g_tol;
        let within = at_hi < 0.0;
        if on_g || !within {
            let rho = if on_g { 0.0 } else { self.radius };
            return Ok(Some(Ball { on_g, within, rho }));
        }
        let (mut lo, mut hi) = (0.0, self.radius);
        for _ in 0..RADIUS_STEPS {
            if hi - lo <= EFF_ZERO * (1.0 + self.radius) {
                break;
            }
            let mid = 0.5 * (lo + hi);
            let Some(x) = gap(mid, budget)? else {
                return Ok(None);
            };
            if x > 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        Ok(Some(Ball {
            on_g,
            within,
            rho: 0.5 * (lo + hi),
        }))
    }
}

/// The foot of `p` on `s` continued as itself (no domain), with its point.
pub(super) fn foot_on(
    s: &Surface,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(scx_num::vector2d::Point2, Point3)>, Missed> {
    match s.invert(p, None, None, budget, stop) {
        Ok(i) => {
            let foot = i.into_foot();
            Ok(Some((foot.at, foot.point)))
        }
        Err(scx_surface::SurfaceError::Exhausted(x)) => Err(Missed::Exhausted(x)),
        Err(scx_surface::SurfaceError::Stopped) => Err(Missed::Stopped),
        Err(_) => Ok(None),
    }
}

/// The pin's `radius_reaching_side_edge_end`: where rail `k` of `run` at run-out vertex
/// `v` (spine parameter `tv`) runs past the far end `P` of its support's edge on end face
/// `f`, the radius whose rail reaches `P` (module docs); `None` where it does not run past
/// `P`, or the edge, its far end or the round's section there cannot be read (the End
/// then refuses as before). `margin_tol` is the blended edge's tolerance.
#[allow(clippy::too_many_arguments)]
pub(crate) fn fit(
    body: &Brep,
    run: &Run,
    k: usize,
    f: FaceId,
    v: VertexId,
    tv: f64,
    margin_tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, Missed> {
    budget.charge(1).map_err(Missed::Exhausted)?;
    let (Some(&support), Some(&g)) = (run.faces().get(k), run.faces().get(1 - k)) else {
        return Ok(None);
    };
    let supports = run.blend().supports();
    let (Some(sf), Some(sg)) = (supports.get(k), supports.get(1 - k)) else {
        return Ok(None);
    };
    let Some(vertex) = body.vertex(v) else {
        return Ok(None);
    };
    let Some(ek) = vertex.edges().find(|x| {
        let fs: Vec<FaceId> = x.fins().map(|u| u.face).collect();
        fs.contains(&support) && fs.contains(&f)
    }) else {
        return Ok(None);
    };
    let far = if ek.start().id() == v {
        ek.end().id()
    } else {
        ek.start().id()
    };
    // a closed side edge has no separate far end
    if far == v {
        return Ok(None);
    }
    let Some(far_v) = body.vertex(far) else {
        return Ok(None);
    };
    let EdgeShape::Curve { curve, interval } = ek.shape() else {
        return Ok(None);
    };
    let Ok(st) = run
        .blend()
        .station_from(tv, [sf.rail().point(tv), sg.rail().point(tv)])
    else {
        return Ok(None);
    };
    let zone = body.resolution().zone().mm();
    let pair = Pair {
        f: sf,
        g: sg.surface(),
        radius: st.radius(),
        on_g_tol: body
            .face(g)
            .and_then(scx_brep::Face::accuracy)
            .map_or(zone, |a| a.length().mm().max(zone)),
    };
    let far_on_g = far_v.edges().any(|x| x.fins().any(|u| u.face == g));
    let ball = if far_on_g {
        Ball {
            on_g: true,
            within: false,
            rho: 0.0,
        }
    } else {
        let Some(b) = pair.ball(far_v.point(), budget, stop)? else {
            return Ok(None);
        };
        b
    };
    if ball.on_g {
        let over = |t: f64, budget: &mut Budget| -> Result<Option<f64>, Missed> {
            Ok(pair
                .ball(curve.point(t), budget, stop)?
                .and_then(|b| (b.on_g || b.within).then_some(b.rho)))
        };
        return most_over(over, [interval.min(), interval.max()], budget)
            .map(|most| most.map(|m| (m - FIT_MARGIN * margin_tol).max(0.0)));
    }
    Ok(ball.within.then_some(ball.rho))
}

/// The pin's `refuse_end_overflowing_side_edge` (with `ball_touching_at`): where the round
/// of `run` is concave and rail `k` at run-out vertex `v` misses its support's edge `e_k`
/// on end face `f`, an edge of the other convexity (convex), the rail passes over `e_k`
/// and the round would run on past the end face, adding material over it. The radius
/// whose rail still ends on `e_k` is the largest ball touching `F` on `e_k` and the other
/// support `G` ([`Pair::ball`], the round's radius where a ball reaches it), the most over
/// `e_k` and the edges continuing it across seams' vertices
/// ([`crate::chain::across_seam_vertex`]), each by golden section over its interval
/// ([`most_along`]), less the
/// part's own resolution (the pin's `target.tolerance()`: the bound is open). `None` where
/// the End is not that one (a convex round, a side edge of the same convexity), or the
/// edge, its convexity or a ball cannot be read (the End then refuses as before).
#[allow(clippy::too_many_arguments)]
pub(crate) fn overflow(
    body: &Brep,
    run: &Run,
    k: usize,
    f: FaceId,
    v: VertexId,
    tv: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, Missed> {
    budget.charge(1).map_err(Missed::Exhausted)?;
    let (Some(&support), Some(&g)) = (run.faces().get(k), run.faces().get(1 - k)) else {
        return Ok(None);
    };
    let supports = run.blend().supports();
    let (Some(sf), Some(sg)) = (supports.get(k), supports.get(1 - k)) else {
        return Ok(None);
    };
    let Some(vertex) = body.vertex(v) else {
        return Ok(None);
    };
    let Some(ek) = vertex.edges().find(|x| {
        let fs: Vec<FaceId> = x.fins().map(|u| u.face).collect();
        fs.contains(&support) && fs.contains(&f)
    }) else {
        return Ok(None);
    };
    let Ok(st) = run
        .blend()
        .station_from(tv, [sf.rail().point(tv), sg.rail().point(tv)])
    else {
        return Ok(None);
    };
    let radius = st.radius();
    // a concave round's End whose side edge is convex: the pin's `same_convexity_edges`
    // false for a concave blended edge
    let bend = |x: scx_brep::EdgeId, budget: &mut Budget| -> Result<Option<Bend>, Missed> {
        match crate::plan::character(body, x, radius, budget, stop) {
            Ok(Character::Sharp(b)) => Ok(Some(b)),
            Err(PlanError::Exhausted(x)) => Err(Missed::Exhausted(x)),
            Err(PlanError::Stopped) => Err(Missed::Stopped),
            // a smooth edge, or one whose bend is not read: no convexity
            Ok(Character::Smooth) | Err(_) => Ok(None),
        }
    };
    if bend(run.edge(), budget)? != Some(Bend::Concave)
        || bend(ek.id(), budget)? != Some(Bend::Convex)
    {
        return Ok(None);
    }
    let zone = body.resolution().zone().mm();
    let pair = Pair {
        f: sf,
        g: sg.surface(),
        radius,
        on_g_tol: body
            .face(g)
            .and_then(scx_brep::Face::accuracy)
            .map_or(zone, |a| a.length().mm().max(zone)),
    };
    // `e_k` from the vertex on, continued across seams' vertices (the pin's
    // `side_edge_chain_to`, [`crate::chain::side_chain`])
    let steps = crate::chain::side_chain(body, ek.id(), v).unwrap_or_default();
    let chain = core::iter::once(ek.id()).chain(steps.iter().map(|s| s.next));
    let mut most: f64 = 0.0;
    for x in chain {
        let Some(EdgeShape::Curve { curve, interval }) = body.edge(x).map(scx_brep::Edge::shape)
        else {
            return Ok(None);
        };
        let rho = |t: f64, budget: &mut Budget| -> Result<Option<f64>, Missed> {
            Ok(pair.ball(curve.point(t), budget, stop)?.map(|b| b.rho))
        };
        let Some(piece) = most_along(rho, [interval.min(), interval.max()], budget)? else {
            return Ok(None);
        };
        most = most.max(piece);
    }
    Ok(Some((most - zone).max(0.0)))
}

/// The pin's search in `refuse_end_overflowing_side_edge`: the largest `ball(t)` over
/// `[lo, hi]` by golden section from the whole interval (at most [`BALL_STEPS`] steps), read
/// at the last bracket's middle; `None` where a ball cannot be read.
fn most_along(
    mut ball: impl FnMut(f64, &mut Budget) -> Result<Option<f64>, Missed>,
    [lo, hi]: [f64; 2],
    budget: &mut Budget,
) -> Result<Option<f64>, Missed> {
    let gold = 0.5 * (5.0_f64.sqrt() - 1.0);
    let (mut a, mut b) = (lo, hi);
    let (mut c, mut d) = (b - gold * (b - a), a + gold * (b - a));
    let (Some(mut at_c), Some(mut at_d)) = (ball(c, budget)?, ball(d, budget)?) else {
        return Ok(None);
    };
    for _ in 0..BALL_STEPS {
        if b - a <= EFF_ZERO * (1.0 + (hi - lo)) {
            break;
        }
        if at_c >= at_d {
            (b, d, at_d) = (d, c, at_c);
            c = b - gold * (b - a);
            let Some(x) = ball(c, budget)? else {
                return Ok(None);
            };
            at_c = x;
        } else {
            (a, c, at_c) = (c, d, at_d);
            d = a + gold * (b - a);
            let Some(x) = ball(d, budget)? else {
                return Ok(None);
            };
            at_d = x;
        }
    }
    ball(0.5 * (a + b), budget)
}

/// The pin's `max_ball_over_side_edge` search: the largest `ball(t)` over `[a, b]`, from
/// [`SIDE_EDGE_BALL_SAMPLES`] samples refined by golden section around the largest;
/// `None` where any probe reaches the round's radius (`ball` is `None`) or none is
/// positive.
fn most_over(
    mut ball: impl FnMut(f64, &mut Budget) -> Result<Option<f64>, Missed>,
    [lo, hi]: [f64; 2],
    budget: &mut Budget,
) -> Result<Option<f64>, Missed> {
    let at = |i: u32| lo + (hi - lo) * (f64::from(i) / f64::from(SIDE_EDGE_BALL_SAMPLES));
    let (mut best_i, mut best) = (0_u32, 0.0_f64);
    for i in 1..SIDE_EDGE_BALL_SAMPLES {
        let Some(rho) = ball(at(i), budget)? else {
            return Ok(None);
        };
        if rho > best {
            (best_i, best) = (i, rho);
        }
    }
    if best_i == 0 || best <= 0.0 {
        return Ok(None);
    }
    let gold = 0.5 * (5.0_f64.sqrt() - 1.0);
    let (mut a, mut b) = (at(best_i.saturating_sub(1)), at(best_i + 1));
    let (mut c, mut d) = (b - gold * (b - a), a + gold * (b - a));
    let (Some(mut at_c), Some(mut at_d)) = (ball(c, budget)?, ball(d, budget)?) else {
        return Ok(None);
    };
    let mut most = best.max(at_c).max(at_d);
    for _ in 0..BALL_STEPS {
        if b - a <= EFF_ZERO * (1.0 + (hi - lo).abs()) {
            break;
        }
        if at_c >= at_d {
            (b, d, at_d) = (d, c, at_c);
            c = b - gold * (b - a);
            let Some(rho) = ball(c, budget)? else {
                return Ok(None);
            };
            at_c = rho;
        } else {
            (a, c, at_c) = (c, d, at_d);
            d = a + gold * (b - a);
            let Some(rho) = ball(d, budget)? else {
                return Ok(None);
            };
            at_d = rho;
        }
        most = most.max(at_c).max(at_d);
    }
    let Some(mid) = ball(0.5 * (a + b), budget)? else {
        return Ok(None);
    };
    Ok(Some(most.max(mid)))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_largest_ball_over_an_edge_is_its_peak() {
        let mut budget = Budget::unlimited();
        // 0 at both ends, rising to 0.3 at t = 0.37
        let ball = |t: f64, _: &mut Budget| Ok(Some(0.3 - 2.0 * (t - 0.37) * (t - 0.37)));
        let most = most_over(ball, [0.0, 1.0], &mut budget).ok().flatten();
        assert!(most.is_some_and(|m| (m - 0.3).abs() < 1e-12), "{most:?}");
    }

    #[test]
    fn a_probe_reaching_the_radius_finds_no_largest_ball() {
        let mut budget = Budget::unlimited();
        let ball = |t: f64, _: &mut Budget| Ok((t < 0.5).then_some(t));
        assert_eq!(most_over(ball, [0.0, 1.0], &mut budget), Ok(None));
    }
}
