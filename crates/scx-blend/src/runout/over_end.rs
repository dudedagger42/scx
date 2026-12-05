// Written for solidcorex. Apache-2.0.
//! The pin's End refused where its rail passes over the end face it ends on
//! (`end.rs`'s `largest_ball_ending_on_end_face`, SolidCraft #19454).
//!
//! A run-out rail `k` on support `F` ends where it crosses the end face `E`'s surface. The
//! ball touching `F` there touches it on the curve `C` in which `E`'s surface crosses `F`'s,
//! which leaves the vertex along the blended edge's side. So the rail of a round of radius
//! `r` ends on `E` only where a ball touching `F` on `C`, and the other support `G`, has
//! radius `r`. Where `E` falls away under the round (a ridge between `G` and `E`, `E` the
//! shallower) those balls stay small: the largest of them over `C`, as far as `C` lies on
//! the face `F`, is the largest round whose rail still ends on `E`, and the End is refused
//! naming it less the fit margin.
//!
//! `C` is walked from the vertex in steps of a forty-eighth of the blended edge's length, at
//! most [`WALK_STEPS`], each point solved on both surfaces. The rail is judged only where
//! the walk comes to `C`'s end on `F`: `C` leaves `F` across its rim (the last point on `F`
//! found by bisection, on the rim) or comes back onto `G`. Where the ball at a point is the
//! round's (its rail does end on `E`), the steps run out, or a solve fails inside `F`, the
//! walk has not seen all of `C` and nothing is judged. The largest ball walked is refined by
//! golden section over the two steps about it. Between the points walked the ball is not
//! enclosed: a larger one between them is not seen, which can only name a smaller size than
//! the largest that ends on `E`.

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, UvSide, VertexId};
use scx_curve::{CurveError, Inversion};
use scx_num::budget::{Budget, Stop};
use scx_num::math::EFF_ZERO;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;
use scx_surface::blend::Section;

use super::Missed;
use super::past_side::{FIT_MARGIN, Pair, foot_on};
use crate::Run;

/// The most steps of the walk along `C`, each a forty-eighth of the blended edge's length,
/// so twice that length (the pin's `END_FACE_WALK_STEPS`).
const WALK_STEPS: usize = 96;

/// The steps of the blended edge's length (the pin's polygon of sixteen chords) and of
/// its walk (the pin's forty-eighth).
const LENGTH_CHORDS: u32 = 16;
const WALK_PARTS: f64 = 48.0;

/// The most steps of each solve: a point on both surfaces, the bisection to `F`'s rim and
/// the golden section about the largest ball (the pin's `END_FACE_SOLVE_STEPS`).
const SOLVE_STEPS: usize = 60;

/// The ball at a point of `C` (the pin's `CrossingBall`).
enum AtC {
    /// Its radius, below the round's and the margin.
    Radius(f64),
    /// As large as the round and the margin, or larger: the round's rail reaches `C`.
    Reaches,
    /// The point lies on `G`: `C` is back on the blended edge.
    OnOtherFace,
    /// Not solved.
    Unknown,
}

/// The walk's surfaces, faces and tolerances.
struct Walk<'a> {
    body: &'a Brep,
    f: &'a Surface,
    e: &'a Surface,
    face: FaceId,
    pair: Pair<'a>,
    tol: f64,
    zone: f64,
}

impl Walk<'_> {
    /// The point of `C` nearest `guess` and `C`'s direction there: a Newton step onto both
    /// tangent planes each time (the pin's `on_both`).
    fn on_both(
        &self,
        guess: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(Point3, Vec3)>, Missed> {
        let mut p = guess;
        for _ in 0..SOLVE_STEPS {
            let (Some((uf, a)), Some((ue, b))) = (
                foot_on(self.f, p, budget, stop)?,
                foot_on(self.e, p, budget, stop)?,
            ) else {
                return Ok(None);
            };
            let (Some(nf), Some(ne)) = (
                self.f.normal(uf, [Approach::Above; 2]),
                self.e.normal(ue, [Approach::Above; 2]),
            ) else {
                return Ok(None);
            };
            let (nf, ne) = (Vec3::from(nf), Vec3::from(ne));
            if (a - p).length() <= self.tol && (b - p).length() <= self.tol {
                return Ok(Some((a, nf.cross(ne))));
            }
            let c = nf.dot(ne);
            let det = 1.0 - c * c;
            if det <= EFF_ZERO {
                return Ok(None);
            }
            let (to_f, to_e) = ((a - p).dot(nf), (b - p).dot(ne));
            p = p + nf * ((to_f - c * to_e) / det) + ne * ((to_e - c * to_f) / det);
        }
        Ok(None)
    }

    /// Where a point of `F`'s surface lies against the face `F`: `None` off it, `Some(true)`
    /// on its rim (within the zone of one of its edges, or where its region cannot tell),
    /// `Some(false)` inside it.
    fn on_face(&self, p: Point3, budget: &mut Budget, stop: &Stop) -> Result<Option<bool>, Missed> {
        let Some(face) = self.body.face(self.face) else {
            return Ok(None);
        };
        for u in face.uses() {
            let edge = u.edge();
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                continue;
            };
            // the foot over the edge's own span only: an arc's circle runs on past it
            match curve.invert_within(p, Some(interval), budget, stop) {
                Ok(Inversion::Inside(foot))
                    if foot.distance <= self.zone && interval.contains_value(foot.at, 0.0) =>
                {
                    return Ok(Some(true));
                }
                Err(CurveError::Exhausted(x)) => return Err(Missed::Exhausted(x)),
                Err(CurveError::Stopped) => return Err(Missed::Stopped),
                Ok(_) | Err(_) => {}
            }
        }
        let Some((uv, _)) = foot_on(self.f, p, budget, stop)? else {
            return Ok(None);
        };
        Ok(match crate::trace::side_on(face, uv, None) {
            Ok(UvSide::Inside) => Some(false),
            Ok(UvSide::Near) => Some(true),
            Ok(UvSide::Outside) | Err(_) => None,
        })
    }

    /// The ball touching `F` at `p` and `G`, judged up to the round's and the margin.
    fn ball(&self, p: Point3, budget: &mut Budget, stop: &Stop) -> Result<AtC, Missed> {
        Ok(match self.pair.ball(p, budget, stop)? {
            Some(b) if b.on_g => AtC::OnOtherFace,
            Some(b) if !b.within => AtC::Reaches,
            Some(b) => AtC::Radius(b.rho),
            None => AtC::Unknown,
        })
    }
}

/// The pin's `largest_ball_ending_on_end_face` for rail `k` of `run`, which ran out at vertex
/// `v` (spine parameter `tv`) of blended edge `e` without crossing end face `f`'s surface:
/// the largest round whose rail still ends on `f`, less the fit margin (`margin_tol` the
/// blended edge's tolerance), where `f` falls away under the round (module docs). `None`
/// where nothing is judged: `f` a support, a chamfer, a round whose radii differ, the walk not seeing
/// all of `C`, or the round's rail reaching `C`.
#[allow(clippy::too_many_arguments, clippy::too_many_lines)] // one judgement: the lookups, the walk, the two refinements
pub(crate) fn fit(
    body: &Brep,
    run: &Run,
    e: EdgeId,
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
    if f == support || f == g {
        return Ok(None);
    }
    let supports = run.blend().supports();
    let (Some(sf), Some(sg)) = (supports.get(k), supports.get(1 - k)) else {
        return Ok(None);
    };
    let (Some(edge), Some(vertex), Some(end)) = (body.edge(e), body.vertex(v), body.face(f)) else {
        return Ok(None);
    };
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(None);
    };
    // a round (the pin's constant offsets: not a chamfer's distances): one radius on both
    // sides
    if run.blend().section() != Section::Circle {
        return Ok(None);
    }
    let Ok(st) = run
        .blend()
        .station_from(tv, [sf.rail().point(tv), sg.rail().point(tv)])
    else {
        return Ok(None);
    };
    let [o0, o1] = st.offsets();
    let radius = st.radius();
    if radius <= 0.0 || (o0.abs() - o1.abs()).abs() > EFF_ZERO * (1.0 + radius) {
        return Ok(None);
    }
    // the blended edge's length, a polygon of sixteen chords, and its way from the vertex
    let start = vertex.point();
    let (lo, hi) = (interval.min(), interval.max());
    let at = |i: u32| curve.point(lo + (hi - lo) * f64::from(i) / f64::from(LENGTH_CHORDS));
    let (first, last) = (at(0), at(LENGTH_CHORDS));
    let length: f64 = (1..=LENGTH_CHORDS)
        .map(|i| (at(i) - at(i - 1)).length())
        .sum();
    if length.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
        return Ok(None);
    }
    let from_start = (first - start).length() <= (last - start).length();
    let inward = curve.point(if from_start {
        lo + 1e-3 * (hi - lo)
    } else {
        hi - 1e-3 * (hi - lo)
    }) - start;
    let step = length / WALK_PARTS;
    let zone = body.resolution().zone().mm();
    let margin = FIT_MARGIN * margin_tol;
    let most_judged = radius + margin;
    let walk = Walk {
        body,
        f: sf.surface(),
        e: end.surface(),
        face: support,
        pair: Pair {
            f: sf,
            g: sg.surface(),
            radius: most_judged,
            on_g_tol: body
                .face(g)
                .and_then(scx_brep::Face::accuracy)
                .map_or(zone, |a| a.length().mm().max(zone)),
        },
        // the pin's 1e-3 of the body's tolerance
        tol: 1e-3 * zone,
        zone,
    };
    let Some((mut p, along)) = walk.on_both(start, budget, stop)? else {
        return Ok(None);
    };
    let Some(mut d) = along.normalized().map(|u| *u) else {
        return Ok(None);
    };
    if d.dot(inward) < 0.0 {
        d = -d;
    }
    let mut walked = vec![(p, 0.0_f64)];
    let (mut reached, mut ended) = (false, false);
    // the step that left F, or that no point of C was solved at
    let mut left: Option<Point3> = None;
    for _ in 0..WALK_STEPS {
        let ahead = p + d * step;
        let Some((q, along)) = walk.on_both(ahead, budget, stop)? else {
            left = Some(ahead);
            break;
        };
        if walk.on_face(q, budget, stop)?.is_none() {
            left = Some(q);
            break;
        }
        match walk.ball(q, budget, stop)? {
            AtC::Reaches => {
                reached = true;
                break;
            }
            AtC::OnOtherFace => {
                ended = true;
                break;
            }
            AtC::Unknown => break,
            AtC::Radius(rho) => walked.push((q, rho)),
        }
        let Some(mut u) = along.normalized().map(|u| *u) else {
            break;
        };
        if u.dot(d) < 0.0 {
            u = -u;
        }
        p = q;
        d = u;
    }
    if reached {
        return Ok(None);
    }
    // the last point of C on F before the step past it: C ends there only on F's rim
    if let Some(off) = left {
        let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
        let mut last = None;
        for _ in 0..SOLVE_STEPS {
            let mid = 0.5 * (lo + hi);
            let on = match walk.on_both(p + (off - p) * mid, budget, stop)? {
                Some((q, _)) => walk.on_face(q, budget, stop)?.map(|rim| (q, rim)),
                None => None,
            };
            if on.is_some() {
                lo = mid;
                last = on;
            } else {
                hi = mid;
            }
        }
        match last {
            Some((q, rim)) => match walk.ball(q, budget, stop)? {
                AtC::Reaches => return Ok(None),
                AtC::Radius(rho) => {
                    walked.push((q, rho));
                    ended = rim;
                }
                AtC::OnOtherFace => ended = true,
                AtC::Unknown => {}
            },
            None => ended = walk.on_face(p, budget, stop)? == Some(true),
        }
    }
    // a walk that ran out of steps, or stopped inside F, has not seen all of C
    if !ended || walked.len() < 2 {
        return Ok(None);
    }
    let (mut at_i, mut most) = (0, 0.0_f64);
    for (i, &(_, rho)) in walked.iter().enumerate() {
        if rho > most {
            (at_i, most) = (i, rho);
        }
    }
    // an inner largest ball: golden section over the two chords about it
    if let (Some(&(before, _)), Some(&(here, _)), Some(&(after, _))) = (
        at_i.checked_sub(1).and_then(|i| walked.get(i)),
        walked.get(at_i),
        walked.get(at_i + 1),
    ) {
        let mut reaches = false;
        let mut rho_at = |x: f64, budget: &mut Budget| -> Result<Option<f64>, Missed> {
            let guess = if x < 0.0 {
                here + (before - here) * -x
            } else {
                here + (after - here) * x
            };
            let Some((q, _)) = walk.on_both(guess, budget, stop)? else {
                return Ok(None);
            };
            if walk.on_face(q, budget, stop)?.is_none() {
                return Ok(None);
            }
            Ok(match walk.ball(q, budget, stop)? {
                AtC::Reaches => {
                    reaches = true;
                    Some(most_judged)
                }
                AtC::Radius(rho) => Some(rho),
                AtC::OnOtherFace | AtC::Unknown => None,
            })
        };
        let gold = 0.5 * (5.0_f64.sqrt() - 1.0);
        let (mut a, mut b) = (-1.0_f64, 1.0_f64);
        let mut c = b - gold * (b - a);
        let mut x = a + gold * (b - a);
        let (mut at_c, mut at_x) = (rho_at(c, budget)?, rho_at(x, budget)?);
        for _ in 0..SOLVE_STEPS {
            let (Some(rc), Some(rx)) = (at_c, at_x) else {
                break;
            };
            most = most.max(rc).max(rx);
            if rc >= rx {
                (b, x, at_x) = (x, c, at_c);
                c = b - gold * (b - a);
                at_c = rho_at(c, budget)?;
            } else {
                (a, c, at_c) = (c, x, at_x);
                x = a + gold * (b - a);
                at_x = rho_at(x, budget)?;
            }
        }
        if reaches {
            return Ok(None);
        }
    }
    if most >= most_judged {
        return Ok(None);
    }
    let fit = most - margin;
    Ok((fit > 0.0).then_some(fit))
}
