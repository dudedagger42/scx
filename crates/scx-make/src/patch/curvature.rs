// Written for solidcorex. Apache-2.0.
//! The curvature jump across an n-sided patch's sides, bounded: the normal curvature in the
//! direction across each side, square to it in the tangent plane, enclosed by interval
//! partials over pieces of the side and compared with the neighbour's (zero for every
//! [`Neighbour`] kind) or with the next patch's (research 80 `BL14c`).
//!
//! With `T` the derivative along the side and `C` the one across, `n = S_u x S_v`, the
//! direction `d = |T|^2 C - (C . T) T` lies in the tangent plane square to `T`, with
//! `|d|^2 = |T|^2 |n|^2`, so the normal curvature along it is
//! `n . ((C . T)^2 S_TT - 2 (C . T) |T|^2 S_TC + |T|^4 S_CC) / (|n|^3 |T|^2)` (do Carmo
//! §3-3, the second fundamental form over the first), the same for `-T` and `-C`: only the
//! sign of `n` matters, and where two patches' normals face apart one's is negated.

use scx_num::budget::{Budget, Stop};
use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_nurbs_surface::{About, EnclosureCause, NurbsSurface, NurbsSurfaceError, ParamAxis};

use super::join::Edge;
use super::{CurvatureJump, Neighbour, PatchError};

/// How many times a piece of a side is halved before its bound is taken as it stands.
const MAX_DEPTH: u32 = 8;

/// A piece's bound is taken once it is within this factor of the largest measured jump
/// (plus [`SLACK`]); a wider one is halved.
const NEAR: f64 = 1.125;

/// The absolute slack (1/mm) in a piece's bound against the measured jump: a millionth of
/// a 1 mm radius's curvature.
const SLACK: f64 = 1e-6;

/// A straight run of a patch's side: the parameter `along` it over a range at the fixed
/// value `at` of the other.
#[derive(Clone, Copy)]
struct Run {
    along: ParamAxis,
    at: f64,
}

impl Run {
    /// The parameter point at `t` along it.
    const fn uv(self, t: f64) -> [f64; 2] {
        match self.along {
            ParamAxis::U => [t, self.at],
            ParamAxis::V => [self.at, t],
        }
    }

    /// The parameter box over `t` along it.
    const fn boxed(self, t: Ivl) -> [Ivl; 2] {
        let at = Ivl::new(self.at, self.at);
        match self.along {
            ParamAxis::U => [t, at],
            ParamAxis::V => [at, t],
        }
    }

    /// The partial orders `(a, b)` of `S_T`, `S_C`, `S_TT`, `S_TC` and `S_CC`.
    const fn orders(self) -> [(usize, usize); 5] {
        match self.along {
            ParamAxis::U => [(1, 0), (0, 1), (2, 0), (1, 1), (0, 2)],
            ParamAxis::V => [(0, 1), (1, 0), (0, 2), (1, 1), (2, 0)],
        }
    }
}

/// The jump between `patch`'s normal curvature across its outer side `edge` (`Bottom`, in
/// `u` at the least `v`; `Right`, in `v` at the greatest `u`) and `neighbour`'s
/// ([`Neighbour::cross_curvature`]). The side is cut at the patch's knots and each piece's
/// curvature enclosed ([`enclose`]); a piece whose bound is past the largest jump measured
/// at the pieces' middles by more than an eighth (and [`SLACK`]) is halved, at most
/// [`MAX_DEPTH`] times, and taken as it stands after. Each piece is one unit of `budget` and
/// polls `stop`. [`CurvatureJump::Unbounded`] where a piece has no finite enclosure at the
/// last depth.
pub(super) fn outer_jump(
    patch: &NurbsSurface<3>,
    edge: Edge,
    neighbour: &Neighbour,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<CurvatureJump, PatchError> {
    let d = patch.domain();
    let (run, lo, hi) = match edge {
        Edge::Bottom => (
            Run {
                along: ParamAxis::U,
                at: d.y_min(),
            },
            d.x_min(),
            d.x_max(),
        ),
        Edge::Right => (
            Run {
                along: ParamAxis::V,
                at: d.x_max(),
            },
            d.y_min(),
            d.y_max(),
        ),
        Edge::Start | Edge::Top => return Err(super::defect("an outer side's edge")),
    };
    // never reached for a cone or a sphere: the only caller, `n_sided_curvature`, refuses
    // them (`PatchUnsupported::CurvedNeighbour`) before any patch is made
    let theirs = neighbour
        .cross_curvature()
        .ok_or(super::defect("a curved neighbour's cross curvature"))?;
    let cuts = cut(lo, hi, patch.knots(run.along));
    search(
        &cuts,
        |t| Ok((curvature(patch, run, t)? - theirs).abs()),
        |a, b| {
            Ok(enclose(patch, run, Ivl::new(a, b))?.map(|k| (k - Ivl::new(theirs, theirs)).mag()))
        },
        budget,
        stop,
    )
}

/// The jump between the normal curvatures across the inner side `this(0, t) =
/// before(1 - t, 1)`, `t` in `[0, 1]`, of the two patches on it: the side cut at both
/// patches' knots and searched as [`outer_jump`]'s. Where the two normals face apart at
/// the side's middle, `before`'s curvature is negated (taken against `this`'s normal).
pub(super) fn inner_jump(
    this: &NurbsSurface<3>,
    before: &NurbsSurface<3>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<CurvatureJump, PatchError> {
    let ours = Run {
        along: ParamAxis::V,
        at: 0.0,
    };
    let theirs = Run {
        along: ParamAxis::U,
        at: 1.0,
    };
    let facing = normal(this, ours.uv(0.5))?.dot(normal(before, theirs.uv(0.5))?);
    let sign = if facing < 0.0 { -1.0 } else { 1.0 };
    let mut knots: Vec<f64> = this.knots(ParamAxis::V).to_vec();
    knots.extend(before.knots(ParamAxis::U).iter().map(|&k| 1.0 - k));
    let cuts = cut(0.0, 1.0, &knots);
    search(
        &cuts,
        |t| Ok((curvature(this, ours, t)? - sign * curvature(before, theirs, 1.0 - t)?).abs()),
        |a, b| {
            let back = Ivl::new(1.0, 1.0) - Ivl::new(a, b);
            let back = Ivl::new(back.lo.max(0.0), back.hi.min(1.0));
            let (Some(p), Some(q)) = (
                enclose(this, ours, Ivl::new(a, b))?,
                enclose(before, theirs, back)?,
            ) else {
                return Ok(None);
            };
            Ok(Some((p - Ivl::new(sign, sign) * q).mag()))
        },
        budget,
        stop,
    )
}

/// `[lo, hi]` cut at the values of `knots` inside it, in order.
fn cut(lo: f64, hi: f64, knots: &[f64]) -> Vec<f64> {
    let mut cuts: Vec<f64> = vec![lo, hi];
    cuts.extend(knots.iter().copied());
    cuts.retain(|&t| (lo..=hi).contains(&t));
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    cuts
}

/// The search over the pieces between `cuts`: each piece measured at its middle
/// (`measure`) and bounded (`bound`, `None` where it has no finite enclosure), halved while
/// its bound is past [`NEAR`] times the largest measurement and [`SLACK`] or missing, at most
/// [`MAX_DEPTH`] times.
fn search(
    cuts: &[f64],
    measure: impl Fn(f64) -> Result<f64, PatchError>,
    bound: impl Fn(f64, f64) -> Result<Option<f64>, PatchError>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<CurvatureJump, PatchError> {
    // The middles first, so every piece's bound is judged against the whole side's.
    let mut sampled = 0.0_f64;
    for w in cuts.windows(2) {
        if let [a, b] = *w
            && a < b
        {
            sampled = sampled.max(measure(0.5 * (a + b))?);
        }
    }
    let mut pieces: Vec<(f64, f64, u32)> = cuts
        .windows(2)
        .rev()
        .filter_map(|w| match *w {
            [a, b] if a < b => Some((a, b, 0)),
            _ => None,
        })
        .collect();
    let (mut proved, mut open) = (0.0_f64, false);
    while let Some((a, b, depth)) = pieces.pop() {
        budget.charge(1).map_err(PatchError::Exhausted)?;
        if stop.is_set() {
            return Err(PatchError::Stopped);
        }
        let m = 0.5 * (a + b);
        if depth > 0 {
            sampled = sampled.max(measure(m)?);
        }
        let got = bound(a, b)?;
        let near = got.is_some_and(|g| g <= NEAR * sampled + SLACK);
        match got {
            Some(g) if near => proved = proved.max(g),
            _ if depth < MAX_DEPTH && a < m && m < b => {
                pieces.push((m, b, depth + 1));
                pieces.push((a, m, depth + 1));
            }
            Some(g) => proved = proved.max(g),
            None => open = true,
        }
    }
    Ok(if open {
        CurvatureJump::Unbounded { sampled }
    } else {
        CurvatureJump::Within {
            jump: proved.max(sampled),
            sampled,
        }
    })
}

/// The side of the parameter an evaluation at `t` reads: from inside the domain.
fn side(t: f64) -> Approach {
    if t >= 1.0 {
        Approach::Below
    } else {
        Approach::Above
    }
}

/// The normal `S_u x S_v` at `uv`.
fn normal(s: &NurbsSurface<3>, uv: [f64; 2]) -> Result<Vec3, PatchError> {
    let j = s
        .jet::<1>(uv, [side(uv[0]), side(uv[1])])
        .map_err(PatchError::Surface)?;
    let (Some(su), Some(sv)) = (j.get(1, 0), j.get(0, 1)) else {
        return Err(super::defect("a first partial"));
    };
    Ok(Vec3::from_array(su).cross(Vec3::from_array(sv)))
}

/// The normal curvature across `run` at `t`, against `S_u x S_v`; 0 where the normal or
/// the side's tangent vanishes (a measurement, never a bound).
fn curvature(s: &NurbsSurface<3>, run: Run, t: f64) -> Result<f64, PatchError> {
    let uv = run.uv(t);
    let j = s
        .jet::<2>(uv, [side(uv[0]), side(uv[1])])
        .map_err(PatchError::Surface)?;
    let mut d = [Vec3::new(0.0, 0.0, 0.0); 5];
    for (slot, (a, b)) in d.iter_mut().zip(run.orders()) {
        *slot = Vec3::from_array(j.get(a, b).ok_or(super::defect("a partial"))?);
    }
    let [st, sc, stt, stc, scc] = d;
    let (su, sv) = match run.along {
        ParamAxis::U => (st, sc),
        ParamAxis::V => (sc, st),
    };
    let n = su.cross(sv);
    let (ct, tt) = (sc.dot(st), st.dot(st));
    let len = n.length();
    let den = len * len * len * tt;
    if !(den > 0.0 && den.is_finite()) {
        return Ok(0.0);
    }
    let q = stt * (ct * ct) - stc * (2.0 * ct * tt) + scc * (tt * tt);
    Ok(n.dot(q) / den)
}

/// The normal curvature across `run` at every `t` in `range`, against `S_u x S_v`, enclosed
/// by the interval partials over the range ([`NurbsSurface::partials_over`]); `None` where
/// the weights, the normal or the tangent are not proved away from zero there, or the
/// enclosure is not finite.
fn enclose(s: &NurbsSurface<3>, run: Run, range: Ivl) -> Result<Option<Ivl>, PatchError> {
    let j = match s.partials_over::<2>(run.boxed(range), 0, About::Middle) {
        Ok(j) => j,
        Err(NurbsSurfaceError::Enclosure(EnclosureCause::WeightsNotPositive { .. })) => {
            return Ok(None);
        }
        Err(e) => return Err(PatchError::Surface(e)),
    };
    let mut d = [Vec3::new(Ivl::new(0.0, 0.0), Ivl::new(0.0, 0.0), Ivl::new(0.0, 0.0)); 5];
    for (slot, (a, b)) in d.iter_mut().zip(run.orders()) {
        *slot = Vec3::from_array(j.get(a, b).ok_or(super::defect("a partial's enclosure"))?);
    }
    let [st, sc, stt, stc, scc] = d;
    let (su, sv) = match run.along {
        ParamAxis::U => (st, sc),
        ParamAxis::V => (sc, st),
    };
    let n = su.cross(sv);
    let (ct, tt) = (sc.dot(st), st.dot(st));
    let len = n.norm();
    let den = len * len * len * tt;
    if !(den.lo > 0.0 && den.is_finite()) {
        return Ok(None);
    }
    let two = Ivl::new(2.0, 2.0);
    let q = add(
        add(
            stt.map(|x| x * (ct * ct)),
            stc.map(|x| Ivl::new(0.0, 0.0) - x * (two * ct * tt)),
        ),
        scc.map(|x| x * (tt * tt)),
    );
    let k = n.dot(q) / den;
    Ok(k.is_finite().then_some(k))
}

/// `a + b`, enclosed.
fn add(a: Vec3<Ivl>, b: Vec3<Ivl>) -> Vec3<Ivl> {
    Vec3::new(a.x + b.x, a.y + b.y, a.z + b.z)
}
