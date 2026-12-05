// Written for solidcorex. Apache-2.0.
//! The two passes that take the exporter shapes the model needs completed (74 §62): an edge
//! through a pole of its face's sphere or cone is split there, and a face on a periodic
//! surface that the file leaves without a seam is given one.
//!
//! The kernel keeps every loop closed in uv (07 §3 rule 5); ISO 10303-42 asks no seam of an
//! `ADVANCED_FACE`, and allows a `VERTEX_LOOP` bound. So the read completes the topology:
//!
//! - **Poles.** Each edge of a face on a sphere or a cone whose closed-form pcurve refuses
//!   with [`PcurveError::CrossesPole`] inside its interval is split there, in every face
//!   that uses it (the pieces keep the file's entity); the writer's collapsed edge then
//!   joins the pieces at the pole.
//! - **Seams.** On a face with no edge used twice, each loop's pcurves are lifted into one
//!   chain about the surface's natural normal and its turns counted per periodic direction.
//!   A sphere bounded by points alone is given a meridian from pole to pole; one loop that
//!   winds once round a sphere's or a cone's axis is joined to the pole on the face's side;
//!   two loops that wind once each, opposite ways in one direction, are joined to each
//!   other along an iso line (split at the crossing where the second has no vertex there).
//!   A ring torus face with no bounds at all is the whole torus and gets both its seams.
//!   The seam is an edge of the face's entity that is not the file's. Any other shape waits
//!   ([`Waits::Seamless`]), and a `VERTEX_LOOP` no seam took waits ([`Waits::VertexLoop`]).

use core::f64::consts::{FRAC_PI_2, PI};
use scx_brep::{Draft, EdgeGeom, EdgeId, EdgeShape, FaceRecord, ShellId, VertexId, VertexRecord};
use scx_curve::{ChartKind, Circle, Curve, Curve2, Line, OnChart};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Boundary, NurbsSurface, ParamAxis};
use scx_surface::{PcurveError, Pole, Sphere, Surface, pcurve_of};
use std::sync::Arc;

use super::{Assembler, EdgeIn, Result, reversed};
use crate::import::{BuildError, Waits};

mod slit;

/// The most splits at poles one face makes: a curve meets a sphere's axis at most twice a
/// turn, so a few turns' worth; past it the writer refuses with its cause.
const MAX_SPLITS: usize = 8;
/// The largest distance of a vertex from its surface a seam's start is moved across (the
/// pin's `MAX_TOLERANCE`, the largest tolerance its record takes), in mm.
const MAX_TOLERANCE: f64 = 1.0;
/// Steps per use in a lifted chain (the pin's `SAMPLES`, `assembly::seams`).
const STEPS: usize = 16;
/// The most rulings a band's seam through its other loops tries (the pin's 100).
const MAX_RULINGS: usize = 100;

fn co(p: Point2, k: usize) -> f64 {
    if k == 0 { p.x } else { p.y }
}

fn with(p: Point2, k: usize, c: f64) -> Point2 {
    if k == 0 {
        Point2 { x: c, y: p.y }
    } else {
        Point2 { x: p.x, y: c }
    }
}

/// The surface's poles (a sphere's two, a cone's apex, a horn torus's one, and each end in
/// `v` of a NURBS surface closed round `u` that is one point).
fn poles(surface: &Surface) -> Vec<Pole> {
    match surface {
        Surface::Sphere(s) => s.poles().to_vec(),
        Surface::Cone(c) => vec![c.pole()],
        Surface::Torus(t) => t.pole().into_iter().collect(),
        Surface::Nurbs(n) => nurbs_poles(surface, n),
        _ => Vec::new(),
    }
}

/// The poles of a NURBS surface closed round `u` (the pin's `spline_axis_in` pole: an end of
/// the other parameter where the surface's points across the closed one are one point): each
/// end in `v` whose side [`Surface::collapsed_side`] proves one point, to rounding, from its
/// control points rather than the pin's 8 samples at `1e-9` relative. A surface closed round
/// `v` only has its poles at ends in `u`, which [`Pole`] (a `v`) cannot name: none.
fn nurbs_poles(surface: &Surface, n: &NurbsSurface<3>) -> Vec<Pole> {
    if n.period(ParamAxis::U).is_none() || n.period(ParamAxis::V).is_some() {
        return Vec::new();
    }
    let (lo, hi) = n.knot_vector(ParamAxis::V).ends();
    let u = n.knot_vector(ParamAxis::U).ends().0;
    [(Boundary::VMin, lo), (Boundary::VMax, hi)]
        .into_iter()
        .filter(|&(side, _)| surface.collapsed_side(side))
        .map(|(_, v)| Pole {
            v,
            point: surface.point(Point2 { x: u, y: v }),
        })
        .collect()
}

/// One use of a loop, its pcurve sampled and lifted into the loop's chain.
struct Use {
    edge: EdgeId,
    /// The vertex it leaves.
    start: VertexId,
    /// The pcurve: the closed form, or on a NURBS surface with none ([`Self::exact`] false)
    /// the polyline through the feet of the samples ([`feet`]).
    pc: Curve2,
    /// Whether `pc` is the closed form; else a point between samples is refined by
    /// [`Assembler::foot_crossing`].
    exact: bool,
    /// The whole periods added to the pcurve to continue the chain.
    shift: Vec2,
    /// The curve's parameters at the samples, in the use's direction.
    ts: Vec<f64>,
    /// The lifted samples.
    pts: Vec<Point2>,
}

impl Use {
    fn first(&self) -> Option<Point2> {
        self.pts.first().copied()
    }

    fn at(&self, t: f64) -> Point2 {
        self.pc.point(t) + self.shift
    }

    /// Whether its crossings of an iso line in each periodic direction of `pers` are read
    /// from the closed form ([`turns_of`]), not from its samples.
    fn closed(&self, pers: [Option<f64>; 2]) -> bool {
        let (Some(&first), Some(&last)) = (self.ts.first(), self.ts.last()) else {
            return false;
        };
        let (lo, hi) = (first.min(last), first.max(last));
        self.exact
            && (0..2).all(|k| {
                pers.get(k).copied().flatten().is_none() || turns_of(&self.pc, k, lo, hi).is_some()
            })
    }
}

/// A loop as one lifted chain.
struct Lifted {
    uses: Vec<Use>,
    /// Whole turns in `u` and in `v` (zero for a loop through a pole, where `u` jumps).
    turns: [i64; 2],
}

/// A seam to add: from `va` (a vertex of loop `a`, when there is one) to `vb` (a vertex of
/// loop `b`, or a pole).
struct Seam {
    a: Option<usize>,
    va: VertexId,
    b: Option<usize>,
    vb: VertexId,
    curve: Curve,
    interval: Extent1d,
    /// The proof owed where the seam was placed from sampled pcurves.
    owed: Option<Owed>,
}

/// The seam's curve from `p0` to `p1` on `surface`, along an iso line: a ruling of a cylinder
/// or a cone, the surface's own iso curve on a NURBS surface ([`nurbs_seam`]), otherwise the
/// circle through the ends and the iso line's middle.
fn seam_curve(surface: &Surface, p0: Point2, p1: Point2) -> Option<(Curve, Extent1d)> {
    if let Surface::Nurbs(n) = surface {
        return nurbs_seam(n, p0, p1);
    }
    let (a, z) = (surface.point(p0), surface.point(p1));
    if let Surface::Cylinder(_) | Surface::Cone(_) = surface {
        let line = Line::through(a, z).ok()?;
        return Some((Curve::Line(line), Extent1d::new(0.0, 1.0)?));
    }
    let m = surface.point(Point2 {
        x: 0.5 * (p0.x + p1.x),
        y: 0.5 * (p0.y + p1.y),
    });
    // A sphere's meridian is centred on the sphere's own centre: the circle through three
    // points of a short seam (one near a pole) is not, and ends a hair past the pole.
    let c = if let Surface::Sphere(s) = surface {
        s.frame().origin()
    } else {
        let (u, v) = (m - a, z - a);
        let w = u.cross(v);
        let ww = w.dot(w);
        if ww.is_nan() || ww <= f64::MIN_POSITIVE {
            return None;
        }
        a + (v.cross(w) * u.dot(u) + w.cross(u) * v.dot(v)) / (2.0 * ww)
    };
    let x = a - c;
    let frame = Frame::new(c, x.cross(m - c), x)?;
    let circle = Circle::new(frame, Length::from_mm(x.length()), Sense::Forward).ok()?;
    let angle = |p: Point3| {
        let d = p - c;
        fmath::atan2(d.dot(frame.y().as_vec()), d.dot(frame.x().as_vec()))
            .rem_euclid(core::f64::consts::TAU)
    };
    let (tm, tz) = (angle(m), angle(z));
    (tm > 0.0 && tz > tm)
        .then(|| Extent1d::new(0.0, tz))
        .flatten()
        .map(|iv| (Curve::Circle(circle), iv))
}

/// What lifting a loop by its feet spends: the build's budget and the caller's stop.
pub(super) struct Work<'w> {
    budget: &'w mut Budget,
    stop: &'w Stop,
}

/// The pcurve of `curve` over `(lo, hi)` on a NURBS surface where it has no closed form, for
/// the seam pass's lifting only: the polyline through the feet of [`STEPS`] samples
/// ([`Surface::invert`], each started from the last), each moved by whole periods next to the
/// last so the polyline does not jump across the cut. A point between samples is refined on
/// the feet ([`Assembler::foot_crossing`]); the face's own pcurves are written later, by the
/// writer.
fn feet(
    curve: &Curve,
    surface: &Surface,
    (lo, hi): (f64, f64),
    periods: [Option<f64>; 2],
    work: &mut Work<'_>,
) -> Option<Curve2> {
    let mut ts = Vec::with_capacity(STEPS + 1);
    let mut pts: Vec<[f64; 2]> = Vec::with_capacity(STEPS + 1);
    let mut last: Option<Point2> = None;
    for i in 0..=STEPS {
        let t = lo + (hi - lo) * (i as f64 / STEPS as f64);
        let mut f = surface
            .invert(curve.point(t), last, None, work.budget, work.stop)
            .ok()?
            .into_foot()
            .at;
        if let Some(l) = last {
            let near = |x: f64, g: f64, per: Option<f64>| {
                per.map_or(x, |per| x + ((g - x) / per).round() * per)
            };
            f = Point2 {
                x: near(f.x, l.x, periods[0]),
                y: near(f.y, l.y, periods[1]),
            };
        }
        last = Some(f);
        ts.push(t);
        pts.push([f.x, f.y]);
    }
    let mut knots = Vec::with_capacity(ts.len() + 2);
    knots.push(lo);
    knots.extend(&ts);
    knots.push(hi);
    let kv = KnotVector::new(1, knots).ok()?;
    let c = NurbsCurve::new(kv, pts, None).ok()?;
    Some(Curve2::Nurbs(Arc::new(c)))
}

/// The seam from `p0` to `p1` on a NURBS surface closed along the iso line they share (the
/// pin's `spline_axis_in`, `Kind::Iso`, PF121): the surface's own curve there
/// ([`NurbsSurface::iso`], exact to the rounding of a knot insertion), run from `p0` to `p1`
/// over the other parameter. The pin takes the line at the closed parameter's first knot,
/// where its control points are the curve's; the insertion gives the line through any vertex,
/// so the seam joins the loops where they are. The shared parameter is brought into the knots'
/// domain by whole periods, and the run must stay inside the other parameter's domain (moved
/// by whole periods where that one is closed too): a seam across that end waits.
fn nurbs_seam(n: &NurbsSurface<3>, p0: Point2, p1: Point2) -> Option<(Curve, Extent1d)> {
    let (axis, other, t, from, to) = if p0.x == p1.x {
        (ParamAxis::U, ParamAxis::V, p0.x, p0.y, p1.y)
    } else if p0.y == p1.y {
        (ParamAxis::V, ParamAxis::U, p0.y, p0.x, p1.x)
    } else {
        return None;
    };
    // `x` moved by whole periods of `a` to the start of its knots or past it.
    let into = |a: ParamAxis, x: f64| {
        let (lo, hi) = n.knot_vector(a).ends();
        match n.period(a) {
            Some(p) => {
                let r = lo + (x - lo).rem_euclid(p);
                if r >= hi { lo } else { r }
            }
            None => x,
        }
    };
    let t = into(axis, t);
    let shift = from - into(other, from);
    let (from, to) = (from - shift, to - shift);
    let (lo, hi) = n.knot_vector(other).ends();
    if from.min(to) < lo || from.max(to) > hi || from == to {
        return None;
    }
    let iso = n.iso(axis, t).ok()?;
    if from < to {
        Some((Curve::Nurbs(Arc::new(iso)), Extent1d::new(from, to)?))
    } else {
        Some((
            Curve::Nurbs(Arc::new(iso.reversed())),
            Extent1d::new(-from, -to)?,
        ))
    }
}

impl Assembler<'_> {
    fn edge_in(&self, id: EdgeId) -> Option<&EdgeIn> {
        self.edges.iter().find(|e| e.id == id)
    }

    fn start_of(&self, (e, s): (EdgeId, Sense)) -> Option<VertexId> {
        let [a, z] = self.edge_in(e)?.ends;
        Some(if s == Sense::Forward { a } else { z })
    }

    fn point_of(&self, v: VertexId) -> Option<Point3> {
        self.draft.vertex(v).map(scx_brep::Vertex::point)
    }

    /// Splits each edge of a face on a sphere or a cone where it crosses a pole.
    pub(super) fn split_at_poles(&mut self) -> Result<()> {
        let res = self.doc.resolution();
        for fi in 0..self.faces.len() {
            let Some(f) = self.faces.get(fi) else {
                continue;
            };
            if !matches!(f.surface, Surface::Sphere(_) | Surface::Cone(_)) {
                continue;
            }
            let surface = f.surface.clone();
            let mut work: Vec<EdgeId> = Vec::new();
            for &(e, _) in f.loops.iter().flatten() {
                if !work.contains(&e) {
                    work.push(e);
                }
            }
            let mut splits = 0;
            while let Some(e) = work.pop() {
                let Some(edge) = self.edge_in(e) else {
                    continue;
                };
                let (lo, hi) = (edge.interval.min(), edge.interval.max());
                let eps = 1e-9 * (hi - lo);
                let crossing = |over: Extent1d| match pcurve_of(&edge.curve, &surface, over, res) {
                    Err(PcurveError::CrossesPole { at }) => Some(at),
                    _ => None,
                };
                let Some(mut at) = crossing(edge.interval) else {
                    continue;
                };
                if at <= lo + eps || at >= hi - eps {
                    // An edge that starts or ends on a pole may be refused there, at its
                    // end; the interval a hair inside its ends gives the crossing past it.
                    let inner = Extent1d::new(lo + 1e-6 * (hi - lo), hi - 1e-6 * (hi - lo));
                    match inner.and_then(crossing) {
                        Some(next) if next > lo + eps && next < hi - eps => at = next,
                        _ => continue,
                    }
                }
                if splits >= MAX_SPLITS {
                    continue;
                }
                if let Some((_, pieces)) = self.split(e, at)? {
                    splits += 1;
                    work.extend(pieces);
                }
            }
        }
        Ok(())
    }

    /// Splits edge `id` at its curve's parameter `at` into two pieces of its entity, in every
    /// face that uses it, and gives the new vertex and the pieces in the edge's direction.
    fn split(&mut self, id: EdgeId, at: f64) -> Result<Option<(VertexId, [EdgeId; 2])>> {
        let Some(k) = self.edges.iter().position(|e| e.id == id) else {
            return Ok(None);
        };
        let Some(old) = self.edges.get(k) else {
            return Ok(None);
        };
        let (curve, entity, [a, z], iv, file, owed) = (
            old.curve.clone(),
            old.entity,
            old.ends,
            old.interval,
            old.file,
            old.owed,
        );
        let (Some(i0), Some(i1)) = (Extent1d::new(iv.min(), at), Extent1d::new(at, iv.max()))
        else {
            return Ok(None);
        };
        let point = curve.point(at);
        let v = self.draft.add_vertex(VertexRecord::new(point))?;
        // Measured by the gaps step as a vertex of the file's is: a seam that ends there ends on
        // the surface, which the split edge need not be.
        self.vertices.push((entity, v, point));
        let piece = |draft: &mut Draft, interval: Extent1d, ends: [VertexId; 2]| {
            draft.add_edge(EdgeGeom::new(
                EdgeShape::Curve {
                    curve: curve.clone(),
                    interval,
                },
                ends,
            ))
        };
        let p0 = piece(&mut self.draft, i0, [a, v])?;
        let p1 = piece(&mut self.draft, i1, [v, z])?;
        self.draft.remove_edge(id);
        let made = |id, interval, ends| EdgeIn {
            entity,
            id,
            curve: curve.clone(),
            interval,
            ends,
            file,
            owed,
        };
        if let Some(slot) = self.edges.get_mut(k) {
            *slot = made(p0, i0, [a, v]);
        }
        self.edges.push(made(p1, i1, [v, z]));
        for f in &mut self.faces {
            for l in &mut f.loops {
                *l = l
                    .iter()
                    .flat_map(|&(e, s)| match (e == id, s) {
                        (false, _) => vec![(e, s)],
                        (true, Sense::Forward) => vec![(p0, s), (p1, s)],
                        (true, Sense::Reversed) => vec![(p1, s), (p0, s)],
                    })
                    .collect();
            }
        }
        Ok(Some((v, [p0, p1])))
    }

    /// `uses` (about the natural normal) as one lifted chain, or `None` where a use has no
    /// closed-form pcurve (the writer gives that cause).
    fn lift(
        &self,
        uses: &[(EdgeId, Sense)],
        surface: &Surface,
        poles: &[Pole],
        work: &mut Work<'_>,
    ) -> Option<Lifted> {
        let res = self.doc.resolution();
        let domain = surface.domain();
        let periods = [domain.u.period(), domain.v.period()];
        let reach = self.allowance();
        let mut out: Vec<Use> = Vec::with_capacity(uses.len());
        let mut pole = false;
        let mut prev: Option<Point2> = None;
        for &(e, s) in uses {
            let edge = self.edge_in(e)?;
            let start = self.start_of((e, s))?;
            if let Some(p) = self.point_of(start)
                && poles.iter().any(|q| (p - q.point).length() <= reach)
            {
                pole = true;
            }
            let (lo, hi) = (edge.interval.min(), edge.interval.max());
            let (pc, exact) = match pcurve_of(&edge.curve, surface, edge.interval, res) {
                Ok(pc) => (pc, true),
                Err(_) if matches!(surface, Surface::Nurbs(_)) => {
                    (feet(&edge.curve, surface, (lo, hi), periods, work)?, false)
                }
                Err(_) => return None,
            };
            let ts: Vec<f64> = (0..=STEPS)
                .map(|i| {
                    let f = i as f64 / STEPS as f64;
                    if s == Sense::Forward {
                        lo + (hi - lo) * f
                    } else {
                        hi - (hi - lo) * f
                    }
                })
                .collect();
            let first = pc.point(*ts.first()?);
            let mut shift = Vec2::default();
            if let Some(p) = prev {
                let whole = |k: usize, per: Option<f64>| {
                    per.map_or(0.0, |per| ((co(p, k) - co(first, k)) / per).round() * per)
                };
                shift = Vec2 {
                    x: whole(0, periods[0]),
                    y: whole(1, periods[1]),
                };
            }
            let pts: Vec<Point2> = ts.iter().map(|&t| pc.point(t) + shift).collect();
            prev = pts.last().copied();
            out.push(Use {
                edge: e,
                start,
                pc,
                exact,
                shift,
                ts,
                pts,
            });
        }
        let (Some(a), Some(z)) = (out.first().and_then(Use::first), prev) else {
            return Some(Lifted {
                uses: out,
                turns: [0, 0],
            });
        };
        let turn = |k: usize, per: Option<f64>| {
            per.filter(|_| !pole)
                .map_or(0, |per| ((co(z, k) - co(a, k)) / per).round() as i64)
        };
        let turns = [turn(0, periods[0]), turn(1, periods[1])];
        Some(Lifted { uses: out, turns })
    }

    /// The crossing of the iso line `k = c` by a use whose pcurve is the polyline of its feet,
    /// near `t`, its crossing of that polyline: the curve parameter, between the samples
    /// around `t`, where the foot of the edge's point on `surface` has coordinate `k` at `c`
    /// (the period nearest), by bisection on the feet, and that foot lifted into the use's
    /// chain. `None` where a foot is not found or the feet do not bracket the line.
    #[allow(clippy::too_many_arguments)]
    fn foot_crossing(
        &self,
        surface: &Surface,
        u: &Use,
        k: usize,
        c: f64,
        t: f64,
        pers: [Option<f64>; 2],
        work: &mut Work<'_>,
    ) -> Option<(f64, Point2)> {
        let curve = &self.edge_in(u.edge)?.curve;
        let i =
            u.ts.windows(2)
                .position(|w| matches!(w, [a, b] if a.min(*b) <= t && t <= a.max(*b)))?;
        let (mut a, mut b) = (*u.ts.get(i)?, *u.ts.get(i + 1)?);
        let pk = pers.get(k).copied().flatten()?;
        let target = c + ((co(u.at(t), k) - c) / pk).round() * pk;
        let mut lifted = |s: f64| -> Option<Point2> {
            let guess = u.at(s);
            let foot = surface
                .invert(
                    curve.point(s),
                    Some(guess - u.shift),
                    None,
                    work.budget,
                    work.stop,
                )
                .ok()?
                .into_foot()
                .at;
            let near = |x: f64, g: f64, per: Option<f64>| {
                per.map_or(x, |per| x + ((g - x) / per).round() * per)
            };
            Some(Point2 {
                x: near(foot.x, guess.x, pers[0]),
                y: near(foot.y, guess.y, pers[1]),
            })
        };
        let (pa, pb) = (lifted(a)?, lifted(b)?);
        let (mut fa, fb) = (co(pa, k) - target, co(pb, k) - target);
        if fa == 0.0 {
            return Some((a, pa));
        }
        if fb == 0.0 {
            return Some((b, pb));
        }
        if (fa < 0.0) == (fb < 0.0) {
            return None;
        }
        let mut at = pa;
        for _ in 0..60 {
            let m = 0.5 * (a + b);
            let pm = lifted(m)?;
            let fm = co(pm, k) - target;
            at = pm;
            if fm == 0.0 {
                return Some((m, pm));
            }
            if (fm < 0.0) == (fa < 0.0) {
                (a, fa) = (m, fm);
            } else {
                b = m;
            }
        }
        Some((0.5 * (a + b), at))
    }

    /// Whether a sample of `lifted` stands on the iso line `k = c`, between `s0` and `span`
    /// past it on the side `side`, away from its ends: a seam there would cross a loop.
    fn blocked(
        lifted: &[Lifted],
        k: usize,
        c: f64,
        s0: f64,
        side: f64,
        span: f64,
        pers: [Option<f64>; 2],
    ) -> bool {
        let (pk, ps) = if k == 0 {
            (pers[0], pers[1])
        } else {
            (pers[1], pers[0])
        };
        let Some(pk) = pk else { return true };
        let band = pk / 64.0;
        let margin = span / 32.0;
        let inside = |p: Point2| {
            let mut t = (co(p, 1 - k) - s0) * side;
            if let Some(ps) = ps {
                t = t.rem_euclid(ps);
            }
            t > margin && t < span - margin
        };
        let uses = || lifted.iter().flat_map(|l| &l.uses);
        // A closed-form use's every crossing of the line, exactly: one inside the span blocks.
        let crossed = uses().any(|u| {
            exact_crossings(u, k, c, pk, true).is_some_and(|ts| ts.iter().any(|&t| inside(u.at(t))))
        });
        // Any use's sample near the line inside the span blocks too: on a closed-form use this
        // only refuses more, on another it is the read ([`Owed::SeamWinding`]).
        crossed
            || uses().flat_map(|u| &u.pts).any(|&p| {
                let d = (co(p, k) - c).rem_euclid(pk);
                d.min(pk - d) < band && inside(p)
            })
    }

    /// The vertex at `pole`: a `VERTEX_LOOP`'s there, taken from `points`, or a new one.
    fn pole_vertex(&mut self, pole: Point3, points: &mut Vec<VertexId>) -> Result<VertexId> {
        let reach = self.allowance();
        let found = points.iter().position(|&v| {
            self.point_of(v)
                .is_some_and(|p| (p - pole).length() <= reach)
        });
        if let Some(i) = found {
            return Ok(points.remove(i));
        }
        Ok(self.draft.add_vertex(VertexRecord::new(pole))?)
    }

    /// Gives each face on a periodic surface the file leaves without a seam its seam, and
    /// takes each `VERTEX_LOOP` at a pole into the loop there.
    pub(super) fn seams(&mut self, budget: &mut Budget, stop: &Stop) -> Result<()> {
        let mut work = Work { budget, stop };
        for fi in 0..self.faces.len() {
            self.seam_face(fi, &mut work)?;
        }
        Ok(())
    }

    fn seam_face(&mut self, fi: usize, work: &mut Work<'_>) -> Result<()> {
        if self.complete_slit(fi)? {
            return Ok(());
        }
        let Some(f) = self.faces.get(fi) else {
            return Ok(());
        };
        let (entity, surface, natural) = (f.entity, f.surface.clone(), f.natural);
        let wait = |waits| Err(BuildError::Pending { entity, waits });
        let mut ends: Vec<VertexId> = Vec::new();
        let mut twice = false;
        let mut seen: Vec<EdgeId> = Vec::new();
        for &(e, _) in f.loops.iter().flatten() {
            twice |= seen.contains(&e);
            seen.push(e);
            if let Some(x) = self.edge_in(e) {
                ends.extend(x.ends);
            }
        }
        // A point already on the face's edges is in its loops.
        let mut points: Vec<VertexId> = f
            .points
            .iter()
            .copied()
            .filter(|v| !ends.contains(v))
            .collect();
        let domain = surface.domain();
        let pers = [domain.u.period(), domain.v.period()];
        // A NURBS surface closed round v alone with a side in u that is one point (the pin's
        // `spline_axis` pole of a spline closed in v): the same surface with u and v exchanged
        // (exactly, its normal turned, so the face's side turned with it), whose poles are at
        // its ends in v as [`nurbs_poles`] names them.
        if let (Surface::Nurbs(n), [None, Some(_)]) = (&surface, pers)
            && (surface.collapsed_side(Boundary::UMin) || surface.collapsed_side(Boundary::UMax))
        {
            let swapped = Surface::Nurbs(Arc::new(n.swapped()));
            if let Some(g) = self.faces.get_mut(fi) {
                g.surface = swapped;
                g.natural = !g.natural;
            }
            return self.seam_face(fi, work);
        }
        if pers == [None, None] || twice {
            return if points.is_empty() {
                Ok(())
            } else {
                wait(Waits::VertexLoop)
            };
        }
        let nat: Vec<Vec<(EdgeId, Sense)>> = if natural {
            f.loops.clone()
        } else {
            f.loops.iter().map(|l| reversed(l)).collect()
        };
        let ps = poles(&surface);
        let mut lifted = Vec::with_capacity(nat.len());
        for l in &nat {
            match self.lift(l, &surface, &ps, work) {
                Some(x) => lifted.push(x),
                None if points.is_empty() => return Ok(()),
                None => return wait(Waits::VertexLoop),
            }
        }
        let winding: Vec<usize> = (0..lifted.len())
            .filter(|&i| lifted.get(i).is_some_and(|l| l.turns != [0, 0]))
            .collect();
        let seam = match *winding.as_slice() {
            [] if nat.is_empty() && points.is_empty() => {
                return match &surface {
                    Surface::Torus(t) if t.pole().is_none() => {
                        self.whole_torus(fi, entity, &surface)
                    }
                    _ => Ok(()),
                };
            }
            [] if points.is_empty() => {
                // A sphere face that is the outside of its one loop: seated so the loop winds
                // round the new axis, it gets its seam to the lower pole as a cap does.
                if let Some(seated) = self.sphere_outside(fi, &surface, &nat, &lifted, work)
                    && let Some(f) = self.faces.get_mut(fi)
                {
                    f.surface = seated;
                    return self.seam_face(fi, work);
                }
                // A torus face that is the outside of its loops: the torus less what they
                // enclose, its two seams round the rest as its outer bound.
                if let Some(at) = self.torus_outside(fi, &surface, &nat, &lifted)
                    && let Some(f) = self.faces.get(fi)
                {
                    let natural = f.natural;
                    let lp = self.torus_box(entity, &surface, at)?;
                    if let Some(f) = self.faces.get_mut(fi) {
                        f.loops.insert(0, if natural { lp } else { reversed(&lp) });
                    }
                }
                return Ok(());
            }
            [] if nat.is_empty() && matches!(surface, Surface::Sphere(_)) => {
                self.whole_sphere(&surface, &mut points)?
            }
            [] => return wait(Waits::VertexLoop),
            [a] => self.seam_to_pole(&surface, &lifted, a, pers, &mut points, work)?,
            [a, b] => match self.band(&surface, &lifted, a, b, pers, work)? {
                None if points.is_empty()
                    && lifted.len() > 2
                    && matches!(surface, Surface::Cylinder(_) | Surface::Cone(_)) =>
                {
                    return self.band_through(fi, entity, &surface, &lifted, [a, b], pers);
                }
                seam => seam,
            },
            _ => None,
        };
        let Some(seam) = seam else {
            return wait(Waits::Seamless);
        };
        if !points.is_empty() {
            return wait(Waits::VertexLoop);
        }
        // Placed from samples where a use has no closed form to read its crossings from (the
        // pin's 16 samples): on the polyline of a NURBS face's feet, which loops wind, the
        // seam's line and the rims' crossings of it; on a closed form that is not monotone
        // between known turns, the crossings. Read between samples unproved.
        let sampled = lifted.iter().flat_map(|l| &l.uses).any(|u| !u.closed(pers));
        let seam = Seam {
            owed: sampled.then_some(Owed::SeamWinding),
            ..seam
        };
        self.add_seam(fi, entity, seam)
    }

    /// The sphere of face `fi` seated to make it the outside of its one loop (the pin's
    /// `complete_sphere_outside`, #15046, #25090), or `None` to leave the face as read. A loop
    /// that winds round neither the axis nor a pole encloses a patch, and run clockwise about
    /// the sphere's outward normal it bounds all the rest of the sphere: a ball written as two
    /// faces sharing one loop, a cap and the rest round it, has the rest so, and read as the
    /// cap turned over it comes in with both faces on the cap. The face is taken as the rest
    /// only where a face beside it settles the loop's way round ([`Self::patch_beside`]): one
    /// on the same sphere facing the same way, or a plane whose loops are proved the right way
    /// round (a ball cut flat). Its sphere is then turned about its centre (the same surface):
    /// the axis towards the loop's mean point, so the upper pole is inside the patch, and the
    /// x axis through the loop's first vertex. The loop must then run once round the new axis
    /// the way `u` falls, read from its exact pcurves ([`Self::lift`]): the face holds the lower
    /// pole and the seam pass gives it its seam there.
    fn sphere_outside(
        &self,
        fi: usize,
        surface: &Surface,
        nat: &[Vec<(EdgeId, Sense)>],
        lifted: &[Lifted],
        work: &mut Work<'_>,
    ) -> Option<Surface> {
        let Surface::Sphere(sphere) = surface else {
            return None;
        };
        let ([l], [lift]) = (nat, lifted) else {
            return None;
        };
        let centre = sphere.frame().origin();
        let (radius, reach) = (sphere.radius().mm(), self.allowance());
        let same = |g: &Surface| {
            matches!(g, Surface::Sphere(o)
                if (o.frame().origin() - centre).length() <= reach
                    && (o.radius().mm() - radius).abs() <= reach)
        };
        if !self.patch_beside(fi, same) {
            return None;
        }
        let mut sum = Vec3::default();
        let mut n = 0.0;
        for u in &lift.uses {
            let curve = &self.edge_in(u.edge)?.curve;
            for &t in &u.ts {
                sum += curve.point(t) - centre;
                n += 1.0;
            }
        }
        let up = sum * (1.0 / n);
        let start = self.point_of(lift.uses.first()?.start)? - centre;
        let frame = Frame::new(centre, up, start)?;
        let seated = Surface::Sphere(Sphere::new(frame, sphere.radius(), sphere.sense()).ok()?);
        let again = self.lift(l, &seated, &poles(&seated), work)?;
        (again.turns == [-1, 0]).then_some(seated)
    }

    /// Where the seams of the torus of face `fi` go when the face is the outside of its
    /// loops (the pin's `complete_outsides` for a torus, #17930, #20550), or `None` to leave
    /// the face as read. On a torus, closed both ways, a loop that winds round neither way
    /// encloses a patch, and run clockwise about the natural normal it bounds all the rest of
    /// the torus. A full ring written as two faces sharing one loop, a patch and the rest
    /// round it, has the rest so: read as the patch turned over, the solid has both faces on
    /// the patch and no volume. So every loop must be clockwise, judged as the reader judges
    /// every face (its exact pcurves do not bound a region, [`FaceRecord::is_bounded_region`],
    /// where the pin integrates 16 samples a use), and a face beside it must settle the way
    /// round ([`Self::patch_beside`]): one on a torus facing the same way (this torus, or
    /// another, as two rings joined are each the torus less the disc inside the other), or a
    /// plane whose loops are proved the right way round. Not a sphere: a torus beside a
    /// sphere would be completed alone, and the pair stays as read, as in the pin.
    ///
    /// The seams go through the middle of the widest stretch of `u` and of `v` the loops
    /// leave free (the pin's `widest_free`), each clear of them by more than four times the
    /// allowance at the smallest radius that angle is measured at (the pin's margin). The
    /// stretches are read from each use's exact extent ([`Curve2::extent_over`], within the
    /// allowance), not from samples.
    fn torus_outside(
        &self,
        fi: usize,
        surface: &Surface,
        nat: &[Vec<(EdgeId, Sense)>],
        lifted: &[Lifted],
    ) -> Option<Point2> {
        let Surface::Torus(torus) = surface else {
            return None;
        };
        if torus.pole().is_some() || nat.is_empty() {
            return None;
        }
        let sides = [ShellId::from_raw(0); 2];
        for l in nat {
            let records = self
                .draft
                .exact_loops(surface, core::slice::from_ref(l), self.doc)
                .ok()?;
            if FaceRecord::new(surface.clone(), sides, records).is_bounded_region() != Some(false) {
                return None;
            }
        }
        if !self.patch_beside(fi, |g| matches!(g, Surface::Torus(_))) {
            return None;
        }
        let (major, minor) = (torus.major().mm(), torus.minor().mm());
        let reach = self.allowance();
        let free = |k: usize, radius: f64| {
            // The allowance in turns of this angle at its smallest radius.
            let tol = reach / (core::f64::consts::TAU * radius);
            let mut spans = Vec::new();
            for u in lifted.iter().flat_map(|l| &l.uses) {
                let (&first, &last) = (u.ts.first()?, u.ts.last()?);
                let b = u.pc.extent_over(first.min(last), first.max(last), tol)?;
                let i = if k == 0 {
                    b.x_interval()
                } else {
                    b.y_interval()
                };
                let (lo, width) = (i.min(), i.max() - i.min());
                if width >= 1.0 {
                    return None;
                }
                let lo = lo.rem_euclid(1.0);
                spans.push((lo, lo + width));
            }
            widest_free(&mut spans, 4.0 * tol)
        };
        let (x, y) = (free(0, major - minor)?, free(1, minor)?);
        Some(Point2 { x, y })
    }

    /// A face sharing an edge with face `fi` settles its loops' way round (the pin's
    /// `patch_beside`): it lies on a surface `same` takes for face `fi`'s and faces the same
    /// way, or it lies on a plane whose loops are the right way round
    /// ([`Self::plane_settled`]) and runs every edge it shares with face `fi` against face
    /// `fi`, as two faces of a closed shell run an edge they share.
    fn patch_beside(&self, fi: usize, same: impl Fn(&Surface) -> bool) -> bool {
        let Some(f) = self.faces.get(fi) else {
            return false;
        };
        let mine: Vec<(EdgeId, Sense)> = f.loops.iter().flatten().copied().collect();
        let mut planes = Vec::new();
        for (gi, g) in self.faces.iter().enumerate() {
            let beside = g
                .loops
                .iter()
                .flatten()
                .any(|&(e, _)| mine.iter().any(|&(m, _)| m == e));
            if gi == fi || !beside {
                continue;
            }
            if g.natural == f.natural && same(&g.surface) {
                return true;
            }
            if matches!(g.surface, Surface::Plane(_)) {
                planes.push(gi);
            }
        }
        planes.into_iter().any(|gi| {
            let Some(g) = self.faces.get(gi) else {
                return false;
            };
            let against: Vec<bool> = g
                .loops
                .iter()
                .flatten()
                .flat_map(|&(ge, gs)| {
                    mine.iter()
                        .filter(move |&&(e, _)| e == ge)
                        .map(move |&(_, s)| s != gs)
                })
                .collect();
            !against.is_empty() && against.iter().all(|&a| a) && self.plane_settled(gi)
        })
    }

    /// Face `gi`, on a plane, has its loops the right way round (the pin's `plane_settled`):
    /// written about the plane's natural normal by the exact pcurve writer, they bound a region
    /// ([`FaceRecord::is_bounded_region`], the certified signed area). Loops the writer cannot
    /// place, or whose sign does not show, settle nothing.
    fn plane_settled(&self, gi: usize) -> bool {
        let Some(g) = self.faces.get(gi) else {
            return false;
        };
        let about: Vec<Vec<(EdgeId, Sense)>> = if g.natural {
            g.loops.clone()
        } else {
            g.loops.iter().map(|l| reversed(l)).collect()
        };
        let Ok(records) = self.draft.exact_loops(&g.surface, &about, self.doc) else {
            return false;
        };
        let sides = [ShellId::from_raw(0); 2];
        FaceRecord::new(g.surface.clone(), sides, records).is_bounded_region() == Some(true)
    }

    /// A ring torus face with no bounds at all, both its seams left out by the writer (pin
    /// #22997, `whole_surface` and `torus_seams`): the whole torus. It gets the circle round
    /// the axis at `v = 0` and the circle round the tube at `u = 0`, through one new vertex,
    /// as one loop running round the whole `(u, v)` box counter-clockwise about the natural
    /// normal: round the axis, round the tube, back round the axis, back round the tube.
    fn whole_torus(&mut self, fi: usize, entity: u64, surface: &Surface) -> Result<()> {
        let lp = self.torus_box(entity, surface, Point2 { x: 0.0, y: 0.0 })?;
        if let Some(f) = self.faces.get_mut(fi) {
            f.loops = vec![if f.natural { lp } else { reversed(&lp) }];
        }
        Ok(())
    }

    /// The torus's two seams through its point at `at` (pin `torus_seams`): the circle round
    /// the axis at `v = at.y` and the circle round the tube at `u = at.x`, through one new
    /// vertex, as one loop running round one whole period in each direction counter-clockwise
    /// about the natural normal: round the axis, round the tube, back round the axis, back
    /// round the tube.
    fn torus_box(
        &mut self,
        entity: u64,
        surface: &Surface,
        at: Point2,
    ) -> Result<Vec<(EdgeId, Sense)>> {
        let seamless = || BuildError::Pending {
            entity,
            waits: Waits::Seamless,
        };
        let on = |du: f64, dv: f64| {
            surface.point(Point2 {
                x: at.x + du,
                y: at.y + dv,
            })
        };
        let v = self.draft.add_vertex(VertexRecord::new(on(0.0, 0.0)))?;
        // Each circle through the surface's points at quarter turns of one parameter from
        // `at`, the other held: its centre midway between the opposite points, its x axis to
        // the start, its normal so that it runs the way the parameter does.
        let mut uses = Vec::with_capacity(2);
        for along in [0, 1] {
            let p = |t: f64| if along == 0 { on(t, 0.0) } else { on(0.0, t) };
            let (a, q, h) = (p(0.0), p(0.25), p(0.5));
            let c = a + (h - a) * 0.5;
            let x = a - c;
            let frame = Frame::new(c, x.cross(q - c), x).ok_or_else(seamless)?;
            let circle = Circle::new(frame, Length::from_mm(x.length()), Sense::Forward)
                .map_err(|_| seamless())?;
            let interval = Extent1d::new(0.0, core::f64::consts::TAU).ok_or_else(seamless)?;
            let curve = Curve::Circle(circle);
            let id = self.draft.add_edge(EdgeGeom::new(
                EdgeShape::Curve {
                    curve: curve.clone(),
                    interval,
                },
                [v, v],
            ))?;
            self.edges.push(EdgeIn {
                entity,
                id,
                curve,
                interval,
                ends: [v, v],
                file: false,
                owed: None,
            });
            uses.push(id);
        }
        let [ring, tube] = uses[..] else {
            return Err(seamless());
        };
        Ok(vec![
            (ring, Sense::Forward),
            (tube, Sense::Forward),
            (ring, Sense::Reversed),
            (tube, Sense::Reversed),
        ])
    }

    /// A sphere bounded by points alone: a meridian from the south pole to the north.
    fn whole_sphere(
        &mut self,
        surface: &Surface,
        points: &mut Vec<VertexId>,
    ) -> Result<Option<Seam>> {
        let Surface::Sphere(s) = surface else {
            return Ok(None);
        };
        let [south, north] = s.poles();
        let Some((curve, interval)) = seam_curve(
            surface,
            Point2 { x: 0.0, y: south.v },
            Point2 { x: 0.0, y: north.v },
        ) else {
            return Ok(None);
        };
        let va = self.pole_vertex(south.point, points)?;
        let vb = self.pole_vertex(north.point, points)?;
        Ok(Some(Seam {
            a: None,
            va,
            b: None,
            vb,
            curve,
            interval,
            owed: None,
        }))
    }

    /// One loop winding once round a sphere's, a cone's or a closed NURBS surface's axis: a
    /// seam from one of its vertices to the pole on the face's side.
    fn seam_to_pole(
        &mut self,
        surface: &Surface,
        lifted: &[Lifted],
        a: usize,
        pers: [Option<f64>; 2],
        points: &mut Vec<VertexId>,
        work: &mut Work<'_>,
    ) -> Result<Option<Seam>> {
        if !matches!(
            surface,
            Surface::Sphere(_) | Surface::Cone(_) | Surface::Nurbs(_)
        ) && !matches!(surface, Surface::Torus(t) if t.pole().is_some()
        ) {
            return Ok(None);
        }
        let Some(la) = lifted.get(a) else {
            return Ok(None);
        };
        let [tu, tv] = la.turns;
        if tv != 0 || tu.abs() != 1 {
            return Ok(None);
        }
        // About the natural normal the face lies left of its loop: `+v` of a loop running `+u`.
        let side = tu.signum() as f64;
        let (sum, n) = la
            .uses
            .iter()
            .flat_map(|u| &u.pts)
            .fold((0.0, 0.0), |(s, n), p| (s + p.y, n + 1.0));
        let mean = sum / n;
        // On a surface closed round `v` too (a horn torus), the pole's copy next on the
        // face's side of the loop.
        let Some(pole) = poles(surface)
            .into_iter()
            .map(|p| match pers[1] {
                Some(pv) => Pole {
                    v: mean + side * ((p.v - mean) * side).rem_euclid(pv),
                    ..p
                },
                None => p,
            })
            .find(|p| (p.v - mean) * side > 0.0)
        else {
            return Ok(None);
        };
        for u in &la.uses {
            let Some(pa) = u.first() else { continue };
            let span = (pole.v - pa.y) * side;
            if span <= 0.0 || Self::blocked(lifted, 0, pa.x, pa.y, side, span, pers) {
                continue;
            }
            let Some((curve, interval)) = seam_curve(surface, pa, with(pa, 1, pole.v)) else {
                continue;
            };
            let vb = self.pole_vertex(pole.point, points)?;
            return Ok(Some(Seam {
                a: Some(a),
                va: u.start,
                b: None,
                vb,
                curve,
                interval,
                owed: None,
            }));
        }
        // No vertex sees the pole (the pin's #22812: arcs passing near the pole fan out round
        // it, so the loop passes the vertices' angles more than once): the seam starts where
        // the loop crosses the middle of the widest gap between its samples' angles, the edge
        // split there.
        let Some(pu) = pers[0] else { return Ok(None) };
        let mut angles: Vec<f64> = la
            .uses
            .iter()
            .flat_map(|u| &u.pts)
            .map(|p| p.x.rem_euclid(pu))
            .collect();
        angles.sort_by(f64::total_cmp);
        let mut gaps: Vec<(f64, f64)> = angles
            .iter()
            .zip(angles.iter().cycle().skip(1))
            .map(|(&lo, &hi)| {
                let w = (hi - lo).rem_euclid(pu);
                (w, lo + 0.5 * w)
            })
            .collect();
        gaps.sort_by(|x, y| y.0.total_cmp(&x.0));
        for &(_, c) in gaps.iter().take(4) {
            for u in &la.uses {
                let Some(t) = crossing(u, 0, c, pu) else {
                    continue;
                };
                let (t, pa) = if u.exact {
                    (t, u.at(t))
                } else {
                    match self.foot_crossing(surface, u, 0, c, t, pers, work) {
                        Some(x) => x,
                        None => continue,
                    }
                };
                let span = (pole.v - pa.y) * side;
                if span <= 0.0 || Self::blocked(lifted, 0, pa.x, pa.y, side, span, pers) {
                    continue;
                }
                let Some((curve, interval)) = seam_curve(surface, pa, with(pa, 1, pole.v)) else {
                    continue;
                };
                let edge = u.edge;
                let Some(e) = self.edge_in(edge) else {
                    continue;
                };
                let (iv, [e0, e1]) = (e.interval, e.ends);
                let eps = 1e-9 * iv.length();
                let va = if (t - iv.min()).abs() <= eps {
                    e0
                } else if (t - iv.max()).abs() <= eps {
                    e1
                } else {
                    let Some((v, _)) = self.split(edge, t)? else {
                        continue;
                    };
                    v
                };
                let vb = self.pole_vertex(pole.point, points)?;
                return Ok(Some(Seam {
                    a: Some(a),
                    va,
                    b: None,
                    vb,
                    curve,
                    interval,
                    owed: None,
                }));
            }
        }
        Ok(None)
    }

    /// Where loop `l` meets the iso line `k = c` (modulo the period `pk`): a use's vertex
    /// whose foot is within the zone of the line on the surface, or within the vertex's own
    /// distance from the surface (the pin's `seam_start` tolerance, as [`Self::band`] reads a
    /// vertex on a line), else the loop's first crossing of the line, as the use, the curve's
    /// parameter and the lifted point on the line.
    #[allow(clippy::too_many_arguments)]
    fn on_line<'l>(
        &self,
        surface: &Surface,
        l: &'l Lifted,
        k: usize,
        c: f64,
        pk: f64,
        pers: [Option<f64>; 2],
        work: &mut Work<'_>,
    ) -> Option<(&'l Use, Option<f64>, Point2)> {
        let zone = self.doc.resolution().zone().mm();
        for u in &l.uses {
            let Some(p) = u.first() else { continue };
            let line = c + ((co(p, k) - c) / pk).round() * pk;
            let on = with(p, k, line);
            let foot = surface.point(p);
            let off = self.point_of(u.start).map_or(0.0, |q| (q - foot).length());
            let reach = zone.max(off).min(MAX_TOLERANCE);
            if (surface.point(on) - foot).length() <= reach {
                return Some((u, None, on));
            }
        }
        for u in &l.uses {
            let Some(t) = crossing(u, k, c, pk) else {
                continue;
            };
            let (t, at) = if u.exact {
                (t, u.at(t))
            } else {
                match self.foot_crossing(surface, u, k, c, t, pers, work) {
                    Some(x) => x,
                    None => continue,
                }
            };
            let line = c + ((co(at, k) - c) / pk).round() * pk;
            return Some((u, Some(t), with(at, k, line)));
        }
        None
    }

    /// The vertex at the curve parameter `t` of `edge`: an end's within rounding of it, else
    /// a new one the edge is split at.
    fn vertex_at(&mut self, edge: EdgeId, t: f64) -> Result<Option<VertexId>> {
        let Some(e) = self.edge_in(edge) else {
            return Ok(None);
        };
        let (iv, [e0, e1]) = (e.interval, e.ends);
        let eps = 1e-9 * iv.length();
        if (t - iv.min()).abs() <= eps {
            return Ok(Some(e0));
        }
        if (t - iv.max()).abs() <= eps {
            return Ok(Some(e1));
        }
        Ok(self.split(edge, t)?.map(|(v, _)| v))
    }

    /// [`Self::band`]'s seam on the iso line `k = c`: from where loop `a` meets it to where
    /// loop `b` does, along the face's `side`, each loop split there where it has no vertex;
    /// `None`, nothing split, where a loop misses the line or another loop blocks it.
    #[allow(clippy::too_many_arguments)]
    fn band_at_line(
        &mut self,
        surface: &Surface,
        lifted: &[Lifted],
        [a, b]: [usize; 2],
        k: usize,
        c: f64,
        side: f64,
        pers: [Option<f64>; 2],
        work: &mut Work<'_>,
    ) -> Result<Option<Seam>> {
        let (Some(la), Some(lb)) = (lifted.get(a), lifted.get(b)) else {
            return Ok(None);
        };
        let Some(pk) = pers.get(k).copied().flatten() else {
            return Ok(None);
        };
        let ps = pers.get(1 - k).copied().flatten();
        let (Some((ua, ta, pa)), Some((ub, tb, pb))) = (
            self.on_line(surface, la, k, c, pk, pers, work),
            self.on_line(surface, lb, k, c, pk, pers, work),
        ) else {
            return Ok(None);
        };
        let mut d = (co(pb, 1 - k) - co(pa, 1 - k)) * side;
        if let Some(ps) = ps {
            d = d.rem_euclid(ps);
        }
        if d.is_nan()
            || d <= 0.0
            || Self::blocked(lifted, k, co(pa, k), co(pa, 1 - k), side, d, pers)
        {
            return Ok(None);
        }
        let end = with(pa, 1 - k, co(pa, 1 - k) + d * side);
        let Some((curve, interval)) = seam_curve(surface, pa, end) else {
            return Ok(None);
        };
        let ((ea, sa), (eb, sb)) = ((ua.edge, ua.start), (ub.edge, ub.start));
        let va = match ta {
            None => Some(sa),
            Some(t) => self.vertex_at(ea, t)?,
        };
        let vb = match tb {
            None => Some(sb),
            Some(t) => self.vertex_at(eb, t)?,
        };
        let (Some(va), Some(vb)) = (va, vb) else {
            return Ok(None);
        };
        Ok(Some(Seam {
            a: Some(a),
            va,
            b: Some(b),
            vb,
            curve,
            interval,
            owed: None,
        }))
    }

    /// Two loops winding once each, opposite ways in one direction: a seam along an iso line
    /// from a vertex of the first to the second, split at the crossing where it has no
    /// vertex there.
    fn band(
        &mut self,
        surface: &Surface,
        lifted: &[Lifted],
        a: usize,
        b: usize,
        pers: [Option<f64>; 2],
        work: &mut Work<'_>,
    ) -> Result<Option<Seam>> {
        let (Some(la), Some(lb)) = (lifted.get(a), lifted.get(b)) else {
            return Ok(None);
        };
        let k = match (la.turns, lb.turns) {
            ([ta, 0], [tb, 0]) if ta.abs() == 1 && tb == -ta => 0,
            ([0, ta], [0, tb]) if ta.abs() == 1 && tb == -ta => 1,
            _ => return Ok(None),
        };
        let (pk, ps) = if k == 0 {
            (pers[0], pers[1])
        } else {
            (pers[1], pers[0])
        };
        let Some(pk) = pk else { return Ok(None) };
        let ta = if k == 0 { la.turns[0] } else { la.turns[1] };
        // Left of a loop running `+u` is `+v`; left of one running `+v` is `-u`.
        let side = if k == 0 { ta.signum() } else { -ta.signum() } as f64;
        let zone = self.doc.resolution().zone().mm();
        // The span from `pa` to the crossing `pb` along the face's side, if any.
        let span = |pa: Point2, pb: Point2| {
            let mut d = (co(pb, 1 - k) - co(pa, 1 - k)) * side;
            if let Some(ps) = ps {
                d = d.rem_euclid(ps);
            }
            (d > 0.0).then_some(d)
        };
        // On a NURBS face, the pin's spline seam (`band_seam` `Kind::Iso`, `seam_start`,
        // PF1068): the form's own start line in the winding direction, both loops starting
        // there, split where they have no vertex on it. A seam elsewhere leaves a use running
        // across the period's end of the form, which its pcurve cannot follow.
        if let Surface::Nurbs(n) = surface {
            let axis = if k == 0 { ParamAxis::U } else { ParamAxis::V };
            let c = n.knot_vector(axis).ends().0;
            if let Some(seam) =
                self.band_at_line(surface, lifted, [a, b], k, c, side, pers, work)?
            {
                return Ok(Some(seam));
            }
        }
        // First a vertex of the second loop on the iso line through a vertex of the first: within
        // the zone of it, or within the vertex's own distance from the surface of its foot (the
        // pin's `seam_start`): a surface a little off its edges puts each loop's vertex that far
        // off every line of it, and the loop then crosses the line too near the vertex for a
        // split. The gaps step raises the vertex to the seam's end.
        for ua in &la.uses {
            let Some(pa) = ua.first() else { continue };
            let c = co(pa, k);
            for ub in &lb.uses {
                let Some(pb) = ub.first() else { continue };
                let on = with(pb, k, c);
                let foot = surface.point(pb);
                // On a NURBS face only: the pin widens only its spline seam's (`Kind::Iso`).
                let off = match surface {
                    Surface::Nurbs(_) => {
                        self.point_of(ub.start).map_or(0.0, |p| (p - foot).length())
                    }
                    _ => 0.0,
                };
                let reach = zone.max(off).min(MAX_TOLERANCE);
                if (surface.point(on) - foot).length() > reach {
                    continue;
                }
                let Some(d) = span(pa, on) else { continue };
                if Self::blocked(lifted, k, c, co(pa, 1 - k), side, d, pers) {
                    continue;
                }
                let end = with(pa, 1 - k, co(pa, 1 - k) + d * side);
                if let Some((curve, interval)) = seam_curve(surface, pa, end) {
                    return Ok(Some(Seam {
                        a: Some(a),
                        va: ua.start,
                        b: Some(b),
                        vb: ub.start,
                        curve,
                        interval,
                        owed: None,
                    }));
                }
            }
        }
        // Then the second loop's crossing of the iso line, split there.
        for ua in &la.uses {
            let Some(pa) = ua.first() else { continue };
            let c = co(pa, k);
            for ub in &lb.uses {
                let Some(t) = crossing(ub, k, c, pk) else {
                    continue;
                };
                let (t, at) = if ub.exact {
                    (t, ub.at(t))
                } else {
                    match self.foot_crossing(surface, ub, k, c, t, pers, work) {
                        Some(x) => x,
                        None => continue,
                    }
                };
                let on = with(at, k, c);
                let Some(d) = span(pa, on) else { continue };
                if Self::blocked(lifted, k, c, co(pa, 1 - k), side, d, pers) {
                    continue;
                }
                let end = with(pa, 1 - k, co(pa, 1 - k) + d * side);
                let Some((curve, interval)) = seam_curve(surface, pa, end) else {
                    continue;
                };
                let edge = ub.edge;
                let Some(e) = self.edge_in(edge) else {
                    continue;
                };
                let (iv, [e0, e1]) = (e.interval, e.ends);
                let eps = 1e-9 * iv.length();
                // At an end the vertex there is the crossing; inside, the edge is split.
                let vb = if (t - iv.min()).abs() <= eps {
                    e0
                } else if (t - iv.max()).abs() <= eps {
                    e1
                } else {
                    let Some((v, _)) = self.split(edge, t)? else {
                        continue;
                    };
                    v
                };
                return Ok(Some(Seam {
                    a: Some(a),
                    va: ua.start,
                    b: Some(b),
                    vb,
                    curve,
                    interval,
                    owed: None,
                }));
            }
        }
        Ok(None)
    }

    /// The seam of a band on a cylinder or a cone between its winding loops `la` and `lb` (the
    /// face on `la`'s left) when its other loops together reach every angle, so no ruling from
    /// one to the other misses them (pin `seam_through_loops`, #25089: a tube with windows
    /// overlapping in angle). The seam runs along one ruling through the loops it crosses:
    /// from `la` up to the first other loop, on from where the ruling leaves it to the next, and
    /// so on to `lb`, each stretch a seam edge joining the loops at its ends, as
    /// [`Self::add_seam`] joins two. Cut so, the band with its holes is one disc in `(u, v)`
    /// (J. Erickson and S. Har-Peled, "Optimally cutting a surface into a disk", Discrete
    /// Comput. Geom. 31 (2004) 37-59): no window is crossed twice in one stretch, which would cut
    /// a piece off.
    ///
    /// The rulings tried are the middles of the ranges between the loops' vertices' angles,
    /// widest first. One is taken where its crossings, from `la` up, are one of `la`, two of each
    /// other loop it meets, one after the other and each loop once, and one of `lb`, each
    /// further than the zone from the next. Each crossing is at a vertex of its edge or splits
    /// the edge there. Any other shape waits ([`Waits::Seamless`]).
    fn band_through(
        &mut self,
        fi: usize,
        entity: u64,
        surface: &Surface,
        lifted: &[Lifted],
        [a, b]: [usize; 2],
        pers: [Option<f64>; 2],
    ) -> Result<()> {
        let seamless = || {
            Err(BuildError::Pending {
                entity,
                waits: Waits::Seamless,
            })
        };
        let Some(la) = lifted.get(a) else {
            return seamless();
        };
        let k = match la.turns {
            [t, 0] if t.abs() == 1 => 0,
            [0, t] if t.abs() == 1 => 1,
            _ => return seamless(),
        };
        let Some(pk) = pers.get(k).copied().flatten() else {
            return seamless();
        };
        let ps = pers.get(1 - k).copied().flatten();
        let ta = la.turns.get(k).copied().unwrap_or(0);
        // Left of a loop running `+u` is `+v`; left of one running `+v` is `-u`.
        let side = if k == 0 { ta.signum() } else { -ta.signum() } as f64;
        let zone = self.doc.resolution().zone().mm();
        // Each other loop must wind round nothing: a hole in the band.
        if lifted
            .iter()
            .enumerate()
            .any(|(i, l)| i != a && i != b && l.turns != [0, 0])
        {
            return seamless();
        }
        // The angles of the loops' vertices, and the ranges between them round the turn,
        // widest first.
        let mut ends: Vec<f64> = lifted
            .iter()
            .flat_map(|l| &l.uses)
            .filter_map(Use::first)
            .map(|p| co(p, k).rem_euclid(pk))
            .collect();
        ends.sort_by(f64::total_cmp);
        ends.dedup();
        let mut ranges: Vec<(f64, f64)> = Vec::with_capacity(ends.len());
        for (i, &x) in ends.iter().enumerate() {
            let next = ends
                .get(i + 1)
                .copied()
                .or_else(|| ends.first().map(|f| f + pk));
            if let Some(y) = next {
                ranges.push((y - x, x + 0.5 * (y - x)));
            }
        }
        ranges.sort_by(|x, y| y.0.total_cmp(&x.0).then(x.1.total_cmp(&y.1)));
        // (height along the face's side from `la`, loop, edge, curve parameter, uv point).
        let mut chosen: Option<Vec<Crossed>> = None;
        for &(width, c) in ranges.iter().take(MAX_RULINGS) {
            if width.is_nan() || width <= 0.0 {
                break;
            }
            let mut found = Vec::new();
            for (li, l) in lifted.iter().enumerate() {
                for u in &l.uses {
                    for t in crossings(u, k, c, pk) {
                        found.push((li, u.edge, t, u.at(t)));
                    }
                }
            }
            let Some(&(_, _, _, from)) = found.iter().find(|x| x.0 == a) else {
                continue;
            };
            let height = |p: Point2| {
                let mut d = (co(p, 1 - k) - co(from, 1 - k)) * side;
                if let Some(ps) = ps {
                    d = d.rem_euclid(ps);
                }
                d
            };
            let mut crossed: Vec<Crossed> = found
                .into_iter()
                .map(|(li, e, t, p)| (height(p), li, e, t, p))
                .collect();
            crossed.sort_by(|x, y| x.0.total_cmp(&y.0));
            let n = crossed.len();
            let loop_at = |i: usize| crossed.get(i).map(|x| x.1);
            let mut ordered = n >= 4
                && n.is_multiple_of(2)
                && loop_at(0) == Some(a)
                && n.checked_sub(1).and_then(loop_at) == Some(b);
            let mut others: Vec<usize> = Vec::new();
            for i in (1..n.saturating_sub(1)).step_by(2) {
                let (Some(x), Some(y)) = (loop_at(i), loop_at(i + 1)) else {
                    ordered = false;
                    break;
                };
                ordered &= x == y && x != a && x != b && !others.contains(&x);
                others.push(x);
            }
            let apart = crossed.windows(2).all(|w| match w {
                [p, q] => (surface.point(q.4) - surface.point(p.4)).length() > zone,
                _ => true,
            });
            if ordered && apart {
                chosen = Some(crossed);
                break;
            }
        }
        let Some(crossed) = chosen else {
            return seamless();
        };
        // Each crossing's vertex: an end of its edge it is at, else a split of the edge there.
        // An edge met twice is split at its higher parameter first, so its lower crossing is on
        // the first piece.
        let mut vertex: Vec<Option<VertexId>> = vec![None; crossed.len()];
        let mut cuts: Vec<(EdgeId, f64, usize)> = Vec::new();
        for (i, &(_, _, e, t, _)) in crossed.iter().enumerate() {
            let Some(x) = self.edge_in(e) else {
                return seamless();
            };
            let (iv, [e0, e1]) = (x.interval, x.ends);
            let eps = 1e-9 * iv.length();
            let at = if (t - iv.min()).abs() <= eps {
                Some(e0)
            } else if (t - iv.max()).abs() <= eps {
                Some(e1)
            } else {
                cuts.push((e, t, i));
                None
            };
            if let Some(slot) = vertex.get_mut(i) {
                *slot = at;
            }
        }
        cuts.sort_by(|x, y| x.0.cmp(&y.0).then(y.1.total_cmp(&x.1)));
        if cuts.len() > MAX_SPLITS {
            return seamless();
        }
        let mut now: Vec<(EdgeId, EdgeId)> = Vec::new();
        for (e, t, i) in cuts {
            let id = now.iter().rev().find(|x| x.0 == e).map_or(e, |x| x.1);
            let Some((v, [lower, _])) = self.split(id, t)? else {
                return seamless();
            };
            now.push((e, lower));
            if let Some(slot) = vertex.get_mut(i) {
                *slot = Some(v);
            }
        }
        // The stretches inside the face, from the lowest: each joins the loops at its ends.
        for (pair, ends) in crossed.chunks(2).zip(vertex.chunks(2)) {
            let ([lo, hi], [Some(va), Some(vb)]) = (pair, ends) else {
                return seamless();
            };
            let start = with(lo.4, k, c_of(lo.4, k, pk, crossed.first().map(|x| x.4)));
            let end = with(start, 1 - k, co(start, 1 - k) + (hi.0 - lo.0) * side);
            let Some((curve, interval)) = seam_curve(surface, start, end) else {
                return seamless();
            };
            let (Some(sa), Some(sb)) = (self.loop_of(fi, *va), self.loop_of(fi, *vb)) else {
                return seamless();
            };
            if sa == sb {
                return seamless();
            }
            self.add_seam(
                fi,
                entity,
                Seam {
                    a: Some(sa),
                    va: *va,
                    b: Some(sb),
                    vb: *vb,
                    curve,
                    interval,
                    owed: None,
                },
            )?;
        }
        Ok(())
    }

    /// The loop of face `fi` with a use that leaves vertex `v`.
    fn loop_of(&self, fi: usize, v: VertexId) -> Option<usize> {
        let f = self.faces.get(fi)?;
        f.loops
            .iter()
            .position(|l| l.iter().any(|&u| self.start_of(u) == Some(v)))
    }

    /// Adds `seam` to face `fi` as an edge of its entity, and makes its loops one: the first
    /// loop from the seam's start, the seam, the second loop from its end, the seam back.
    fn add_seam(&mut self, fi: usize, entity: u64, seam: Seam) -> Result<()> {
        let ends = [seam.va, seam.vb];
        let id = self.draft.add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: seam.curve.clone(),
                interval: seam.interval,
            },
            ends,
        ))?;
        self.edges.push(EdgeIn {
            entity,
            id,
            curve: seam.curve,
            interval: seam.interval,
            ends,
            file: false,
            owed: seam.owed,
        });
        let Some(f) = self.faces.get(fi) else {
            return Ok(());
        };
        let natural = f.natural;
        let nat = |l: &Vec<(EdgeId, Sense)>| if natural { l.clone() } else { reversed(l) };
        let from = |l: Option<usize>, v: VertexId| -> Option<Vec<(EdgeId, Sense)>> {
            let Some(l) = l else { return Some(Vec::new()) };
            let uses = nat(f.loops.get(l)?);
            let at = uses.iter().position(|&u| self.start_of(u) == Some(v))?;
            Some(
                uses.iter()
                    .cycle()
                    .skip(at)
                    .take(uses.len())
                    .copied()
                    .collect(),
            )
        };
        let (Some(first), Some(second)) = (from(seam.a, seam.va), from(seam.b, seam.vb)) else {
            return Err(BuildError::Pending {
                entity,
                waits: Waits::Seamless,
            });
        };
        let mut merged = first;
        merged.push((id, Sense::Forward));
        merged.extend(second);
        merged.push((id, Sense::Reversed));
        if !natural {
            merged = reversed(&merged);
        }
        let mut gone: Vec<usize> = seam.a.into_iter().chain(seam.b).collect();
        gone.sort_unstable();
        if let Some(f) = self.faces.get_mut(fi) {
            for &g in gone.iter().rev() {
                if g < f.loops.len() {
                    f.loops.remove(g);
                }
            }
            f.loops.insert(0, merged);
            f.points.clear();
        }
        Ok(())
    }
}

/// The curve parameter in `u`'s range where its lifted coordinate `k` is `c` modulo `pk`, by
/// bisection between the samples that bracket it.
/// The middle of the widest stretch of one turn (`[0, 1)`, periodic) that none of `spans`
/// covers, each span `(lo, hi)` with `lo` in `[0, 1)` and `hi - lo < 1`, when the middle is
/// clear of them by more than `clear` (the pin's `widest_free`, read from extents, not
/// samples); `None` otherwise.
fn widest_free(spans: &mut [(f64, f64)], clear: f64) -> Option<f64> {
    spans.sort_by(|a, b| a.0.total_cmp(&b.0));
    let &(first, _) = spans.first()?;
    // Sweep once round from the first start: the end reached so far, and the widest gap.
    let mut reach = f64::NEG_INFINITY;
    let mut best: Option<(f64, f64)> = None;
    for &(lo, hi) in spans.iter() {
        if reach > f64::NEG_INFINITY && lo > reach && best.is_none_or(|(g, _)| lo - reach > g) {
            best = Some((lo - reach, reach));
        }
        reach = reach.max(hi);
    }
    // The gap from the last end round to the first start.
    let wrap_gap = first + 1.0 - reach;
    if wrap_gap > 0.0 && best.is_none_or(|(g, _)| wrap_gap > g) {
        best = Some((wrap_gap, reach));
    }
    let (gap, from) = best?;
    (0.5 * gap > clear).then(|| (from + 0.5 * gap).rem_euclid(1.0))
}

fn crossing(u: &Use, k: usize, c: f64, pk: f64) -> Option<f64> {
    if let Some(ts) = exact_crossings(u, k, c, pk, true) {
        return ts.first().copied();
    }
    let pairs = u.ts.iter().zip(&u.pts).zip(u.ts.iter().zip(&u.pts).skip(1));
    for ((&t0, &p0), (&t1, &p1)) in pairs {
        let (g0, g1) = (co(p0, k), co(p1, k));
        let (lo, hi) = (g0.min(g1), g0.max(g1));
        let target = c + ((lo - c) / pk).ceil() * pk;
        if target > hi {
            continue;
        }
        let f = |t: f64| co(u.at(t), k) - target;
        let (mut a, mut b) = (t0, t1);
        let mut fa = f(a);
        for _ in 0..60 {
            if fa == 0.0 {
                return Some(a);
            }
            let m = 0.5 * (a + b);
            let fm = f(m);
            if (fm < 0.0) == (fa < 0.0) {
                (a, fa) = (m, fm);
            } else {
                b = m;
            }
        }
        return Some(0.5 * (a + b));
    }
    None
}

/// A ruling's crossing of a loop: its height along the face's side from the first rim's, the
/// loop, the edge, the edge curve's parameter and the lifted point.
type Crossed = (f64, usize, EdgeId, f64, Point2);

/// The ruling's coordinate `k` at `p`: the ruling through the first crossing `first`, taken
/// to the period `p` lies in, so every stretch lies on one line.
fn c_of(p: Point2, k: usize, pk: f64, first: Option<Point2>) -> f64 {
    let c = first.map_or_else(|| co(p, k), |f| co(f, k));
    c + ((co(p, k) - c) / pk).round() * pk
}

/// Every curve parameter in `u`'s range where its lifted coordinate `k` is `c` modulo `pk`,
/// by bisection between the samples that bracket it: each crossing once, a sample on the line
/// counted with the pair it enters.
fn crossings(u: &Use, k: usize, c: f64, pk: f64) -> Vec<f64> {
    if let Some(ts) = exact_crossings(u, k, c, pk, false) {
        return ts;
    }
    let off = |g: f64| (g - c + 0.5 * pk).rem_euclid(pk) - 0.5 * pk;
    let mut out = Vec::new();
    let pairs = u.ts.iter().zip(&u.pts).zip(u.ts.iter().zip(&u.pts).skip(1));
    for ((&t0, &p0), (&t1, &p1)) in pairs {
        let (d0, d1) = (off(co(p0, k)), off(co(p1, k)));
        // Past the opposite line the offset jumps a period: no crossing there.
        let jump = (d1 - d0).abs();
        if jump.is_nan() || jump >= 0.5 * pk {
            continue;
        }
        if !((d0 < 0.0 && d1 >= 0.0) || (d1 < 0.0 && d0 >= 0.0)) {
            continue;
        }
        let f = |t: f64| off(co(u.at(t), k));
        let (mut a, mut b) = (t0, t1);
        let mut fa = d0;
        for _ in 0..60 {
            if fa == 0.0 {
                break;
            }
            let m = 0.5 * (a + b);
            let fm = f(m);
            if (fm < 0.0) == (fa < 0.0) {
                (a, fa) = (m, fm);
            } else {
                b = m;
            }
        }
        out.push(if fa == 0.0 { a } else { 0.5 * (a + b) });
    }
    out
}

/// The parameters strictly inside `(lo, hi)` where the coordinate `k` of the closed-form
/// pcurve `pc` turns, so that between them it is monotone; `None` for a kind with no such form
/// here. A uv line is linear in `t`. An angle line's angle coordinate is the arc parameter of
/// an angle linear in `t`, which grows with the angle ([`scx_curve::arcs::Arcs::parameter`]:
/// `tan` of half the angle on each arc, continuous across arcs), and its other coordinate is
/// linear; an angle wave's `u` is the same. A circle's or an ellipse's coordinates, and an
/// angle wave's `v`, are harmonic in `t` ([`harmonic`]), turning where the derivative is zero.
/// A 3-D curve through a chart ([`chart_turns`]) turns where its chart coordinate does.
fn turns_of(pc: &Curve2, k: usize, lo: f64, hi: f64) -> Option<Vec<f64>> {
    let harmonic_k = match pc {
        Curve2::Line(_) | Curve2::AngleLine(_) => false,
        Curve2::AngleWave(_) => k == 1,
        Curve2::Circle(_) | Curve2::Ellipse(_) => true,
        Curve2::OnChart(o) => return chart_turns(o, k, lo, hi),
        _ => return None,
    };
    if !harmonic_k {
        return Some(Vec::new());
    }
    let (_, a, b) = harmonic(|t| co(pc.point(t), k));
    // The derivative is `b cos t - a sin t`.
    harmonic_zeros((0.0, b, -a), lo, hi)
}

/// `(m, a, b)` of a function known to be `m + a cos t + b sin t`, from its values at `t` = 0,
/// `pi` and `pi / 2`.
fn harmonic(f: impl Fn(f64) -> f64) -> (f64, f64, f64) {
    let (f0, f1) = (f(0.0), f(PI));
    let m = 0.5 * (f0 + f1);
    (m, 0.5 * (f0 - f1), f(FRAC_PI_2) - m)
}

/// The zeros strictly inside `(lo, hi)` of `m + a cos t + b sin t`, which is
/// `m + r cos(t - phi)` with `r = |(a, b)|` and `phi = atan2(b, a)`: `phi ± acos(-m / r)` and
/// every turn from them. None listed for `r` zero: no zero, or zero everywhere, where the
/// function whose derivative it is stays constant, monotone too. `None` for an infinite
/// range.
fn harmonic_zeros((m, a, b): (f64, f64, f64), lo: f64, hi: f64) -> Option<Vec<f64>> {
    if !lo.is_finite() || !hi.is_finite() {
        return None;
    }
    let r = fmath::hypot(a, b);
    if r == 0.0 || m.abs() > r {
        return Some(Vec::new());
    }
    let phi = fmath::atan2(b, a);
    let w = fmath::acos((-m / r).clamp(-1.0, 1.0));
    let turn = 2.0 * PI;
    let mut out = Vec::new();
    for base in [phi - w, phi + w] {
        let mut t = base + ((lo - base) / turn).floor() * turn;
        while t < hi {
            if t > lo {
                out.push(t);
            }
            t += turn;
        }
    }
    out.sort_by(f64::total_cmp);
    out.dedup();
    Some(out)
}

/// [`turns_of`] for a 3-D line, circle or ellipse through a cylinder's, a cone's or a
/// sphere's chart, or a torus's `u` (the chart's table, `scx_curve::chart`). Its `u` is the
/// turn at the local `(x, y)`, monotone in their angle, whose derivative has the sign of
/// `x y' - y x'`: for a line a constant, and for a conic, with `x` and `y` harmonic, again
/// harmonic, `(a1 b2 - a2 b1) + (a0 b2 - b0 a2) cos t + (b0 a1 - a0 b1) sin t` for
/// `x = a0 + a1 cos t + a2 sin t` and `y = b0 + b1 cos t + b2 sin t`. Its `v` on a cylinder
/// or a cone is `z`, and on a sphere the half turn at `(rho, z)`, monotone in `z` there:
/// linear on a line, harmonic on a conic. The roots, on the 3-D curve's parameter, are moved
/// onto the pcurve's by its shift, which is increasing.
fn chart_turns(o: &OnChart, k: usize, lo: f64, hi: f64) -> Option<Vec<f64>> {
    let chart = o.chart();
    let frame = chart.frame();
    let local = |axis: Vec3| {
        let curve = o.curve().clone();
        let origin = frame.origin();
        move |t: f64| (curve.point(t) - origin).dot(axis)
    };
    let conic = match o.curve() {
        Curve::Line(_) => false,
        Curve::Circle(_) | Curve::Ellipse(_) => true,
        _ => return None,
    };
    let shift = o.shift();
    let (tlo, thi) = (shift.unapply(lo), shift.unapply(hi));
    let round = matches!(
        chart.kind(),
        ChartKind::Cylinder { .. } | ChartKind::Cone | ChartKind::Sphere
    );
    let zeros = match k {
        0 if round || matches!(chart.kind(), ChartKind::Torus { .. }) => {
            if !conic {
                return Some(Vec::new());
            }
            let (a0, a1, a2) = harmonic(local(*frame.x()));
            let (b0, b1, b2) = harmonic(local(*frame.y()));
            let w = (a1 * b2 - a2 * b1, a0 * b2 - b0 * a2, b0 * a1 - a0 * b1);
            harmonic_zeros(w, tlo, thi)?
        }
        1 if round => {
            if !conic {
                return Some(Vec::new());
            }
            let (_, a, b) = harmonic(local(*frame.z() * chart.sense().sign()));
            harmonic_zeros((0.0, b, -a), tlo, thi)?
        }
        _ => return None,
    };
    Some(
        zeros
            .into_iter()
            .map(|t| shift.apply(t))
            .filter(|&s| lo < s && s < hi)
            .collect(),
    )
}

/// Every parameter of a closed-form use (its pcurve exact, with [`turns_of`]) where its lifted coordinate `k` is
/// `c` modulo `pk`, in the use's direction, each point of it on the line once; with `end`
/// false the use's last point is left to the use after it. Between the turns of [`turns_of`]
/// the coordinate is monotone, so each whole-period level between a piece's end values is met
/// there once, and bisection finds it to rounding: no crossing is missed or doubled between
/// samples. `None` for a use without a closed form, whose crossings are read from samples.
fn exact_crossings(u: &Use, k: usize, c: f64, pk: f64, end: bool) -> Option<Vec<f64>> {
    if !u.exact || pk.is_nan() || pk <= 0.0 {
        return None;
    }
    let (&first, &last) = (u.ts.first()?, u.ts.last()?);
    let (lo, hi) = (first.min(last), first.max(last));
    let mut cuts = vec![lo];
    cuts.extend(turns_of(&u.pc, k, lo, hi)?);
    cuts.push(hi);
    let g = |t: f64| co(u.at(t), k);
    let mut out = Vec::new();
    for w in cuts.windows(2) {
        let [p, q] = *w else { continue };
        let (gp, gq) = (g(p), g(q));
        let rising = gq > gp;
        let mut level = c + ((gp.min(gq) - c) / pk).ceil() * pk;
        while level <= gp.max(gq) {
            let t = if gp == level {
                p
            } else if gq == level {
                q
            } else {
                let (mut a, mut b) = (p, q);
                for _ in 0..60 {
                    let mid = 0.5 * (a + b);
                    if (g(mid) < level) == rising {
                        a = mid;
                    } else {
                        b = mid;
                    }
                }
                0.5 * (a + b)
            };
            out.push(t);
            level += pk;
        }
    }
    out.sort_by(f64::total_cmp);
    out.dedup();
    if first > last {
        out.reverse();
    }
    if !end {
        out.retain(|&t| t != last);
    }
    Some(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_curve::Circle2;
    use scx_num::frame::Frame2;

    /// A unit circle in uv whose three samples (at 0, pi and 2 pi) all lie on `v = 0`: the
    /// samples see no crossing of `v = 1/2`, the closed form both, at `pi/6` and `5 pi/6`.
    #[test]
    fn a_circle_crossing_twice_between_samples_is_crossed_twice() {
        let frame = Frame2::new(Point2 { x: 0.0, y: 0.0 }, Vec2 { x: 1.0, y: 0.0 }).unwrap();
        let circle = Circle2::new(frame, Length::from_mm(1.0), Sense::Forward).unwrap();
        let pc = Curve2::Circle(circle);
        let ts = vec![0.0, PI, 2.0 * PI];
        let pts = ts.iter().map(|&t| pc.point(t)).collect();
        let mut u = Use {
            edge: EdgeId::from_raw(0),
            start: VertexId::from_raw(0),
            pc,
            exact: true,
            shift: Vec2::default(),
            ts,
            pts,
        };
        let ts = exact_crossings(&u, 1, 0.5, 100.0, false).unwrap();
        assert_eq!(ts.len(), 2, "{ts:?}");
        assert!((ts[0] - PI / 6.0).abs() < 1e-12, "{ts:?}");
        assert!((ts[1] - 5.0 * PI / 6.0).abs() < 1e-12, "{ts:?}");
        assert_eq!(crossing(&u, 1, 0.5, 100.0), Some(ts[0]));
        // Without the closed form the samples are the read, and they miss both.
        u.exact = false;
        assert!(exact_crossings(&u, 1, 0.5, 100.0, false).is_none());
        assert!(crossings(&u, 1, 0.5, 100.0).is_empty());
    }

    /// `1/2 + cos t` is zero at `2 pi/3` and `4 pi/3` in each turn; `2 + cos t` nowhere; a
    /// zero function lists none.
    /// The pin's `widest_free`: the middle of the widest stretch no span covers, round the
    /// turn's end where that is widest, and none where the spans leave no stretch clear.
    #[test]
    fn the_widest_free_stretch_is_found_round_the_turn() {
        let mid = widest_free(&mut [(0.1, 0.2), (0.25, 0.3)], 0.0);
        assert!(mid.is_some_and(|m| (m - 0.7).abs() < 1e-12), "{mid:?}");
        let mid = widest_free(&mut [(0.6, 0.9), (0.2, 0.25), (0.25, 0.5)], 0.0);
        assert!(mid.is_some_and(|m| (m - 0.05).abs() < 1e-12), "{mid:?}");
        let mid = widest_free(&mut [(0.5, 0.8), (0.1, 0.55)], 0.0);
        assert!(mid.is_some_and(|m| (m - 0.95).abs() < 1e-12), "{mid:?}");
        assert_eq!(widest_free(&mut [(0.1, 0.8), (0.7, 1.15)], 0.0), None);
        assert_eq!(widest_free(&mut [(0.0, 0.9)], 0.05), None);
        assert!(widest_free(&mut [(0.0, 0.9)], 0.04).is_some());
        assert_eq!(widest_free(&mut [], 0.0), None);
    }

    #[test]
    fn a_harmonic_has_its_closed_form_zeros() {
        let z = harmonic_zeros((0.5, 1.0, 0.0), 0.0, 4.0 * PI).unwrap();
        let want = [2.0, 4.0, 8.0, 10.0].map(|x| x * PI / 3.0);
        assert_eq!(z.len(), 4, "{z:?}");
        for (g, w) in z.iter().zip(want) {
            assert!((g - w).abs() < 1e-12, "{z:?}");
        }
        assert!(
            harmonic_zeros((2.0, 1.0, 0.0), 0.0, 4.0 * PI)
                .unwrap()
                .is_empty()
        );
        assert!(
            harmonic_zeros((0.0, 0.0, 0.0), 0.0, 1.0)
                .unwrap()
                .is_empty()
        );
        let (m, a, b) = harmonic(|t| 3.0 + 2.0 * fmath::cos(t) - 5.0 * fmath::sin(t));
        assert!((m - 3.0).abs() < 1e-12 && (a - 2.0).abs() < 1e-12 && (b + 5.0).abs() < 1e-12);
    }
}
