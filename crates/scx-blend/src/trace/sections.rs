// Written for solidcorex. Apache-2.0.

//! The sections of a traced chain at sampled stations (row `BL63c`, the crease trim of a
//! chain whose section changes along it): at each station the ball touching both supports,
//! solved on the face its foot actually lies on.
//!
//! The pin's order of work (`fillet_executive::session::trim_at_creases`, over the sheet
//! `fillet_overflow` builds): the round's sheet is the ball rolled along the chain, its
//! supports swapped across each smooth seam a foot crosses (the pin's `Recovery`, the
//! roll-over of a spring curve past a smooth edge), and run on past the chain's ends on
//! the supports continued. Here a run of the trace is sampled at given parameters of its
//! spine, marched outward from the middle of its rails; a station whose foot lies off its
//! face is solved again on each face across a smooth seam of that face, seeded at the foot,
//! and the first whose foot is on its face is kept, with that face's support used from
//! there on. A foot off its face with no such neighbour (past the chain's ends) stays on
//! the support continued.
//!
//! The stations are solved by the blend's own station system; the sheet between them is
//! the loft's interpolant, so the sections are sampled, not certified.

use std::sync::Arc;

use scx_brep::{Brep, FaceId, UvSide};
use scx_num::budget::{Budget, Stop};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::blend::{Blend, FeetNear, Station, Support};

use super::neighbour::{side_across, smooth_neighbours};
use super::{Run, Tracer, placeholder};
use crate::TraceError;
use crate::chain::curve_of;

/// One sampled section: the ball's centre and its feet, in the run's support order.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Chord {
    pub(crate) centre: Point3,
    pub(crate) feet: [Point3; 2],
}

/// The stations of a run as sampled: its blend on the current supports and faces.
struct Rolling<'a> {
    body: &'a Brep,
    run: &'a Run,
    faces: [FaceId; 2],
    blend: Blend,
}

/// The parameters a run's stations may take: from the least to the greatest end of its
/// rails (so past the chain's ends where a rail runs on).
pub(crate) fn span(run: &Run) -> [f64; 2] {
    let rails = run.rails();
    [rails[0][0].min(rails[1][0]), rails[0][1].max(rails[1][1])]
}

/// The sections of `run` at the parameters `ts` (ascending, within [`span`]), each solved
/// on the face its foot lies on: marched from the middle of the rails' common span outward
/// both ways, so each support swap is seen in order (the module docs). Where `proved` is
/// false the sections are only compared with, and one whose feet are on its faces takes the
/// same root without the station's proof ([`Blend::feet_from`]), if no more than
/// [`SETTLED`] of `tol` is left of its system.
///
/// # Errors
///
/// [`TraceError::Station`] where a station on the run's own supports does not solve, the
/// budget's and the stop's.
pub(crate) fn chords_at(
    body: &Brep,
    run: &Run,
    ts: &[f64],
    proved: bool,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Chord>, TraceError> {
    let rails = run.rails();
    // the first station where both rails stand, then outward both ways
    let a = rails[0][0].max(rails[1][0]);
    let b = rails[0][1].min(rails[1][1]);
    let start = 0.5 * (a + b);
    let [s0, s1] = run.blend().supports();
    let station_err = |cause| TraceError::Station {
        edge: run.edge(),
        cause,
    };
    budget.charge(1)?;
    let first = run
        .blend()
        .station_from(start, [s0.rail().point(start), s1.rail().point(start)])
        .map_err(station_err)?;
    let mut out: Vec<Chord> = Vec::with_capacity(ts.len());
    let split = ts.partition_point(|t| *t < start);
    let (below, above) = ts.split_at(split);
    let mut downward: Vec<Chord> = Vec::with_capacity(below.len());
    for (part, into_out) in [(below, false), (above, true)] {
        let mut r = Rolling {
            body,
            run,
            faces: run.faces(),
            blend: run.blend().clone(),
        };
        let mut seed = first.uv();
        let order: Vec<f64> = if into_out {
            part.to_vec()
        } else {
            part.iter().rev().copied().collect()
        };
        for t in order {
            stop.check()?;
            budget.charge(1)?;
            let near = if proved {
                None
            } else {
                r.near(t, seed, tol, budget, stop)?
            };
            let c = if let Some(n) = near {
                seed = n.uv;
                Chord {
                    centre: n.centre,
                    feet: n.feet,
                }
            } else {
                let s = r.blend.station_from(t, seed).map_err(station_err)?;
                let s = r.on_faces(t, s, tol, budget, stop)?;
                seed = s.uv();
                Chord {
                    centre: s.centre(),
                    feet: s.feet(),
                }
            };
            if into_out {
                out.push(c);
            } else {
                downward.push(c);
            }
        }
    }
    downward.reverse();
    downward.extend(out);
    Ok(downward)
}

/// The share of the tolerance that may be left of an unproved section's system.
pub(crate) const SETTLED: f64 = 1e-3;

impl Rolling<'_> {
    /// The unproved section at `t`; `None` where it does not settle or a foot of it is off
    /// its face.
    fn near(
        &self,
        t: f64,
        seed: [Point2; 2],
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<FeetNear>, TraceError> {
        let Ok(n) = self.blend.feet_from(t, seed) else {
            return Ok(None);
        };
        if n.residual > SETTLED * tol {
            return Ok(None);
        }
        for first in [true, false] {
            if !pick(self.run.past(), first)
                && on_face(
                    self.body,
                    pick(self.faces, first),
                    pick(n.feet, first),
                    budget,
                    stop,
                )? == UvSide::Outside
            {
                return Ok(None);
            }
        }
        Ok(Some(n))
    }

    /// `s` at `t`, or the station solved on the face across a smooth seam where a foot of
    /// `s` is off its face and on that neighbour (the module docs).
    fn on_faces(
        &mut self,
        t: f64,
        s: Station,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Station, TraceError> {
        for first in [true, false] {
            if pick(self.run.past(), first) {
                continue;
            }
            let foot = pick(s.feet(), first);
            if on_face(self.body, pick(self.faces, first), foot, budget, stop)? != UvSide::Outside {
                continue;
            }
            if let Some(found) = self.swap(first, t, &s, tol, budget, stop)? {
                return Ok(found);
            }
        }
        Ok(s)
    }

    /// The station at `t` with the first slot's support (the second's where `first` is
    /// false) swapped for a smooth neighbour of its face whose foot lies on it; the swap is
    /// kept.
    fn swap(
        &mut self,
        first: bool,
        t: f64,
        s: &Station,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Station>, TraceError> {
        let edge = self.run.edge();
        let (_, edge_t) = curve_of(self.body, edge)?;
        let tracer = Tracer {
            body: self.body,
            edge,
            faces: self.faces,
            blend: self.blend.clone(),
            edge_t,
            tol,
            scale: s.offsets().into_iter().fold(0.0, |m, o| m.max(o.abs())),
            entry: None,
            vanish: [None, None],
            zeros: [None, None],
            runs_out: [false; 2],
            past: self.run.past(),
            unrolled: [None, None],
            swapped: [None, None],
            sampled: None,
        };
        let face = pick(self.faces, first);
        let other = pick(self.faces, !first);
        let foot = pick(s.feet(), first);
        let [a, b] = self.blend.supports();
        let own_side = if first { a.side() } else { b.side() };
        for (seam, onto) in smooth_neighbours(&tracer, face, other, budget, stop)? {
            let Some(side) = side_across(self.body, seam, face, onto, own_side, budget, stop)?
            else {
                continue;
            };
            let Some(f) = self.body.face(onto) else {
                continue;
            };
            budget.charge(1)?;
            let Ok(inv) = f.surface().invert(foot, None, None, budget, stop) else {
                continue;
            };
            let at = inv.foot().at;
            let [u0, u1] = s.uv();
            let seeds = if first { [at, u1] } else { [u0, at] };
            let kept = if first { b } else { a };
            let moved = Support::new(Arc::new(f.surface().clone()), side, placeholder(at)?);
            let held = Support::new(
                kept.shared().clone(),
                kept.side(),
                placeholder(pick(seeds, !first))?,
            );
            let pair = if first { [moved, held] } else { [held, moved] };
            let own = &self.blend;
            let Ok(blend) = Blend::new(pair, own.spine().clone(), own.size(), own.section()) else {
                continue;
            };
            budget.charge(1)?;
            let Ok(next) = blend.station_from(t, seeds) else {
                continue;
            };
            if on_face(self.body, onto, pick(next.feet(), first), budget, stop)? == UvSide::Outside
            {
                continue;
            }
            self.blend = blend;
            let [f0, f1] = &mut self.faces;
            *(if first { f0 } else { f1 }) = onto;
            return Ok(Some(next));
        }
        Ok(None)
    }
}

/// The first of `pair`, or the second where `first` is false.
fn pick<T: Copy>(pair: [T; 2], first: bool) -> T {
    let [a, b] = pair;
    if first { a } else { b }
}

/// Where `p` (on `face`'s surface) lies against the face: its foot's parameters read
/// against the face's region; [`UvSide::Near`] where the region cannot tell.
fn on_face(
    body: &Brep,
    face: FaceId,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<UvSide, TraceError> {
    let Some(f) = body.face(face) else {
        return Ok(UvSide::Outside);
    };
    budget.charge(1)?;
    let Ok(inv) = f.surface().invert(p, None, None, budget, stop) else {
        return Ok(UvSide::Near);
    };
    let uv: Point2 = inv.foot().at;
    Ok(f.contains_uv(uv).unwrap_or(UvSide::Near))
}
