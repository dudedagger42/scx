// Derived from solidcore `solidcore/crates/solidcore/src/sweep/loft_rails.rs` at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8, with tangency-labs/solidcore#23617 (pin
// d0ca331962: `SpaceRailSection`, `loft_rails_space`, `anchor_rail_to_curves`,
// `closest_on_section` and the space branch of `anchor_rails`; and solidcore-ops'
// `segment_segment_closest`).
// Upstream record (verbatim from that file): Upstream: none (not in SMLib). The station
// maps are SolidCraft's (`crates/kernel/src/ loft_rails.rs` at 52afe21: `railed`,
// `station_map`, `rail`, `centroid`), moved into the kernel so no application builds them;
// the certificate and the placement of the stations are new (tangency-labs/solidcore#3140,
// its hull case).
// Changes: a section is one open curve (a caller joins its pieces first, as for
// `sweep_two_rails`), so the result is the sheet the pin's application makes of 3D sections
// (`cap` off); the sections' parameters are the loft's chord lengths, not the mean distance
// between the curves' starts; the nearest point on a section is the certified inversion,
// not a sampled search; the golden-section search reuses one end each step; the stations,
// their maps and their certificate are the rail loft's ([`Railed`], MK10's loop). Errors are
// typed. Not ported: closed sections in space (a tube), a capped solid through them, and the
// pin's `arc_nurbs` (an arc is built exactly where it is drawn).

//! [`loft_rails_space`]: a sheet lofted through open sections held to guide rails, where a
//! section need not lie in a plane (a 3D sketch curve).
//!
//! Each section is one open curve, its parameter mapped onto `[0, 1]`, given with the plane
//! it lies in or none. The sections are made compatible and skinned open, at their chord
//! lengths, of degree `min(3, sections - 1)`: the plain loft. A section's normal is its
//! plane's, or for a section in space the plain loft's direction of travel there (the
//! central difference of its rows' middles); each is turned to agree with the one before.
//!
//! A rail meets a planar section where it crosses the plane, the nearest point of the curve
//! within the resolution. It meets a section in space at the rail's point nearest the curve:
//! the section is cut into 64 chords and the rail into its knot spans (16 pieces each past
//! degree 1); the spans whose boxes, padded by the tolerance, the longest chord and the
//! span's sag, meet the section's are seeded by the nearest point between the span's chord
//! and the section's, and a golden-section search of 48 steps on the true distance to the
//! curve refines each; the span's ends and the seed are tried too. The nearest within the
//! larger of the resolution and the loft's tolerance is the rail's point there. With any
//! section in space, a rail's parameters at the sections must run one way.
//!
//! From there the loft is the rail loft's ([`loft_rails`](super::loft_rails)): stations on
//! the rails' crossings of planes between the sections' normals, mapped (one or two rails)
//! or warped (three or more) through the rails, and certified by MK10's loop within the
//! tolerance. The sheet is the skin's one face.
//!
//! **Refused**, naming why: fewer than two sections or a rail count outside `1..=16`; a
//! section closed (its ends within the resolution) or not finite; two neighbouring sections
//! on top of each other; a rail that misses a section, or whose parameters at the sections
//! turn back; two rails meeting on a section; and the rail loft's refusals for its stations.

use scx_brep::op::Cx;
use std::sync::Arc;

use scx_curve::{Curve, CurveError, Foot};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Accuracy;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::fit::Param;
use scx_nurbs::{CompatibleCurves, NurbsCurve};
use scx_nurbs_surface::fit::{Edge, grid_parameters};
use scx_nurbs_surface::skin::{Skin, Skinned, skin};
use scx_nurbs_surface::{Net, ParamAxis};

use super::error::{LoftDefect, LoftError, LoftRefusal};
use super::guide::{Start, WireAt, check_tolerance, rounds};
use super::rails::{Anchor, MAX_RAILS, Parts, Railed, middle};
use super::two_rails::{RailSheet, sheet, unit};
use super::warp::{WARP_SPANS, point_at, points_of, refine};
use crate::Made;
use crate::error::MakeError;
use crate::sweep::RailFit;
use crate::sweep::rail::{Rail, crossing_at};

/// A section of [`loft_rails_space`]: one open curve, and the plane it lies in, if it does.
#[derive(Debug, Clone, PartialEq)]
pub struct CurveSection {
    /// The curve, a clamped NURBS curve.
    pub curve: NurbsCurve<3>,
    /// A point of its plane and the plane's normal; `None` for a curve in space.
    pub plane: Option<(Point3, UnitVec3)>,
}

/// Chords a section in space is cut into to seed a rail's nearest point (the pin's).
const SECTION_CHORDS: usize = 64;
/// Pieces each knot span of a curved rail is cut into (the pin's).
const RAIL_PIECES: usize = 16;
/// Steps of the golden-section search (the pin's).
const GOLDEN_STEPS: usize = 48;
/// `1 / phi`.
const GOLDEN: f64 = 0.618_033_988_749_894_9;

/// The sheet lofted through `sections` (two or more, each open) held to `rails` (1 to
/// [`MAX_RAILS`] clamped NURBS curves, each passing through every section) within
/// `tolerance`, the stations sized by `fit` for one or two rails (the [module](self)'s
/// construction).
///
/// The work is [`loft_rails`](super::loft_rails)'s, with per rail and section in space a
/// chord test per rail piece and section chord, and a golden-section search of 48 steps, each
/// a certified inversion onto the section, per rail piece near the section.
///
/// # Errors
///
/// [`MakeError::Loft`] with a [`LoftError`]: the refusals the [module](self) names,
/// [`loft_guided`](super::loft_guided)'s, and the sheet's constructor's.
pub fn loft_rails_space(
    sections: &[CurveSection],
    rails: &[NurbsCurve<3>],
    fit: RailFit,
    tolerance: Accuracy,
    cx: &mut Cx<'_>,
) -> Result<Made<RailSheet>, MakeError> {
    let mut budget = cx.budget();
    let made = loft_rails_space_within(sections, rails, fit, tolerance, cx, &mut budget);
    cx.scratch.note_charged(budget.used());
    made
}

/// [`loft_rails_space`] under the caller's `budget`.
#[allow(clippy::too_many_arguments)]
fn loft_rails_space_within(
    sections: &[CurveSection],
    rails: &[NurbsCurve<3>],
    fit: RailFit,
    tolerance: Accuracy,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<RailSheet>, MakeError> {
    let doc = cx.doc;
    let stop = cx.stop;
    let refused = |r| LoftError::Refused(r);
    if sections.len() < 2 {
        return Err(refused(LoftRefusal::TooFewSections {
            count: sections.len(),
        })
        .into());
    }
    if !(1..=MAX_RAILS).contains(&rails.len()) {
        return Err(refused(LoftRefusal::Rails { count: rails.len() }).into());
    }
    check_tolerance(tolerance, *doc)?;
    let res = doc.resolution().zone().mm();
    let mut curves = Vec::with_capacity(sections.len());
    for (section, s) in sections.iter().enumerate() {
        let finite = points_of(&s.curve).iter().all(|p| p.is_finite())
            && s.curve
                .weights()
                .is_none_or(|w| w.iter().all(|&w| w.is_finite() && w > 0.0))
            && s.plane.is_none_or(|(o, _)| o.is_finite());
        if !finite {
            return Err(refused(LoftRefusal::NotFinite { section }).into());
        }
        let c = unit(&s.curve)?;
        if point_at(&c, 0.0)?.distance(point_at(&c, 1.0)?) <= res {
            return Err(refused(LoftRefusal::SectionClosed { section }).into());
        }
        curves.push(c);
    }
    for (section, w) in curves.windows(2).enumerate() {
        let [a, b] = w else { continue };
        if a.points().len() == b.points().len()
            && points_of(a)
                .iter()
                .zip(points_of(b))
                .all(|(p, q)| p.distance(q) <= res)
        {
            return Err(refused(LoftRefusal::SectionsTogether {
                section: section + 1,
            })
            .into());
        }
    }
    let mut compatible = CompatibleCurves::from_curves(&curves).map_err(LoftError::from)?;
    if rails.len() >= 3 {
        compatible = refine(&compatible, WARP_SPANS.max(rails.len()))?;
    }
    let net = Net::new(
        compatible.count(),
        compatible.knot_vector().point_count(),
        compatible.points().to_vec(),
    )
    .map_err(LoftError::from)?;
    let v = grid_parameters(&net, Param::ChordLength)
        .map_err(|e| LoftError::Defect(LoftDefect::Fit(e)))?
        .0;
    let skin_of = |wires: &CompatibleCurves<3>, v: &[f64]| -> Result<Skinned<3>, LoftError> {
        let degree = wires.count().saturating_sub(1).min(3);
        let open = Skin::Open {
            start: Edge::Point,
            end: Edge::Point,
        };
        Ok(skin(wires, v, degree, &open)?)
    };
    let plain = skin_of(&compatible, &v)?.surface;
    let mut normals: Vec<Vec3> = Vec::with_capacity(sections.len());
    for (k, (s, &vk)) in sections.iter().zip(&v).enumerate() {
        let n = match s.plane {
            Some((_, n)) => n.as_vec(),
            None => {
                middle(
                    &plain,
                    &v,
                    &plain.iso(ParamAxis::V, vk).map_err(LoftError::from)?,
                    vk,
                    k,
                )?
                .1
            }
        };
        let prev = normals.last().copied().unwrap_or(n);
        normals.push(if n.dot(prev) < 0.0 { -n } else { n });
    }
    let any_space = sections.iter().any(|s| s.plane.is_none());
    let reach = res.max(tolerance.length().mm());
    let crossed: Vec<Rail> = rails
        .iter()
        .map(|r| Rail::Nurbs(Arc::new(r.clone())))
        .collect();
    let on_curves: Vec<Curve> = curves
        .iter()
        .map(|c| Curve::Nurbs(Arc::new(c.clone())))
        .collect();
    let mut anchors = Vec::with_capacity(rails.len());
    for (rail, (r, crossing)) in rails.iter().zip(&crossed).enumerate() {
        let mut per: Vec<Anchor> = Vec::with_capacity(sections.len());
        for (section, ((s, on), (c, n))) in sections
            .iter()
            .zip(&on_curves)
            .zip(curves.iter().zip(&normals))
            .enumerate()
        {
            // A planar section is met where the rail crosses its plane, within the
            // resolution; one in space where the rail passes nearest, within the reach.
            let (hit, within) = if let Some((origin, _)) = s.plane {
                let unit = n
                    .normalized()
                    .ok_or_else(|| refused(LoftRefusal::StepInPlane))?;
                let (t, point) = crossing_at(crossing, origin, unit, res).map_err(|fault| {
                    refused(LoftRefusal::RailCrossing {
                        rail,
                        at: WireAt::Section(section),
                        fault,
                    })
                })?;
                let foot = nearest(on, point, budget, stop)?;
                (Hit { t, point, foot }, res)
            } else {
                (space_hit(r, on, c, reach, budget, stop)?, reach)
            };
            if hit.foot.distance.is_nan() || hit.foot.distance > within {
                return Err(refused(LoftRefusal::OffSection { rail, section }).into());
            }
            per.push(Anchor {
                t: hit.t,
                u: hit.foot.at,
                on: hit.foot.point,
                nudge: hit.foot.point - hit.point,
            });
        }
        let steps = || {
            per.windows(2).filter_map(|w| match *w {
                [a, b] => Some(b.t - a.t),
                _ => None,
            })
        };
        if any_space && !(steps().all(|d| d > 0.0) || steps().all(|d| d < 0.0)) {
            return Err(refused(LoftRefusal::RailTurnsBack { rail }).into());
        }
        anchors.push(per);
    }
    let guides = Railed::of(
        Parts {
            rails,
            crossed,
            plain,
            v: v.clone(),
            normals,
            anchors,
            fit,
            pieces: 1,
            closed: false,
            sections: sections.len(),
            res,
        },
        &compatible,
    )?;
    let count = v.len();
    let mut start = Vec::with_capacity(count);
    for (k, &vk) in v.iter().enumerate() {
        let curve = compatible
            .curve(k)
            .ok_or(LoftError::Defect(LoftDefect::Matching))?;
        let place = if k + 1 == count {
            (k.saturating_sub(1), 1.0)
        } else {
            (k, 0.0)
        };
        start.push(Start {
            curve,
            place,
            v: vk,
        });
    }
    let done = rounds(start, 1.0, &guides, tolerance, &skin_of, budget, stop)?;
    sheet(done, tolerance, *doc)
}

/// A rail's point at its parameter `t`, and the section's nearest point to it.
#[derive(Debug, Clone, Copy)]
struct Hit {
    t: f64,
    point: Point3,
    foot: Foot,
}

/// The nearest point of `section` to `p`.
pub(super) fn nearest(
    section: &Curve,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Foot, LoftError> {
    Ok(*section
        .invert_within(p, None, budget, stop)
        .map_err(inversion)?
        .foot())
}

/// A section's inversion failing: the budget, the stop, or our defect.
fn inversion(e: CurveError) -> LoftError {
    match e {
        CurveError::Exhausted(x) => LoftError::Exhausted(x),
        CurveError::Stopped => LoftError::Stopped(scx_num::budget::Stopped),
        other => LoftError::Defect(LoftDefect::Inversion(other)),
    }
}

/// Where `rail` passes nearest `section` (`curve`, on `[0, 1]`), searched as the
/// [module](self) says within `reach` of it.
fn space_hit(
    rail: &NurbsCurve<3>,
    section: &Curve,
    curve: &NurbsCurve<3>,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Hit, LoftError> {
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for q in curve.points() {
        for ((l, h), &x) in lo.iter_mut().zip(hi.iter_mut()).zip(q) {
            *l = l.min(x);
            *h = h.max(x);
        }
    }
    let mut chords = Vec::with_capacity(SECTION_CHORDS + 1);
    for j in 0..=SECTION_CHORDS {
        chords.push(point_at(curve, j as f64 / SECTION_CHORDS as f64)?);
    }
    let step = chords
        .windows(2)
        .filter_map(|w| match *w {
            [p, q] => Some(p.distance(q)),
            _ => None,
        })
        .fold(0.0, f64::max);
    let degree = rail.degree();
    let d = rail.domain();
    let (r0, r1) = (d.min(), d.max());
    let mut pieces: Vec<(f64, f64)> = Vec::new();
    for w in rail.knots().windows(2) {
        let [k0, k1] = *w else { continue };
        let (a, b) = (k0.max(r0), k1.min(r1));
        if b <= a {
            continue;
        }
        if degree <= 1 {
            pieces.push((a, b));
        } else {
            for j in 0..RAIL_PIECES {
                let f0 = j as f64 / RAIL_PIECES as f64;
                let f1 = (j + 1) as f64 / RAIL_PIECES as f64;
                pieces.push((a + (b - a) * f0, a + (b - a) * f1));
            }
        }
    }
    // Per piece near the section: its range and the seed; the nearest piece seeds alone if
    // none is near.
    let mut near: Vec<(f64, f64, f64)> = Vec::new();
    let mut nearest_piece: Option<((f64, f64, f64), f64)> = None;
    for (a, b) in pieces {
        let (pa, pb) = (point_at(rail, a)?, point_at(rail, b)?);
        let sag = if degree <= 1 {
            0.0
        } else {
            2.0 * point_at(rail, 0.5 * (a + b))?.distance(pa + (pb - pa) * 0.5)
        };
        let pad = reach + step + sag;
        let overlaps = pa
            .to_array()
            .into_iter()
            .zip(pb.to_array())
            .zip(lo.into_iter().zip(hi))
            .all(|((x, y), (l, h))| x.max(y) >= l - pad && x.min(y) <= h + pad);
        if !overlaps {
            continue;
        }
        let mut seed: Option<(f64, f64)> = None;
        for w in chords.windows(2) {
            let [q0, q1] = *w else { continue };
            let (s, dist) = segment_nearest(pa, pb, q0, q1);
            if seed.is_none_or(|(_, best)| dist < best) {
                seed = Some((s, dist));
            }
        }
        let Some((s, dist)) = seed else { continue };
        let cand = (a, b, a + (b - a) * s);
        if nearest_piece.is_none_or(|(_, best)| dist < best) {
            nearest_piece = Some((cand, dist));
        }
        if dist <= pad {
            near.push(cand);
        }
    }
    if near.is_empty() {
        near.push(nearest_piece.map_or((r0, r1, 0.5 * (r0 + r1)), |(c, _)| c));
    }
    let mut best: Option<Hit> = None;
    for (a, b, t0) in near {
        let mut at = |t: f64| -> Result<Hit, LoftError> {
            let point = point_at(rail, t)?;
            Ok(Hit {
                t,
                point,
                foot: nearest(section, point, budget, stop)?,
            })
        };
        let (mut lo, mut hi) = (a, b);
        let mut x = hi - GOLDEN * (hi - lo);
        let mut y = lo + GOLDEN * (hi - lo);
        let (mut dx, mut dy) = (at(x)?.foot.distance, at(y)?.foot.distance);
        for _ in 1..GOLDEN_STEPS {
            if dx < dy {
                hi = y;
                (y, dy) = (x, dx);
                x = hi - GOLDEN * (hi - lo);
                dx = at(x)?.foot.distance;
            } else {
                lo = x;
                (x, dx) = (y, dy);
                y = lo + GOLDEN * (hi - lo);
                dy = at(y)?.foot.distance;
            }
        }
        let mut here = at(0.5 * (lo + hi))?;
        for t in [a, b, t0] {
            let h = at(t)?;
            if h.foot.distance < here.foot.distance {
                here = h;
            }
        }
        if best.is_none_or(|b| here.foot.distance < b.foot.distance) {
            best = Some(here);
        }
    }
    best.ok_or(LoftError::Defect(LoftDefect::Matching))
}

/// The nearest points of the segments `p0 p1` and `q0 q1`: the share along the first, and
/// their distance (Ericson, Real-Time Collision Detection §5.1.9).
fn segment_nearest(p0: Point3, p1: Point3, q0: Point3, q1: Point3) -> (f64, f64) {
    let (d1, d2, r) = (p1 - p0, q1 - q0, p0 - q0);
    let (a, e, f) = (d1.dot(d1), d2.dot(d2), d2.dot(r));
    let (s, t) = if a <= f64::MIN_POSITIVE && e <= f64::MIN_POSITIVE {
        (0.0, 0.0)
    } else if a <= f64::MIN_POSITIVE {
        (0.0, (f / e).clamp(0.0, 1.0))
    } else {
        let c = d1.dot(r);
        if e <= f64::MIN_POSITIVE {
            ((-c / a).clamp(0.0, 1.0), 0.0)
        } else {
            let b = d1.dot(d2);
            let denom = a * e - b * b;
            let mut s = if denom > 0.0 {
                ((b * f - c * e) / denom).clamp(0.0, 1.0)
            } else {
                0.0
            };
            let mut t = (b * s + f) / e;
            if t < 0.0 {
                t = 0.0;
                s = (-c / a).clamp(0.0, 1.0);
            } else if t > 1.0 {
                t = 1.0;
                s = ((b - c) / a).clamp(0.0, 1.0);
            }
            (s, t)
        }
    };
    let dist = (p0 + d1 * s).distance(q0 + d2 * t);
    (s, dist)
}
