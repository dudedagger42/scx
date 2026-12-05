// Written for solidcorex. Apache-2.0.
//! The tapered extrusion of a region with ellipse arcs or cubics (research 78 `TA3b`).
//!
//! A line keeps its plane and an arc its cone, as in the line-and-arc build; an ellipse arc
//! or a cubic gets a [`DraftWall`] on it (`S(u, v) = G(u) + v (k + t n(u))`, `k` the span's
//! direction, `t` the slope, `n` the generator's left normal), its generator the segment
//! placed at the start (an ellipse arc as rational quadratic pieces of at most a quarter of
//! its parameter, a cubic as its Bézier). When the span descends the generator runs
//! backward, so its left normal is still the segment's and the wall's front faces out.
//!
//! Every joint is smooth or two lines meeting: a smooth joint moves along the common normal,
//! so its seam is the shared ruling from the corner to `corner + t h n`; two lines' joint
//! moves on the meet of their moved lines. Both are straight. Other corners are refused by
//! name ([`TaperUnsupported::Seam`]). A drafted wall's edges have explicit pcurves: its
//! rims are its net's rows at `v = 0` and `v = h` (pcurves `v` constant, the same `u`), its
//! seams the lines `u` constant.
//!
//! Nothing meets below the end: a line whose moved length reaches zero, or an arc whose
//! moved radius does, is refused at the height where it does
//! ([`TaperRefusal::WallsMeet`]); a drafted wall that folds by its fold check
//! ([`TaperRefusal::Folds`]); and the region's [`walls_apart`] certificate proves that no
//! two moved segments meet otherwise, or the build stops undecided
//! ([`TaperUnsupported::Undecided`]). There is no event search: an apex, a ridge or a
//! change of the section's shape is not built for these regions.

use core::f64::consts::FRAC_PI_2;
use std::sync::Arc;

use scx_brep::{EdgeId, EdgeUse, FaceId, LoopRecord, UseGeom, VertexId};
use scx_curve::{Curve, Curve2, CurveError, Ellipse, Line2};
use scx_make::Defect;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::ParamAxis;
use scx_planar::{
    Clearance, Corner, Joint, JointPlan, LoopId, PieceCarrier, PlanPiece, Region, Segment,
    SegmentRef, smooth_joint, walls_apart,
};
use scx_surface::{DraftWall, Fold, Procedural, ProceduralError, Surface, SurfaceError};

use super::{Build, TaperFaces};
use crate::error::{TaperDefect, TaperError, TaperRefusal, TaperUnsupported};

/// How far an ellipse arc's end angle may stand from a quarter turn and still be read as
/// on an axis: the rounding of the angle from its end point.
const QUARTER_SLACK: f64 = 1e-12;

/// An edge and the sense a loop runs along it.
type Use = (EdgeId, Sense);

/// A loop's wall faces, one a segment, and its rim uses at the start and at the top.
type RingFaces = (Vec<FaceId>, Vec<Use>, Vec<Use>);

/// One loop as the build reads it.
struct Ring {
    in_loop: LoopId,
    segs: Vec<Segment>,
    /// The joint at each segment's end, moved to the top.
    tops: Vec<Point2>,
    /// Each general segment's wall, checked.
    walls: Vec<Option<DraftWall>>,
}

/// The faces of `region`'s tapered extrusion with ellipse arcs or cubics, into `b`.
pub(super) fn solid(
    b: &mut Build<'_>,
    region: &Region,
    corner: Corner,
) -> Result<TaperFaces, TaperError> {
    let loops = core::iter::once((LoopId::Outer, region.outer()))
        .chain(
            region
                .holes()
                .iter()
                .enumerate()
                .map(|(i, l)| (LoopId::Hole(i), l)),
        )
        .map(|(id, l)| b.plan_ring(id, l.segments(), corner))
        .collect::<Result<Vec<Ring>, TaperError>>()?;
    // The farthest any point moves: the offset, or a corner's travel.
    let d = b.slope * b.h_top;
    let mut reach = d.abs();
    for r in &loops {
        for (s, q) in r.segs.iter().zip(&r.tops) {
            let p = s.end();
            reach = reach.max(fmath::hypot(q.x - p.x, q.y - p.y));
        }
    }
    if let Clearance::Undecided { between } = walls_apart(region, d, reach) {
        return Err(TaperError::Unsupported(TaperUnsupported::Undecided {
            between,
        }));
    }
    let mut walls = Vec::with_capacity(loops.len());
    let mut bottoms = Vec::with_capacity(loops.len());
    let mut uppers = Vec::with_capacity(loops.len());
    for r in loops {
        let (faces, bottom, upper) = b.build_ring(r)?;
        walls.push(faces);
        bottoms.push(bottom);
        uppers.push(upper);
    }
    let (start, end) = b.caps(Some(bottoms), uppers, false)?;
    Ok(TaperFaces {
        start: start.ok_or_else(defect)?,
        ends: end.into_iter().collect(),
        walls,
        corners: Vec::new(),
    })
}

/// The unit left normal of `v`.
fn left(v: Vec2) -> Option<Vec2> {
    let l = fmath::hypot(v.x, v.y);
    (l > 0.0 && l.is_finite()).then(|| Vec2::new(-v.y / l, v.x / l))
}

fn defect() -> TaperError {
    TaperError::Defect(TaperDefect::Plan)
}

/// The use along an edge with a pcurve on the line `at + dir s` over `interval`.
fn on_line(
    e: EdgeId,
    sense: Sense,
    at: Point2,
    dir: Vec2,
    interval: Extent1d,
) -> Result<EdgeUse, TaperError> {
    let line = Line2::new(at, dir)?;
    Ok(EdgeUse::new(
        e,
        sense,
        UseGeom::Pcurve {
            curve: Curve2::Line(line),
            interval,
        },
    ))
}

impl Build<'_> {
    /// One loop's tops, refusals and walls, before anything is written.
    fn plan_ring(
        &self,
        in_loop: LoopId,
        segs: &[Segment],
        corner: Corner,
    ) -> Result<Ring, TaperError> {
        let n = segs.len();
        let d = self.slope * self.h_top;
        let at = |segment: usize| SegmentRef { in_loop, segment };
        let mut tops = Vec::with_capacity(n);
        if let [Segment::Circle { centre, radius, .. }] = *segs {
            tops.push(Point2::new(centre.x + radius, centre.y));
        } else {
            for (j, (s, t)) in segs.iter().zip(segs.iter().cycle().skip(1)).enumerate() {
                let between = [at(j), at((j + 1) % n)];
                let p = s.end();
                let top = if smooth_joint(s, t) {
                    let (a, c) = (s.derivative_at(1.0), t.derivative_at(0.0));
                    let ua = left(a).ok_or_else(defect)?;
                    let uc = left(c).ok_or_else(defect)?;
                    // The unit sum of the two left normals: `left` of it turned right.
                    let nrm = left(Vec2::new(ua.y + uc.y, -(ua.x + uc.x))).ok_or_else(defect)?;
                    Point2::new(p.x + d * nrm.x, p.y + d * nrm.y)
                } else {
                    let seam = TaperError::Unsupported(TaperUnsupported::Seam { between });
                    let (Segment::Line { start: a0, .. }, Segment::Line { end: c1, .. }) = (*s, *t)
                    else {
                        return Err(seam);
                    };
                    let (ta, tc) = (p - a0, c1 - p);
                    let cross = ta.x * tc.y - ta.y * tc.x;
                    if corner == Corner::Round && cross * d < 0.0 {
                        return Err(seam);
                    }
                    // The meet of `n_a·x = n_a·p + d` and `n_c·x = n_c·p + d`.
                    let (na, nc) = (left(ta).ok_or_else(defect)?, left(tc).ok_or_else(defect)?);
                    let det = na.x * nc.y - na.y * nc.x;
                    if det.abs() <= 1e-12 {
                        return Err(seam);
                    }
                    let (ra, rc) = (na.x * p.x + na.y * p.y + d, nc.x * p.x + nc.y * p.y + d);
                    Point2::new((ra * nc.y - rc * na.y) / det, (na.x * rc - nc.x * ra) / det)
                };
                tops.push(top);
            }
        }
        let mut walls = Vec::with_capacity(n);
        for (k, s) in segs.iter().enumerate() {
            let prev = (k + n - 1) % n;
            match *s {
                Segment::Line { start, end } => {
                    let (Some(&q0), Some(&q1)) = (tops.get(prev), tops.get(k)) else {
                        return Err(defect());
                    };
                    let (dx, dy) = (end.x - start.x, end.y - start.y);
                    let l0 = fmath::hypot(dx, dy);
                    let l1 = ((q1.x - q0.x) * dx + (q1.y - q0.y) * dy) / l0;
                    if l1 <= self.tol {
                        let f = l0 / (l0 - l1);
                        let h = self.h_top * f;
                        let mid = Point2::new(
                            0.5 * (start.x + end.x) + f * (0.5 * (q0.x + q1.x - start.x - end.x)),
                            0.5 * (start.y + end.y) + f * (0.5 * (q0.y + q1.y - start.y - end.y)),
                        );
                        return Err(TaperError::Unsupported(TaperUnsupported::WallsMeet {
                            at: Length::from_mm(h),
                            point: self.place.at(mid, h),
                            between: [at(prev), at((k + 1) % n)],
                        }));
                    }
                    walls.push(None);
                }
                Segment::Arc {
                    centre,
                    start,
                    end,
                    sense,
                } => {
                    let r = 0.5
                        * (fmath::hypot(start.x - centre.x, start.y - centre.y)
                            + fmath::hypot(end.x - centre.x, end.y - centre.y));
                    self.radius_stays(r, sense, centre, at(k))?;
                    walls.push(None);
                }
                Segment::Circle {
                    centre,
                    radius,
                    sense,
                } => {
                    self.radius_stays(radius, sense, centre, at(k))?;
                    walls.push(None);
                }
                _ => walls.push(Some(self.draft_wall(s, at(k))?)),
            }
        }
        Ok(Ring {
            in_loop,
            segs: segs.to_vec(),
            tops,
            walls,
        })
    }

    /// A moved arc's radius stays above the resolution up to the end, or the walls meet
    /// where it closes.
    fn radius_stays(
        &self,
        r: f64,
        sense: Sense,
        centre: Point2,
        seg: SegmentRef,
    ) -> Result<(), TaperError> {
        let shrink = sense.sign() * self.slope;
        if r - shrink * self.h_top <= self.tol {
            let h = r / shrink;
            return Err(TaperError::Unsupported(TaperUnsupported::WallsMeet {
                at: Length::from_mm(h),
                point: self.place.at(centre, h),
                between: [seg, seg],
            }));
        }
        Ok(())
    }

    /// The drafted wall of a general segment, its fold check passed.
    fn draft_wall(&self, s: &Segment, seg: SegmentRef) -> Result<DraftWall, TaperError> {
        let g = if self.place.g > 0.0 { *s } else { s.reversed() };
        let (curve, range) = self.generator(&g)?;
        let heights = Extent1d::new(0.0, self.h_top).ok_or(Defect::Interval)?;
        let wall = DraftWall::new(
            &curve,
            range,
            self.place.up(),
            self.slope,
            heights,
            self.res,
        )
        .map_err(|e| match e {
            ProceduralError::SelfIntersecting { radius, .. } => {
                TaperError::Refused(TaperRefusal::Folds {
                    segment: seg,
                    at: Length::from_mm(radius / self.slope.abs()),
                    radius: Length::from_mm(radius),
                })
            }
            e => SurfaceError::Procedural(e).into(),
        })?;
        if let Fold::Undecided { .. } = wall.fold() {
            return Err(TaperError::Unsupported(TaperUnsupported::Undecided {
                between: [seg, seg],
            }));
        }
        Ok(wall)
    }

    /// The segment placed at the start as a curve, and its parameter range: an ellipse arc
    /// between the ends of its axes as the ellipse over its whole quarter turns (the wall's
    /// fit is many times cheaper on the conic than on its rational image); any other
    /// ellipse arc as rational quadratic pieces over `[0, n]`, each at most a quarter of its
    /// parameter; a cubic as its Bézier over `[0, 1]`.
    fn generator(&self, s: &Segment) -> Result<(Curve, Extent1d), TaperError> {
        if let Some(conic) = self.quarter_ellipse(s) {
            return Ok(conic);
        }
        let lift = |p: Point2| self.place.at(p, 0.0).to_array();
        let (knots, pts, weights, top, degree) = match *s {
            Segment::Ellipse {
                centre,
                major,
                ratio,
                ..
            } => {
                let (phi0, sweep) = s.ellipse_angles().ok_or_else(defect)?;
                let minor = Vec2::new(-major.y * ratio, major.x * ratio);
                let on = |phi: f64, scale: f64| {
                    let (sn, cs) = fmath::sin_cos(phi);
                    Point2::new(
                        centre.x + scale * (major.x * cs + minor.x * sn),
                        centre.y + scale * (major.y * cs + minor.y * sn),
                    )
                };
                let n = (sweep.abs() / FRAC_PI_2).ceil().max(1.0);
                let pieces = n as usize;
                let step = sweep / n;
                let w = fmath::cos(0.5 * step);
                let mut knots = vec![0.0; 3];
                let mut pts = vec![lift(on(phi0, 1.0))];
                let mut weights = vec![1.0];
                for i in 0..pieces {
                    let a = phi0 + step * i as f64;
                    pts.push(lift(on(a + 0.5 * step, 1.0 / w)));
                    pts.push(lift(on(a + step, 1.0)));
                    weights.extend([w, 1.0]);
                    let k = (i + 1) as f64;
                    knots.extend(if i + 1 == pieces {
                        [k; 3].to_vec()
                    } else {
                        vec![k, k]
                    });
                }
                (knots, pts, Some(weights), n, 2)
            }
            Segment::Cubic { start, c1, c2, end } => (
                vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
                vec![lift(start), lift(c1), lift(c2), lift(end)],
                None,
                1.0,
                3,
            ),
            _ => return Err(defect()),
        };
        let k = KnotVector::new(degree, knots).map_err(CurveError::Nurbs)?;
        let c = NurbsCurve::new(k, pts, weights).map_err(CurveError::Nurbs)?;
        let range = Extent1d::new(0.0, top).ok_or(Defect::Interval)?;
        Ok((Curve::Nurbs(Arc::new(c)), range))
    }

    /// An ellipse arc whose ends are on its axes, as the placed ellipse over its angles
    /// (the parameter runs clockwise for a clockwise arc); `None` for any other segment.
    fn quarter_ellipse(&self, s: &Segment) -> Option<(Curve, Extent1d)> {
        let Segment::Ellipse {
            centre,
            major,
            ratio,
            ..
        } = *s
        else {
            return None;
        };
        let (phi0, sweep) = s.ellipse_angles()?;
        let quarters = |t: f64| {
            let k = (t / FRAC_PI_2).round();
            ((t - k * FRAC_PI_2).abs() <= QUARTER_SLACK).then_some(k * FRAC_PI_2)
        };
        let (a0, turn) = (quarters(phi0)?, quarters(sweep)?);
        let (sense, t0) = if turn > 0.0 {
            (Sense::Forward, a0)
        } else {
            (Sense::Reversed, -a0)
        };
        let semi = fmath::hypot(major.x, major.y);
        let frame = Frame::new(
            self.place.at(centre, 0.0),
            self.place.z,
            self.place.dir(major.x, major.y),
        )?;
        let e = Ellipse::new(
            frame,
            Length::from_mm(semi),
            Length::from_mm(semi * ratio),
            sense,
        )
        .ok()?;
        Some((Curve::Ellipse(e), Extent1d::new(t0, t0 + turn.abs())?))
    }

    /// One loop's walls, written; returns each segment's wall and the rim uses at the start
    /// and at the top, along the loop.
    fn build_ring(&mut self, ring: Ring) -> Result<RingFaces, TaperError> {
        let h = self.h_top;
        let n = ring.segs.len();
        let at = |segment: usize| SegmentRef {
            in_loop: ring.in_loop,
            segment,
        };
        if let [
            s @ Segment::Circle {
                centre,
                radius,
                sense,
            },
        ] = ring.segs.as_slice()
        {
            let p = PlanPiece {
                source: at(0),
                base: Some(*s),
                carrier: PieceCarrier::Circle {
                    centre: *centre,
                    radius: *radius,
                    sense: *sense,
                },
                end: None,
            };
            let rho = radius - sense.sign() * self.slope * h;
            let t = self
                .w
                .vertex(self.place.at(Point2::new(centre.x + rho, centre.y), h))?;
            let (f, (bottom, upper)) = self.whole_circle(&p, &[t], None)?;
            return Ok((vec![f], bottom, upper));
        }
        let mut base = Vec::with_capacity(n);
        let mut top = Vec::with_capacity(n);
        let mut seams = Vec::with_capacity(n);
        for (s, &q) in ring.segs.iter().zip(&ring.tops) {
            let b = self.w.vertex(self.place.at(s.end(), 0.0))?;
            let t = self.w.vertex(self.place.at(q, h))?;
            base.push(b);
            top.push(t);
            seams.push(self.w.line(b, t)?);
        }
        let mut faces = Vec::with_capacity(n);
        let mut bottom = Vec::with_capacity(n);
        let mut upper = Vec::with_capacity(n);
        for (k, (s, wall)) in ring.segs.iter().zip(ring.walls).enumerate() {
            let prev = (k + n - 1) % n;
            let (Some(&b0), Some(&b1), Some(&t0), Some(&t1), Some(&q0), Some(&q1)) = (
                base.get(prev),
                base.get(k),
                top.get(prev),
                top.get(k),
                ring.tops.get(prev),
                ring.tops.get(k),
            ) else {
                return Err(defect());
            };
            let (Some(&s0), Some(&s1)) = (seams.get(prev), seams.get(k)) else {
                return Err(defect());
            };
            let (f, lo, hi) = if let Some(w) = wall {
                self.draft_face(w, [b0, b1, t0, t1], [s0, s1])?
            } else {
                let (carrier, upper_seg) = match *s {
                    Segment::Line { start, end } => {
                        let nrm = left(end - start).ok_or_else(defect)?;
                        (
                            PieceCarrier::Line {
                                normal: nrm,
                                offset: nrm.x * start.x + nrm.y * start.y,
                            },
                            Segment::line(q0, q1),
                        )
                    }
                    Segment::Arc {
                        centre,
                        start,
                        end,
                        sense,
                    } => (
                        PieceCarrier::Circle {
                            centre,
                            radius: 0.5
                                * (fmath::hypot(start.x - centre.x, start.y - centre.y)
                                    + fmath::hypot(end.x - centre.x, end.y - centre.y)),
                            sense,
                        },
                        Segment::arc(centre, q0, q1, sense),
                    ),
                    _ => return Err(defect()),
                };
                let piece = PlanPiece {
                    source: at(k),
                    base: Some(*s),
                    carrier,
                    end: Some(JointPlan {
                        kind: Joint::Lines,
                        at: s.end(),
                    }),
                };
                let surface = self.wall(&piece)?;
                let lo = self.rim(s, 0.0, [b0, b1], at(k))?;
                let hi = self.rim(&upper_seg, h, [t0, t1], at(k))?;
                let uses = vec![lo, s1, (hi.0, hi.1.reversed()), (s0.0, s0.1.reversed())];
                (self.face(surface.surface(), uses)?, lo, hi)
            };
            faces.push(f);
            bottom.push(lo);
            upper.push(hi);
        }
        Ok((faces, bottom, upper))
    }

    /// A drafted wall's face between the joints' base vertices `b0, b1`, top vertices
    /// `t0, t1` and seams (the uses from base to top) at the segment's start and end; returns
    /// it and its rim uses at the start and the top, along the loop.
    fn draft_face(
        &mut self,
        wall: DraftWall,
        [b0, b1, t0, t1]: [VertexId; 4],
        [s0, s1]: [Use; 2],
    ) -> Result<(FaceId, Use, Use), TaperError> {
        let h = self.h_top;
        let surface = Procedural::new(wall).map_err(SurfaceError::Procedural)?;
        let net = surface.net();
        let range = net.domain();
        let (u0, u1) = (range.min().x, range.max().x);
        let along = Extent1d::new(u0, u1).ok_or(Defect::Interval)?;
        let row = |v: f64| -> Result<Curve, TaperError> {
            Ok(Curve::Nurbs(Arc::new(
                net.iso(ParamAxis::V, v).map_err(SurfaceError::Nurbs)?,
            )))
        };
        let (bottom_curve, top_curve) = (row(range.min().y)?, row(range.max().y)?);
        // `u` runs along the loop when the span ascends, against it when it descends.
        let ascending = self.place.g > 0.0;
        let ([bu0, bu1], [tu0, tu1], [left_seam, right_seam]) = if ascending {
            ([b0, b1], [t0, t1], [s0, s1])
        } else {
            ([b1, b0], [t1, t0], [s1, s0])
        };
        let lo = self.w.edge(bottom_curve, along, [bu0, bu1])?;
        let hi = self.w.edge(top_curve, along, [tu0, tu1])?;
        let unit = Extent1d::new(0.0, 1.0).ok_or(Defect::Interval)?;
        // A seam's line runs from its lower vertex id to its higher: up when the use from
        // base to top is forward.
        let seam = |(e, up): (EdgeId, Sense), u: f64, sense: Sense| {
            if up == Sense::Forward {
                on_line(e, sense, Point2::new(u, 0.0), Vec2::new(0.0, h), unit)
            } else {
                on_line(e, sense, Point2::new(u, h), Vec2::new(0.0, -h), unit)
            }
        };
        let uses = vec![
            on_line(
                lo,
                Sense::Forward,
                Point2::new(0.0, 0.0),
                Vec2::new(1.0, 0.0),
                along,
            )?,
            seam(right_seam, u1, right_seam.1)?,
            on_line(
                hi,
                Sense::Reversed,
                Point2::new(0.0, h),
                Vec2::new(1.0, 0.0),
                along,
            )?,
            seam(left_seam, u0, left_seam.1.reversed())?,
        ];
        let f = self.w.face_records(
            Surface::Procedural(Arc::new(surface)),
            vec![LoopRecord::new(uses)],
        )?;
        let along_loop = if ascending {
            Sense::Forward
        } else {
            Sense::Reversed
        };
        Ok((f, (lo, along_loop), (hi, along_loop)))
    }
}
