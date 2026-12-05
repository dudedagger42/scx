// Written for solidcorex. Apache-2.0.
//! How far a toe may lie from the joint along a planar face before it leaves the face, in
//! closed form.
//!
//! In the face's plane, `s` runs along the joint from its start and `w` into the face. The
//! toe's strip, `0 <= s <= len` and `0 <= w <= leg`, lies on the face exactly when no trim
//! other than the joint crosses it. The room is the least `w` any trim reaches inside the
//! open slab `zone < s < len - zone` (the trims that meet the joint at its ends start on the
//! slab's sides and are left out by it), counting only trims that rise into the face
//! (`w > 0` somewhere); a trim that starts at or below the joint line gives 0. On a line `s`
//! and `w` are linear in the parameter, on a circle or an ellipse each is
//! `k + a cos θ + b sin θ`: the slab's sides cut the trim at closed-form roots and `w`'s least
//! value on a piece is at a piece's end or where `w' = 0`, so nothing is sampled.

use core::f64::consts::{PI, TAU};

use scx_brep::{EdgeId, EdgeShape, Face};
use scx_curve::{Curve, Line};
use scx_num::budget::Budget;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};

use crate::corner::WallCut;
use crate::error::{BeadError, BeadUnsupported};

/// The joint line in a face's plane: its start, its unit direction `s`, the unit direction
/// `w` into the face, its length and the resolution's zone.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Strip {
    pub start: Point3,
    pub along: Vec3,
    pub into: Vec3,
    pub len: f64,
    pub zone: f64,
    /// How far off a cut block's face a point still lies in it (the pin's `1e-9 (1 + leg)`).
    pub slack: f64,
    /// How far a NURBS trim's control points may stand from its line for it to be read as
    /// that line: the resolution's approximation tolerance.
    pub approx: f64,
}

/// A trim's `s` and `w` as functions of its parameter: `k + a t` for a line,
/// `k + a cos t + b sin t` for a conic.
#[derive(Debug, Clone, Copy)]
enum Wave {
    Linear { k: f64, a: f64 },
    Sinusoid { k: f64, a: f64, b: f64 },
}

impl Wave {
    fn at(self, t: f64) -> f64 {
        match self {
            Self::Linear { k, a } => k + a * t,
            Self::Sinusoid { k, a, b } => {
                let (sin, cos) = fmath::sin_cos(t);
                k + a * cos + b * sin
            }
        }
    }

    /// The parameters in `[lo, hi]` where the wave equals `v`.
    fn roots(self, v: f64, lo: f64, hi: f64, out: &mut Vec<f64>) {
        match self {
            Self::Linear { k, a } => {
                if a != 0.0 {
                    push_in((v - k) / a, lo, hi, out);
                }
            }
            Self::Sinusoid { k, a, b } => {
                // `ρ cos(t - φ) = v - k`.
                let rho = fmath::hypot(a, b);
                if rho == 0.0 {
                    return;
                }
                let c = (v - k) / rho;
                if !(-1.0..=1.0).contains(&c) {
                    return;
                }
                let phi = fmath::atan2(b, a);
                let half = fmath::acos(c);
                periodic(phi + half, lo, hi, out);
                periodic(phi - half, lo, hi, out);
            }
        }
    }

    /// The parameters in `[lo, hi]` where the wave's derivative is 0.
    fn turns(self, lo: f64, hi: f64, out: &mut Vec<f64>) {
        if let Self::Sinusoid { a, b, .. } = self {
            // `-a sin t + b cos t = 0`.
            if a != 0.0 || b != 0.0 {
                let t = fmath::atan2(b, a);
                periodic(t, lo, hi, out);
                periodic(t + PI, lo, hi, out);
            }
        }
    }
}

fn push_in(t: f64, lo: f64, hi: f64, out: &mut Vec<f64>) {
    if t.is_finite() && t > lo && t < hi {
        out.push(t);
    }
}

/// `t + 2πk` for each `k` that puts it in `(lo, hi)`. A conic's interval in a valid body is
/// at most one turn; a longer one is read over its first two turns from `lo`.
fn periodic(t: f64, lo: f64, hi: f64, out: &mut Vec<f64>) {
    let first = ((lo - t) / TAU).ceil();
    if !first.is_finite() {
        return;
    }
    for k in 0..3_u8 {
        push_in(t + (first + f64::from(k)) * TAU, lo, hi, out);
    }
}

/// The room on `face` beside the joint `joint` (the module docs): the least `w` a trim
/// reaches in the slab, or infinity where none rises into the face there.
///
/// # Errors
///
/// [`BeadUnsupported::TrimKind`] for a trim that is not a line, a circle or an ellipse;
/// [`BeadError::Exhausted`], one unit per trim read.
pub(crate) fn room(
    face: Face<'_>,
    joint: &[EdgeId],
    strip: &Strip,
    excused: &[WallCut],
    budget: &mut Budget,
) -> Result<f64, BeadError> {
    let mut room = f64::INFINITY;
    let mut cuts = Vec::new();
    let mut turns = Vec::new();
    for u in face.uses() {
        let edge = u.edge();
        if joint.contains(&edge.id()) {
            continue;
        }
        budget.charge(1)?;
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            continue;
        };
        let rel = |p: Point3| p - strip.start;
        let (mut lo, mut hi) = (interval.min(), interval.max());
        // A NURBS trim proved a line ([`Curve::line_within`], within the approximation
        // tolerance: the strong convex hull property) is read as that line, by distance from
        // its start (an exporter writes a flat face's trims so, as the pin reads them).
        let line = match curve {
            Curve::Line(l) => Some(*l),
            Curve::Nurbs(_) => curve
                .line_within(*interval, strip.approx)
                .and_then(|(a, d)| {
                    let len = (curve.point(hi) - a).length();
                    (lo, hi) = (0.0, len);
                    Line::new(a, d).ok()
                }),
            _ => None,
        };
        let (s, w) = match (line, curve) {
            (Some(l), _) => {
                let o = rel(l.origin());
                let d = l.direction();
                (
                    Wave::Linear {
                        k: o.dot(strip.along),
                        a: d.dot(strip.along),
                    },
                    Wave::Linear {
                        k: o.dot(strip.into),
                        a: d.dot(strip.into),
                    },
                )
            }
            (None, Curve::Circle(c)) => {
                let r = c.radius().mm();
                conic(c.frame(), r, r * c.sense().sign(), strip)
            }
            (None, Curve::Ellipse(e)) => conic(
                e.frame(),
                e.semi_x().mm(),
                e.semi_y().mm() * e.sense().sign(),
                strip,
            ),
            _ => {
                return Err(BeadError::Unsupported(BeadUnsupported::TrimKind {
                    face: face.id(),
                    edge: edge.id(),
                }));
            }
        };
        cuts.clear();
        cuts.push(lo);
        s.roots(strip.zone, lo, hi, &mut cuts);
        s.roots(strip.len - strip.zone, lo, hi, &mut cuts);
        // a line's piece inside a wall's cut block is excused, as the cut removes the toes
        // there (the pin's excused toes): split it where it enters and leaves each block
        if let Some(l) = line {
            for c in excused {
                if let Some([a, b]) = c.span_of(l.origin(), l.direction(), strip.slack) {
                    push_in(a, lo, hi, &mut cuts);
                    push_in(b, lo, hi, &mut cuts);
                }
            }
        }
        cuts.push(hi);
        cuts.sort_by(f64::total_cmp);
        for pair in cuts.windows(2) {
            let &[a, b] = pair else { continue };
            if b <= a {
                continue;
            }
            let mid = s.at(0.5 * (a + b));
            if !(mid > strip.zone && mid < strip.len - strip.zone) {
                continue;
            }
            if let Some(l) = line {
                let m = l.point(0.5 * (a + b));
                if excused.iter().any(|c| c.holds(m, strip.slack)) {
                    continue;
                }
            }
            let mut least = w.at(a).min(w.at(b));
            let mut most = w.at(a).max(w.at(b));
            turns.clear();
            w.turns(a, b, &mut turns);
            for &t in &turns {
                let v = w.at(t);
                least = least.min(v);
                most = most.max(v);
            }
            if most > 0.0 {
                room = room.min(least.max(0.0));
            }
        }
    }
    Ok(room)
}

/// `s` and `w` of the conic `centre + rx cos t x + ry sin t y` over `frame`.
fn conic(frame: &Frame, rx: f64, ry: f64, strip: &Strip) -> (Wave, Wave) {
    let o = frame.origin() - strip.start;
    let x = frame.x().as_vec();
    let y = frame.y().as_vec();
    let wave = |axis: Vec3| Wave::Sinusoid {
        k: o.dot(axis),
        a: rx * x.dot(axis),
        b: ry * y.dot(axis),
    };
    (wave(strip.along), wave(strip.into))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_make::{Span, extrude};
    use scx_num::frame::Sense;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};

    use super::*;

    /// The cap of a profile whose top is an arc dipping toward its bottom edge: the room
    /// beside the bottom edge is the arc's lowest point, `9 - √50`, at a turn of `w` inside
    /// the trim (no end of any trim reaches it).
    #[test]
    fn room_reaches_a_dipping_arc_at_its_turn() {
        let doc = Document::default();
        let p = Point2::new;
        let outer = vec![
            Segment::Line {
                start: p(0.0, 0.0),
                end: p(10.0, 0.0),
            },
            Segment::Line {
                start: p(10.0, 0.0),
                end: p(10.0, 4.0),
            },
            Segment::Arc {
                centre: p(5.0, 9.0),
                start: p(10.0, 4.0),
                end: p(0.0, 4.0),
                sense: Sense::Reversed,
            },
            Segment::Line {
                start: p(0.0, 4.0),
                end: p(0.0, 0.0),
            },
        ];
        let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
        let made = extrude(
            &region,
            &Frame::WORLD,
            Span::new(Length::ZERO, Length::from_mm(3.0)),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap();
        let cap = made.body.face(made.faces.start).unwrap();
        let joint = cap
            .uses()
            .map(scx_brep::Use::edge)
            .find(|e| e.start().point().y.abs() < 1e-12 && e.end().point().y.abs() < 1e-12)
            .unwrap()
            .id();
        let strip = Strip {
            start: Point3::new(0.0, 0.0, 0.0),
            along: Vec3::new(1.0, 0.0, 0.0),
            into: Vec3::new(0.0, 1.0, 0.0),
            len: 10.0,
            zone: doc.resolution().zone().mm(),
            slack: 0.0,
            approx: doc.resolution().approx().mm(),
        };
        let mut budget = Budget::unlimited();
        let got = room(cap, &[joint], &strip, &[], &mut budget).unwrap();
        let want = 9.0 - 50.0_f64.sqrt();
        assert!((got - want).abs() < 1e-12, "{got} {want}");
        // One unit per trim read: the three trims besides the joint.
        assert_eq!(budget.used(), 3);
    }
}
