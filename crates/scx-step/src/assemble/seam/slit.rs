// Written for solidcorex. Apache-2.0.
//! A face bounded by a slit alone, made the whole of its closed surface (the pin's
//! `complete_slits`, `slit_path`, `meridian_slit`, `torus_slit` and `seated`).
//!
//! A slit is a loop that runs out along a chain of edges and straight back: it encloses no
//! `(u, v)` area, yet on a closed surface it bounds all of it less a cut of none (a ball whose
//! one face is bounded by part of a meridian, out and back). The face is the surface's whole
//! domain, closed by its seams, so the slit is made one:
//! - on a sphere, the meridian the slit lies along is run on from its ends to the poles, out
//!   and back; a sphere whose meridians miss the slit (a great circle arc off them) is seated
//!   with its pole at the slit's start, as any frame about its centre is the same sphere;
//! - on a ring torus, the circle the slit lies along (round the tube or round the axis) is
//!   closed from the slit's end round to its start, and the other circle through the start is
//!   the second seam.
//!
//! The slit is read from its edges' closed forms: each must be a circle that is the seam line
//! within the allowance, its centre, plane and radius compared in closed form (the pin reads
//! 16 samples of any curve). A slit on another kind, or off the seam lines, waits
//! ([`Waits::Seamless`]), never a body of no volume.

use core::f64::consts::TAU;

use scx_brep::{EdgeGeom, EdgeId, EdgeShape, FaceRecord, ShellId, VertexId, VertexRecord};
use scx_curve::{Circle, Curve};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Sphere, Surface};

use super::{Assembler, EdgeIn, Result, STEPS, reversed};
use crate::import::{BuildError, Waits};

/// The path a slit runs out along (the pin's `slit_path`): a loop that runs out along a chain
/// of edges and straight back along it, each edge used once each way, started at one of its
/// two turns; `None` for any other loop.
fn slit_path(es: &[(EdgeId, Sense)]) -> Option<Vec<(EdgeId, Sense)>> {
    let n = es.len();
    if n < 2 || !n.is_multiple_of(2) {
        return None;
    }
    // A turn: a use followed by its edge the other way.
    let k = (0..n).find(|&k| {
        matches!((es.get((k + n - 1) % n), es.get(k)), (Some(a), Some(b)) if a.0 == b.0 && a.1 != b.1)
    })?;
    let ring: Vec<(EdgeId, Sense)> = es
        .iter()
        .skip(k)
        .chain(es.iter().take(k))
        .copied()
        .collect();
    let (out, back) = ring.split_at(n / 2);
    back.iter()
        .rev()
        .zip(out)
        .all(|(b, o)| b.0 == o.0 && b.1 != o.1)
        .then(|| out.to_vec())
}

/// A circle as its centre, unit normal and radius.
#[derive(Clone, Copy)]
struct Ring {
    centre: Point3,
    normal: Vec3,
    radius: f64,
}

impl Ring {
    /// Whether `curve` lies on this circle within `reach` (its centre, plane and radius, in
    /// closed form): every point of a circle of centre `c'`, normal `n'` and radius `r'` is
    /// within `|c' - c| + r' |n' x n|` of the plane and `|c' - c| + |r' - r|` of the radius.
    fn holds(&self, curve: &Curve, reach: f64) -> bool {
        let Curve::Circle(k) = curve else {
            return false;
        };
        let (c, n, r) = (k.frame().origin(), k.frame().z().as_vec(), k.radius().mm());
        let off = (c - self.centre).length();
        off + r * n.cross(self.normal).length() <= reach && off + (r - self.radius).abs() <= reach
    }
}

impl Assembler<'_> {
    /// Completes face `fi` where its one loop is a slit alone on a sphere or a ring torus:
    /// `Ok(true)` when done, `Ok(false)` when the face is not such a face, and
    /// [`Waits::Seamless`] when the slit is off its surface's seam lines.
    pub(super) fn complete_slit(&mut self, fi: usize) -> Result<bool> {
        let Some(f) = self.faces.get(fi) else {
            return Ok(false);
        };
        let ([lp], true) = (f.loops.as_slice(), f.points.is_empty()) else {
            return Ok(false);
        };
        let Some(path) = slit_path(lp) else {
            return Ok(false);
        };
        let (entity, surface) = (f.entity, f.surface.clone());
        let (merged, seated) = match &surface {
            Surface::Torus(t) if t.pole().is_none() => {
                (self.torus_slit(entity, &path, &surface)?, None)
            }
            Surface::Sphere(s) => match self.meridian_slit(entity, &path, s)? {
                Some(m) => (Some(m), None),
                None => match self.seated(&path, s) {
                    Some(seat) => (
                        self.meridian_slit(entity, &path, &seat)?,
                        Some(Surface::Sphere(seat)),
                    ),
                    None => (None, None),
                },
            },
            _ => return Ok(false),
        };
        let Some(merged) = merged else {
            return Err(BuildError::Pending {
                entity,
                waits: Waits::Seamless,
            });
        };
        if let Some(f) = self.faces.get_mut(fi) {
            if let Some(s) = seated {
                f.surface = s;
            }
            f.loops = vec![merged];
        }
        Ok(true)
    }

    /// Whether the vertex `v` is at `p`, within the allowance.
    fn at(&self, v: VertexId, p: Point3) -> bool {
        self.point_of(v)
            .is_some_and(|q| (q - p).length() <= self.allowance())
    }

    /// The edge of `curve` over `interval` from `a` to `b`, added to the build as a seam.
    fn slit_edge(
        &mut self,
        entity: u64,
        curve: Curve,
        interval: Extent1d,
        ends: [VertexId; 2],
    ) -> Result<EdgeId> {
        let id = self.draft.add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: curve.clone(),
                interval,
            },
            ends,
        ))?;
        self.edges.push(EdgeIn {
            entity,
            id,
            curve,
            interval,
            ends,
            file: false,
            owed: None,
        });
        Ok(id)
    }

    /// The arc of the circle about `centre` (unit `normal`) from `p` the way `toward` lies
    /// (a direction at `p` in the circle's plane) round to `q`, as a curve and interval;
    /// `None` where the arc is no longer than the allowance or a whole turn.
    fn arc(
        &self,
        centre: Point3,
        normal: Vec3,
        p: Point3,
        toward: Vec3,
        q: Point3,
    ) -> Option<(Curve, Extent1d)> {
        let x = (p - centre).normalized()?.as_vec();
        let y = normal.cross(x);
        let y = if toward.dot(y) >= 0.0 { y } else { -y };
        let d = q - centre;
        let theta = fmath::atan2(d.dot(y), d.dot(x)).rem_euclid(TAU);
        let radius = (p - centre).length();
        // A NaN is no arc either.
        if theta.is_nan() || theta * radius <= self.allowance() {
            return None;
        }
        let frame = Frame::new(centre, x.cross(y), x)?;
        let circle = Circle::new(frame, Length::from_mm(radius), Sense::Forward).ok()?;
        Some((Curve::Circle(circle), Extent1d::new(0.0, theta)?))
    }

    /// The direction the path arrives at its end in: from a point of its last edge a step
    /// ([`STEPS`]) before its end to the end.
    fn arriving(&self, last: (EdgeId, Sense), end: Point3) -> Option<Vec3> {
        let e = self.edge_in(last.0)?;
        let (lo, hi) = (e.interval.min(), e.interval.max());
        let step = (hi - lo) / STEPS as f64;
        let t = if last.1 == Sense::Forward {
            hi - step
        } else {
            lo + step
        };
        Some(end - e.curve.point(t))
    }

    /// A slit along a circle of a ring torus (the pin's `torus_slit`): that circle closed
    /// from the slit's end round to its start, the way the slit runs, and the other circle
    /// through the start; the loop runs round the first, the second, the first back and the
    /// second back, turned to run counter-clockwise about the natural normal (the certified
    /// sign of its exact pcurves). `None` when the slit is off both circles.
    fn torus_slit(
        &mut self,
        entity: u64,
        path: &[(EdgeId, Sense)],
        surface: &Surface,
    ) -> Result<Option<Vec<(EdgeId, Sense)>>> {
        let Surface::Torus(t) = surface else {
            return Ok(None);
        };
        let (Some(&first), Some(&last)) = (path.first(), path.last()) else {
            return Ok(None);
        };
        let (Some(a), Some(b)) = (
            self.start_of(first),
            self.start_of((last.0, last.1.reversed())),
        ) else {
            return Ok(None);
        };
        let (Some(pa), Some(pb)) = (self.point_of(a), self.point_of(b)) else {
            return Ok(None);
        };
        let (o, z) = (t.frame().origin(), t.frame().z().as_vec());
        let off = pa - o;
        let h = off.dot(z);
        let Some(radial) = (off - z * h).normalized() else {
            return Ok(None);
        };
        let radial = radial.as_vec();
        let tube = Ring {
            centre: o + radial * t.major().mm(),
            normal: radial.cross(z),
            radius: (pa - (o + radial * t.major().mm())).length(),
        };
        let ring = Ring {
            centre: o + z * h,
            normal: z,
            radius: (pa - (o + z * h)).length(),
        };
        let reach = self.allowance();
        let along = |s: &Self, k: &Ring| {
            path.iter()
                .all(|&(e, _)| s.edge_in(e).is_some_and(|x| k.holds(&x.curve, reach)))
        };
        let (circle, other) = if along(self, &tube) {
            (tube, ring)
        } else if along(self, &ring) {
            (ring, tube)
        } else {
            return Ok(None);
        };
        let mut round = path.to_vec();
        if a != b {
            let Some(toward) = self.arriving(last, pb) else {
                return Ok(None);
            };
            let Some((curve, interval)) = self.arc(circle.centre, circle.normal, pb, toward, pa)
            else {
                return Ok(None);
            };
            round.push((
                self.slit_edge(entity, curve, interval, [b, a])?,
                Sense::Forward,
            ));
        }
        let Some(x) = (pa - other.centre).normalized() else {
            return Ok(None);
        };
        let x = x.as_vec();
        let Some(frame) = Frame::new(other.centre, other.normal, x) else {
            return Ok(None);
        };
        let Ok(full) = Circle::new(frame, Length::from_mm(other.radius), Sense::Forward) else {
            return Ok(None);
        };
        let Some(whole) = Extent1d::new(0.0, TAU) else {
            return Ok(None);
        };
        let second = self.slit_edge(entity, Curve::Circle(full), whole, [a, a])?;
        let mut merged = round.clone();
        merged.push((second, Sense::Forward));
        merged.extend(reversed(&round));
        merged.push((second, Sense::Reversed));
        let records = self
            .draft
            .exact_loops(surface, core::slice::from_ref(&merged), self.doc)
            .ok();
        let sides = [ShellId::from_raw(0); 2];
        Ok(
            match records
                .and_then(|r| FaceRecord::new(surface.clone(), sides, r).is_bounded_region())
            {
                Some(true) => Some(merged),
                Some(false) => Some(reversed(&merged)),
                None => None,
            },
        )
    }

    /// A slit along a meridian of sphere `s`, run on to its poles (the pin's
    /// `meridian_slit`): the meridian from the south pole to the north (the slit's path, with
    /// a seam from each end of it that is not at its pole), then back. `None` when the slit
    /// is off every meridian, or passes a pole within it.
    fn meridian_slit(
        &mut self,
        entity: u64,
        path: &[(EdgeId, Sense)],
        s: &Sphere,
    ) -> Result<Option<Vec<(EdgeId, Sense)>>> {
        let (c, z, r) = (s.frame().origin(), s.frame().z().as_vec(), s.radius().mm());
        let [south, north] = s.poles().map(|p| p.point);
        let reach = self.allowance();
        // Each edge a circle about the centre of the sphere's radius, in a plane through the
        // axis, no pole inside its arc.
        for &(e, _) in path {
            let Some(x) = self.edge_in(e) else {
                return Ok(None);
            };
            let Curve::Circle(k) = &x.curve else {
                return Ok(None);
            };
            let n = k.frame().z().as_vec();
            let meridian = Ring {
                centre: c,
                normal: n,
                radius: r,
            };
            if !meridian.holds(&x.curve, reach) || n.dot(z).abs() * r > reach {
                return Ok(None);
            }
            let (lo, hi) = (x.interval.min(), x.interval.max());
            let pad = reach / r;
            for p in [south, north] {
                let d = p - k.frame().origin();
                let at = fmath::atan2(d.dot(k.frame().y().as_vec()), d.dot(k.frame().x().as_vec()));
                let at = lo + (at - lo).rem_euclid(TAU);
                if at > lo + pad && at < hi - pad {
                    return Ok(None);
                }
            }
        }
        let (Some(&first), Some(&last)) = (path.first(), path.last()) else {
            return Ok(None);
        };
        let (Some(a), Some(b)) = (
            self.start_of(first),
            self.start_of((last.0, last.1.reversed())),
        ) else {
            return Ok(None);
        };
        // How far up the meridian a vertex is: a pole's from its end, else its height.
        let height = |me: &Self, v: VertexId| -> Option<f64> {
            if me.at(v, south) {
                Some(f64::NEG_INFINITY)
            } else if me.at(v, north) {
                Some(f64::INFINITY)
            } else {
                me.point_of(v).map(|p| (p - c).dot(z))
            }
        };
        let (Some(ha), Some(hb)) = (height(self, a), height(self, b)) else {
            return Ok(None);
        };
        if !(ha != hb) {
            return Ok(None);
        }
        let (up, lower, upper) = if ha < hb {
            (path.to_vec(), a, b)
        } else {
            (reversed(path), b, a)
        };
        let mut merged = Vec::with_capacity(2 * up.len() + 4);
        if !self.at(lower, south) {
            let Some(e) = self.pole_seam_edge(entity, lower, south, c)? else {
                return Ok(None);
            };
            merged.push((e, Sense::Reversed));
        }
        merged.extend(up);
        if !self.at(upper, north) {
            let Some(e) = self.pole_seam_edge(entity, upper, north, c)? else {
                return Ok(None);
            };
            merged.push((e, Sense::Forward));
        }
        let back = reversed(&merged);
        merged.extend(back);
        Ok(Some(merged))
    }

    /// The meridian arc from vertex `v` to `pole` of the sphere about `centre`, through a new
    /// vertex at the pole.
    fn pole_seam_edge(
        &mut self,
        entity: u64,
        v: VertexId,
        pole: Point3,
        centre: Point3,
    ) -> Result<Option<EdgeId>> {
        let Some(p) = self.point_of(v) else {
            return Ok(None);
        };
        let x = p - centre;
        let toward = (pole - centre) - x * ((pole - centre).dot(x) / x.dot(x));
        let normal = x.cross(toward);
        let Some(normal) = normal.normalized() else {
            return Ok(None);
        };
        let Some((curve, interval)) = self.arc(centre, normal.as_vec(), p, toward, pole) else {
            return Ok(None);
        };
        let w = self.draft.add_vertex(VertexRecord::new(pole))?;
        Ok(Some(self.slit_edge(entity, curve, interval, [v, w])?))
    }

    /// Sphere `s` seated on a slit along a great circle off its meridians (the pin's
    /// `seated`): the same sphere with its north pole at the slit's start, its x axis through
    /// the slit's middle, so the great circle is a meridian. `None` when an edge is no great circle of the sphere.
    fn seated(&self, path: &[(EdgeId, Sense)], s: &Sphere) -> Option<Sphere> {
        let (c, r) = (s.frame().origin(), s.radius().mm());
        let reach = self.allowance();
        let &(e, _) = path.first()?;
        let Curve::Circle(k) = &self.edge_in(e)?.curve else {
            return None;
        };
        let n = k.frame().z().as_vec();
        let great = Ring {
            centre: c,
            normal: n,
            radius: r,
        };
        if !path.iter().all(|&(e, _)| {
            self.edge_in(e)
                .is_some_and(|x| great.holds(&x.curve, reach))
        }) {
            return None;
        }
        let a = self.start_of(*path.first()?)?;
        let z = (self.point_of(a)? - c).normalized()?.as_vec();
        // Its x axis through the slit's middle: the middle of its middle edge.
        let &(m, _) = path.get(path.len() / 2)?;
        let m = self.edge_in(m)?;
        let off = m.curve.point(0.5 * (m.interval.min() + m.interval.max())) - c;
        let frame = Frame::new(c, z, off - z * off.dot(z))?;
        Sphere::new(frame, s.radius(), s.sense()).ok()
    }
}
