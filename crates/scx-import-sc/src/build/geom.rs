// Written for solidcorex. Apache-2.0.
//! A record's curves and surfaces as the kernel's, by the kernels' own checked constructors.
//!
//! What a record says and what is built:
//!
//! - A **line** is `start + t (end - start)`, as [`Line::through`]. A **polyline** is the
//!   degree-1 spline with segment `i` on `[i, i + 1]`; a **spline** its own knots and points
//!   (homogeneous ones copied, not divided and multiplied again).
//! - A **circle or ellipse** (and a **line** that carries one) has a NURBS form, the curve SMLib
//!   holds the edge as, with the edge's interval and every pcurve in the form's parameter. The
//!   label is the exact conic: it is built as [`Circle`] or [`Ellipse`] on the record's frame, in
//!   radians, and the interval is recovered from the form: the angle of the form at the
//!   interval's start, and the turn it makes by the end, found by sampling and refused
//!   ([`BuildCause::FormDirection`]) unless counter-clockwise and at most once round. The form
//!   must lie on the label: sampled, within the allowance ([`BuildCause::FormOffLabel`]).
//!   Sampling is not a proof; the certificate is [`Open`](crate) work.
//! - A **plane** is the frame at its origin with `z` the unit cross of its axes and `x` the
//!   part of `u_axis` square to it (a plane's own uv is not the record's; the writer gives each
//!   use its pcurve in the kernel's). A **cylinder, cone, sphere, torus** is its exact kind on
//!   the record's frame; its form must lie on it (sampled, as above) and is then dropped. A
//!   label the kind's constructor refuses (a cone narrower than 1e-12, a torus whose tube
//!   reaches its axis) is a name for its form: the form is the face's geometry
//!   ([`Kept::Form`]).
//! - An **offset** by its definition is the kernel's [`Offset`] of the definition's base, the
//!   form its net, which must be within the bound the record states for it (certified, not
//!   sampled; [`Offset::from_net`]). The pin certifies it again on reading too.
//! - A **ball patch, placed revolution, other blend (an offset of a blend among them) and
//!   sweep** have no kernel kind of their own that a record maps onto yet: the form is the
//!   geometry ([`Kept::Form`]), and the definition is kept by the caller as data (86 Q13). A
//!   **spline** surface is its NURBS surface.
//!
//! The record's own uv (a plane's `origin + u a + v b`, a form's knots) is not used for faces:
//! the kernel's exact pcurve writer gives every use its pcurve on the surface built here.

use scx_curve::{Circle, Curve, Ellipse, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, NurbsSurfaceError, ParamAxis};
use scx_surface::{Cone, Cylinder, Offset, Plane, Procedural, Sphere, Surface, Torus};

use super::BuildCause as B;
use crate::record;
use crate::record::blend::{NurbsSurfaceRecord, OffsetDefinitionRecord, ParameterMapRecord};

/// Samples per knot span along a form, at least, and the most along one parameter.
const PER_SPAN: usize = 16;
const MOST_SAMPLES: usize = 4096;
/// The turn of a conic form within this of a whole turn is a whole turn.
const WHOLE_TURN: f64 = 1e-9;

fn p3(a: [f64; 3]) -> Point3 {
    Point3::new(a[0], a[1], a[2])
}

fn v3(a: [f64; 3]) -> Vec3 {
    Vec3::new(a[0], a[1], a[2])
}

/// The record's frame: `z` is the cross of the axes it gives, and its `y` must be the one the
/// frame then has. The axes are kept exactly as given.
pub(crate) fn frame(f: &record::Frame) -> Result<Frame, B> {
    let (x, y) = (v3(f.x_axis), v3(f.y_axis));
    let z = x.cross(y);
    let made = Frame::from_axes(p3(f.origin), x, z).map_err(B::Frame)?;
    // The record's y is z x x: right handed.
    let got = made.y().as_vec();
    if (got - y).length() > 1e-12 {
        return Err(B::NotRightHanded);
    }
    Ok(made)
}

fn knot_vector(knots: &[f64], count: usize) -> Result<KnotVector, B> {
    let degree = knots.len().saturating_sub(count + 1);
    KnotVector::new(degree, knots.to_vec()).map_err(B::Nurbs)
}

/// A spline curve record as a NURBS curve, points and weights as written.
pub(crate) fn nurbs_curve(c: &record::Curve) -> Option<Result<NurbsCurve<3>, B>> {
    Some(match c {
        record::Curve::Spline { knots, points } => knot_vector(knots, points.len())
            .and_then(|kv| NurbsCurve::new(kv, points.clone(), None).map_err(B::Nurbs)),
        record::Curve::RationalSpline { knots, homogeneous } => {
            knot_vector(knots, homogeneous.len()).and_then(|kv| {
                let weights = homogeneous.iter().map(|h| h[3]).collect();
                let weighted = homogeneous.iter().map(|h| [h[0], h[1], h[2]]).collect();
                NurbsCurve::from_homogeneous(kv, weighted, weights).map_err(B::Nurbs)
            })
        }
        record::Curve::Polyline { points } => {
            let n = points.len();
            let mut all = Vec::with_capacity(n + 2);
            all.push(0.0);
            all.extend((0..n).map(|i| i as f64));
            all.push(n.saturating_sub(1) as f64);
            KnotVector::new(1, all)
                .and_then(|kv| NurbsCurve::new(kv, points.clone(), None))
                .map_err(B::Nurbs)
        }
        _ => return None,
    })
}

fn extent(a: f64, b: f64) -> Result<Extent1d, B> {
    Extent1d::new(a, b).ok_or(B::Structure(record::StructureCause::EmptyInterval))
}

/// The samples of `[lo, hi]`: `PER_SPAN` per knot span inside it, at most `MOST_SAMPLES`.
fn sample_params(knots: &[f64], lo: f64, hi: f64) -> Vec<f64> {
    let mut breaks = vec![lo];
    breaks.extend(knots.iter().copied().filter(|&k| k > lo && k < hi));
    breaks.dedup();
    breaks.push(hi);
    let spans = breaks.len().saturating_sub(1);
    let per = (MOST_SAMPLES / spans.max(1)).clamp(2, PER_SPAN);
    let mut out = Vec::with_capacity(spans * per + 1);
    for w in breaks.windows(2) {
        if let &[a, b] = w {
            for k in 0..per {
                out.push(a + (b - a) * k as f64 / per as f64);
            }
        }
    }
    out.push(hi);
    out
}

/// What a curve built from a record is, and the interval it is wanted over.
#[derive(Debug, Clone)]
pub struct EdgeCurve {
    /// The kernel's curve.
    pub curve: Curve,
    /// The interval in the kernel's parameter (radians on a circle or ellipse).
    pub interval: Extent1d,
}

/// The distance from `p` to the nearest point of an analytic curve.
fn distance_to(curve: &Curve, p: Point3) -> Result<f64, B> {
    use scx_curve::Closest;
    Ok(match curve.closest(p).map_err(B::Curve)? {
        Closest::One(f) => f.distance,
        Closest::Two([a, b]) => a.distance.min(b.distance),
        Closest::Every { distance } => distance,
    })
}

/// An edge's curve and interval (`record_interval` in the parameter of the form where there is
/// one) as the kernel's, the form proved on the label by sampling within `allowance` mm.
///
/// # Errors
///
/// [`B::IntersectionCurve`] for a traced curve, [`B::FormOffLabel`], [`B::FormDirection`] or
/// [`B::FormBackward`] for a form that is not its label, the kernel's errors for numbers its
/// constructors refuse.
pub(crate) fn edge_curve(e: &record::Edge, allowance: f64) -> Result<EdgeCurve, B> {
    let [lo, hi] = e.interval;
    if let record::Curve::SurfaceIntersection { .. } = e.curve {
        return Err(B::IntersectionCurve);
    }
    let Some(form) = &e.nurbs else {
        // The record's parameter is the curve's own.
        let curve = match &e.curve {
            record::Curve::Line { start, end } => {
                Curve::Line(Line::through(p3(*start), p3(*end)).map_err(B::Curve)?)
            }
            other => {
                let n = nurbs_curve(other).ok_or(B::IntersectionCurve)??;
                Curve::Nurbs(std::sync::Arc::new(n))
            }
        };
        return Ok(EdgeCurve {
            curve,
            interval: extent(lo, hi)?,
        });
    };
    let nurbs = nurbs_curve(form).ok_or(B::IntersectionCurve)??;
    let at =
        |t: f64| -> Result<Point3, B> { nurbs.point(t, Approach::Above).map(p3).map_err(B::Nurbs) };
    let knots = nurbs.knots();
    let params = sample_params(knots, lo, hi);
    let points = params
        .iter()
        .map(|&t| at(t))
        .collect::<Result<Vec<_>, _>>()?;
    let sampled_off = |label: &Curve| -> Result<(), B> {
        let mut worst = 0.0f64;
        for &p in &points {
            worst = worst.max(distance_to(label, p)?);
        }
        if worst <= allowance {
            Ok(())
        } else {
            Err(B::FormOffLabel {
                distance: worst,
                allowance,
            })
        }
    };
    match &e.curve {
        record::Curve::Line { start, end } => {
            let line = Line::through(p3(*start), p3(*end)).map_err(B::Curve)?;
            let curve = Curve::Line(line);
            sampled_off(&curve)?;
            let (Some(&first), Some(&last)) = (points.first(), points.last()) else {
                return Err(B::FormBackward);
            };
            let (t0, t1) = (line.closest(first).at, line.closest(last).at);
            if t1 <= t0 {
                return Err(B::FormBackward);
            }
            Ok(EdgeCurve {
                curve,
                interval: extent(t0, t1)?,
            })
        }
        record::Curve::Circle { frame: f, radius } => {
            let fr = frame(f)?;
            let curve = Curve::Circle(
                Circle::new(fr, Length::from_mm(*radius), Sense::Forward).map_err(B::Curve)?,
            );
            sampled_off(&curve)?;
            let interval = turn(&points, &fr, *radius, *radius)?;
            Ok(EdgeCurve { curve, interval })
        }
        record::Curve::Ellipse { frame: f, radii } => {
            let fr = frame(f)?;
            let curve = Curve::Ellipse(
                Ellipse::new(
                    fr,
                    Length::from_mm(radii[0]),
                    Length::from_mm(radii[1]),
                    Sense::Forward,
                )
                .map_err(B::Curve)?,
            );
            sampled_off(&curve)?;
            let interval = turn(&points, &fr, radii[0], radii[1])?;
            Ok(EdgeCurve { curve, interval })
        }
        // A form on any other label is refused by the structure check.
        _ => Err(B::Structure(record::StructureCause::FormOnWrongKind)),
    }
}

/// The angles of the samples about `fr` (`atan2(y / ry, x / rx)`), unwrapped; the interval from
/// the first to the first plus the turn they make. Counter-clockwise, at most once round.
fn turn(points: &[Point3], fr: &Frame, rx: f64, ry: f64) -> Result<Extent1d, B> {
    use core::f64::consts::{PI, TAU};
    let (x, y) = (fr.x().as_vec(), fr.y().as_vec());
    let angle = |p: Point3| {
        let d = p - fr.origin();
        scx_num::fmath::atan2(d.dot(y) / ry, d.dot(x) / rx)
    };
    let Some((&start, rest)) = points.split_first() else {
        return Err(B::FormDirection);
    };
    let first = angle(start);
    let mut prev = first;
    let mut sweep = 0.0;
    for &p in rest {
        let a = angle(p);
        let mut d = a - prev;
        // Into (-pi, pi]: the samples are close enough that a step is under a half turn.
        if d > PI {
            d -= TAU;
        } else if d <= -PI {
            d += TAU;
        }
        // A step back is a form that turns the wrong way (rounding aside).
        if d < -1e-9 {
            return Err(B::FormDirection);
        }
        sweep += d.max(0.0);
        prev = a;
    }
    if sweep <= 0.0 || sweep > TAU + WHOLE_TURN {
        return Err(B::FormDirection);
    }
    if (sweep - TAU).abs() <= WHOLE_TURN {
        sweep = TAU;
    }
    extent(first, first + sweep)
}

/// A grid of a spline surface's samples: `PER_SPAN` per knot span each way, at most
/// `MOST_SAMPLES` per direction.
fn grid(form: &record::Surface) -> Option<(NurbsSurface<3>, Vec<f64>, Vec<f64>)> {
    let n = nurbs_surface(form)?.ok()?;
    let d = n.domain();
    let us = sample_params(n.knots(ParamAxis::U), d.x_min(), d.x_max());
    let vs = sample_params(n.knots(ParamAxis::V), d.y_min(), d.y_max());
    Some((n, us, vs))
}

/// A spline surface record as a NURBS surface, points and weights as written.
pub(crate) fn nurbs_surface(s: &record::Surface) -> Option<Result<NurbsSurface<3>, B>> {
    let err = B::NurbsSurface;
    let make =
        |u: &[f64], v: &[f64], rows: usize, cols: usize| -> Result<(KnotVector, KnotVector), B> {
            let kv = |axis, k: &[f64], count: usize| {
                KnotVector::new(k.len().saturating_sub(count + 1), k.to_vec())
                    .map_err(|cause| err(NurbsSurfaceError::BadKnots { axis, cause }))
            };
            Ok((kv(ParamAxis::U, u, rows)?, kv(ParamAxis::V, v, cols)?))
        };
    Some(match s {
        record::Surface::Spline {
            u_knots,
            v_knots,
            points,
        } => (|| {
            let (rows, cols) = (points.len(), points.first().map_or(0, Vec::len));
            let (u, v) = make(u_knots, v_knots, rows, cols)?;
            let net =
                Net::new(rows, cols, points.iter().flatten().copied().collect()).map_err(err)?;
            NurbsSurface::new(u, v, net, None).map_err(err)
        })(),
        record::Surface::RationalSpline {
            u_knots,
            v_knots,
            homogeneous,
        } => (|| {
            let (rows, cols) = (homogeneous.len(), homogeneous.first().map_or(0, Vec::len));
            let (u, v) = make(u_knots, v_knots, rows, cols)?;
            let flat = || homogeneous.iter().flatten();
            let weighted =
                Net::new(rows, cols, flat().map(|h| [h[0], h[1], h[2]]).collect()).map_err(err)?;
            let weights = Net::new(rows, cols, flat().map(|h| h[3]).collect()).map_err(err)?;
            NurbsSurface::from_homogeneous(u, v, weighted, weights).map_err(err)
        })(),
        _ => return None,
    })
}

/// How a face's surface came to be.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kept {
    /// The record's own kind, built exactly (a form, where it had one, was proved on it by
    /// sampling and dropped).
    Exact,
    /// The face's form is its geometry, for this reason.
    Form(Why),
    /// The record's definition is the face's geometry, its form the definition's net, proved
    /// within the bound the record states for it.
    Defined {
        /// Whether the surface's uv is the form's, so the record's pcurves are on it.
        same_uv: bool,
    },
}

/// Why a face keeps its form.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Why {
    /// The label's constructor refuses its numbers (a cone narrower than 1e-12, a torus whose
    /// tube reaches its axis).
    Degenerate,
    /// A ball patch: a rational patch on a sphere with no uv of its own.
    BallPatch,
    /// A revolution held as its profile, axis and placement.
    PlacedRevolution,
    /// A blend held as its definition.
    Blend,
    /// A screw-swept wall held as its definition: the pin builds the face on its net too and
    /// keeps the definition as a label no evaluation reads (`convert::brep::to_kernel`,
    /// `adopt_sweeps`).
    Sweep,
    /// The record has only a spline.
    Spline,
}

/// A net as a face's surface: periodic where its ends are proved one curve and join smoothly,
/// as an analytic kind is, so a seam or a rim run on across the cut is on it.
fn net(n: NurbsSurface<3>) -> Surface {
    Surface::Nurbs(std::sync::Arc::new(n).with_smooth_periods())
}

/// A face's surface as the kernel's, and how.
///
/// # Errors
///
/// As [`edge_curve`] for the surface: [`B::FormOffLabel`] for a form off its label, the kernel's
/// errors for numbers its constructors refuse.
///
/// An offset's definition is [`B::Offset`] where its net is not the offset it says.
pub(crate) fn surface(
    f: &record::Face,
    allowance: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Surface, Kept), B> {
    use record::Surface as S;
    use record::blend::BlendDefinition;
    let form = || -> Result<Surface, B> {
        let n = f
            .nurbs
            .as_ref()
            .and_then(nurbs_surface)
            .ok_or(B::Structure(record::StructureCause::LabelWithoutForm))??;
        Ok(net(n))
    };
    let mm = Length::from_mm;
    let exact = |s: Surface| -> Result<(Surface, Kept), B> {
        sampled_on(f, &s, allowance)?;
        Ok((s, Kept::Exact))
    };
    match &f.surface {
        S::Plane {
            origin,
            u_axis,
            v_axis,
        } => exact(plane(*origin, v3(*u_axis), v3(*v_axis))?),
        S::PlaneThrough {
            origin,
            u_point,
            v_point,
        } => exact(plane(
            *origin,
            p3(*u_point) - p3(*origin),
            p3(*v_point) - p3(*origin),
        )?),
        S::Cylinder { frame: fr, radius } => {
            let fr = frame(fr)?;
            let make =
                |sense| Cylinder::new(on(fr, sense), mm(*radius), sense).map(Surface::Cylinder);
            exact(natural(f, make).map_err(B::Surface)?)
        }
        S::Cone {
            frame: fr,
            radius_at_origin,
            half_angle,
        } => {
            let fr = frame(fr)?;
            let make = |sense| {
                Cone::new(on(fr, sense), mm(*radius_at_origin), *half_angle, sense)
                    .map(Surface::Cone)
            };
            match natural(f, make) {
                Ok(c) => exact(c),
                Err(_) => Ok((form()?, Kept::Form(Why::Degenerate))),
            }
        }
        S::Sphere { frame: fr, radius } => {
            let fr = frame(fr)?;
            let make = |sense| Sphere::new(on(fr, sense), mm(*radius), sense).map(Surface::Sphere);
            exact(natural(f, make).map_err(B::Surface)?)
        }
        S::Torus {
            frame: fr,
            major_radius,
            minor_radius,
            ..
        } => {
            let fr = frame(fr)?;
            let make = |sense| {
                Torus::new(on(fr, sense), mm(*major_radius), mm(*minor_radius), sense)
                    .map(Surface::Torus)
            };
            match natural(f, make) {
                Ok(t) => exact(t),
                Err(_) => Ok((form()?, Kept::Form(Why::Degenerate))),
            }
        }
        S::BallPatch { .. } => Ok((form()?, Kept::Form(Why::BallPatch))),
        S::PlacedRevolution { .. } => Ok((form()?, Kept::Form(Why::PlacedRevolution))),
        S::Blend { definition } => match &**definition {
            BlendDefinition::Offset(o) => {
                let n = f
                    .nurbs
                    .as_ref()
                    .and_then(nurbs_surface)
                    .ok_or(B::Structure(record::StructureCause::LabelWithoutForm))??;
                offset(o, n, budget, stop)
            }
            BlendDefinition::Procedural(_)
            | BlendDefinition::ExactRound(_)
            | BlendDefinition::BlendOffset(_) => Ok((form()?, Kept::Form(Why::Blend))),
        },
        S::Sweep { .. } => Ok((form()?, Kept::Form(Why::Sweep))),
        s @ (S::Spline { .. } | S::RationalSpline { .. }) => {
            let n =
                nurbs_surface(s).ok_or(B::Structure(record::StructureCause::FormOnWrongKind))??;
            Ok((net(n), Kept::Form(Why::Spline)))
        }
    }
}

/// A definition's NURBS surface, points (weighted where rational) and weights as written.
fn definition_surface(s: &NurbsSurfaceRecord) -> Result<NurbsSurface<3>, B> {
    let err = B::NurbsSurface;
    let kv = |axis, degree: u32, k: &[f64]| {
        KnotVector::new(degree as usize, k.to_vec())
            .map_err(|cause| err(NurbsSurfaceError::BadKnots { axis, cause }))
    };
    let u = kv(ParamAxis::U, s.u_degree, &s.u_knots)?;
    let v = kv(ParamAxis::V, s.v_degree, &s.v_knots)?;
    let (rows, cols) = (s.u_count as usize, s.v_count as usize);
    let net = Net::new(rows, cols, s.points.clone()).map_err(err)?;
    match &s.weights {
        None => NurbsSurface::new(u, v, net, None),
        Some(w) => {
            let w = Net::new(rows, cols, w.clone()).map_err(err)?;
            NurbsSurface::from_homogeneous(u, v, net, w)
        }
    }
    .map_err(err)
}

/// An offset by its definition, `net` its form. The kernel's offset has its base's uv, so the
/// net is brought to it: its rows and columns exchanged where the map swaps, a direction the map
/// reverses reversed, and its knots mapped. The certificate is the moved net's, so the rounding
/// of moving a knot is in it. Each direction reversed is then turned back on the offset, and a
/// swap, which turns the normal, is undone in the normal by reversing `u`.
fn offset(
    o: &OffsetDefinitionRecord,
    net: NurbsSurface<3>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Surface, Kept), B> {
    let ParameterMapRecord { a, b, swapped } = o.map;
    let mut n = if swapped { net.swapped() } else { net };
    let mut turned = Vec::new();
    for ((axis, a), b) in [ParamAxis::U, ParamAxis::V].into_iter().zip(a).zip(b) {
        if b < 0.0 {
            n = n.reversed(axis);
            turned.push(axis);
        }
        if (a, b.abs()) != (0.0, 1.0) {
            n = mapped(&n, axis, a, b.abs())?;
        }
    }
    let base = Surface::Nurbs(std::sync::Arc::new(definition_surface(&o.base)?));
    let made = Offset::from_net(base, Length::from_mm(o.distance), n, o.bound, budget, stop)
        .and_then(Procedural::new)
        .map_err(B::Offset)?;
    if swapped {
        turned.push(ParamAxis::U);
    }
    let made = turned.into_iter().fold(made, |p, axis| p.reversed(axis).0);
    let same_uv = !swapped && a == [0.0; 2] && b.iter().all(|b| b.abs() == 1.0);
    Ok((
        Surface::Procedural(std::sync::Arc::new(made)),
        Kept::Defined { same_uv },
    ))
}

/// `n` with each knot `t` along `axis` at `a + b t`, `b > 0`.
fn mapped(n: &NurbsSurface<3>, axis: ParamAxis, a: f64, b: f64) -> Result<NurbsSurface<3>, B> {
    let moved = |of: ParamAxis| -> Result<KnotVector, B> {
        let k = n.knot_vector(of);
        if of != axis {
            return Ok(k.clone());
        }
        let knots = k.knots().iter().map(|t| a + b * t).collect();
        KnotVector::new(k.degree(), knots)
            .map_err(|cause| B::NurbsSurface(NurbsSurfaceError::BadKnots { axis, cause }))
    };
    let (u, v) = (moved(ParamAxis::U)?, moved(ParamAxis::V)?);
    match n.weighted_points().zip(n.weights()) {
        Some((p, w)) => NurbsSurface::from_homogeneous(u, v, p.clone(), w.clone()),
        None => NurbsSurface::new(u, v, n.points().clone(), None),
    }
    .map_err(B::NurbsSurface)
}

/// The frame an axial kind in `sense` is built on so its points are the record's: in
/// [`Sense::Reversed`] the kernel runs the kind's axis along `-z` (a mirror's sense, research
/// 63 D14), so the frame is turned half a turn about its `x` axis and the axis stays put; the
/// angle then runs the other way round and the normal points the other way.
fn on(fr: Frame, sense: Sense) -> Frame {
    match sense {
        Sense::Forward => fr,
        Sense::Reversed => Frame::new(fr.origin(), -fr.z().as_vec(), fr.x().as_vec()).unwrap_or(fr),
    }
}

/// The analytic surface `make` gives, in the sense whose natural normal is the face's: the
/// normal of the form the record parameterises the face on (its loops are written about it).
/// A record's form may run its parameters the other way round from the kernel's analytic uv
/// (a cylinder's form with `u` along the axis and `v` around it has the inward normal), and
/// there the kernel's surface takes [`Sense::Reversed`], so the loops as written bound the
/// face and its sides stay on the record's. Read at the middle of the form's domain; a face
/// with no form, or a form whose normal cannot be read there, keeps [`Sense::Forward`].
fn natural<E>(f: &record::Face, make: impl Fn(Sense) -> Result<Surface, E>) -> Result<Surface, E> {
    let forward = make(Sense::Forward)?;
    if form_normal_opposes(f, &forward) {
        make(Sense::Reversed)
    } else {
        Ok(forward)
    }
}

/// Whether the face's form's normal at the middle of its domain points against `exact`'s at
/// the foot of that point.
fn form_normal_opposes(f: &record::Face, exact: &Surface) -> bool {
    let Some(Ok(n)) = f.nurbs.as_ref().and_then(nurbs_surface) else {
        return false;
    };
    let d = n.domain();
    let uv = Point2::new(0.5 * (d.x_min() + d.x_max()), 0.5 * (d.y_min() + d.y_max()));
    let form = Surface::Nurbs(std::sync::Arc::new(n));
    let p = form.point(uv);
    let Some(nf) = form.normal(uv, [Approach::Above; 2]) else {
        return false;
    };
    let Ok(foot) = exact.invert(p, None, None, &mut Budget::unlimited(), &Stop::new()) else {
        return false;
    };
    exact
        .normal(foot.foot().at, [Approach::Above; 2])
        .is_some_and(|ne| ne.as_vec().dot(nf.as_vec()) < 0.0)
}

fn plane(origin: [f64; 3], u: Vec3, v: Vec3) -> Result<Surface, B> {
    let z = u.cross(v);
    let fr = Frame::new(p3(origin), z, u).ok_or(B::DegeneratePlane)?;
    Ok(Surface::Plane(Plane::new(fr)))
}

/// The face's form (where it has one) lies on `exact` within `allowance`, by sampling.
fn sampled_on(f: &record::Face, exact: &Surface, allowance: f64) -> Result<(), B> {
    let Some(form) = &f.nurbs else {
        return Ok(());
    };
    let Some((n, us, vs)) = grid(form) else {
        return Ok(());
    };
    let stop = Stop::new();
    let mut worst = 0.0f64;
    for &u in &us {
        for &v in &vs {
            let p = n
                .point([u, v], [Approach::Above; 2])
                .map(p3)
                .map_err(B::NurbsSurface)?;
            let mut budget = Budget::unlimited();
            let foot = exact
                .invert(p, None, None, &mut budget, &stop)
                .map_err(B::Surface)?;
            worst = worst.max(foot.foot().distance);
        }
    }
    if worst <= allowance {
        Ok(())
    } else {
        Err(B::FormOffLabel {
            distance: worst,
            allowance,
        })
    }
}
