// Written for solidcorex. Apache-2.0.
//! A smooth body of closed-form faces offset whole (row `PT16`, research 88 "PT16 as built"):
//! every face of the body asked at one distance, every face a plane, cylinder, cone, sphere or
//! torus, and every edge one where its two faces share a tangent plane (a rounded box: its
//! rounds and corner balls tangent to its sides). The offset of such a body is the offset of
//! one smooth closed surface, so it keeps the body's topology: each face goes on its offset
//! surface ([`crate::offset_surface`]'s closed form), its pcurves under the offset's
//! [`UvMap`](scx_surface::UvMap), each edge on the offset of its curve and each vertex moved
//! along the shared normal. This is the extension of the revolutions' carry (`CO22`,
//! `crate::revolved`) to bodies whose faces are not about one axis, and the shape the pin's
//! general executive gives such a body (its edges and vertices kept, the rounds' radii less
//! the distance).
//!
//! **The edges.** An edge's offset is its points moved by `w(t) = d n(t)`, `n` the shared unit
//! normal, read from one of its faces. A line whose `w` is one vector is that line moved by
//! it; a circle whose `w` is `a z + b ρ(t)` (`z` its axis, `ρ(t)` the way out from its
//! centre) with `a` and `b` constant is the circle of radius `R + b` about the centre moved by
//! `a z`. Both keep the edge's parameter. Any other edge, or one whose offset does not lie on
//! both its faces' new surfaces at [`SAMPLES`] points to the zone, is not carried, and the
//! body falls through to the face-by-face join unchanged. That two far parts of the offset do
//! not meet is the executive's gate.
//!
//! **Tangent edges on nets** (row `PF81`). The same carry, edge by edge, serves the
//! face-by-face join where a net meets a face at a tangent edge (a shelled spline prism's
//! cavity sides): the faces' offsets touch along the moved edge, so their section has no
//! transverse branch to trace. [`moved_edges`] gives the join those edges' moved lines and
//! circles, checked on both new surfaces at `SAMPLES` points, and the replacement takes
//! them as given instead of intersecting.
//!
//! **Cost.** A body with an asked face missing, two distances or a face of another kind is
//! turned down on one pass over its faces. Otherwise each face's closed-form offset (O(1)) and,
//! per edge, `SAMPLES` points on its faces: a box's first sharp edge turns it down.

use std::collections::BTreeMap;

use scx_brep::op::Cx;
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, FaceId, UseGeom, VertexId};
use scx_curve::arcs::Arcs;
use scx_curve::{AngleAxis, AngleLine2, Circle, Curve, Curve2, Line, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Vec2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Surface, UvMap};

use crate::error::OffsetError;
use crate::faces::offsets_by;
use crate::surface::offset_over;

/// Points read along each edge to check it on its faces' new surfaces.
const SAMPLES: usize = 9;

/// The carried body: the body with every face offset, what changed, and the work charged.
pub(crate) struct Carried {
    pub body: Brep,
    pub changes: Changes,
    pub work: u64,
}

/// `body` offset whole by the one distance of `asks` (module docs); `None` where it is not
/// such a body, or an edge is not carried.
///
/// # Errors
///
/// [`OffsetError::Stopped`].
pub(crate) fn carry(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Option<Carried>, OffsetError> {
    let Some(&(_, d)) = asks.first() else {
        return Ok(None);
    };
    if asks.len() != body.faces().len()
        || asks.iter().any(|&(_, a)| a != d)
        || body.faces().any(|f| {
            !matches!(
                f.surface(),
                Surface::Plane(_)
                    | Surface::Cylinder(_)
                    | Surface::Cone(_)
                    | Surface::Sphere(_)
                    | Surface::Torus(_)
            )
        })
    {
        return Ok(None);
    }
    let aim = body.resolution().approx().mm();
    let tol = body.resolution().zone().mm();
    let mut budget = cx.budget();
    let stop = cx.stop;
    let Ok(made) = offsets_by(body, asks, stop, |face, along| {
        offset_over(
            face.surface(),
            along,
            || face.uv_extent(),
            aim,
            &mut budget,
            stop,
        )
    }) else {
        stop.check().map_err(|_| OffsetError::Stopped)?;
        return Ok(None);
    };
    // Each face's new surface, its uv map and its distance along its natural normal.
    let new: BTreeMap<FaceId, (Surface, UvMap, f64)> = made
        .into_iter()
        .map(|(f, _, along, o)| (f, (o.surface, o.map, along.mm())))
        .collect();
    let mut edges: BTreeMap<EdgeId, EdgeShape> = BTreeMap::new();
    let mut ends: BTreeMap<VertexId, Point3> = BTreeMap::new();
    for edge in body.edges() {
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Ok(None);
        };
        let uses: Vec<_> = edge.uses().collect();
        let Some(first) = uses.first() else {
            return Ok(None);
        };
        let Some((_, _, along)) = new.get(&first.face().id()) else {
            return Ok(None);
        };
        let UseGeom::Pcurve { curve: pc, .. } = first.geom() else {
            return Ok(None);
        };
        let old = first.face().surface();
        // the move of the edge's point at `t`
        let w = |t: f64| -> Option<Vec3> {
            Some(old.normal(pc.point(t), [Approach::Above; 2])?.as_vec() * *along)
        };
        let ts = samples(*interval);
        let Some(moved) = moved_curve(curve, &ts, &w, tol) else {
            return Ok(None);
        };
        for u in &uses {
            let (UseGeom::Pcurve { curve: pc, .. }, Some((s, map, _))) =
                (u.geom(), new.get(&u.face().id()))
            else {
                return Ok(None);
            };
            if ts
                .iter()
                .any(|&t| (s.point(map.apply(pc.point(t))) - moved.point(t)).length() > tol)
            {
                return Ok(None);
            }
        }
        if !put(
            &mut ends,
            edge.start().id(),
            moved.point(interval.min()),
            tol,
        ) || !put(&mut ends, edge.end().id(), moved.point(interval.max()), tol)
        {
            return Ok(None);
        }
        edges.insert(
            edge.id(),
            EdgeShape::Curve {
                curve: moved,
                interval: *interval,
            },
        );
    }
    let mut edit = body.edit();
    for (f, (s, map, _)) in new {
        let Some(rec) = edit.face_mut(f) else {
            return Ok(None);
        };
        rec.surface = s;
        for lp in &mut rec.loops {
            for u in &mut lp.uses {
                let UseGeom::Pcurve { curve, interval } = &u.geom else {
                    return Ok(None);
                };
                let Some(mapped) = mapped(curve, &map) else {
                    return Ok(None);
                };
                u.geom = UseGeom::Pcurve {
                    curve: mapped,
                    interval: *interval,
                };
            }
        }
    }
    for (e, shape) in edges {
        let Some(rec) = edit.edge_mut(e) else {
            return Ok(None);
        };
        rec.shape = shape;
    }
    for (v, p) in ends {
        let Some(rec) = edit.vertex_mut(v) else {
            return Ok(None);
        };
        rec.point = p;
    }
    let Ok((made, changes)) = edit.finish(cx.doc) else {
        return Ok(None);
    };
    Ok(Some(Carried {
        body: made,
        changes,
        work: budget.used(),
    }))
}

/// The new curves of `body`'s edges on a net that are their old ones moved along a face's
/// normal, for the join to take as given. Each is a line or circle ([`moved_curve`]) that lies
/// on both faces' new surfaces at [`SAMPLES`] points, to the zone. Two kinds are:
///
/// - **A tangent edge** (row `PF81`): both faces are moved, one of them on a surface with no
///   closed form (a net), and their moves `w(t) = along n(t)` agree at those points to the
///   zone. The pin extends such an edge (its tangent sector) rather than intersecting its
///   faces' offsets, which touch along it.
/// - **A square edge** (row `PF773`): one face is on a net and the other's new surface holds
///   the edge moved along the net face's normal, as a flat through a ball's centre does. The
///   section of the two is that curve, read without a trace, which a net's pole stops.
///
/// `alongs` is each moved face's distance along its natural normal. An end at a pole is not
/// read for `w` (the normal there is the net's rounding), only for where the curve lies. Any
/// other edge is left to the replacement's section.
pub(crate) fn moved_edges(
    body: &Brep,
    alongs: &BTreeMap<FaceId, f64>,
    new: &BTreeMap<FaceId, &Surface>,
    budget: &mut Budget,
    stop: &Stop,
) -> BTreeMap<EdgeId, Curve> {
    let tol = body.resolution().zone().mm();
    let analytic = |s: &Surface| {
        matches!(
            s,
            Surface::Plane(_)
                | Surface::Cylinder(_)
                | Surface::Cone(_)
                | Surface::Sphere(_)
                | Surface::Torus(_)
        )
    };
    let mut given = BTreeMap::new();
    for edge in body.edges() {
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            continue;
        };
        // A loft stores a straight ruling as a net's column: it is read as the line it is.
        let line = curve.as_line().map(Curve::Line);
        let curve = line.as_ref().unwrap_or(curve);
        let closed = matches!(curve, Curve::Line(_) | Curve::Circle(_));
        if !closed && !matches!(curve, Curve::Nurbs(_)) {
            continue;
        }
        let uses: Vec<_> = edge.uses().collect();
        let [ua, ub] = uses[..] else {
            continue;
        };
        let (fa, fb) = (ua.face().id(), ub.face().id());
        let (oa, ob) = (ua.face().surface(), ub.face().surface());
        let (sa, sb) = (
            new.get(&fa).copied().unwrap_or(oa),
            new.get(&fb).copied().unwrap_or(ob),
        );
        if fa == fb || (analytic(sa) && analytic(sb)) {
            continue;
        }
        let (UseGeom::Pcurve { curve: pa, .. }, UseGeom::Pcurve { curve: pb, .. }) =
            (ua.geom(), ub.geom())
        else {
            continue;
        };
        let move_of = |s: &Surface, p: &Curve2, d: f64, t: f64| -> Option<Vec3> {
            Some(s.normal(p.point(t), [Approach::Above; 2])?.as_vec() * d)
        };
        let ts = samples(*interval);
        let mut inner = ts.as_slice();
        let [va, vb] = edge.ends();
        if at_pole(body, va) {
            inner = inner.get(1..).unwrap_or_default();
        }
        if at_pole(body, vb) {
            inner = inner.split_last().map_or(inner, |(_, rest)| rest);
        }
        let (da, db) = (alongs.get(&fa), alongs.get(&fb));
        let wa = da.map(|&d| move |t: f64| move_of(oa, pa, d, t));
        let wb = db.map(|&d| move |t: f64| move_of(ob, pb, d, t));
        let alike = match (&wa, &wb) {
            (Some(wa), Some(wb)) => inner.iter().all(|&t| match (wa(t), wb(t)) {
                (Some(a), Some(b)) => (a - b).length() <= tol,
                _ => false,
            }),
            _ => false,
        };
        let on = |c: &Curve, s: &Surface, budget: &mut Budget| {
            ts.iter().all(|&t| {
                s.invert(c.point(t), None, None, budget, stop)
                    .is_ok_and(|i| i.foot().distance <= tol)
            })
        };
        let moved = if !closed {
            // A spline edge (row `PF971`): only a tangent one, on a plane, cylinder or sphere.
            if alike {
                let image = |w: &dyn Fn(f64) -> Option<Vec3>, s: &Surface| {
                    moved_on_quadric(curve, s, inner, w, tol)
                };
                wa.as_ref()
                    .and_then(|w| image(w, oa))
                    .or_else(|| wb.as_ref().and_then(|w| image(w, ob)))
                    .filter(|c| on(c, sa, budget) && on(c, sb, budget))
            } else {
                None
            }
        } else if alike {
            wa.and_then(|w| moved_curve(curve, inner, &w, tol))
                .filter(|c| on(c, sa, budget) && on(c, sb, budget))
        } else {
            // The other face's surface first: it turns most edges down, and a closed form's
            // foot is cheap.
            let a = wa
                .filter(|_| !analytic(sa))
                .and_then(|w| moved_curve(curve, inner, &w, tol))
                .filter(|c| on(c, sb, budget) && on(c, sa, budget));
            a.or_else(|| {
                wb.filter(|_| !analytic(sb))
                    .and_then(|w| moved_curve(curve, inner, &w, tol))
                    .filter(|c| on(c, sa, budget) && on(c, sb, budget))
            })
        };
        if let Some(c) = moved {
            given.insert(edge.id(), c);
        }
    }
    given
}

/// A spline edge on a plane, cylinder or sphere `s`, moved by `w` along that surface's normal
/// (row `PF971`, module docs): such a move is affine (a translation, a scaling square to the
/// axis about it, a scaling about the centre), read from `w` at the first of `ts`, so the
/// moved edge is the edge with its control points mapped, exact and at the edge's own
/// parameter; checked against `w` at `ts` to `tol`. `None` on any other surface.
fn moved_on_quadric(
    curve: &Curve,
    s: &Surface,
    ts: &[f64],
    w: &dyn Fn(f64) -> Option<Vec3>,
    tol: f64,
) -> Option<Curve> {
    let &t0 = ts.first()?;
    let (p0, w0) = (curve.point(t0), w(t0)?);
    // the ratio of a radius `r` moved by `w0` along `out`, the way from the axis or centre
    let ratio = |r: f64, out: Vec3| {
        let ratio = (r + w0.dot(out) / out.length()) / r;
        (ratio > 0.0 && ratio.is_finite()).then_some(ratio)
    };
    let map = match s {
        Surface::Plane(_) => Affine::translation(w0),
        Surface::Cylinder(c) => {
            let f = c.frame();
            let (o, z) = (f.origin(), f.z().as_vec());
            let q = p0 - o;
            let k = ratio(c.radius().mm(), q - z * q.dot(z))?;
            let column = |e: Vec3| e * k + z * ((1.0 - k) * e.dot(z));
            let [x, y, zz] = [
                column(Vec3::new(1.0, 0.0, 0.0)),
                column(Vec3::new(0.0, 1.0, 0.0)),
                column(Vec3::new(0.0, 0.0, 1.0)),
            ];
            let shift = o.to_vec() - (x * o.x + y * o.y + zz * o.z);
            Affine::from_axes(x, y, zz, shift.to_point())
        }
        Surface::Sphere(b) => {
            let c = b.frame().origin();
            Affine::uniform_scaling(c, ratio(b.radius().mm(), p0 - c)?).ok()?
        }
        _ => return None,
    };
    let (image, _) = curve.transformed(&map).ok()?;
    ts.iter()
        .all(|&t| w(t).is_some_and(|wt| (image.point(t) - (curve.point(t) + wt)).length() <= tol))
        .then_some(image)
}

/// Whether a face of `body` has a pole at `v`.
fn at_pole(body: &Brep, v: VertexId) -> bool {
    body.vertex(v).is_some_and(|v| {
        v.edges()
            .any(|e| matches!(e.geometry().shape, EdgeShape::Collapsed))
    })
}

/// [`SAMPLES`] parameters evenly over `ivl`, both ends included.
fn samples(ivl: Extent1d) -> Vec<f64> {
    (0..SAMPLES)
        .map(|k| {
            #[allow(clippy::cast_precision_loss)]
            let s = k as f64 / (SAMPLES - 1) as f64;
            ivl.min() + s * (ivl.max() - ivl.min())
        })
        .collect()
}

/// `curve` moved by `w` (module docs): a line moved by one vector, or a circle whose move is
/// one rise along its axis and one growth of its radius; checked at `ts` to `tol`.
fn moved_curve(
    curve: &Curve,
    ts: &[f64],
    w: &dyn Fn(f64) -> Option<Vec3>,
    tol: f64,
) -> Option<Curve> {
    match curve {
        Curve::Line(l) => {
            let w0 = w(*ts.first()?)?;
            for &t in ts {
                if (w(t)? - w0).length() > tol {
                    return None;
                }
            }
            Line::new(l.origin() + w0, l.direction())
                .ok()
                .map(Curve::Line)
        }
        Curve::Circle(c) => {
            let f = c.frame();
            let (o, z) = (f.origin(), f.z().as_vec());
            let r = c.radius().mm();
            let parts = |t: f64| -> Option<(f64, f64)> {
                let rho = (c.point(t) - o) * (1.0 / r);
                let wt = w(t)?;
                Some((wt.dot(z), wt.dot(rho)))
            };
            let (a, b) = parts(*ts.first()?)?;
            for &t in ts {
                let (at, bt) = parts(t)?;
                if (at - a).abs() > tol || (bt - b).abs() > tol {
                    return None;
                }
            }
            let frame = Frame::from_axes(o + z * a, f.x().as_vec(), z).ok()?;
            Circle::new(frame, Length::from_mm(r + b), c.sense())
                .ok()
                .map(Curve::Circle)
        }
        _ => None,
    }
}

/// A pcurve under the offset's uv map, where the image keeps its kind and parameter: any
/// pcurve under the identity, a line under any map, and an angle line under a scaling of its
/// height alone or of its angle with the angle's period (a cylinder's `u`), as
/// `scx_brep`'s transform maps them.
fn mapped(curve: &Curve2, map: &UvMap) -> Option<Curve2> {
    if *map == UvMap::IDENTITY {
        return Some(curve.clone());
    }
    let [[p, q], [r, s]] = map.matrix();
    match curve {
        Curve2::Line(l) => {
            let d = l.direction();
            Line2::new(
                map.apply(l.origin()),
                Vec2::new(p * d.x + q * d.y, r * d.x + s * d.y),
            )
            .ok()
            .map(Curve2::Line)
        }
        Curve2::AngleLine(l) if q == 0.0 && r == 0.0 && map.offset() == [0.0, 0.0] => {
            let (scale, other) = match l.axis() {
                AngleAxis::U => (p, s),
                AngleAxis::V => (s, p),
            };
            let arcs = l.arcs();
            let arcs = if scale == 1.0 {
                arcs
            } else if arcs.is_turn() {
                Arcs::try_turn(scale * arcs.length()).ok()?
            } else {
                return None;
            };
            AngleLine2::new(
                arcs,
                l.axis(),
                l.start(),
                l.sense(),
                other * l.other(),
                other * l.rate(),
            )
            .ok()
            .map(Curve2::AngleLine)
        }
        _ => None,
    }
}

/// Records `p` as vertex `v`'s new point, or checks it against the one recorded.
fn put(ends: &mut BTreeMap<VertexId, Point3>, v: VertexId, p: Point3, tol: f64) -> bool {
    if let Some(q) = ends.get(&v) {
        return (*q - p).length() <= tol;
    }
    ends.insert(v, p);
    true
}
