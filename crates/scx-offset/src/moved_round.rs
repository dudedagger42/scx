// Written for solidcorex. Apache-2.0.
//! A round that moves with both its supports and has no closed form (row `PF742`): a stored
//! blend of a chord's width or of a conic section, whose supports both move by its own
//! distance. The moved round is the round's points moved along its normals. It is no blend of
//! the moved supports at a recorded size, so it is not made again; it stays tangent to them
//! along its moved rails, so the body keeps its topology.
//!
//! **The net.** The round's own net can hold a hundred thousand points (a pipe's branch), and a
//! certified offset of it does not finish. The moved round is fitted instead from its points
//! ([`approximate_sampled`]), a tenth of the zone from them: the face goes on that net. The fit
//! is judged at points of its own, [`PLACES`] of every span each way, which are none of the
//! fit's, and refused where one is farther than the aim ([`NetWhy::Apart`]). It is never given
//! a looser aim. What stands on it is recorded as sampled ([`Owed::MovedRound`]).
//!
//! **Too tight.** At the same points the round's larger principal curvature toward the move is
//! read within the face: a move past its radius folds the round, refused as a fold
//! ([`OffsetSurfaceError::Collapses`]), as the pin's `certified_offset` refuses it.
//!
//! **The rails.** The net touches the moved supports along its first and last rows, so there is
//! no section to trace there: those rows are the moved edges, given to the replacement, which
//! holds them to both faces.
//!
//! **Cost.** The fit's samples and four points of each of its spans, each one evaluation of the
//! round. Nothing is read of a body without such a round.

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, Face, FaceId, UseGeom};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{
    ApproximateError, OffsetError as SurfaceOffsetError, ProceduralError, Surface, SurfaceAim,
    SurfaceFnF64, approximate_sampled,
};

use crate::error::{NetWhy, OffsetDefect, OffsetError, OffsetSurfaceError, Part};
use crate::margin::extension_margin;
use crate::surface::clamped;

/// The fit's aim in approximation tolerances: a tenth of the zone.
const AIM: f64 = 0.2;

/// Where each span of the net is judged, each way: Gauss's two places, between the evenly
/// spaced ones the fit measures itself at.
const PLACES: [f64; 2] = [0.211_324_865_405_187_1, 0.788_675_134_594_812_9];

/// The net's degree each way.
const DEGREE: usize = 3;

/// A round moved along its normals.
#[derive(Debug, Clone)]
pub(crate) struct MovedRound {
    /// The net the face goes on.
    pub net: Surface,
    /// The round's rails on it.
    pub rails: BTreeMap<EdgeId, Curve>,
}

/// The round `face` lies on, moved by `along` its natural normal (module docs), over the face's
/// box grown by its extension margin as far as the round goes; `Err` inside for a net not within
/// the aim.
///
/// # Errors
///
/// [`OffsetSurfaceError::Collapses`] for a fold, [`OffsetSurfaceError::NoBox`],
/// [`OffsetSurfaceError::Stopped`], and the fit's own refusals.
pub(crate) fn moved_round(
    face: Face<'_>,
    along: Length,
    distances: &BTreeMap<FaceId, f64>,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Result<MovedRound, NetWhy>, OffsetSurfaceError> {
    let round = face.surface();
    let d = along.mm();
    let over = face
        .uv_box()
        .and_then(|b| {
            let margin = extension_margin(face, distances).unwrap_or(0.0);
            clamped(scx_surface::grown_by(round, b, margin), &round.domain())
        })
        .ok_or(OffsetSurfaceError::NoBox)?;
    let moved = Moved { round, d, over };
    let aim = SurfaceAim {
        within: AIM * aim,
        degrees: (DEGREE, DEGREE),
    };
    let fit = approximate_sampled(&moved, &aim, budget, stop).map_err(|e| match e {
        ApproximateError::Stopped(_) => OffsetSurfaceError::Stopped,
        e => OffsetSurfaceError::Surface(SurfaceOffsetError::Definition(ProceduralError::Fit(e))),
    })?;
    // the points that judge it, and the round's curvature there
    let face_box = face.uv_box().ok_or(OffsetSurfaceError::NoBox)?;
    for cell in &fit.cells {
        stop.check().map_err(|_| OffsetSurfaceError::Stopped)?;
        let (u, v) = (cell.uv.x_interval(), cell.uv.y_interval());
        for (a, b) in PLACES.iter().flat_map(|&a| PLACES.map(|b| (a, b))) {
            let at = Point2::new(lerp(u, a), lerp(v, b));
            // the larger curvature toward the move: a move of one over it folds the round
            if face_box.contains_point(at, 0.0)
                && let Some([k1, k2]) = round.principal_curvatures(at, [Approach::Above; 2])
                && let k = if d > 0.0 { k1 } else { -k2 }
                && k * d.abs() >= 1.0
            {
                return Err(OffsetSurfaceError::Collapses {
                    part: Part::Fold { at },
                    radius: 1.0 / k - d.abs(),
                    at: d.signum() / k,
                });
            }
            let [x, y, z] = moved.eval(at.x, at.y);
            let off = fit
                .surface
                .point(at.to_array(), [Approach::Above; 2])
                .map_or(f64::INFINITY, |q| {
                    (Vec3::from(q) - Vec3::new(x, y, z)).length()
                });
            // a point that is not finite is not within the aim
            if off.is_nan() || off > aim.within {
                return Ok(Err(NetWhy::Apart));
            }
        }
    }
    // a round that closes on itself repeats where its net does too
    let net = fit.surface.with_periods();
    let rails = rails(face, &net);
    Ok(Ok(MovedRound {
        net: Surface::Nurbs(Arc::new(net)),
        rails,
    }))
}

/// The rails of `face` on its new net: each edge it meets another face along whose image runs
/// along the round (one `v` throughout) is the net's row there.
fn rails(face: Face<'_>, net: &NurbsSurface<3>) -> BTreeMap<EdgeId, Curve> {
    let mut out = BTreeMap::new();
    for u in face.uses() {
        let edge = u.edge();
        let (EdgeShape::Curve { .. }, UseGeom::Pcurve { curve, interval }) =
            (edge.shape(), u.geom())
        else {
            continue;
        };
        let [a, m, b] = [interval.min(), interval.mid(), interval.max()].map(|t| curve.point(t));
        let slack = 1.0e-9 * (b.x - a.x).abs();
        if edge.fins().all(|f| f.face == face.id())
            || (a.y - m.y).abs() > slack
            || (b.y - m.y).abs() > slack
        {
            continue;
        }
        if let Ok(row) = net.iso(ParamAxis::V, m.y) {
            out.insert(edge.id(), Curve::Nurbs(Arc::new(row)));
        }
    }
    out
}

/// `body` with the edges of `rounds` recorded as sampled (module docs): each keeps the larger
/// accuracy it has, or stands within the zone as an edge with no record does.
pub(crate) fn recorded(body: &Brep, rounds: &[FaceId], cx: &Cx<'_>) -> Result<Brep, OffsetError> {
    let Some(within) = Accuracy::new(body.resolution().zone()) else {
        return Ok(body.clone());
    };
    let mut draft = body.edit();
    for face in rounds.iter().filter_map(|&f| body.face(f)) {
        for u in face.uses() {
            if let Some(g) = draft.edge_mut(u.edge().id()) {
                let acc = g.accuracy.as_deref().map_or(within, |r| r.acc);
                g.accuracy = Some(Arc::new(Recorded {
                    acc,
                    basis: Basis::Sampled {
                        owed: Owed::MovedRound,
                    },
                }));
            }
        }
    }
    draft
        .finish(cx.doc)
        .map(|(b, _)| b)
        .map_err(|un| OffsetError::Defect(OffsetDefect::Finish(un.cause)))
}

/// The round's points moved by `d` along its unit normals, over a box of its domain.
struct Moved<'a> {
    round: &'a Surface,
    d: f64,
    over: Extent2d,
}

impl SurfaceFnF64<3> for Moved<'_> {
    fn domain(&self) -> Extent2d {
        self.over
    }

    fn eval(&self, u: f64, v: f64) -> [f64; 3] {
        // the far sides are approached from inside
        let end = self.over.max();
        let side = |x: f64, end: f64| {
            if x >= end {
                Approach::Below
            } else {
                Approach::Above
            }
        };
        let uv = Point2::new(u, v);
        let sides = [side(u, end.x), side(v, end.y)];
        let Some(n) = self.round.normal(uv, sides) else {
            return [f64::NAN; 3];
        };
        let p = self.round.point(uv) + n.as_vec() * self.d;
        [p.x, p.y, p.z]
    }
}

/// `e` at the fraction `f` of it.
fn lerp(e: Extent1d, f: f64) -> f64 {
    e.min() + (e.max() - e.min()) * f
}
