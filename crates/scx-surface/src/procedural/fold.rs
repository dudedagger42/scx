// Written for solidcorex. Apache-2.0.
//! The fold certificate of a continued revolution or extrusion (PT66; the pin's
//! `fold_certificate::swept` and `extruded_net`): [`Procedural::certify_no_fold`].
//!
//! A swept surface's normal is a rigid copy of one that depends on the generator parameter
//! alone: `G'(u) x E` for an extrusion `G(u) + v E`, and `M(v) = (a x (G(v) - A)) x G'(v)`
//! turned by `u` about the axis for a revolution of `G(v)` (`A` a point of the axis, `a` its
//! unit direction; `u` the quarter-arc turn, increasing with the angle, so the direction is
//! the same). So a continuation along the sweep adds no normal, and no zero of one, the face
//! does not have: proved. A continuation of the generator is proved only for a line, whose
//! continuation is the line itself: the extrusion's normal is then constant, and the
//! revolution's `M` is linear in `v`, so `M . d` (`d = M` at the middle of the natural
//! interval) is positive over the merge interval when it is at that interval's ends and at
//! the natural interval's ends inside it (an undecided value is allowed only on the natural
//! interval's closed ends: a pole the face itself has). An extrusion's NURBS generator is
//! the certificate of the net with the two columns `G` and `G + E` ([`extruded_net`]).
//! Other generators' continuations are not proved
//! ([`NotProvedReason::Generator`]), nor are the other procedural kinds
//! ([`NotProvedReason::Kind`]).
//!
//! | solidcore at the pin (`surface/surface/fold_certificate.rs`) | here |
//! |---|---|
//! | `swept` | [`Procedural::certify_no_fold`] |
//! | `extruded_net` | private `extruded_net`, through [`NurbsSurface::certify_no_fold_within`] |
//! | `GeneratorNotCertified`, `GeneratorNotFinite`, `GeneratorTurnsOrVanishes`, `KindNotCertified` | [`NotProvedReason::Generator`], [`NotProvedReason::GeneratorNotFinite`], [`NotProvedReason::GeneratorTurns`], [`NotProvedReason::Kind`] |
//! | `NetForm` (a 2D or power-basis generator) | none: a NURBS generator is a 3D B-spline |
//! | a line generator `P + t V s` (point, vector, scale) | `origin + direction t`: the rounding terms below without the scale |

use scx_num::certified::{above, gamma};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{FoldCertificate, Net, NotProvedReason, NurbsSurface};

use super::{Definition, Generator, Procedural};
use crate::error::SurfaceError;

fn not(reason: NotProvedReason, merge: &Extent2d) -> FoldCertificate {
    let at = merge.mid();
    FoldCertificate::NotProved {
        reason,
        at: [at.x, at.y],
    }
}

/// `|x|_1`.
fn l1(v: Vec3) -> f64 {
    v.x.abs() + v.y.abs() + v.z.abs()
}

impl Procedural {
    /// Whether the surface over `merge` outside the closed `natural` domain folds (module
    /// docs): [`FoldCertificate::Proved`] when it does not, else the reason and where. The
    /// surface is the continued one (`scx_surface::extend`); `natural` is its domain before
    /// the continuation.
    ///
    /// # Errors
    ///
    /// Those of [`NurbsSurface::certify_no_fold_within`] for an extrusion's NURBS generator
    /// (a merge interval past the generator's domain).
    pub fn certify_no_fold(
        &self,
        natural: Extent2d,
        merge: Extent2d,
    ) -> Result<FoldCertificate, SurfaceError> {
        // the generator, whether its parameter is u, the revolution's axis, the extrusion
        let (generator, along_u, axis, along) = match self.definition() {
            Definition::Extrusion(e) => (e.generator(), true, None, e.along()),
            Definition::Revolution(r) => (
                r.generator(),
                false,
                Some((r.origin(), r.axis().as_vec())),
                Vec3::ZERO,
            ),
            Definition::Sweep(_)
            | Definition::InVolume(_)
            | Definition::Blend(_)
            | Definition::Offset(_)
            | Definition::DraftWall(_) => return Ok(not(NotProvedReason::Kind, &merge)),
        };
        let (d, n) = if along_u {
            (merge.x_interval(), natural.x_interval())
        } else {
            (merge.y_interval(), natural.y_interval())
        };
        if d.min() >= n.min() && d.max() <= n.max() {
            return Ok(FoldCertificate::Proved);
        }
        let (origin, direction) = match (generator, axis) {
            (Generator::Line { origin, direction }, _) => (origin, direction),
            (Generator::Nurbs(c), None) => return extruded_net(&c, along, n, d, &merge),
            _ => return Ok(not(NotProvedReason::Generator, &merge)),
        };
        let Some((a_point, a_dir)) = axis else {
            // `G' x E`, the same everywhere
            return Ok(FoldCertificate::Proved);
        };
        Ok(line_revolution(
            origin, direction, a_point, a_dir, n, d, &merge,
        ))
    }
}

/// The revolution of the line `origin + direction t` about the axis through `a_point` along
/// the unit `a_dir`: `M(t) . d` positive at the merge interval `d`'s ends and the natural
/// interval `n`'s ends inside it, or undecided on `n` (module docs).
///
/// The rounding bound of `M(t) . d`, from the evaluation's own terms in 1-norms (which bound
/// every sum of products of components below): each coordinate of `G = O + t D` is within
/// `gamma_2 (|O|_1 + |t| |D|_1)` (a product and a sum), `G - A` adds `gamma_1 (|G|_1 +
/// |A|_1)`, each cross product's coordinate is a difference of two products (`gamma_2` of
/// `|x|_1 |y|_1`) and the dot a sum of three products (`gamma_3`): within `gamma_11 S
/// |d|_1` (Higham §3.1), `S = (|O|_1 + |t| |D|_1 + |A|_1) |a|_1 |D|_1`. The pin's `gamma_32`
/// also covers the rounding of `S`, `|d|_1` and their product.
fn line_revolution(
    origin: Point3,
    direction: Vec3,
    a_point: Point3,
    a_dir: Vec3,
    n: Extent1d,
    d: Extent1d,
    merge: &Extent2d,
) -> FoldCertificate {
    let (o1, d1, a1, ax1) = (
        l1(origin.to_vec()),
        l1(direction),
        l1(a_point.to_vec()),
        l1(a_dir),
    );
    let m = |t: f64| -> (Vec3, f64) {
        let g = origin + direction * t;
        let size = (o1 + t.abs() * d1 + a1) * ax1 * d1;
        (a_dir.cross(g - a_point).cross(direction), size)
    };
    let (middle, _) = m(n.mid());
    let dlen = l1(middle);
    let mut ts = vec![d.min(), d.max()];
    ts.extend(
        [n.min(), n.max()]
            .into_iter()
            .filter(|&t| t > d.min() && t < d.max()),
    );
    for t in ts {
        let (mt, size) = m(t);
        let x = mt.dot(middle);
        let e = gamma(32) * size * dlen;
        if !(x.is_finite() && e.is_finite()) {
            return not(NotProvedReason::GeneratorNotFinite, merge);
        }
        // positive, or undecided on the natural interval's closed ends
        let on_natural = t >= n.min() && t <= n.max();
        if !(above(x, e) || (on_natural && !above(-x, e))) {
            return not(NotProvedReason::GeneratorTurns, merge);
        }
    }
    FoldCertificate::Proved
}

/// The certificate of an extrusion `G(u) + v E` of a NURBS generator past its natural
/// interval `n`, over the merge interval `d`. The extrusion continues `G` by its end spans,
/// as a NURBS surface does, and its normal `G'(u) x E` does not depend on `v`; so it is the
/// certificate of the NURBS surface whose net has, for each control point of `G`
/// (homogeneous `w P`, weight `w`), the two columns `w P` and `w P + w E` (degree 1 in `v`
/// over `[0, 1]`: exactly `G(u) + v E`), over `n x [0, 1]` and `d x [0, 1]`. The second
/// column's coordinates are rounded sums and products, and `w P` itself the generator's
/// rounded product: within `gamma_3 (|w P| + |w| |E|)` of the exact ones, the net's
/// `extra` error ([`NurbsSurface::certify_no_fold_within`]). The answer's `v` is the merge
/// domain's middle (the normal does not depend on it).
fn extruded_net(
    g: &NurbsCurve<3>,
    e: Vec3,
    n: Extent1d,
    d: Extent1d,
    merge: &Extent2d,
) -> Result<FoldCertificate, SurfaceError> {
    let emax = e.x.abs().max(e.y.abs()).max(e.z.abs());
    let ev = [e.x, e.y, e.z];
    let rows = g.points().len();
    let mut extra = 0.0_f64;
    let mut weighted = Vec::with_capacity(2 * rows);
    let mut weights = Vec::with_capacity(2 * rows);
    for (i, p) in g.points().iter().enumerate() {
        let w = g.weights().and_then(|ws| ws.get(i)).copied().unwrap_or(1.0);
        let wp = g
            .weighted_points()
            .and_then(|ps| ps.get(i))
            .copied()
            .unwrap_or(*p);
        let mut moved = wp;
        for (x, c) in moved.iter_mut().zip(ev) {
            *x += w * c;
        }
        let size = wp.iter().fold(0.0_f64, |m, x| m.max(x.abs())) + w.abs() * emax;
        extra = extra.max(gamma(3) * size);
        weighted.extend([wp, moved]);
        weights.extend([w, w]);
    }
    let net = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0])
        .ok()
        .and_then(|v| {
            let weighted = Net::new(rows, 2, weighted).ok()?;
            let weights = Net::new(rows, 2, weights).ok()?;
            NurbsSurface::from_homogeneous(g.knot_vector().clone(), v, weighted, weights).ok()
        });
    let Some(net) = net else {
        return Ok(not(NotProvedReason::Construction, merge));
    };
    let (Some(natural), Some(domain)) = (
        Extent2d::from_bounds(n.min(), 0.0, n.max(), 1.0),
        Extent2d::from_bounds(d.min(), 0.0, d.max(), 1.0),
    ) else {
        return Ok(not(NotProvedReason::Construction, merge));
    };
    Ok(match net.certify_no_fold_within(natural, domain, extra)? {
        FoldCertificate::NotProved { reason, at } => FoldCertificate::NotProved {
            reason,
            at: [at[0], merge.mid().y],
        },
        FoldCertificate::Proved => FoldCertificate::Proved,
    })
}

#[cfg(test)]
mod tests;
