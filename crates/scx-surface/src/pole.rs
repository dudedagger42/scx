// Written for solidcorex. Apache-2.0.
//! The collapsed directions of any surface at a parameter point (PT64b): one pole test for
//! every kind, in place of the sampled tests on partials and on control points that callers
//! kept (research 88, `PT64b` as built).
//!
//! | kind | the iso-line along `u` (around the axis) | along `v` |
//! |---|---|---|
//! | plane | never a point | never |
//! | cylinder, cone, sphere, torus | at the kind's pole `v` ([`Sphere::poles`], [`Cone::pole`], [`Torus::pole`]) exactly, or a circle about the axis whose diameter is at most `reach` | the sphere's meridian or the torus's tube when its diameter is at most `reach`; a cylinder's or cone's line never |
//! | NURBS | [`NurbsSurface::collapse_near`]: [`NurbsSurface::collapse`] (certified on the control points), a point a little past the knot range asked at the range with the reach less a certified bound on the move (the pin's `SurfaceEval::pole_within`) | the same |
//! | procedural | its net's [`NurbsSurface::collapse`] at `reach` plus twice the net's bound | the same |
//!
//! [`NurbsSurface::collapse_near`]: scx_nurbs_surface::NurbsSurface::collapse_near
//!
//! The analytic poles are decided on the pole's `v` (exact) and otherwise on the circle's
//! computed radius; a radius within its rounding of `reach / 2` may go either way, which only
//! a caller asking at exactly that reach sees.

use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs_surface::{Collapse, CollapseCause, ParamAxis};

use crate::error::SurfaceError;
use crate::{Result, Surface};

impl Surface {
    /// The directions the surface is collapsed along at `uv`: the iso-lines through `uv` that
    /// are one point, or lie within `reach` of one (their diameter at most `reach`; 0 asks
    /// for an exact pole). See the module for each kind.
    ///
    /// # Errors
    ///
    /// [`SurfaceError::Collapse`] for a `uv` or `reach` that is not finite or a negative
    /// `reach`; [`SurfaceError::Nurbs`] from [`NurbsSurface::collapse_near`] (a `uv` past the
    /// knots' box by a shift not under `reach`, `CollapseCause::OffRange`; a line point that
    /// overflows); [`SurfaceError::OutsideDomain`] for a procedural surface's `uv` past its
    /// net's knots.
    ///
    /// [`NurbsSurface::collapse_near`]: scx_nurbs_surface::NurbsSurface::collapse_near
    pub fn collapse(&self, uv: Point2, reach: f64) -> Result<Collapse> {
        if !(reach.is_finite() && reach >= 0.0) {
            return Err(SurfaceError::Collapse(CollapseCause::Reach { reach }));
        }
        for (axis, t) in [(ParamAxis::U, uv.x), (ParamAxis::V, uv.y)] {
            if !t.is_finite() {
                return Err(SurfaceError::Collapse(CollapseCause::ParameterNotFinite {
                    axis,
                }));
            }
        }
        let around = |o: Point3, z: scx_num::vector3d::UnitVec3, pole_v: Option<f64>| {
            let d = self.point(uv) - o;
            let radial = d - z.as_vec() * d.dot(z.as_vec());
            pole_v == Some(uv.y) || 2.0 * radial.length() <= reach
        };
        Ok(match self {
            Self::Plane(_) => Collapse::Neither,
            Self::Cylinder(c) => {
                Collapse::of(around(c.frame().origin(), c.frame().z(), None), false)
            }
            Self::Cone(c) => Collapse::of(
                around(c.frame().origin(), c.frame().z(), Some(c.pole().v)),
                false,
            ),
            Self::Sphere(s) => {
                let [lo, hi] = s.poles();
                let u = around(s.frame().origin(), s.frame().z(), Some(lo.v))
                    || around(s.frame().origin(), s.frame().z(), Some(hi.v));
                Collapse::of(u, 2.0 * s.radius().mm() <= reach)
            }
            Self::Torus(t) => Collapse::of(
                around(t.frame().origin(), t.frame().z(), t.pole().map(|p| p.v)),
                2.0 * t.minor().mm() <= reach,
            ),
            Self::Nurbs(n) => n
                .collapse_near([uv.x, uv.y], reach)
                .map_err(SurfaceError::Nurbs)?,
            Self::Procedural(p) => {
                let at = scx_num::extent2d::Extent2d::from_bounds(uv.x, uv.y, uv.x, uv.y);
                let Some((net, bound)) = at.as_ref().and_then(|b| p.net_over(b)) else {
                    let d = p.net().domain();
                    return Err(SurfaceError::OutsideDomain {
                        axis: ParamAxis::U,
                        min: d.x_min(),
                        max: d.x_max(),
                    });
                };
                net.collapse([uv.x, uv.y], reach + 2.0 * bound)
                    .map_err(SurfaceError::Nurbs)?
            }
        })
    }
}

#[cfg(test)]
mod tests;
