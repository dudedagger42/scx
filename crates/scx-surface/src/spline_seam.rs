// Written for solidcorex. Apache-2.0.
//! [`Surface::seam_moved`]: a surface closed in `u` with its seam moved to another `u`
//! isoline, by kind (the pin's `surface::spline_seam::spline_seam_at`, SolidCraft #19691).
//!
//! A NURBS surface's net is split at the new seam and joined the other way round on the old
//! one ([`scx_nurbs_surface::NurbsSurface::seam_moved`]); a linear extrusion's NURBS generator is moved the same
//! way and the extrusion made again on it over the shifted range
//! ([`crate::Extrusion::seam_moved`]). Every other kind is refused: the analytic
//! kinds are turned about their axes by their own seam rules, and the other procedural kinds'
//! seams are not moved here.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `spline_seam_at(k, surface, u, tol) -> Option<Surface>` | [`Surface::seam_moved`]: a typed refusal for each `None` (the kind, the net's [`scx_nurbs_surface::NurbsSurfaceError::NotClosed`] or [`scx_nurbs_surface::NurbsSurfaceError::SeamCrease`], a `u` not strictly inside) |
//! | `tol` (the seam rows' agreement and the legs' parallelism) | the net's own closure test ([`scx_nurbs_surface::NurbsSurface::seam_moved`]) |
//! | the extrusion with `swap_uv` | none: an extrusion's `u` is always its generator's |

use std::sync::Arc;

use scx_nurbs_surface::ParamAxis;

use crate::error::SurfaceError;
use crate::procedural::{Definition, Procedural};
use crate::surface::Surface;

impl Surface {
    /// The same point set with its seam on the `u` isoline at `u`, its parameter starting
    /// there and running once round (module docs).
    ///
    /// # Errors
    ///
    /// [`SurfaceError::SeamNotMovable`] for a kind other than a NURBS surface or the linear
    /// extrusion of a NURBS generator; [`SurfaceError::Nurbs`] over the net's refusal (not
    /// closed in `u`, a crease at the seam, a `u` not strictly inside its domain);
    /// [`SurfaceError::Procedural`] over the extrusion's.
    pub fn seam_moved(&self, u: f64) -> Result<Self, SurfaceError> {
        match self {
            Self::Nurbs(n) => Ok(Self::Nurbs(Arc::new(
                n.seam_moved(ParamAxis::U, u).map_err(SurfaceError::Nurbs)?,
            ))),
            Self::Procedural(p) => match p.definition() {
                Definition::Extrusion(x) => {
                    let moved = x.seam_moved(u).map_err(SurfaceError::Procedural)?;
                    Ok(Self::Procedural(Arc::new(
                        Procedural::new(moved).map_err(SurfaceError::Procedural)?,
                    )))
                }
                _ => Err(SurfaceError::SeamNotMovable {
                    kind: "procedural surface other than an extrusion",
                }),
            },
            Self::Plane(_) => Err(SurfaceError::SeamNotMovable { kind: "plane" }),
            Self::Cylinder(_) | Self::Cone(_) | Self::Sphere(_) | Self::Torus(_) => {
                Err(SurfaceError::SeamNotMovable {
                    kind: "analytic surface",
                })
            }
        }
    }
}
