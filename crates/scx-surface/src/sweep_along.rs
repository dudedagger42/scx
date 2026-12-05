// Written for solidcorex. Apache-2.0.
//! How a surface stands to a sweep along a direction (an extrusion): whether the sweep runs
//! along it everywhere, so it never meets it and the surface cannot end it (the pin's kernel
//! `eval::sweep_along`, which the application's choice of the face an extrusion To an edge ends
//! on reads). The tolerance is the pin's [`ANGLE_TOLERANCE`], on the sine or cosine of the
//! angle between unit directions.

use scx_num::vector3d::UnitVec3;

use crate::Surface;

/// The angle (radians) within which faces at an edge an extrusion is picked at meet smoothly,
/// so are one surface and not two that could each end it: half a degree (the pin's
/// `SMOOTH_ANGLE`, the application's smooth-edge angle).
pub const SMOOTH_ANGLE: f64 = 0.5 * core::f64::consts::PI / 180.0;

/// Two unit directions are square (or parallel) when the cosine (or the sine) of the angle
/// between them is below this (the pin's `ANGLE_TOLERANCE`).
pub const ANGLE_TOLERANCE: f64 = 1e-6;

/// Whether a sweep along `direction` runs along `surface` everywhere: a plane whose normal is
/// square to `direction`, or a cylinder whose axis is parallel to it (the side of a prism or of
/// a cylinder along the sweep). Any other surface is not one the sweep runs along.
#[must_use]
pub fn runs_along(surface: &Surface, direction: UnitVec3) -> bool {
    match surface {
        Surface::Plane(p) => p.frame().z().dot(*direction).abs() < ANGLE_TOLERANCE,
        Surface::Cylinder(c) => c.frame().z().cross(*direction).length() < ANGLE_TOLERANCE,
        _ => false,
    }
}
