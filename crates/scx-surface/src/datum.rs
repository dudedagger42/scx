// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-kernel/src/geom/datum/surface.rs` (pin
// 08ddd4cd09, #23716), which has no upstream.
// Changes: the surface is scx's [`Surface`], whose analytic kinds are validated when they are
// built, so the pin's `normalised` (a check of the record's numbers) has no work left: its
// refusals are the kinds' constructors' (`Cylinder::new`, `Cone::new`, ...). [`analytic_of`]
// reads a kind's frame and sense (the axis is `z` times the sense) where the pin read a record
// label's frame. Refusals are `scx_algo::geom::datum::DatumError`.
//! A surface's axis, centre, foot and normal, and facing point for the analytic kinds, in
//! closed form: the surface half of the datum constructions (`scx_algo::geom::datum`).
//!
//! | Rust | solidcore (`geom::datum::surface`) |
//! |---|---|
//! | [`Analytic`], [`analytic_of`] | `datum::Analytic`, `analytic_of` |
//! | the kinds' constructors | `normalised` |
//! | [`axis_of`], [`centre_of`] | `axis_of`, `centre_of` |
//! | [`foot_and_normal`], [`facing_point`] | `foot_and_normal`, `facing_point` (and `around`) |

use scx_algo::geom::datum::{DatumError, Line, Result, Tolerances, extent, tilt_within};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};

use crate::Surface;

/// An analytic surface by its parameters, directions unit: the view the datum constructions
/// read of a [`Surface`]'s analytic kinds.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Analytic {
    /// The plane through `point` with unit normal `normal`.
    Plane {
        /// A point of the plane.
        point: Point3,
        /// Its unit normal.
        normal: UnitVec3,
    },
    /// The cylinder of radius `radius` about the line through `origin` along `axis`.
    Cylinder {
        /// A point of the axis.
        origin: Point3,
        /// The unit axis.
        axis: UnitVec3,
        /// The radius.
        radius: f64,
    },
    /// The cone with apex `apex`, unit axis `axis` pointing into the cone, and half-angle
    /// `half_angle` (radians, in (0, π/2)).
    Cone {
        /// The apex.
        apex: Point3,
        /// The unit axis, pointing into the cone.
        axis: UnitVec3,
        /// The half-angle, in radians.
        half_angle: f64,
    },
    /// The sphere of radius `radius` about `centre`.
    Sphere {
        /// The centre.
        centre: Point3,
        /// The radius.
        radius: f64,
    },
    /// The torus about the line through `centre` along `axis`: its ring (major) and tube
    /// (minor) radii.
    Torus {
        /// The centre of the ring.
        centre: Point3,
        /// The unit axis.
        axis: UnitVec3,
        /// The ring's radius.
        major: f64,
        /// The tube's radius.
        minor: f64,
    },
}

/// The analytic surface `s` is, with its parameters. A cone's apex is where its radius
/// `r + v tan(half_angle)` vanishes, `v = -r / tan(half_angle)` along its axis, and its axis
/// points into the cone (against the frame's axis for a negative half-angle).
///
/// # Errors
///
/// [`DatumError::NotAnalytic`] for a NURBS or procedural surface.
pub fn analytic_of(s: &Surface) -> Result<Analytic> {
    match s {
        Surface::Plane(p) => Ok(Analytic::Plane {
            point: p.frame().origin(),
            normal: p.frame().z(),
        }),
        Surface::Cylinder(c) => Ok(Analytic::Cylinder {
            origin: c.frame().origin(),
            axis: axis_of_kind(c.frame(), c.sense()),
            radius: c.radius().mm(),
        }),
        Surface::Cone(c) => {
            let z = axis_of_kind(c.frame(), c.sense());
            let half = c.half_angle();
            Ok(Analytic::Cone {
                apex: c.frame().origin() - *z * (c.radius().mm() / c.slope()),
                axis: if half > 0.0 { z } else { -z },
                half_angle: half.abs(),
            })
        }
        Surface::Sphere(s) => Ok(Analytic::Sphere {
            centre: s.frame().origin(),
            radius: s.radius().mm(),
        }),
        Surface::Torus(t) => Ok(Analytic::Torus {
            centre: t.frame().origin(),
            axis: axis_of_kind(t.frame(), t.sense()),
            major: t.major().mm(),
            minor: t.minor().mm(),
        }),
        _ => Err(DatumError::NotAnalytic),
    }
}

/// A kind's axis: its frame's `z`, reversed for [`Sense::Reversed`].
fn axis_of_kind(frame: &Frame, sense: Sense) -> UnitVec3 {
    match sense {
        Sense::Forward => frame.z(),
        Sense::Reversed => -frame.z(),
    }
}

/// The axis line of a cylinder, cone (through its apex) or torus.
///
/// # Errors
///
/// [`DatumError::NoAxis`] for a plane or a sphere.
pub fn axis_of(a: &Analytic) -> Result<Line> {
    match *a {
        Analytic::Cylinder { origin, axis, .. } => Ok(Line {
            origin,
            direction: axis,
        }),
        Analytic::Cone { apex, axis, .. } => Ok(Line {
            origin: apex,
            direction: axis,
        }),
        Analytic::Torus { centre, axis, .. } => Ok(Line {
            origin: centre,
            direction: axis,
        }),
        Analytic::Plane { .. } | Analytic::Sphere { .. } => Err(DatumError::NoAxis),
    }
}

/// The centre of a sphere or torus.
///
/// # Errors
///
/// [`DatumError::NoCentre`] for any other surface.
pub fn centre_of(a: &Analytic) -> Result<Point3> {
    match *a {
        Analytic::Sphere { centre, .. } | Analytic::Torus { centre, .. } => Ok(centre),
        Analytic::Plane { .. } | Analytic::Cylinder { .. } | Analytic::Cone { .. } => {
            Err(DatumError::NoCentre)
        }
    }
}

/// The point of the whole surface nearest `p`, and the unit normal there (pointing away from
/// the axis or centre, a plane's own normal).
///
/// # Errors
///
/// [`DatumError::PointOnAxis`] where that point is not unique (on a cylinder's or a torus's
/// axis, or its ring; on a sphere's centre or on a cone's axis), [`DatumError::BehindApex`]
/// where a cone's nearest point is its apex (`p` off the axis, behind the apex), and
/// [`DatumError::NotFinite`] for a non-finite `p`.
pub fn foot_and_normal(a: &Analytic, p: Point3, tol: &Tolerances) -> Result<(Point3, UnitVec3)> {
    ensure_finite(p)?;
    let linear = tol.linear.mm();
    match *a {
        Analytic::Plane { point, normal } => Ok((p - *normal * (p - point).dot(*normal), normal)),
        Analytic::Cylinder {
            origin,
            axis,
            radius,
        } => {
            let w = p - origin;
            let h = w.dot(*axis);
            let rho = off_axis(w - *axis * h, linear)?;
            Ok((origin + *axis * h + *rho * radius, rho))
        }
        Analytic::Sphere { centre, radius } => {
            let rho = off_axis(p - centre, linear)?;
            Ok((centre + *rho * radius, rho))
        }
        Analytic::Cone {
            apex,
            axis,
            half_angle,
        } => {
            let w = p - apex;
            let rho = off_axis(w - *axis * w.dot(*axis), linear)?;
            let (s, c) = (fmath::sin(half_angle), fmath::cos(half_angle));
            let generator = *axis * c + *rho * s;
            let normal = unit(*rho * c - *axis * s)?;
            let along = w.dot(generator);
            if along <= linear {
                // The apex is the nearest point, and no one normal is there: `p` is off the
                // axis, behind the cone's apex.
                return Err(DatumError::BehindApex);
            }
            Ok((apex + generator * along, normal))
        }
        Analytic::Torus {
            centre,
            axis,
            major,
            minor,
        } => {
            let w = p - centre;
            let tube = centre + *off_axis(w - *axis * w.dot(*axis), linear)? * major;
            // within the tolerance of the ring every point of the tube's circle is as near
            let normal = off_axis(p - tube, linear)?;
            Ok((tube + *normal * minor, normal))
        }
    }
}

/// The unit direction of `r`, the offset of a point from an axis or centre; refuses
/// [`DatumError::PointOnAxis`] when it is within `linear`.
fn off_axis(r: Vec3, linear: f64) -> Result<UnitVec3> {
    if r.length() <= linear {
        return Err(DatumError::PointOnAxis);
    }
    unit(r)
}

/// The point over the surface where it turns towards `towards` (its normal projected square
/// to the axis, turned `angle` about it, on `at`'s side), at `at`'s height along the axis. A
/// cone's radius there is `h tan(half_angle)`, `h` being `at`'s height above the apex; a
/// torus's point is on its outer equator, where the tube's normal points along the turned
/// direction; a plane's is `at`; a sphere's is along `towards` (on `at`'s side of the
/// centre).
///
/// # Errors
///
/// [`DatumError::ReferenceAlongAxis`] when `towards` is parallel to the axis,
/// [`DatumError::NoAxis`] for a sphere turned by a non-zero angle, [`DatumError::BehindApex`]
/// for a cone where `at` is no higher than the apex (within `tol.linear`), and
/// [`DatumError::NotFinite`] for a non-finite input.
pub fn facing_point(
    a: &Analytic,
    at: Point3,
    towards: Vec3,
    angle: f64,
    tol: &Tolerances,
) -> Result<Point3> {
    ensure_finite(at)?;
    if !(towards.is_finite() && angle.is_finite()) {
        return Err(DatumError::NotFinite);
    }
    match *a {
        Analytic::Plane { .. } => Ok(at),
        Analytic::Cylinder {
            origin,
            axis,
            radius,
        } => {
            let d = around(*axis, origin, at, towards, angle, tol)?;
            Ok(origin + *axis * (at - origin).dot(*axis) + d * radius)
        }
        Analytic::Cone {
            apex,
            axis,
            half_angle,
        } => {
            let d = around(*axis, apex, at, towards, angle, tol)?;
            let h = (at - apex).dot(*axis);
            if h <= tol.linear.mm() {
                return Err(DatumError::BehindApex);
            }
            Ok(apex + *axis * h + d * (h * fmath::tan(half_angle)))
        }
        Analytic::Torus {
            centre,
            axis,
            major,
            minor,
        } => {
            let d = around(*axis, centre, at, towards, angle, tol)?;
            Ok(centre + d * (major + minor))
        }
        Analytic::Sphere { centre, radius } => {
            if angle != 0.0 {
                return Err(DatumError::NoAxis);
            }
            let mut t = *unit(towards)?;
            if t.dot(at - centre) < 0.0 {
                t = -t;
            }
            Ok(centre + t * radius)
        }
    }
}

/// The direction round `axis` through `anchor` that `towards` picks out, turned `angle`
/// about the axis and on `at`'s side.
///
/// # Errors
///
/// [`DatumError::ReferenceAlongAxis`] when `towards` is parallel to the axis, within the
/// tolerance over the extent of `at` and `anchor`.
fn around(
    axis: Vec3,
    anchor: Point3,
    at: Point3,
    towards: Vec3,
    angle: f64,
    tol: &Tolerances,
) -> Result<Vec3> {
    let t = *unit(towards)?;
    if tilt_within(t.cross(axis).length(), extent(&[at, anchor], tol), tol) {
        return Err(DatumError::ReferenceAlongAxis);
    }
    let d0 = *unit(t - axis * t.dot(axis))?;
    let d = d0 * fmath::cos(angle) + axis.cross(d0) * fmath::sin(angle);
    let w = at - anchor;
    let r = w - axis * w.dot(axis);
    Ok(if d.dot(r) < 0.0 { -d } else { d })
}

/// `v` made unit; a direction with no length is refused.
fn unit(v: Vec3) -> Result<UnitVec3> {
    scx_algo::geom::datum::unit_or_no_direction(v)
}

fn ensure_finite(p: Point3) -> Result<()> {
    if p.is_finite() {
        Ok(())
    } else {
        Err(DatumError::NotFinite)
    }
}

#[cfg(test)]
mod datum_tests;
