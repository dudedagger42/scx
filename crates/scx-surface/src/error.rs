// Written for solidcorex. Apache-2.0.
//! Why a surface cannot be built or edited, a NURBS surface's inversion did not finish, or a
//! curve-surface intersection cannot answer.
//!
//! Errors follow research 62 §10: every cause has a kind ([`SurfaceError::kind`]), a stable
//! [`SurfaceError::name`] and a one-frame Display. A kind is validated once, when it is built;
//! its evaluation is a bounded closed form and cannot fail (63 X13). The one iterating call,
//! [`Surface::invert`](crate::Surface::invert) on a NURBS surface, ends with
//! [`SurfaceError::Exhausted`] or [`SurfaceError::Stopped`] when its budget runs out or the
//! caller stops it, and [`SurfaceError::Defect`] where the search itself goes wrong.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `Cone::new_unbounded`: `InvalidInput` (origin or radius not finite; semi-angle not finite) | [`SurfaceError::NotFinite`] |
//! | `Cone::new_unbounded`: `InvalidInput` (semi-angle 90 degrees modulo 180) | [`SurfaceError::Degenerate`] of [`Size::HalfAngle`]; an angle outside `(-pi/2, pi/2)` is refused, not reduced modulo `pi` |
//! | `Cone::new_unbounded` with semi-angle 0 builds a cylinder | [`SurfaceError::Degenerate`] of [`Size::HalfAngle`]: a cylinder is its own kind |
//! | `canonical_frame`: `InvalidInput` (axes with no frame) | none: a [`Frame`](scx_num::frame::Frame) is valid by construction |
//! | none: a zero or negative radius builds a surface | [`SurfaceError::Degenerate`] or [`SurfaceError::Negative`] |
//! | none: a torus with minor radius at least its major builds | [`SurfaceError::SelfIntersecting`] (Unsupported) |
//! | none: `intersect_curve_surface` fixes its tolerance at `0.001`, and the crate's `intersect_curve_face_within` checks none | none: `intersect_curve` takes a [`Resolution`](scx_num::units::Resolution), which cannot be zero, negative or non-finite (FU2, 63 §4.14) |

use core::fmt;

use scx_num::budget::{Exhausted, Stopped};
use scx_num::error::ErrorKind;
use scx_nurbs::arc_length::ArcLengthError;
use scx_nurbs_surface::{AcrossError, CollapseCause, NurbsSurfaceError, ParamAxis};

use crate::procedural::ProceduralError;

/// A size of an analytic kind.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Size {
    /// The radius of a cylinder or sphere, or a cone's radius at `v = 0`.
    Radius,
    /// A cone's half-angle.
    HalfAngle,
    /// A torus's major radius (centre to tube centre).
    Major,
    /// A torus's minor radius (the tube's).
    Minor,
}

/// Why an analytic surface cannot be built.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum SurfaceError {
    /// The size is infinite or NaN.
    NotFinite {
        /// Which size.
        size: Size,
        /// The value given.
        value: f64,
    },
    /// The size makes no surface of the kind: a zero radius (a line, a point or a circle),
    /// a zero half-angle (a cylinder) or one of `pi/2` or more in magnitude (a plane).
    Degenerate {
        /// Which size.
        size: Size,
        /// The value given.
        value: f64,
    },
    /// The size is below zero.
    Negative {
        /// Which size.
        size: Size,
        /// The value given.
        value: f64,
    },
    /// A torus whose minor radius is not below its major one (a horn or spindle torus)
    /// passes through its own axis. Not a step-2 kind.
    SelfIntersecting {
        /// The major radius.
        major: f64,
        /// The minor radius.
        minor: f64,
    },
    /// A side point that tells neither part of a spindle torus
    /// ([`SpindlePart::at`](crate::SpindlePart::at)): as near the one tube circle as the
    /// other (an apex, or any point when the two parts are one sphere), or not finite.
    SideAmbiguous {
        /// Its distance from the torus meridian's own tube circle.
        own: f64,
        /// Its distance from the tube circle across the axis.
        other: f64,
    },
    /// An extent that is a single value along `axis` (`restrict`, `to_nurbs`): no surface
    /// has an empty domain.
    EmptyExtent {
        /// The direction.
        axis: ParamAxis,
        /// The value.
        at: f64,
    },
    /// An extent that leaves the surface's domain along `axis` (`restrict`, `to_nurbs`):
    /// past a pole of the sphere, past the cone's apex, or outside a NURBS surface's domain;
    /// for `to_nurbs` also more than one period of a periodic direction.
    OutsideDomain {
        /// The direction.
        axis: ParamAxis,
        /// The extent's low end.
        min: f64,
        /// The extent's high end.
        max: f64,
    },
    /// A certificate's node whose rail parameter `at` lies outside the rail's domain
    /// ([`crate::certificate::span_bound`]).
    OffRail {
        /// The node's rail parameter.
        at: f64,
    },
    /// The transform's matrix has a coefficient that is infinite or NaN, or the image of
    /// the frame's origin overflows.
    MapNotFinite,
    /// The transform flattens the surface: its linear part is singular on the frame's axes.
    MapFlattens,
    /// A cylinder, cone, sphere or torus under a map that is not a similarity: the image is
    /// not a surface of the kind, and its exact image as a NURBS surface needs an extent the
    /// kind does not carry (`to_nurbs`; research 63 §4.9). Refused, not snapped to the
    /// nearest similarity.
    NotSimilar,
    /// An extension (`extend`) along `axis` of a procedural kind whose definition has no
    /// exact continuation there yet: a sweep's turn, a surface carried through a volume map.
    /// Named, never a fit.
    NotExtendable {
        /// The direction.
        axis: ParamAxis,
        /// The kind.
        kind: &'static str,
    },
    /// A seam move (`Surface::seam_moved`) of a kind whose seam is not moved here: an
    /// analytic kind (turned about its axis by its own rules) or a procedural kind other
    /// than an extrusion.
    SeamNotMovable {
        /// The kind.
        kind: &'static str,
    },
    /// Building, splitting or editing a NURBS surface failed (`to_nurbs`, `restrict`): a
    /// context frame over the `scx-nurbs-surface` error, whose kind it has. From finite
    /// sizes and extents `to_nurbs` reaches it only on overflow (sizes near the largest
    /// double).
    Nurbs(NurbsSurfaceError),
    /// A pole test ([`Surface::collapse`](crate::Surface::collapse)) refused its `uv` or
    /// `reach`: the cause, as a NURBS surface's pole test names it.
    Collapse(CollapseCause),
    /// Building a procedural surface failed (its `to_nurbs` past the net or its `transformed`
    /// image): a context frame over the [`ProceduralError`], whose kind it has.
    Procedural(ProceduralError),
    /// A curve-surface intersection with a procedural surface's definition: not built yet
    /// (every curve against an analytic or a NURBS surface is; a NURBS curve against a NURBS
    /// surface since research 80 `BO23g`). Named, never an empty answer.
    NurbsIntersection,
    /// A curve-surface intersection that the certified search could not decide near the
    /// curve's parameter `t`: on a NURBS surface, a box down to the resolution that nothing
    /// proved (a ray through a pole, a contact flatter than the resolution resolves); for a
    /// NURBS curve, a root or a flat span not certified at the resolution. The caller reads
    /// it as unclean, never as an empty answer.
    Undecided {
        /// The curve parameter near the undecided place.
        t: f64,
    },
    /// The work budget of an iterating call (a NURBS surface's inversion, a curve-surface
    /// intersection) ran out.
    Exhausted(Exhausted),
    /// The caller stopped an iterating call.
    Stopped,
    /// The length across a side, measured for an extension by a distance
    /// ([`extend_by_distance`](crate::extend_by_distance)), could not be enclosed to its stop
    /// (the pin's `ExtendRefusal::NotExact`): the arc length's cause.
    Across(ArcLengthError),
    /// The length across a side, measured for an extension by a distance past a mirror or a
    /// ruled span ([`NurbsSurface::length_across_side`](scx_nurbs_surface::NurbsSurface::length_across_side)),
    /// has no enclosure: its cause.
    AcrossSide(AcrossError),
    /// An extension by a distance did not reach it: the length across stayed short of
    /// `distance` after the pin's 60 doublings of the extension (its `NotConverged`), or
    /// the iso curve across has no length past the side.
    NotReached {
        /// The distance asked.
        distance: f64,
    },
    /// A mirror or ruled extension by a distance asked past a side of the face box that is
    /// not the end of the NURBS net (the pin's "the side is not the end of the surface's
    /// B-spline form").
    SideNotAtFormEnd {
        /// The side's parameter in the face box.
        at: f64,
        /// The net's end there.
        end: f64,
    },
    /// An extension by a distance the side's least step is already proved past: no extension
    /// the side's knot can carry is that short (the pin answers none, the side left as it is).
    BelowLeastStep {
        /// The distance asked.
        distance: f64,
    },
    /// A weight of the extension would not be positive within the distance asked (the pin's
    /// `ExtendRefusal::WeightVanishes`): `workable`, where found, is a distance whose
    /// extension has every weight positive and is met.
    WeightVanishes {
        /// A distance that works.
        workable: Option<f64>,
    },
    /// The length across the side at the distance could not be measured to the stop, or no
    /// extension of the form reaches it (the pin's `ExtendRefusal::NotExact`): `workable`,
    /// where found, is the longest distance found that is met.
    NotExact {
        /// A distance that works.
        workable: Option<f64>,
    },
    /// A NURBS surface's inversion went wrong inside: a bug, not the input's fault.
    Defect {
        /// What went wrong.
        reason: &'static str,
    },
}

impl SurfaceError {
    /// The error's kind: [`ErrorKind::Refused`] for sizes that make no surface and for an
    /// edit's extent or map, [`ErrorKind::Unsupported`] for a self-intersecting torus and a
    /// kind's image under a map that is not a similarity and a NURBS curve-surface
    /// intersection, the NURBS error's own kind for
    /// [`SurfaceError::Nurbs`], and the inversion's [`ErrorKind::Exhausted`],
    /// [`ErrorKind::Cancelled`] and [`ErrorKind::Defect`].
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::NotFinite { .. } | Self::Degenerate { .. } | Self::Negative { .. } => {
                ErrorKind::Refused
            }
            Self::SelfIntersecting { .. }
            | Self::NotSimilar
            | Self::NotExtendable { .. }
            | Self::SeamNotMovable { .. }
            | Self::NurbsIntersection
            | Self::Undecided { .. } => ErrorKind::Unsupported,
            Self::EmptyExtent { .. }
            | Self::SideAmbiguous { .. }
            | Self::OutsideDomain { .. }
            | Self::OffRail { .. }
            | Self::MapNotFinite
            | Self::MapFlattens
            | Self::NotReached { .. }
            | Self::SideNotAtFormEnd { .. }
            | Self::BelowLeastStep { .. }
            | Self::WeightVanishes { .. }
            | Self::NotExact { .. } => ErrorKind::Refused,
            Self::Nurbs(e) => e.kind(),
            Self::Collapse(c) => c.kind(),
            Self::Procedural(e) => e.kind(),
            Self::Across(e) => e.kind(),
            Self::AcrossSide(e) => e.kind(),
            Self::Exhausted(_) => ErrorKind::Exhausted,
            Self::Stopped => ErrorKind::Cancelled,
            Self::Defect { .. } => ErrorKind::Defect,
        }
    }

    /// The cause's stable name (62 D6).
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotFinite { .. } => "size_not_finite",
            Self::Degenerate { .. } => "size_degenerate",
            Self::Negative { .. } => "size_negative",
            Self::SelfIntersecting { .. } => "torus_self_intersecting",
            Self::SideAmbiguous { .. } => "spindle_side_ambiguous",
            Self::EmptyExtent { .. } => "extent_empty",
            Self::OutsideDomain { .. } => "extent_outside_domain",
            Self::OffRail { .. } => "node_off_rail",
            Self::MapNotFinite => "map_not_finite",
            Self::MapFlattens => "map_flattens",
            Self::NotSimilar => "map_not_similar",
            Self::NotExtendable { .. } => "extension_unbuilt",
            Self::SeamNotMovable { .. } => "seam_move_unbuilt",
            Self::SideNotAtFormEnd { .. } => "extension_side_not_net_end",
            Self::BelowLeastStep { .. } => "extension_below_least_step",
            Self::WeightVanishes { .. } => "extension_weight_vanishes",
            Self::NotExact { .. } => "extension_not_exact",
            Self::Nurbs(_) => "nurbs_failed",
            Self::Collapse(_) => "pole_test_refused",
            Self::Procedural(_) => "procedural_failed",
            Self::NurbsIntersection => "nurbs_intersection_unbuilt",
            Self::Undecided { .. } => "intersection_undecided",
            Self::Across(e) => e.name(),
            Self::AcrossSide(e) => e.name(),
            Self::NotReached { .. } => "extension_not_reached",
            Self::Exhausted(e) => e.name(),
            Self::Stopped => Stopped.name(),
            Self::Defect { .. } => "inversion_defect",
        }
    }
}

impl fmt::Display for Size {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Radius => "radius",
            Self::HalfAngle => "half-angle",
            Self::Major => "major radius",
            Self::Minor => "minor radius",
        })
    }
}

impl fmt::Display for SurfaceError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::NotFinite { size, value } => write!(f, "the {size} {value} is not finite"),
            Self::Degenerate { size, value } => {
                write!(f, "the {size} {value} makes no surface of this kind")
            }
            Self::Negative { size, value } => write!(f, "the {size} {value} is negative"),
            Self::SelfIntersecting { major, minor } => write!(
                f,
                "a torus with minor radius {minor} not below its major radius {major} \
                 intersects itself"
            ),
            Self::SideAmbiguous { own, other } => write!(
                f,
                "the side point is {own} from one tube circle and {other} from the other, \
                 so it picks neither part of the spindle torus"
            ),
            Self::EmptyExtent { axis, at } => {
                write!(f, "the extent is the single value {at} along {axis}")
            }
            Self::OutsideDomain { axis, min, max } => write!(
                f,
                "the extent [{min}, {max}] along {axis} leaves the surface's domain"
            ),
            Self::OffRail { at } => write!(f, "the node at {at} lies off the rail's domain"),
            Self::MapNotFinite => f.write_str("the transform or its image is not finite"),
            Self::MapFlattens => f.write_str("the transform flattens the surface"),
            Self::NotSimilar => f.write_str(
                "the transform is not a similarity, so the image is not a surface of the kind",
            ),
            Self::NotExtendable { axis, kind } => {
                write!(f, "extending a {kind} along {axis} is not built yet")
            }
            Self::SeamNotMovable { kind } => write!(f, "moving a {kind}'s seam is not built"),
            Self::Nurbs(_) => f.write_str("the NURBS surface could not be built or edited"),
            Self::Collapse(c) => write!(f, "the pole test refused: {c}"),
            Self::Procedural(_) => f.write_str("the procedural surface could not be built"),
            Self::NurbsIntersection => {
                f.write_str("intersecting a curve with a procedural surface is not built yet")
            }
            Self::Undecided { t } => write!(
                f,
                "the curve-surface intersection could not be decided near t = {t}"
            ),
            Self::Across(e) => write!(f, "the length across the side is not enclosed: {e}"),
            Self::AcrossSide(e) => write!(f, "the length across the side is not enclosed: {e}"),
            Self::NotReached { distance } => {
                write!(f, "the extension does not reach {distance} across the side")
            }
            Self::SideNotAtFormEnd { at, end } => write!(
                f,
                "the side at {at} is not the end {end} of the NURBS net, as a mirror needs"
            ),
            Self::BelowLeastStep { distance } => write!(
                f,
                "{distance} is shorter than the least extension the side's knot can carry"
            ),
            Self::WeightVanishes { workable } => {
                f.write_str("a weight of the extension would not be positive")?;
                named(f, workable)
            }
            Self::NotExact { workable } => {
                f.write_str("the length across the side is not met to its stop")?;
                named(f, workable)
            }
            Self::Exhausted(e) => write!(f, "{e}"),
            Self::Stopped => write!(f, "{Stopped}"),
            Self::Defect { reason } => write!(f, "the inversion failed inside: {reason}"),
        }
    }
}

/// ", {x} works" for a distance that works.
fn named(f: &mut fmt::Formatter<'_>, workable: Option<f64>) -> fmt::Result {
    match workable {
        Some(x) => write!(f, "; {x} works"),
        None => Ok(()),
    }
}

impl std::error::Error for SurfaceError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Nurbs(e) => Some(e),
            Self::Procedural(e) => Some(e),
            Self::Across(e) => Some(e),
            Self::AcrossSide(e) => Some(e),
            _ => None,
        }
    }
}

impl From<NurbsSurfaceError> for SurfaceError {
    fn from(e: NurbsSurfaceError) -> Self {
        Self::Nurbs(e)
    }
}

/// A finite, positive size.
pub(crate) fn positive(size: Size, value: f64) -> Result<f64, SurfaceError> {
    let value = at_least_zero(size, value)?;
    if value == 0.0 {
        return Err(SurfaceError::Degenerate { size, value });
    }
    Ok(value)
}

/// A finite size of zero or more.
pub(crate) fn at_least_zero(size: Size, value: f64) -> Result<f64, SurfaceError> {
    if !value.is_finite() {
        return Err(SurfaceError::NotFinite { size, value });
    }
    if value < 0.0 {
        return Err(SurfaceError::Negative { size, value });
    }
    Ok(value)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn kinds_and_names() {
        let e = positive(Size::Radius, 0.0);
        assert_eq!(e.map_err(|e| e.name()), Err("size_degenerate"));
        let e = positive(Size::Radius, -1.0);
        assert_eq!(e.map_err(|e| e.kind()), Err(ErrorKind::Refused));
        let e = positive(Size::Minor, f64::NAN).map_err(|e| e.name());
        assert_eq!(e, Err("size_not_finite"));
        let t = SurfaceError::SelfIntersecting {
            major: 1.0,
            minor: 2.0,
        };
        assert_eq!(t.kind(), ErrorKind::Unsupported);
        assert!(t.to_string().contains("intersects itself"));
        let n = SurfaceError::NurbsIntersection;
        assert_eq!(
            (n.kind(), n.name()),
            (ErrorKind::Unsupported, "nurbs_intersection_unbuilt")
        );
        let e = SurfaceError::NotExtendable {
            axis: ParamAxis::U,
            kind: "sweep",
        };
        assert_eq!(
            (e.kind(), e.name()),
            (ErrorKind::Unsupported, "extension_unbuilt")
        );
        assert!(e.to_string().contains("sweep"));
        let x = SurfaceError::Exhausted(Exhausted { limit: 3 });
        assert_eq!(
            (x.kind(), x.name()),
            (ErrorKind::Exhausted, "budget_exhausted")
        );
        assert_eq!(x.to_string(), "the work budget of 3 units ran out");
        let s = SurfaceError::Stopped;
        assert_eq!((s.kind(), s.name()), (ErrorKind::Cancelled, "stopped"));
        let d = SurfaceError::Defect { reason: "r" };
        assert_eq!(
            (d.kind(), d.name()),
            (ErrorKind::Defect, "inversion_defect")
        );
        assert!(d.to_string().ends_with(": r"));
        for (e, name) in [
            (
                SurfaceError::SideNotAtFormEnd { at: 0.5, end: 1.0 },
                "extension_side_not_net_end",
            ),
            (
                SurfaceError::BelowLeastStep { distance: 1e-12 },
                "extension_below_least_step",
            ),
            (
                SurfaceError::WeightVanishes {
                    workable: Some(2.0),
                },
                "extension_weight_vanishes",
            ),
            (
                SurfaceError::NotExact { workable: None },
                "extension_not_exact",
            ),
        ] {
            assert_eq!((e.kind(), e.name()), (ErrorKind::Refused, name));
        }
        let w = SurfaceError::WeightVanishes {
            workable: Some(2.0),
        };
        assert!(w.to_string().ends_with("; 2 works"), "{w}");
    }
}
