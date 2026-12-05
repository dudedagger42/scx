// Written for solidcorex. Apache-2.0.
//! The closed-form intersections (research 63 §5): the answer types, the pair dispatch and
//! the plane sections (63 SS5).
//!
//! # The answer
//!
//! [`Intersection`] is where two surfaces meet within their extents: [`Intersection::Empty`],
//! [`Intersection::Coincident`] (one surface, over the pieces of the patches' overlap, each a
//! polygon in both surfaces' uv),
//! [`Intersection::Pieces`], the curves and isolated points, or [`Intersection::Mixed`],
//! coincident pieces with curves and points elsewhere (an extrusion partly in a plane). Each [`IntersectionCurve`] is one
//! connected piece: an exact [`Curve`] kind (a line, a circle, an ellipse, a parabola, a
//! hyperbola's branch, or a rational quartic NURBS for a nodal pair's lobe) and the span of its parameter inside both extents. A curve runs along `n_a x n_b`, the first surface's
//! normal across the second's (each with its sense); where the surfaces are tangent along
//! it that product vanishes, and the direction is the construction's (fixed for a given
//! input).
//!
//! # The pairs
//!
//! [`intersect`] puts the pair in order (a plane second when there is one) and answers:
//!
//! - a plane against a plane, cylinder, cone, sphere or torus: [`section_by_plane`];
//! - two spheres, or two of cylinder, cone, sphere and torus on one axis: circles about the
//!   axis (the coaxial sections below);
//! - two cylinders with parallel axes, a cone and a cone or cylinder with parallel axes
//!   touching or apart, two cones with parallel axes whose walls slope alike, and two
//!   cylinders or cones sharing an inscribed
//!   sphere (Miller-Goldman, two cylinders of one radius whose axes meet among them): the
//!   off-axis pairs below (research 73 §4.2);
//! - a sphere and a cylinder or ring torus off its axis, where they touch or stand apart:
//!   the touch point or nothing (the off-axis pairs below, BO22);
//! - a sphere and a cylinder through its centre with the sphere's radius more than the
//!   cylinder's and tangent to it (Viviani's curve), and two cylinders of unequal radii at
//!   right angles, internally tangent (the tangent tee): the nodal pairs, two exact rational
//!   quartic lobes through the node by projection from it (research 74 §82);
//! - a ring torus and a plane touching its inner equator: the third nodal pair, from
//!   [`section_by_plane`];
//! - a screw sweep's wall and a cylinder on its axis: the helices where the profile meets
//!   the radius (`screw.rs`, row `PF19-a4`);
//! - every other pair: [`Closed::General`] for now (63 SS2).
//!
//! # The plane sections
//!
//! | surface | solved | `General` |
//! |---|---|---|
//! | plane | a line, coincident or empty | never |
//! | cylinder | an ellipse, a circle, two lines or one tangent line, or empty | an ellipse too long for its precision |
//! | cone | an ellipse, a circle, a parabola (the plane parallel to a generator), the branch of a hyperbola on the nappe (steeper), two generators or one tangent generator, the apex, or empty | a conic too long for its precision and not within the tolerance of a parabola |
//! | sphere | a circle or a touch point, or empty | never |
//! | torus | one or two circles across the axis, a touch point on the tube's outside, two meridian circles along it, two Villarceau circles (the plane through the centre tangent to the tube twice, the two branch points), the figure of eight of a plane touching the inner equator, or near enough to it that the curve stands within the tolerance (the nodal pairs, the one branch point), or empty | every other plane (a spiric section), and a Villarceau plane on part of the tube |
//! | procedural extrusion | coincident when certified in the plane over its whole extent (the pin's `plane_patch` certificate, `extruded.rs`, row `PT64c`), or empty | every extrusion not certified in the plane, and one only partly in it |
//!
//! A section within the tolerance of a simpler one is that one: a cylinder or cone cut
//! nearly square to its axis is a circle when every point of the true ellipse lies within
//! the tolerance of it along the surface, a plane nearly along a cylinder's axis gives its
//! lines when they lie within the tolerance of the true ellipse over the extent's height,
//! a cone's near-parabolic ellipse or hyperbola is a parabola when it lies within the
//! tolerance of it over the extent's height.
//!
//! One rule decides tangency, here and in the coaxial sections: two crossings whose surfaces
//! part by no more than the tolerance between them (a cap, a lens or a strip no deeper than
//! it) are one tangent piece at the deepest point; a miss within the tolerance is the same
//! touch. A sphere's cap, a cylinder's strip between two lines, a torus's tube top, a
//! cone's thin sector between two generators and two meridians' lens are each measured by
//! that depth, not by the width between the crossings.
//!
//! Each curve is clipped to both extents: every side of an extent is a linear function of
//! the point (a plane's side, a revolution's half-plane at an angle, a height, a latitude's
//! height, a tube angle's half-line on a meridian), so its crossings are the roots of
//! `a cos t + b sin t + c` on a conic, of a quadratic on a parabola, of a quadratic in `e^t`
//! on a hyperbola and of a linear function on a line. The spans between crossings are kept
//! where their middles lie in both extents within the tolerance, and neighbours merge
//! (across the turn's start on a conic). A piece no longer than the tolerance is a point.
//!
//! # The coaxial sections
//!
//! Two surfaces of revolution on one axis meet where their meridians (the half-plane
//! sections, as functions of the distance from the axis and the height along it) meet: each
//! meeting point is a circle about the axis, or a touch point on it. Two spheres share the
//! line of their centres; a sphere shares any axis through its centre.
//!
//! | meridians | solved | `General` |
//! |---|---|---|
//! | two lines (cylinder, cone) | one circle, the surfaces coincident over their shared heights, or empty | a gap between the tolerance and the tolerance widened by the axes' offset |
//! | a line and a circle (sphere, torus) | one or two circles, a tangent circle, or empty | as above |
//! | two circles (spheres, tori) | one or two circles, a tangent circle, the surfaces coincident, or empty | as above |
//!
//! A crossing past an apex (a negative distance from the axis) is on the cone's other
//! nappe, outside any extent: the pair is empty when the apex is farther than the widened
//! tolerance from the other meridian, and `General` otherwise.
//!
//! The axes are one when the second's tilt and offset, carried over its reach, are within
//! the tolerance; past it the pair is [`Closed::General`], however far apart. Everything
//! else (the heights' overlap, a meridian's slack) widens the tolerance by that offset, so
//! an `Empty` is only answered where every point is apart by more. The circles are clipped
//! to both extents like the plane sections'.
//!
//! # The off-axis pairs
//!
//! | pair | solved | `General` |
//! |---|---|---|
//! | two cylinders, axes parallel | two lines, one tangent line, or empty | a tilt moving a point more than the tolerance, or a gap between the tolerance and its slack |
//! | a cone and a cone or cylinder, axes parallel | the touch points at the ends of the shared heights, the tangent generator between them, or empty | the overlap across a cut past the tolerance or greatest between the ends, a negative radius, shared heights no longer than the tolerance, a gap between the tolerance and its slack |
//! | two cones, axes parallel, walls sloping alike (either way) | one conic, `a`'s section by the plane their equations differ by, clipped | a tilt or a change of slope moving a point past the tolerance, the axes one, a section grazing `a` |
//! | two cylinders or cones about one inscribed sphere | `a`'s sections by the two planes `L_a = +- L_b` (conics), cut at the branch points where the circles of contact cross, each a `Tangent` point | the axes' distance plus the spheres' radii apart past the tolerance; a section holding a tangent piece or a touch; the circles of contact touching |
//!
//! | a sphere and a cylinder or ring torus | the touch point where the centre stands the radii's sum from the spine (or, the sphere inside, their difference), or empty past it | every crossing (a quartic) |
//!
//! A curve that runs through a branch point is cut there: the surfaces are tangent at it,
//! and `n_a x n_b` turns over across it, so each piece runs along its own.
//!
//! Coincident patches give their overlap's pieces, rectangles of both surfaces' uv split at
//! either one's seam. Two spheres one within the tolerance whose axes differ by more are
//! [`Closed::General`]: the overlap of their latitude and longitude patches is no rectangle
//! of either's uv.

mod clip;
mod coaxial;
mod extruded;
mod nodal;
mod overlap;
mod quadric;
mod screw;
mod section;
mod swept;
mod touch;

pub use nodal::tangent_tee;
use section::Order;

use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::units::{Accuracy, Length, Resolution, coincident};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::{Closed, Plane, Surface};

/// How the surfaces meet along a piece.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Contact {
    /// They cross.
    Transversal,
    /// They touch: a tangent line or circle, a sphere's touch point, a cone's apex.
    Tangent,
}

/// One connected piece of an intersection: a curve over a span of its parameter.
#[derive(Clone, Debug, PartialEq)]
pub struct IntersectionCurve {
    /// The curve, an exact kind (it holds no interval; the span is here).
    pub curve: Curve,
    /// The span of the curve's parameter inside both extents (a conic's may pass `2 pi`).
    pub span: Extent1d,
    /// How the surfaces meet along it.
    pub contact: Contact,
    /// How far the true section may stand from the curve, where a closed form answers a near
    /// pair with the exact one's curve and proves it: a plane nearly touching a ring torus's
    /// inner equator. Zero everywhere else. An edge made of the curve records it.
    pub near: Length,
}

/// An isolated point of an intersection.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct IntersectionPoint {
    /// The point.
    pub point: Point3,
    /// How the surfaces meet there: `Tangent` for a touch or a branch point (where curves
    /// cross, the surfaces tangent), `Transversal` for a crossing curve whose piece inside
    /// the extents is no longer than the tolerance.
    pub contact: Contact,
}

/// One piece of two coincident patches' overlap: the same region on both, a convex polygon
/// in each surface's uv (research 63 D13), vertex for vertex (`on_a[i]` and `on_b[i]` are
/// one point within the tolerance; the second's turn may run the other way). A plane's
/// piece has up to eight vertices; a surface of revolution's is a rectangle of its uv. A
/// piece of no width is where the patches only touch, within the tolerance.
#[derive(Clone, Debug, PartialEq)]
pub struct Overlap {
    /// The polygon in the first surface's uv, inside its extent.
    pub on_a: Vec<Point2>,
    /// The same polygon in the second surface's uv, inside its extent.
    pub on_b: Vec<Point2>,
}

/// Where two surfaces meet within their extents.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum Intersection {
    /// Along these curves and at these points (at least one of them).
    Pieces {
        /// The curves, in the order of construction.
        curves: Vec<IntersectionCurve>,
        /// The isolated points.
        points: Vec<IntersectionPoint>,
    },
    /// The surfaces are one surface, within the tolerance, over these pieces of their
    /// extents' overlap (at least one; module docs): two planes, two concentric spheres of
    /// one radius, or two surfaces of revolution on one axis with one meridian.
    Coincident(Vec<Overlap>),
    /// The surfaces are one surface over these pieces, and meet along these curves and at
    /// these points elsewhere (at least one piece, and one curve or point): a surface of
    /// extrusion with a stretch of its generator in a plane along the sweep, crossing it
    /// elsewhere (row `PT64c`).
    Mixed {
        /// The pieces of the extents' overlap where the surfaces are one, as
        /// [`Intersection::Coincident`]'s.
        overlaps: Vec<Overlap>,
        /// The curves, as [`Intersection::Pieces`]'.
        curves: Vec<IntersectionCurve>,
        /// The isolated points.
        points: Vec<IntersectionPoint>,
    },
    /// Nowhere within the extents. Final: no other algorithm is asked.
    Empty,
}

impl Intersection {
    /// The pieces, or [`Intersection::Empty`] when there are none.
    fn pieces(curves: Vec<IntersectionCurve>, points: Vec<IntersectionPoint>) -> Self {
        if curves.is_empty() && points.is_empty() {
            Self::Empty
        } else {
            Self::Pieces { curves, points }
        }
    }

    /// The same intersection seen from the other surface: the extents swapped. The curves
    /// are built for the order asked, so nothing else changes here.
    fn swapped(self) -> Self {
        let flip = |pieces: Vec<Overlap>| -> Vec<Overlap> {
            pieces
                .into_iter()
                .map(|o| Overlap {
                    on_a: o.on_b,
                    on_b: o.on_a,
                })
                .collect()
        };
        match self {
            Self::Coincident(pieces) => Self::Coincident(flip(pieces)),
            Self::Mixed {
                overlaps,
                curves,
                points,
            } => Self::Mixed {
                overlaps: flip(overlaps),
                curves,
                points,
            },
            other => other,
        }
    }
}

/// Where `a` over `ae` meets `b` over `be`, in closed form (module docs), the extents in
/// each surface's uv (research 63 D13). The tolerance is
/// [`coincident`]`(res, acc[0], acc[1])`: the distance within which two places on the
/// surfaces are one.
///
/// [`Closed::General`] when the pair has no closed form here: the general intersector
/// answers it.
#[must_use]
pub fn intersect(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    acc: [Accuracy; 2],
    res: Resolution,
) -> Closed<Intersection> {
    let [acc_a, acc_b] = acc;
    let tol = coincident(res, acc_a, acc_b);
    match (a, b) {
        (_, Surface::Plane(p)) => section::section(a, ae, p, be, tol, res, Order::PlaneSecond),
        (Surface::Plane(p), _) => {
            section::section(b, be, p, ae, tol, res, Order::PlaneFirst).map(Intersection::swapped)
        }
        (Surface::Nurbs(n), Surface::Cylinder(c)) => {
            swept::cylinder(n, ae, (b, c), be, tol.mm(), res.zone().mm(), true)
                .map_or_else(|| coaxial::coaxial(a, ae, b, be, tol), Closed::Solved)
        }
        (Surface::Cylinder(c), Surface::Nurbs(n)) => {
            swept::cylinder(n, be, (a, c), ae, tol.mm(), res.zone().mm(), false)
                .map_or_else(|| coaxial::coaxial(a, ae, b, be, tol), Closed::Solved)
        }
        (Surface::Procedural(w), Surface::Cylinder(c)) => {
            match screw::screw_cylinder(w, ae, (b, c), be, tol.mm(), true) {
                Some(x) => Closed::Solved(x),
                None => coaxial::coaxial(a, ae, b, be, tol),
            }
        }
        (Surface::Cylinder(c), Surface::Procedural(w)) => {
            match screw::screw_cylinder(w, be, (a, c), ae, tol.mm(), false) {
                Some(x) => Closed::Solved(x),
                None => coaxial::coaxial(a, ae, b, be, tol),
            }
        }
        _ => coaxial::coaxial(a, ae, b, be, tol),
    }
}

/// The section of `s` over `se` by `plane` over `pe` (module docs), within `tol`'s zone:
/// the curves run along `n_s x n_plane`. [`Closed::General`] for a NURBS surface (but a
/// ruled net of two rows one vector apart, cut across as its extrusion, PF543) and the
/// cases in the module docs' table.
///
/// `tol` is a [`Resolution`], finite and above zero by construction, as [`intersect`]'s
/// is: a zero, negative or non-finite tolerance is refused where it is made
/// (`Resolution::new` is `None`), not here (FU1, 63 §4.14).
#[must_use]
pub fn section_by_plane(
    s: &Surface,
    se: &Extent2d,
    plane: &Plane,
    pe: &Extent2d,
    tol: Resolution,
) -> Closed<Intersection> {
    section::section(s, se, plane, pe, tol.zone(), tol, Order::PlaneSecond)
}

#[cfg(test)]
mod tests;
