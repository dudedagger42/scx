// Written for solidcorex. Apache-2.0.
//! The general intersector's answer: branches, nodes and touches (research 73 §4.6, §4.7,
//! §4.8).

use std::sync::Arc;

use scx_curve::Curve2;
use scx_num::cert::{Cert, Claim, Method, Reads};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::NurbsCurve;

use crate::analytic::{Contact, Overlap};

/// Where two surfaces meet within their extents, traced by the general method: curves,
/// the points where their ends meet, and isolated points, each in a fixed order (module
/// docs). All four empty is a proof that the surfaces do not meet within the extents
/// (pairs are dropped only by proof), final as the closed forms' `Empty` is.
///
/// Non-exhaustive: later rows may add fields.
#[derive(Clone, Debug, PartialEq, Default)]
#[non_exhaustive]
pub struct Traced {
    /// The curves.
    pub branches: Vec<Branch>,
    /// The points where branch ends meet: crossings, and splits at poles and seams.
    /// [`End::Node`] indexes this list.
    pub nodes: Vec<Node>,
    /// The isolated points.
    pub touches: Vec<Touch>,
    /// Where the surfaces are one surface within the coincidence: the same pieces as the
    /// closed forms' [`Intersection::Coincident`](crate::analytic::Intersection::Coincident)
    /// (convex polygons in both surfaces' uv, vertex for vertex), or a region bounded by what
    /// the caller cut the patches from ([`SharedRegion`]). A region lies here and not in `branches` when the surfaces
    /// agree over it: a curve is only where they cross or touch alone. The method that proves
    /// it (a field with every coefficient zero within its bound, row `SM6a`) puts it here;
    /// none does before that.
    pub coincident: Vec<SharedRegion>,
}

/// A region where two surfaces are one, by what bounds it.
#[derive(Clone, Debug, PartialEq)]
pub enum SharedRegion {
    /// This polygon.
    Polygon(Overlap),
    /// The edges of the faces on the two patches: every place inside both faces beside these
    /// points, each given on the first surface and on the second (row PF694). The points are on
    /// the region's outline, one on each side of a patch that bounds it, and none is inside it.
    InBothFaces(Vec<[Point2; 2]>),
}

impl SharedRegion {
    /// The same region, the two surfaces the other way about.
    #[must_use]
    pub(super) fn turned(self) -> Self {
        match self {
            Self::Polygon(Overlap { on_a, on_b }) => Self::Polygon(Overlap {
                on_a: on_b,
                on_b: on_a,
            }),
            Self::InBothFaces(at) => {
                Self::InBothFaces(at.into_iter().map(|[a, b]| [b, a]).collect())
            }
        }
    }
}

impl Traced {
    /// Whether the surfaces do not meet within the extents (proved).
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.branches.is_empty()
            && self.nodes.is_empty()
            && self.touches.is_empty()
            && self.coincident.is_empty()
    }
}

/// One curve of a traced intersection: a 3D B-spline and a pcurve on each surface, all on
/// one parameter (73 §4.7b), with the certificate that bounds them (73 §4.8).
///
/// The parameter is the 3D curve's over its knots' domain. A pcurve that is a B-spline
/// shares the 3D curve's knot vector (the pin's invariant 4); one on an analytic surface may
/// instead be that surface's closed-form chart inverse of the 3D curve (73 §4.7b), exact at
/// the same parameter, and one fitted to a patch's side (row PF693) has its own knots over the
/// 3D curve's domain. The curve runs along `n_a x n_b`, as the closed forms' do; one along
/// which the surfaces touch runs either way.
#[derive(Clone, Debug, PartialEq)]
pub struct Branch {
    /// The curve in space.
    pub curve: Arc<NurbsCurve<3>>,
    /// Its uv on the first surface, then on the second.
    pub pcurves: [Curve2; 2],
    /// Where it starts and ends.
    pub ends: Ends,
    /// The proved bounds.
    pub certificate: Certificate,
}

/// Where a branch starts and ends.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Ends {
    /// A closed loop: its end is its start, and it meets no node.
    Closed,
    /// An arc from `start` to `end` (along the curve's parameter).
    Open {
        /// Where the parameter's low end lies.
        start: End,
        /// Where the parameter's high end lies.
        end: End,
    },
}

/// One end of an open branch.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum End {
    /// It leaves the extents there, across the boundary of the one named.
    Rim(Rim),
    /// It meets node `.0` of [`Traced::nodes`].
    Node(usize),
}

/// Which extent's boundary a branch leaves across.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Rim {
    /// The first surface's.
    A,
    /// The second surface's.
    B,
    /// Both at once (within the coincidence): a corner where the boundaries meet.
    Both,
}

/// A point where branch ends meet, with its uv on each surface.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Node {
    /// The point.
    pub point: Point3,
    /// Its uv on the first surface, then on the second.
    pub uv: [Point2; 2],
    /// Why the branches split there.
    pub kind: NodeKind,
}

/// Why branches meet at a node.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum NodeKind {
    /// Two branches cross: a collinear-normal point within the coincidence whose relative
    /// form `II_A - II_B` is indefinite (Steinmetz, Viviani, Villarceau; 73 §4.6). Four arcs
    /// leave it along the form's null directions. A vertex of any edge through it.
    Crossing,
    /// A branch passes through a pole or apex of one surface, where that surface's uv is
    /// not continuous: split there, two arcs.
    Pole,
    /// A branch crosses a periodic seam of one surface's uv: split there, two arcs.
    Seam,
    /// A branch runs into a curve the answer holds along a side of one patch (a stretch where
    /// that side lies along the other patch): the stretch is split there, three arcs.
    Stretch,
    /// Branches of a tangent curve meet: a contact of order above 2 from which more than two
    /// branches leave along which the surfaces touch (the pin's tangent curve pass marches
    /// each from it). A vertex of any edge through it. Sampled only (`Owed::TangentTrace`).
    Tangent,
}

impl NodeKind {
    /// Whether branches meet here as curves of their own: a vertex of any edge through it
    /// ([`Self::Crossing`], [`Self::Tangent`] and [`Self::Stretch`]). A [`Self::Pole`] or
    /// [`Self::Seam`] only splits one curve for a surface's uv.
    #[must_use]
    pub const fn meets(self) -> bool {
        matches!(self, Self::Crossing | Self::Tangent | Self::Stretch)
    }
}

/// An isolated point: the surfaces touch there (a definite relative form within the
/// coincidence, at the deepest point, as the closed forms' depth rule places it), or meet
/// in a loop no larger than the coincidence.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Touch {
    /// The point.
    pub point: Point3,
    /// Its uv on the first surface, then on the second.
    pub uv: [Point2; 2],
}

impl Branch {
    /// How the surfaces meet along it: what its certificate claims.
    #[must_use]
    pub const fn contact(&self) -> Contact {
        match self.certificate.curve {
            CurveBound::ToIntersection(_) => Contact::Transversal,
            CurveBound::ToSurfaces(_) => Contact::Tangent,
        }
    }
}

/// What is proved of a branch's 3D curve. The two claims are kept apart because the second
/// does not give the first: where the surfaces touch, the intersection itself may be empty,
/// or `sqrt(bound R)` away (a flat wall 0.99e-6 deep in a cylinder of radius 10 crosses it
/// 4.4e-3 from the contact, row `PF816`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum CurveBound {
    /// The surfaces cross: a unique true intersection point lies within this of the curve,
    /// on the plane across it, at every parameter.
    ToIntersection(Length),
    /// The surfaces touch: the curve lies within this of each surface.
    ToSurfaces(Length),
}

impl CurveBound {
    /// The curve lies within this of each surface: what both claims give.
    #[must_use]
    pub const fn to_surfaces(self) -> Length {
        match self {
            Self::ToIntersection(d) | Self::ToSurfaces(d) => d,
        }
    }

    /// What holds of a curve joined from one of each bound: the larger, and the claim of
    /// the intersection only where both make it.
    #[must_use]
    pub fn join(self, o: Self) -> Self {
        let d = self.to_surfaces().max(o.to_surfaces());
        match (self, o) {
            (Self::ToIntersection(_), Self::ToIntersection(_)) => Self::ToIntersection(d),
            (Self::ToSurfaces(_), _) | (_, Self::ToSurfaces(_)) => Self::ToSurfaces(d),
        }
    }

    /// The same claim with `f` of its bound.
    #[must_use]
    pub(super) fn map(self, f: impl Fn(Length) -> Length) -> Self {
        match self {
            Self::ToIntersection(d) => Self::ToIntersection(f(d)),
            Self::ToSurfaces(d) => Self::ToSurfaces(f(d)),
        }
    }

    /// The claim as a record holds it, reading `reads` (the curve and both surfaces): a
    /// crossing by [`Method::Krawczyk`], a contact by its field's coefficients.
    #[must_use]
    pub const fn cert(self, reads: Reads) -> Cert {
        let (claim, bound, method) = match self {
            Self::ToIntersection(d) => (Claim::CurveToIntersection, d, Method::Krawczyk),
            Self::ToSurfaces(d) => (Claim::CurveOnSurfaces, d, Method::Bernstein),
        };
        Cert {
            claim,
            bound,
            method,
            reads,
        }
    }
}

/// The proved bounds of a branch (73 §4.8), over every knot span: the residual of its
/// pcurves on their surfaces, enclosed, and what holds of the 3D curve. Rounding is included
/// in each.
///
/// The body layer stores them as `Basis::Certified` records with the inputs' keys
/// ([`CurveBound::cert`], [`OnSurface::cert`]); this crate knows no keys.
///
/// Non-exhaustive: row SM8 may keep per-span bounds as a field.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct Certificate {
    /// The 3D curve's bound.
    pub curve: CurveBound,
    /// Each pcurve's residual on its surface, against the 3D curve: the first surface's,
    /// then the second's.
    pub on_surface: [OnSurface; 2],
}

/// A pcurve's bound on its surface.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum OnSurface {
    /// The surface's closed-form chart inverse of the 3D curve: exact, no record (an exact
    /// kind carries none).
    Exact,
    /// `|S(p(t)) - c(t)|` is at most this, by an interval Bernstein or mean-value
    /// enclosure of the composition over each span.
    Within(Length),
}

impl OnSurface {
    /// The claim as a record holds it ([`Claim::PcurveOnSurface`] by [`Method::Interval`],
    /// reading `reads`), or `None` for an exact pcurve, which carries no record.
    #[must_use]
    pub const fn cert(self, reads: Reads) -> Option<Cert> {
        match self {
            Self::Exact => None,
            Self::Within(bound) => Some(Cert {
                claim: Claim::PcurveOnSurface,
                bound,
                method: Method::Interval,
                reads,
            }),
        }
    }
}
