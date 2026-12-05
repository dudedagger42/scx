// Written for solidcorex. Apache-2.0.
//! The crossing of two planar faces inside a coincident pair: no event (the pin's
//! `coincident_strip::crossing_inside_coincident_pair`, #15718, tangency-labs/solidcore#1794).
//!
//! Two planes crossing at a small angle meet in a line fixed only to the reach over the
//! sine. The signed distance to a plane is affine in the point: zero on the crossing, growing
//! linearly to either side. Take each side of the crossing. When on both sides one of the two
//! faces lies, over the whole of its part there, within the reach of the other's plane, every
//! point where both faces exist beside the crossing is within the reach of the other face: the
//! two pieces are one coincident pair and the crossing is where they cross within it, not a
//! feature. The pair then makes no section. Where both faces go on past the reach on one side,
//! the crossing is an exit and stays.
//!
//! The decision is over the whole face, not a sample. A face whose edges are all lines is a
//! polygon of its plane (holes too): an affine function's largest value over it is at its
//! corners. On a face, the side of the crossing a point lies on is the sign of its distance
//! above the other face's plane (the normals turned alike; on the second face the sign is
//! turned, as it rises above the first exactly where the first lies below it). So each corner,
//! its signed distance on the side with its rounding below the reach, proves the face's whole
//! part on that side. The rule is for a crossing through both faces: each has a corner
//! strictly above the other's plane and one strictly below, past the distance's rounding (two
//! faces meeting only along their boundaries have no pieces beside the line to pair). A face
//! with an edge that is not a line, or a corner or edge with a recorded accuracy, never
//! qualifies: the pin bounds B-spline edges by their hulls and widens each point by its
//! edge's tolerance (`boundary_hulls`, `boundary_slack`), not yet here.
//!
//! | scx | pin |
//! |-----|-----|
//! | [`inside_coincident_pair`] | `crossing_inside_coincident_pair` |
//! | `Plane::signed_distance` | `PlanePos::signed_distance` |
//! | `Polygon::of` | `plane_pos`, `boundary_hulls` (lines only) |
//! | `Polygon::crosses` | `crosses_plane`, `beside` |
//! | `Polygon::within` | `hull_within_band_on_side` |

use scx_brep::{EdgeShape, Face};
use scx_curve::Curve;
use scx_num::certified::gamma;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

/// A plane as the rule reads it: a point and the unit normal.
#[derive(Clone, Copy)]
struct Plane {
    origin: Point3,
    normal: Vec3,
}

impl Plane {
    /// The signed distance of `x` from the plane, and a bound on its rounding: the
    /// difference, the dot product and the normal's own normalisation, each a few rounded
    /// operations on coordinates no larger than `|x| + |origin|` (the pin's bound).
    fn signed_distance(self, x: Point3) -> (f64, f64) {
        let rounding = gamma(16) * (x.to_vec().length() + self.origin.to_vec().length());
        ((x - self.origin).dot(self.normal), rounding)
    }
}

/// A planar face as the rule reads it: its plane and its corners; `None` where it is not a
/// plane bounded by lines at the body's resolution.
struct Polygon {
    plane: Plane,
    corners: Vec<Point3>,
}

impl Polygon {
    fn of(face: Face<'_>) -> Option<Self> {
        let Surface::Plane(plane) = face.surface() else {
            return None;
        };
        let frame = plane.frame();
        let mut corners = Vec::new();
        for lp in face.loops() {
            for u in lp.uses() {
                let edge = u.edge();
                let v = u.start();
                let line = matches!(
                    edge.shape(),
                    EdgeShape::Curve {
                        curve: Curve::Line(_),
                        ..
                    }
                );
                if !line || edge.accuracy().is_some() || v.accuracy().is_some() {
                    return None;
                }
                corners.push(v.point());
            }
        }
        (!corners.is_empty()).then(|| Self {
            plane: Plane {
                origin: frame.origin(),
                normal: frame.z().as_vec(),
            },
            corners,
        })
    }

    /// Whether the face has a corner strictly above `other` and one strictly below, past
    /// the distance's rounding: its interior, connected, then reaches both sides.
    fn crosses(&self, other: Plane) -> bool {
        let (mut above, mut below) = (false, false);
        for &x in &self.corners {
            let (g, rounding) = other.signed_distance(x);
            above |= g > rounding;
            below |= g < -rounding;
        }
        above && below
    }

    /// Whether every corner lies below `reach` in the signed distance `sense` times its
    /// distance from `other`, with the rounding: the face's whole part on that side is then
    /// within the reach of `other`. Written so that a NaN refuses.
    fn within(&self, other: Plane, sense: f64, reach: f64) -> bool {
        self.corners.iter().all(|&x| {
            let (g, rounding) = other.signed_distance(x);
            sense * g + rounding < reach
        })
    }
}

/// Whether the crossing of the planar faces `a` and `b` lies inside a coincident pair within
/// `reach` (the module's rule): the pair then makes no section.
pub(crate) fn inside_coincident_pair(a: Face<'_>, b: Face<'_>, reach: f64) -> bool {
    let (Some(pa), Some(mut pb)) = (Polygon::of(a), Polygon::of(b)) else {
        return false;
    };
    // The other plane's normal turned toward the first's, so both measure "above" alike.
    if pa.plane.normal.dot(pb.plane.normal) < 0.0 {
        pb.plane.normal = -pb.plane.normal;
    }
    if pa
        .plane
        .normal
        .cross(pb.plane.normal)
        .normalized()
        .is_none()
    {
        return false;
    }
    if !pa.crosses(pb.plane) || !pb.crosses(pa.plane) {
        return false;
    }
    // On a side, one face's part within the reach of the other's plane.
    [1.0, -1.0]
        .into_iter()
        .all(|sigma| pa.within(pb.plane, sigma, reach) || pb.within(pa.plane, -sigma, reach))
}
