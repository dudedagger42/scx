// Written for solidcorex. Apache-2.0.
//! Chamfering a vertex: the corner cut off by a plane (the pin's kernel `vertex_chamfer` with
//! ops `vertex_chamfer::plan` and `describe`, #24590, PF85).
//!
//! At a vertex where three straight edges meet, the point `d` along each edge from the vertex
//! is found, and the plane through the three points takes away the tetrahedron between them
//! and the vertex. [`corner_cuts`] works every corner out from the vertex, its edges and the
//! distances: the three points, the plane, the tetrahedron's volume and the triangle's area
//! (in closed form), and a tool that the caller cuts from the body with a Boolean. The tool is
//! a tetrahedron grown from the corner's own: its base lies on the cutting plane, twice the
//! corner's triangle about its centroid, and its apex lies past the vertex, half as far again
//! from that centroid. It holds the corner's tetrahedron, its base the corner's triangle, and
//! only its base meets a convex corner's faces, so where the material at the vertex is the
//! corner's three faces' cone the cut takes the corner's tetrahedron alone. The caller confirms
//! that (the volume taken away is [`VertexCut::volume`]), which refuses a concave corner and a
//! corner whose faces are not flat. [`vertex_chamfers`] reads the corners of a body's vertices.
//!
//! The distances of a corner go to its edges in this order: the edge leaving the vertex most
//! along X takes the first, the one of the other two most along Y the second, the last the
//! third. At a box's corner the first is along X, the second along Y, the third along Z.
//!
//! | pin | here |
//! |---|---|
//! | `Corner` with `pick`, and `plan(corners, reach)`'s `NoVertex` for a pick off its vertex | [`VertexCorner`] names its vertex; [`vertex_chamfers`] refuses a vertex the body does not have |
//! | `plan`, `cut`, `ordered`, `side`, `grid` | [`corner_cuts`] |
//! | ops `describe`: the refusal as a sentence | [`VertexChamferRefusal`]'s `Display` |
//! | ops `plan`: plain arrays in and out | none: typed points and ids |

use core::cmp::Ordering;
use core::fmt;

use scx_brep::{Brep, EdgeId, EdgeShape, VertexId};
use scx_curve::Curve;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};

/// An edge at a corner's vertex.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct VertexCornerEdge {
    /// The edge.
    pub edge: EdgeId,
    /// The edge's other end, `None` for an edge that is not a straight line (a curve, or an
    /// edge that closes on itself).
    pub far: Option<Point3>,
}

/// A vertex to chamfer.
#[derive(Debug, Clone, PartialEq)]
pub struct VertexCorner {
    /// The vertex.
    pub vertex: VertexId,
    /// The vertex's point.
    pub at: Point3,
    /// The edges at the vertex.
    pub edges: Vec<VertexCornerEdge>,
    /// The distances along its edges, in the order the module's note gives.
    pub distances: [f64; 3],
}

/// A vertex of a body to chamfer, with the distances along its edges in the order the
/// module's note gives.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct VertexChamfer {
    /// The vertex.
    pub vertex: VertexId,
    /// The distances.
    pub distances: [f64; 3],
}

/// The cut of one corner ([`corner_cuts`]).
#[derive(Debug, Clone, PartialEq)]
pub struct VertexCut {
    /// The vertex.
    pub vertex: VertexId,
    /// Its edges, in the order the distances went to them.
    pub edges: [EdgeId; 3],
    /// The point on each of [`VertexCut::edges`] the plane passes through.
    pub points: [Point3; 3],
    /// The cutting plane `n . p = d`, `n` the unit normal pointing to the vertex (the chamfer
    /// face's outward normal).
    pub plane: (UnitVec3, f64),
    /// The tool's half-spaces `n . p <= d`, `n` outward: the first is the cutting plane's,
    /// whose face of the tool is the chamfer face.
    pub tool: [(UnitVec3, f64); 4],
    /// The volume of the corner's tetrahedron: a sixth of the absolute determinant of the
    /// edges' vectors from the vertex to the points.
    pub volume: f64,
    /// The area of the chamfer face, the triangle through the points.
    pub area: f64,
}

/// Why a corner is not chamfered.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum VertexChamferRefusal {
    /// The body has no such vertex, or its point is not finite.
    NoVertex {
        /// The vertex.
        vertex: VertexId,
    },
    /// The vertex was asked twice.
    Twice {
        /// The vertex.
        at: Point3,
    },
    /// The vertex does not have three edges.
    NotThreeEdges {
        /// The vertex.
        at: Point3,
        /// How many edges it has.
        count: usize,
    },
    /// An edge at the vertex is not a straight line.
    Curved {
        /// The vertex.
        at: Point3,
    },
    /// A distance is not finite or not more than 0.
    Distance {
        /// The distance.
        value: f64,
    },
    /// A distance reaches the end of its edge.
    TooLong {
        /// The vertex.
        at: Point3,
        /// The distance.
        distance: f64,
        /// The edge's length.
        length: f64,
    },
    /// The three edges lie in one plane, or two of them along one line.
    Flat {
        /// The vertex.
        at: Point3,
    },
    /// Two corners' cuts meet on the edge between them.
    Overlap {
        /// The two vertices.
        at: [Point3; 2],
        /// The two distances along the edge.
        distances: [f64; 2],
        /// The edge's length.
        length: f64,
    },
}

/// A point as the sentences write it.
struct At(Point3);

impl fmt::Display for At {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "[{}, {}, {}]", self.0.x, self.0.y, self.0.z)
    }
}

impl fmt::Display for VertexChamferRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NoVertex { vertex } => write!(f, "no vertex {vertex}"),
            Self::Twice { at } => write!(f, "the vertex at {} is asked twice", At(*at)),
            Self::NotThreeEdges { at, count } => write!(
                f,
                "the vertex at {} has {count} edges: only a corner of three edges is chamfered",
                At(*at)
            ),
            Self::Curved { at } => write!(
                f,
                "an edge at the vertex at {} is curved: only a corner of three straight edges \
                 is chamfered",
                At(*at)
            ),
            Self::Distance { value } => {
                write!(
                    f,
                    "the distance must be finite and more than 0 (got {value})"
                )
            }
            Self::TooLong {
                at,
                distance,
                length,
            } => write!(
                f,
                "the distance {distance} reaches the end of an edge at the vertex at {} \
                 ({length} long)",
                At(*at)
            ),
            Self::Flat { at } => write!(
                f,
                "the edges at the vertex at {} lie in one plane: there is no corner to cut",
                At(*at)
            ),
            Self::Overlap {
                at: [p, q],
                distances: [d, e],
                length,
            } => write!(
                f,
                "the cuts at the vertices at {} and {} meet on the edge between them \
                 ({d} + {e} reaches its length {length})",
                At(*p),
                At(*q)
            ),
        }
    }
}

impl core::error::Error for VertexChamferRefusal {}

/// The pin's `AXIS_TIE`: two directions along one axis this close (they are unit vectors) are
/// as much along it as each other, so a body turned 45 degrees has edges "as much along X" up
/// to the rounding of its turn.
const AXIS_TIE: f64 = 1e-9;

/// The pin's flatness factor: a corner whose determinant is at most this times the product of
/// its distances has its edges in one plane.
const FLAT: f64 = 1e-9;

/// A component on a grid of [`AXIS_TIE`], so equal-to-rounding components compare equal.
#[allow(clippy::cast_possible_truncation)] // a unit component over AXIS_TIE fits an i64
fn grid(v: f64) -> i64 {
    (v / AXIS_TIE).round() as i64
}

/// An edge's sort key among those as much along an axis: its direction's components on the
/// grid (absolute, then signed), then its far end.
type EdgeKey = ([i64; 3], [i64; 3], [f64; 3]);

fn key(far: Point3, u: Vec3) -> EdgeKey {
    (
        [grid(u.x.abs()), grid(u.y.abs()), grid(u.z.abs())],
        [grid(u.x), grid(u.y), grid(u.z)],
        [far.x, far.y, far.z],
    )
}

fn compare(a: &EdgeKey, b: &EdgeKey) -> Ordering {
    a.0.cmp(&b.0).then(a.1.cmp(&b.1)).then_with(|| {
        a.2.iter()
            .zip(b.2.iter())
            .map(|(x, y)| x.total_cmp(y))
            .find(|o| o.is_ne())
            .unwrap_or(Ordering::Equal)
    })
}

/// The edges of a corner in the order its distances go to them: most along X, then of the
/// others most along Y, then the last. Edges as much along an axis as each other, to
/// [`AXIS_TIE`], go by their other components (X, then Y, then Z; the absolute values, then the
/// signed ones), then by where their far ends are: never by the order the corner lists them
/// in. `None` where an edge has no direction.
fn ordered(at: Point3, edges: [(EdgeId, Point3); 3]) -> Option<[(EdgeId, Point3); 3]> {
    let mut left: Vec<(EdgeId, Point3, Vec3)> = Vec::with_capacity(3);
    for (e, far) in edges {
        left.push((e, far, (far - at).normalized()?.as_vec()));
    }
    let mut take = |along: fn(Vec3) -> f64| -> Option<(EdgeId, Point3)> {
        let most = left
            .iter()
            .map(|(_, _, u)| along(*u).abs())
            .fold(f64::NEG_INFINITY, f64::max);
        let mut best: Option<(usize, EdgeKey)> = None;
        for (i, &(_, far, u)) in left.iter().enumerate() {
            if along(u).abs() < most - AXIS_TIE {
                continue;
            }
            let k = key(far, u);
            if best.as_ref().is_none_or(|(_, b)| compare(&k, b).is_gt()) {
                best = Some((i, k));
            }
        }
        let (e, far, _) = left.remove(best?.0);
        Some((e, far))
    };
    let first = take(|u| u.x)?;
    let second = take(|u| u.y)?;
    let third = take(|u| u.z)?;
    Some([first, second, third])
}

/// The half-space `n . p <= d` of the face through `a`, `b` and `c` that holds `inside`.
fn side(a: Point3, b: Point3, c: Point3, inside: Point3) -> Option<(UnitVec3, f64)> {
    let mut n = (b - a).cross(c - a).normalized()?;
    if n.dot(inside - a) > 0.0 {
        n = -n;
    }
    Some((n, n.dot(a.to_vec())))
}

/// One corner's cut, the distances already checked.
fn cut(c: &VertexCorner) -> Result<VertexCut, VertexChamferRefusal> {
    let at = c.at;
    let &[e0, e1, e2] = c.edges.as_slice() else {
        return Err(VertexChamferRefusal::NotThreeEdges {
            at,
            count: c.edges.len(),
        });
    };
    let line = |e: VertexCornerEdge| {
        e.far
            .map(|far| (e.edge, far))
            .ok_or(VertexChamferRefusal::Curved { at })
    };
    let edges = [line(e0)?, line(e1)?, line(e2)?];
    let flat = VertexChamferRefusal::Flat { at };
    let [(a, pa), (b, pb), (k, pk)] = ordered(at, edges).ok_or_else(|| flat.clone())?;
    let [d0, d1, d2] = c.distances;
    let mut points = [at; 3];
    for (slot, (far, d)) in points.iter_mut().zip([(pa, d0), (pb, d1), (pk, d2)]) {
        let length = far.distance(at);
        if d >= length {
            return Err(VertexChamferRefusal::TooLong {
                at,
                distance: d,
                length,
            });
        }
        *slot = at + (far - at) * (d / length);
    }
    let [p0, p1, p2] = points;
    let det = (p0 - at).dot((p1 - at).cross(p2 - at));
    let span = (p1 - p0).cross(p2 - p0);
    // The edges in one plane, or two along one line: no corner to cut.
    if det.abs() <= FLAT * d0 * d1 * d2 {
        return Err(flat);
    }
    let n = {
        let n = span.normalized().ok_or_else(|| flat.clone())?;
        if n.dot(at - p0) < 0.0 { -n } else { n }
    };
    let plane = (n, n.dot(p0.to_vec()));
    // The tool: its base on the plane, twice the triangle about its centroid; its apex past
    // the vertex, half as far again from the centroid.
    let mid = Point3::new(
        (p0.x + p1.x + p2.x) / 3.0,
        (p0.y + p1.y + p2.y) / 3.0,
        (p0.z + p1.z + p2.z) / 3.0,
    );
    let grow = |p: Point3| mid + (p - mid) * 2.0;
    let (q0, q1, q2) = (grow(p0), grow(p1), grow(p2));
    let apex = at + (at - mid) * 0.5;
    let base = (-n, -n.dot(p0.to_vec()));
    let tool = [
        base,
        side(apex, q0, q1, q2).ok_or_else(|| flat.clone())?,
        side(apex, q1, q2, q0).ok_or_else(|| flat.clone())?,
        side(apex, q2, q0, q1).ok_or(flat)?,
    ];
    Ok(VertexCut {
        vertex: c.vertex,
        edges: [a, b, k],
        points,
        plane,
        tool,
        volume: det.abs() / 6.0,
        area: span.length() / 2.0,
    })
}

/// The cut of each corner of `corners`, in order. Two corners on the two ends of one edge are
/// refused where their distances along it reach each other (their sum is the edge's length or
/// more).
///
/// # Errors
///
/// The first [`VertexChamferRefusal`] met, corner by corner.
pub fn corner_cuts(corners: &[VertexCorner]) -> Result<Vec<VertexCut>, VertexChamferRefusal> {
    let mut cuts: Vec<VertexCut> = Vec::new();
    for c in corners {
        for d in c.distances {
            if !d.is_finite() || d <= 0.0 {
                return Err(VertexChamferRefusal::Distance { value: d });
            }
        }
        if !c.at.is_finite() {
            return Err(VertexChamferRefusal::NoVertex { vertex: c.vertex });
        }
        if cuts.iter().any(|k| k.vertex == c.vertex) {
            return Err(VertexChamferRefusal::Twice { at: c.at });
        }
        let made = cut(c)?;
        for k in &cuts {
            let Some(theirs) = corners.iter().find(|o| o.vertex == k.vertex) else {
                continue;
            };
            for (i, e) in made.edges.iter().enumerate() {
                let Some(j) = k.edges.iter().position(|x| x == e) else {
                    continue;
                };
                let (Some(&mine), Some(&other)) = (c.distances.get(i), theirs.distances.get(j))
                else {
                    continue;
                };
                let length = c.at.distance(theirs.at);
                if mine + other >= length {
                    return Err(VertexChamferRefusal::Overlap {
                        at: [theirs.at, c.at],
                        distances: [other, mine],
                        length,
                    });
                }
            }
        }
        cuts.push(made);
    }
    Ok(cuts)
}

/// The corner of `body` at `ask`'s vertex: its point and its edges, each straight edge with
/// its other end.
///
/// # Errors
///
/// [`VertexChamferRefusal::NoVertex`] for a vertex the body does not have.
pub fn vertex_corner(
    body: &Brep,
    ask: &VertexChamfer,
) -> Result<VertexCorner, VertexChamferRefusal> {
    let v = body
        .vertex(ask.vertex)
        .ok_or(VertexChamferRefusal::NoVertex { vertex: ask.vertex })?;
    let edges = v
        .edges()
        .map(|e| {
            let (s, t) = (e.start(), e.end());
            let straight = matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            );
            let far = if !straight || s.id() == t.id() {
                None
            } else if s.id() == ask.vertex {
                Some(t.point())
            } else {
                Some(s.point())
            };
            VertexCornerEdge { edge: e.id(), far }
        })
        .collect();
    Ok(VertexCorner {
        vertex: ask.vertex,
        at: v.point(),
        edges,
        distances: ask.distances,
    })
}

/// The cut of each asked vertex of `body`, in order: [`vertex_corner`] then [`corner_cuts`].
///
/// # Errors
///
/// As [`vertex_corner`] and [`corner_cuts`].
pub fn vertex_chamfers(
    body: &Brep,
    asks: &[VertexChamfer],
) -> Result<Vec<VertexCut>, VertexChamferRefusal> {
    let corners = asks
        .iter()
        .map(|a| vertex_corner(body, a))
        .collect::<Result<Vec<_>, _>>()?;
    corner_cuts(&corners)
}
