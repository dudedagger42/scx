// Written for solidcorex. Apache-2.0.
//! The sweep of a planar profile along a path of lines and circular arcs, with no law: the
//! profile carried by the path's rotation-minimising frame ([`frames`]), its walls built by
//! kind and its mitres in closed form, all in one draft (research 75 §7 MK5).
//!
//! The profile is a [`Region`] in a frame at the path's start whose z axis is the start's
//! tangent. A station's placement takes a profile point `(x, y)` to `at + x R X + y R Y`,
//! `R` the station's [`Rotation`](crate::Rotation) and `X, Y` the frame's axes.
//!
//! - **Walls by kind** (75 R4, R5: chosen before anything is built). On a line piece the
//!   sweep is an extrusion: a profile line's wall is a plane, an arc's a cylinder. On an arc
//!   piece it is a partial revolve about the arc's axis, which lies in the profile's plane:
//!   a line's wall is a plane normal to the axis, a cylinder or a cone (the revolve's snap
//!   rules), an arc's a sphere, a ring torus or a horn torus. A helix piece needs the
//!   procedural kind and is [`Unsupported::HelixPiece`].
//! - **Collinear lines joined** (the pin's `join_collinear_path_lines`, #24492): a run of
//!   line pieces on one line with no corner between them is swept as that one line, so its
//!   walls are one face each; [`SweepFaces::walls`] still has an entry per piece given, each
//!   piece of a run naming the run's walls.
//! - **Sections shared.** Each joint's section (the profile placed there) is one set of
//!   vertices and edges, used by the walls either side and by a cap. The edge joining a
//!   profile vertex across a piece is a line on a line piece and a circle about the axis on
//!   an arc piece. A closed path (it ends where it starts) has no caps; its last section is
//!   its first, and a hole's walls line a hollow of their own.
//! - **Mitres in closed form.** At a corner between two lines the section is the mitre: the
//!   profile in the bisecting plane, stretched by [`Corner::stretch`] along the turn. Its
//!   lines are lines and its arcs ellipses on the cylinders either side (the principal axes
//!   from the stretch). A corner next to an arc piece would cut a cone, sphere or torus in a
//!   curve that is not a conic: [`Unsupported::CornerOnArc`]. A closed path may close at a
//!   corner between lines; its first section is then that mitre.
//! - **On the axis** (#23447, #23517). The profile may reach an arc piece's axis to within
//!   its corner band `near`, the larger of the zone and `zone_for_size(radius) √2`: outer
//!   loop vertices there turn in place, and a segment between two of them sweeps no face
//!   ([`Wall::OnAxis`]). Each such vertex is merged where the walls either side meet (the
//!   path-tangent lines through its places at the chain's two ends), its accuracy recorded
//!   when the spread passes the zone; the walls keep the true offset, so the volume does.
//!   It must lie between two lines of the outer loop, or where an arc's circle touches the
//!   axis: an outer arc or circle touching it inside itself is split there first (the pin's
//!   horn bend, [`Wall::Split`]), each part's wall a horn torus closing to the touch. Other
//!   arcs and holes must keep `near`
//!   off the axis.
//! - **Refused.** An arc piece the profile passes through the axis of by more than `near`,
//!   or touches other than as above ([`Refusal::TightArc`]); a line piece too short for
//!   its two mitres ([`Refusal::MitresMeet`]); an arc of a whole turn or more on a path that
//!   is not that one turn ([`Refusal::ArcTurn`]); a closed path that brings the profile back
//!   turned ([`Refusal::ClosedTurned`], a twist law's case); a frame not at the path's start
//!   along its tangent ([`Refusal::Placement`]); a piece that sweeps a profile vertex along
//!   an edge not provably longer than the resolution ([`Refusal::ShortPiece`], certified by
//!   `rail_length`: a line about the resolution long, or an arc turning a vertex that far).
//!
//! What is not checked: the swept body meeting itself across pieces that are not
//! neighbours (a path that comes back near itself).

use core::f64::consts::{SQRT_2, TAU};
use std::collections::BTreeMap;

use scx_brep::{Document, EdgeId, FaceId, ShellId, VertexId};
use scx_curve::{Circle, Curve, Ellipse};
use scx_num::certified::{Bounded, UNDERFLOW_ROOT, Verdict, gamma};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::tol::zone_for_size;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{LoopId, Region, Segment, SegmentRef};
use scx_surface::{Cone, Cylinder, Plane, Sphere, Surface, Torus};

use crate::Made;
use crate::assembly::Assembly;
use crate::error::{Defect, MakeError, Refusal, Unsupported};
use crate::extrude::{given, loops_of};
use crate::frames::{Corner, FrameError, G1_TANGENTS, Path, Piece, Rotation, Station, Stop};
use crate::revolve::Wall;

/// Merged vertices by (section, outer-loop vertex): the place and its accuracy (mm) when
/// past the zone.
type Turns = BTreeMap<(usize, usize), (Point3, Option<f64>)>;

/// The faces of a [`sweep`](crate::sweep), by role.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SweepFaces {
    /// The cap at the path's start, its front facing back along the path; none for a closed
    /// path.
    pub start: Option<FaceId>,
    /// The cap at the path's end, its front facing on along it; none for a closed path.
    pub end: Option<FaceId>,
    /// The walls, `[piece][loop][segment]`: each path piece's in order (the pieces of a run
    /// of collinear lines all name the run's one wall); loop 0 is the
    /// profile's outer loop and loop `1 + k` hole `k`, each segment at its index as given to
    /// [`Region::new`], whichever way the region turned the loop. A sweep with a twist or
    /// an end scale has one entry for the whole path: each wall runs its length. A segment
    /// lying on an arc piece's axis sweeps no face there: [`Wall::OnAxis`]. An arc or circle
    /// of the outer loop touching an arc piece's axis inside itself is split at the touch
    /// along every piece: [`Wall::Split`] (a circle's `before` part from the touch, a third
    /// of a turn on in its sense).
    pub walls: Vec<Vec<Vec<Wall>>>,
}

/// The plain sweep ([`sweep`](crate::sweep) with [`Shape::PLAIN`](crate::Shape::PLAIN)):
/// `profile`, placed in `frame`'s `x, y` plane, along `path` with no law: the profile
/// carried by the path's rotation-minimising frame, mitred at corners. `frame`'s origin is
/// the path's start and its z axis the start's tangent.
///
/// # Errors
///
/// - [`Refusal::Resolution`] when the profile was built at a resolution other than `doc`'s.
/// - [`Refusal::Placement`] when `frame` is not at the path's start along its tangent.
/// - [`Refusal::TightArc`], [`Refusal::MitresMeet`], [`Refusal::ArcTurn`] and
///   [`Refusal::ClosedTurned`] when the swept profile would meet itself or its ends not
///   meet, at the first piece that does; [`Refusal::ShortPiece`] for a piece whose edge
///   along the path is not provably longer than the resolution; [`Refusal::Path`] for a
///   closed path that doubles back where it closes.
/// - [`Unsupported::HelixPiece`], [`Unsupported::CornerOnArc`], [`Unsupported::Segment`] for
///   a profile segment that is not a line, arc or circle, and [`Unsupported::SpindleTorus`]
///   for a profile arc whose circle crosses an arc piece's axis outside it.
/// - A [`Defect`] when the body does not finish, or [`MakeError::Full`].
pub(crate) fn build(
    profile: &Region,
    frame: &Frame,
    path: &Path,
    doc: Document,
) -> Result<Made<SweepFaces>, MakeError> {
    let joined = Joined::of(path, doc);
    let plan = Plan::new(profile, frame, joined.path.as_ref().unwrap_or(path), doc)
        .map_err(|e| joined.named(e))?;
    let mut build = Build::new(&plan, Assembly::new(&doc)?);
    let walls = joined.spread(build.walls()?);
    let (start, end) = if plan.closed {
        (None, None)
    } else {
        (Some(build.cap(false)?), Some(build.cap(true)?))
    };
    Ok(Made {
        body: build.asm.finish()?,
        faces: SweepFaces { start, end, walls },
    })
}

/// A path with each run of consecutive line pieces that lie on one line joined into that one
/// line (the pin's `join_collinear_path_lines`, #24492 and #24563): the walls swept along a
/// run are then one face each, not one per piece with an edge between faces on one surface,
/// and a short piece inside a run is no edge of its own (it was [`Refusal::ShortPiece`],
/// where the pin builds).
///
/// A run ([`collinear_run`]) is two or more line pieces with no corner between them, each
/// starting within the resolution of where the last ended, every joint within the
/// resolution of the line through the run's ends with the run going one way
/// ([`joints_on_line`]), every piece running along that line ([`legs_along_line`]) with its
/// tangent the line's to the frames' G1 rule ([`tangents_kept`], stricter than the pin), so
/// the profile is placed along the joined line as it was along the pieces. The joined path
/// is the given one to the resolution. A run is not joined across a closed path's seam.
struct Joined {
    /// The joined path; `None` when nothing joins.
    path: Option<Path>,
    /// By given piece, its piece of the joined path.
    of: Vec<usize>,
    /// By joined piece, the first given piece it stands for.
    first: Vec<usize>,
}

impl Joined {
    fn of(path: &Path, doc: Document) -> Self {
        let zone = doc.resolution().zone().mm();
        let joints: Vec<(Piece, Option<Corner>)> =
            path.joints().map(|(p, _, c)| (*p, c.copied())).collect();
        let straight: Vec<Straight> = joints
            .iter()
            .map(|(p, c)| Straight {
                ends: match *p {
                    Piece::Line { from, to } => Some((from, to)),
                    Piece::Arc { .. } | Piece::Helix { .. } => None,
                },
                after_corner: c.is_some(),
            })
            .collect();
        let mut pieces = Vec::with_capacity(joints.len());
        let mut of = Vec::with_capacity(joints.len());
        let mut first = Vec::with_capacity(joints.len());
        let mut i = 0;
        while let Some(&(piece, _)) = joints.get(i) {
            first.push(i);
            // a run starts at a line piece (collinear_run reads only lines)
            let end = if let Some((end, from, to)) = collinear_run(&straight, i, zone) {
                pieces.push(Piece::Line { from, to });
                end
            } else {
                pieces.push(piece);
                i + 1
            };
            of.extend(core::iter::repeat_n(pieces.len() - 1, end - i));
            i = end;
        }
        let unjoined = || Self {
            path: None,
            of: (0..joints.len()).collect(),
            first: (0..joints.len()).collect(),
        };
        if pieces.len() == joints.len() {
            return unjoined();
        }
        // The joined path keeps the given one's corners and closure: its lines' tangents are
        // each run's pieces' to the G1 rule, so a joint the frames read smooth stays smooth.
        // Where rounding takes one past the rule, the path is swept as given.
        let res = doc.resolution();
        match path.alike(&pieces, res) {
            Ok(p)
                if p.corners().count() == path.corners().count()
                    && p.is_closed(res) == path.is_closed(res) =>
            {
                Self {
                    path: Some(p),
                    of,
                    first,
                }
            }
            Ok(_) | Err(_) => unjoined(),
        }
    }

    /// `e` with the joined path's piece it names read as the first given piece it stands for.
    fn named(&self, e: MakeError) -> MakeError {
        let given = |piece: usize| self.first.get(piece).copied().unwrap_or(piece);
        match e {
            MakeError::Refused(r) => MakeError::Refused(match r {
                Refusal::TightArc {
                    piece,
                    radius,
                    reach,
                } => Refusal::TightArc {
                    piece: given(piece),
                    radius,
                    reach,
                },
                Refusal::MitresMeet { piece } => Refusal::MitresMeet {
                    piece: given(piece),
                },
                Refusal::ShortPiece { piece, length } => Refusal::ShortPiece {
                    piece: given(piece),
                    length,
                },
                Refusal::ArcTurn { piece, angle } => Refusal::ArcTurn {
                    piece: given(piece),
                    angle,
                },
                other => other,
            }),
            MakeError::Unsupported(Unsupported::HelixPiece { piece }) => {
                MakeError::Unsupported(Unsupported::HelixPiece {
                    piece: given(piece),
                })
            }
            other => other,
        }
    }

    /// The walls by joined piece, by given piece: each piece of a run names the run's walls.
    fn spread(&self, walls: Vec<Vec<Vec<Wall>>>) -> Vec<Vec<Vec<Wall>>> {
        if self.path.is_none() {
            return walls;
        }
        self.of
            .iter()
            .filter_map(|&j| walls.get(j).cloned())
            .collect()
    }
}

/// A path piece as [`collinear_run`] reads it.
#[derive(Debug, Clone, Copy)]
struct Straight {
    /// Its ends, for a line piece.
    ends: Option<(Point3, Point3)>,
    /// Whether a corner comes before it.
    after_corner: bool,
}

/// The run of line pieces starting at `i` that lies on one line, given each piece's ends
/// (`None` for a piece that is not a line) and the corners: no corner inside the run, each next piece starting
/// within `zone` of where the run ends, every joint (where a piece ends and where the next
/// starts) within `zone` of the line through the run's ends with the run going one way
/// ([`joints_on_line`]), and every piece running along that line ([`legs_along_line`]). The
/// polyline is then that line to `zone`: the distance to a line is convex along each
/// straight piece, so it is largest at the pieces' ends. `Some((end, start, last))` for a run
/// of two pieces or more (the pieces `i..end`, from `start` to `last`); `None` for a run of
/// one. The pin's `collinear_run`, for a path (`legs_along`).
fn collinear_run(straight: &[Straight], i: usize, zone: f64) -> Option<(usize, Point3, Point3)> {
    let (start, mut last) = straight.get(i)?.ends?;
    let mut end = i + 1;
    let mut joints = Vec::new();
    let mut legs = vec![(start, last)];
    while let Some(&Straight {
        ends: Some((next_start, next_end)),
        after_corner: false,
    }) = straight.get(end)
    {
        let mut trial = joints.clone();
        trial.push(last);
        trial.push(next_start);
        let mut trial_legs = legs.clone();
        trial_legs.push((next_start, next_end));
        if next_start.distance(last) > zone
            || !joints_on_line(start, next_end, &trial, zone)
            || !legs_along_line(start, next_end, &trial_legs, zone)
            || !tangents_kept(start, next_end, &trial_legs)
        {
            break;
        }
        joints = trial;
        legs = trial_legs;
        last = next_end;
        end += 1;
    }
    (end > i + 1).then_some((end, start, last))
}

/// Whether the line from `start` to `end` passes within `zone` of every point of `joints`,
/// each lying strictly between the two ends along it: the polyline through them is that line
/// to `zone`, running one way (the pin's `joints_on_line`).
fn joints_on_line(start: Point3, end: Point3, joints: &[Point3], zone: f64) -> bool {
    let d = end - start;
    let len2 = d.dot(d);
    if !(len2.is_finite() && len2 > 0.0) {
        return false;
    }
    joints.iter().all(|&j| {
        let along = (j - start).dot(d);
        let off = (j - start) - d * (along / len2);
        along > 0.0 && along < len2 && off.length() <= zone
    })
}

/// Whether every leg `(p, q)` of `legs` has the unit tangent of the line from `start` to
/// `end` to the frames' G1 rule ([`G1_TANGENTS`]): the joined line leaves and arrives as its
/// pieces did, so the profile's placement at the path's start and every corner stay as they
/// were. Stricter than the pin, which joins legs turning up to `zone` over the run's length:
/// there the frames see a corner, and a corner is kept.
fn tangents_kept(start: Point3, end: Point3, legs: &[(Point3, Point3)]) -> bool {
    let Some(d) = (end - start).normalized() else {
        return false;
    };
    legs.iter().all(|&(p, q)| {
        (q - p)
            .normalized()
            .is_some_and(|t| (t.as_vec() - d.as_vec()).length() <= G1_TANGENTS)
    })
}

/// Whether every leg `(p, q)` of `legs` runs along the line from `start` to `end`: the leg's
/// direction, carried the line's length, stays within `zone` of the line's,
/// `|(q - p) x (end - start)| <= zone |q - p|` (the line's length times the sine of the angle
/// between them). A short leg whose ends lie within `zone` of the line can still run across
/// it; a sweep along the joined line would then turn its profile by that angle less (the
/// pin's `legs_along_line`).
fn legs_along_line(start: Point3, end: Point3, legs: &[(Point3, Point3)], zone: f64) -> bool {
    let d = end - start;
    legs.iter().all(|&(p, q)| {
        let leg = q - p;
        let across = leg.cross(d).length();
        across.is_finite() && across <= zone * leg.length()
    })
}

/// Where a section puts the profile: `(x, y)` at `at + x ex + y ey`. A station's is a
/// rotation of the frame's axes (`rigid`); a mitre's is stretched along the turn.
#[derive(Debug, Clone, Copy)]
struct Place {
    at: Point3,
    ex: Vec3,
    ey: Vec3,
    rigid: bool,
}

impl Place {
    fn station(s: &Station, x: Vec3, y: Vec3) -> Self {
        Self {
            at: s.at,
            ex: s.turn.apply(x),
            ey: s.turn.apply(y),
            rigid: true,
        }
    }

    /// The mitre at `at` of the profile turned by `half` into the bisecting plane, then
    /// stretched by `stretch` along the unit `d`, the turn's direction in that plane.
    fn mitre(at: Point3, half: &Rotation, d: Vec3, stretch: f64, x: Vec3, y: Vec3) -> Self {
        let s = |v: Vec3| v + d * (v.dot(d) * (stretch - 1.0));
        Self {
            at,
            ex: s(half.apply(x)),
            ey: s(half.apply(y)),
            rigid: false,
        }
    }

    fn point(&self, q: Point2) -> Point3 {
        self.at + (self.ex * q.x + self.ey * q.y)
    }

    fn dir(&self, (x, y): (f64, f64)) -> Vec3 {
        self.ex * x + self.ey * y
    }

    /// The profile coordinates of a direction `v`, for a rigid place.
    fn coords(&self, v: Vec3) -> (f64, f64) {
        (v.dot(self.ex), v.dot(self.ey))
    }
}

/// A path piece as the sweep builds it.
#[derive(Debug, Clone, Copy)]
pub(super) enum Run {
    Line,
    /// About the unit `axis` through `foot`, the radial direction `u` at the start, of
    /// `radius`, over `angle` (a whole turn exactly for a closed path of this one piece).
    Arc {
        foot: Point3,
        axis: Vec3,
        u: Vec3,
        angle: f64,
    },
}

/// A profile loop as stored, with whether the region turned it and its id. An outer-loop
/// arc or circle touching an arc piece's axis inside itself is stored as two arcs split at
/// the touch ([`split_touches`]); `parts` maps each stored segment to the stored segment it
/// was and which part of it, of the `given` stored before splitting.
struct Lp {
    segments: Vec<Segment>,
    turned: bool,
    id: LoopId,
    given: usize,
    parts: Vec<(usize, Part)>,
}

/// Which part of a stored segment a segment is.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Part {
    Whole,
    /// The part from the stored segment's start to the touch.
    First,
    /// The part from the touch to its end.
    Second,
}

impl Lp {
    fn at(&self, i: usize) -> SegmentRef {
        let (j, _) = self.parts.get(i).copied().unwrap_or((i, Part::Whole));
        given(self.id, self.turned, self.given, j)
    }
}

/// The sweep decided before anything is built: every section and every wall's surface.
struct Plan {
    loops: Vec<Lp>,
    runs: Vec<Run>,
    /// The section at each joint, the first piece's start first: one per piece and the end
    /// for an open path, one per piece for a closed one.
    sections: Vec<Place>,
    /// The surface of each wall, `[piece][loop][segment]` in the stored order; none for a
    /// segment on an arc piece's axis, which sweeps no face.
    surfaces: Vec<Vec<Vec<Option<Surface>>>>,
    /// By piece: the outer loop's vertices (by stored segment start) on the arc piece's
    /// axis; empty for a line piece and an arc the profile keeps off its axis.
    on_axis: Vec<Vec<bool>>,
    /// By `(section, vertex)`, where a run of arc pieces keeping an outer vertex on their
    /// axes starts: the one vertex it is across them, and its accuracy beyond the
    /// resolution (`turns`).
    turns: Turns,
    /// The start's and the end's tangent.
    tangents: [Vec3; 2],
    closed: bool,
}

/// The unit bisector of `a` and `b`.
fn bisector(a: Vec3, b: Vec3) -> Result<Vec3, MakeError> {
    (a + b)
        .normalized()
        .map(UnitVec3::as_vec)
        .ok_or(MakeError::Defect(Defect::PlaneFrame))
}

impl Plan {
    #[allow(clippy::too_many_lines)]
    fn new(profile: &Region, frame: &Frame, path: &Path, doc: Document) -> Result<Self, MakeError> {
        if profile.resolution() != doc.resolution() {
            return Err(MakeError::Refused(Refusal::Resolution {
                region: profile.resolution(),
                document: doc.resolution(),
            }));
        }
        let zone = doc.resolution().zone().mm();
        let mut loops: Vec<Lp> = loops_of(profile)
            .map(|(l, turned, id)| Lp {
                segments: l.segments().to_vec(),
                turned,
                id,
                given: l.segments().len(),
                parts: (0..l.segments().len()).map(|i| (i, Part::Whole)).collect(),
            })
            .collect();
        for lp in &loops {
            for (i, s) in lp.segments.iter().enumerate() {
                if !matches!(
                    s,
                    Segment::Line { .. } | Segment::Arc { .. } | Segment::Circle { .. }
                ) {
                    return Err(MakeError::Unsupported(Unsupported::Segment(lp.at(i))));
                }
            }
        }
        let joints: Vec<(Piece, f64, Option<Corner>)> =
            path.joints().map(|(p, f, c)| (*p, f, c.copied())).collect();
        let n = joints.len();
        let is_arc = |i: usize| matches!(joints.get(i), Some((Piece::Arc { .. }, ..)));
        for (i, (p, ..)) in joints.iter().enumerate() {
            if matches!(p, Piece::Helix { .. }) {
                return Err(MakeError::Unsupported(Unsupported::HelixPiece { piece: i }));
            }
        }
        let mut corners = 0;
        for (i, (_, _, c)) in joints.iter().enumerate() {
            if c.is_some() {
                if is_arc(i - 1) || is_arc(i) {
                    return Err(MakeError::Unsupported(Unsupported::CornerOnArc {
                        corner: corners,
                    }));
                }
                corners += 1;
            }
        }

        // The stations: each piece's start, the end, then each corner's mitre.
        let mut stops: Vec<Stop> = joints.iter().map(|j| Stop::At(j.1)).collect();
        stops.push(Stop::At(1.0));
        stops.extend((0..corners).map(Stop::Corner));
        let stations = crate::frames::frames(path, &stops)
            .map_err(|e| MakeError::Defect(Defect::Station(e)))?;
        let station = |k: usize| {
            stations
                .get(k)
                .copied()
                .ok_or(MakeError::Defect(Defect::Interval))
        };
        let (first, last) = (station(0)?, station(n)?);
        let offset = frame.origin().distance(first.at);
        let tilt = (*frame.z() - first.tangent.as_vec()).length();
        if !(offset <= zone && tilt <= G1_TANGENTS) {
            return Err(MakeError::Refused(Refusal::Placement { offset, tilt }));
        }
        let (x, y) = (*frame.x(), *frame.y());

        // An outer arc or circle touching an arc piece's axis inside itself is split there,
        // so the touch is a vertex turning in place (the pin's horn bend).
        let mut axes = Vec::new();
        for (i, (piece, ..)) in joints.iter().enumerate() {
            if let Piece::Arc {
                centre,
                axis,
                start,
                ..
            } = *piece
            {
                let place = Place::station(&station(i)?, x, y);
                axes.push(AxisReach::of(centre, axis, start, &place, zone)?);
            }
        }
        if let Some(lp) = loops.first_mut() {
            split_touches(lp, &axes);
        }
        let outer: &[Segment] = loops.first().map_or(&[], |l| &l.segments);
        let farthest = farthest(outer);

        // A closed path closes smoothly or at a corner between two lines, and must bring
        // the profile back to itself.
        let closed = path.is_closed(doc.resolution());
        let (t_start, t_end) = (first.tangent.as_vec(), last.tangent.as_vec());
        let mut closing: Option<(UnitVec3, f64)> = None;
        if closed {
            let mut back = last.turn;
            if (t_end - t_start).length() > G1_TANGENTS {
                if is_arc(0) || is_arc(n - 1) {
                    return Err(MakeError::Unsupported(Unsupported::CornerOnArc {
                        corner: corners,
                    }));
                }
                let cross = t_end.cross(t_start);
                let axis = cross.normalized().ok_or(MakeError::Refused(Refusal::Path(
                    FrameError::DoublesBack { index: 0 },
                )))?;
                let angle = fmath::atan2(cross.length(), t_end.dot(t_start));
                back = Rotation::about(axis, angle).after(&back);
                closing = Some((axis, angle));
            }
            let off = farthest
                * (back.apply(x) - x)
                    .length()
                    .max((back.apply(y) - y).length());
            if off.is_nan() || off > zone {
                return Err(MakeError::Refused(Refusal::ClosedTurned { off }));
            }
        }

        // Each piece's own rigid placement at its start, its run and its tangent.
        let mut rigid = Vec::with_capacity(n);
        let mut runs = Vec::with_capacity(n);
        let mut on_axis: Vec<Vec<bool>> = Vec::new();
        for (i, (piece, ..)) in joints.iter().enumerate() {
            let s = station(i)?;
            let place = Place::station(&s, x, y);
            let run = match *piece {
                Piece::Line { .. } => Run::Line,
                Piece::Arc {
                    centre,
                    axis,
                    start,
                    angle,
                } => {
                    let a = axis.as_vec();
                    let AxisReach {
                        radius,
                        u,
                        toward,
                        near,
                    } = AxisReach::of(centre, axis, start, &place, zone)?;
                    let radial = u * radius;
                    let inward = reach(outer, toward);
                    let tight = || {
                        MakeError::Refused(Refusal::TightArc {
                            piece: i,
                            radius,
                            reach: inward,
                        })
                    };
                    if (radius - inward).is_nan() || radius - inward < -near {
                        return Err(tight());
                    }
                    if radius - inward <= near {
                        let holes = loops.get(1..).unwrap_or_default();
                        on_axis.resize_with(i, Vec::new);
                        on_axis.push(touch(outer, holes, toward, radius, near).ok_or_else(tight)?);
                    }
                    let widest = radius + reach(outer, place.coords(u));
                    let whole = closed && n == 1;
                    let fits = if whole {
                        (angle - TAU).abs() * widest <= zone
                    } else {
                        angle < TAU && (TAU - angle) * widest > zone
                    };
                    if !fits {
                        return Err(MakeError::Refused(Refusal::ArcTurn { piece: i, angle }));
                    }
                    Run::Arc {
                        foot: start - radial,
                        axis: a,
                        u,
                        angle: if whole { TAU } else { angle },
                    }
                }
                Piece::Helix { .. } => {
                    return Err(MakeError::Unsupported(Unsupported::HelixPiece { piece: i }));
                }
            };
            rigid.push((place, s.tangent.as_vec()));
            runs.push(run);
        }

        // The mitre planes' normals either side of each line piece, and its room for them.
        let closing_normal = match closing {
            Some(_) => Some(bisector(t_end, t_start)?),
            None => None,
        };
        let mut corner_normals = Vec::with_capacity(n);
        for (i, (_, _, c)) in joints.iter().enumerate() {
            corner_normals.push(match c {
                Some(c) => Some(bisector(c.from.as_vec(), c.to.as_vec())?),
                None if i == 0 => closing_normal,
                None => None,
            });
        }
        for (i, (piece, ..)) in joints.iter().enumerate() {
            let Piece::Line { from, to } = *piece else {
                continue;
            };
            let (place, t) = rigid
                .get(i)
                .copied()
                .ok_or(MakeError::Defect(Defect::Interval))?;
            let slant = |m: Option<Vec3>| m.map_or(t, |m| m * (1.0 / t.dot(m)));
            let n_in = slant(corner_normals.get(i).copied().flatten());
            let n_out = slant(if i + 1 == n {
                closing_normal
            } else {
                corner_normals.get(i + 1).copied().flatten()
            });
            let g = n_out - n_in;
            let room = from.distance(to) - reach(outer, place.coords(g));
            if room.is_nan() || room <= zone {
                return Err(MakeError::Refused(Refusal::MitresMeet { piece: i }));
            }
        }

        // The sections: a mitre after each corner (and at a closed path's closing corner),
        // otherwise the station's placement.
        let count = if closed { n } else { n + 1 };
        let mut sections = Vec::with_capacity(count);
        let mut corner = 0;
        for k in 0..count {
            let place = if k == n {
                Place::station(&last, x, y)
            } else if let Some((_, _, Some(c))) = joints.get(k) {
                let s = station(n + 1 + corner)?;
                corner += 1;
                let d = (c.to.as_vec() - c.from.as_vec())
                    .normalized()
                    .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
                Place::mitre(s.at, &s.turn, d.as_vec(), c.stretch, x, y)
            } else if let (0, Some((axis, angle))) = (k, closing) {
                let d = (t_start - t_end)
                    .normalized()
                    .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
                let half = Rotation::about(axis, -0.5 * angle);
                let stretch = 1.0 / fmath::cos(0.5 * angle);
                Place::mitre(first.at, &half, d.as_vec(), stretch, x, y)
            } else {
                rigid.get(k).ok_or(MakeError::Defect(Defect::Interval))?.0
            };
            sections.push(place);
        }

        // Every edge along a piece is provably longer than its accuracy (SW1).
        for (p, &run) in runs.iter().enumerate() {
            let from = sections.get(p).ok_or(MakeError::Defect(Defect::Interval))?;
            let to = sections
                .get((p + 1) % count)
                .ok_or(MakeError::Defect(Defect::Interval))?;
            let axis = on_axis.get(p).map_or(&[][..], Vec::as_slice);
            for (l, lp) in loops.iter().enumerate() {
                for (j, s) in lp.segments.iter().enumerate() {
                    if l == 0 && axis.get(j) == Some(&true) {
                        // it stays on the axis: no edge
                        continue;
                    }
                    let q = s.start();
                    let length = rail_length(run, from.point(q), to.point(q));
                    if length.above(zone) != Verdict::Yes {
                        return Err(MakeError::Refused(Refusal::ShortPiece {
                            piece: p,
                            length: length.value,
                        }));
                    }
                }
            }
        }

        let turns = turns(&on_axis, &runs, &sections, outer, closed, zone)?;

        // Every wall's surface.
        let mut surfaces = Vec::with_capacity(n);
        for (p, (&run, &(place, t))) in runs.iter().zip(&rigid).enumerate() {
            let axis = on_axis.get(p).map_or(&[][..], Vec::as_slice);
            let mut per_loop = Vec::with_capacity(loops.len());
            for (l, lp) in loops.iter().enumerate() {
                let mut walls = Vec::with_capacity(lp.segments.len());
                let m = lp.segments.len();
                for (i, s) in lp.segments.iter().enumerate() {
                    let on = |j: usize| l == 0 && axis.get(j % m.max(1)) == Some(&true);
                    walls.push(if on(i) && on(i + 1) {
                        None
                    } else {
                        Some(wall(run, &place, t, s, lp.at(i), zone)?)
                    });
                }
                per_loop.push(walls);
            }
            surfaces.push(per_loop);
        }
        Ok(Self {
            loops,
            runs,
            sections,
            surfaces,
            on_axis,
            turns,
            tangents: [t_start, t_end],
            closed,
        })
    }
}

/// The length the body's check measures along the edge a piece sweeps from `a` (in the
/// piece's start section) to `b` (in its end section), certified: the finish refuses an
/// edge whose sampled polygon is no longer than its reach, the resolution for these exact
/// edges, so the sweep refuses it first, by name ([`Refusal::ShortPiece`]), unless the
/// bound proves it longer.
///
/// - **A line piece**: the edge is the line `a + (b - a) t`, `t` in `[0, 1]`. Its polygon
///   is at least the chord from its first sample (`a`, exact) to its last (`a + (b - a)`,
///   two roundings from `b`), and at most that chord plus twice the samples' distance
///   from the line, each within `gamma_2 (|a| + |b - a|)` a component. With the rounding
///   of `|b - a|` (`gamma_5`) and of the sampled sum of at most 16 distances (`gamma_20`
///   in all), the polygon is within `gamma_20 l + 32 gamma_2 (|a| + |b| + l)` of the
///   computed `l = |b - a|`.
/// - **An arc piece** about `axis` through `foot`: the edge is the circle of radius `r`,
///   the distance of `a` from the axis, over the piece's `angle`. Sixteen chords of an
///   exact circle over `theta` measure `16 r sin(theta / 16)`, between `r theta (1 -
///   theta^2 / 1536)` and `r theta`; each sample is within `gamma_32 (|c| + r)` of exact
///   (the centre `c`, two roundings for `cos` and `sin` as `scx_num::certified` counts
///   them, the frame's unit axes), so the polygon is within `r theta^3 / 1536 + gamma_20
///   r theta + 32 gamma_32 (|c| + r)` of `r theta`.
///
/// The check samples 8 segments (scx-brep's `check::geometry`); the bounds hold for up to 16.
pub(super) fn rail_length(run: Run, a: Point3, b: Point3) -> Bounded {
    let size = |p: Point3| (p - Point3::ORIGIN).length();
    match run {
        Run::Line => {
            let l = (b - a).length();
            Bounded {
                value: l,
                bound: gamma(20) * l + 32.0 * gamma(2) * (size(a) + size(b) + l) + UNDERFLOW_ROOT,
            }
        }
        Run::Arc {
            foot, axis, angle, ..
        } => {
            let centre = foot + axis * (a - foot).dot(axis);
            let r = (a - centre).length();
            let value = r * angle;
            Bounded {
                value,
                bound: value * angle * angle / 1536.0
                    + gamma(20) * value
                    + 32.0 * gamma(32) * (size(centre) + r)
                    + UNDERFLOW_ROOT,
            }
        }
    }
}

/// The wall surface of profile segment `s` on a piece of `run` from the rigid `place`
/// (tangent `t`), its front away from the solid: right of the segment's travel, which is
/// outward for the counter-clockwise outer loop and into the hole for a clockwise hole.
fn wall(
    run: Run,
    place: &Place,
    t: Vec3,
    s: &Segment,
    at: SegmentRef,
    zone: f64,
) -> Result<Surface, MakeError> {
    let frame = |o: Point3, z: Vec3, x: Vec3| {
        Frame::new(o, z, x).ok_or(MakeError::Defect(Defect::PlaneFrame))
    };
    let sense = |forward: bool| {
        if forward {
            Sense::Forward
        } else {
            Sense::Reversed
        }
    };
    match run {
        Run::Line => match (*s, arc2(s)) {
            (Segment::Line { start: a, end: b }, _) => {
                let (dx, dy) = (b.x - a.x, b.y - a.y);
                Ok(Surface::Plane(Plane::new(frame(
                    place.point(a),
                    place.dir((dy, -dx)),
                    place.dir((dx, dy)),
                )?)))
            }
            (_, Some(g)) => Ok(Surface::Cylinder(Cylinder::new(
                frame(place.point(g.centre), t, place.dir(g.from))?,
                Length::from_mm(g.radius),
                g.sense,
            )?)),
            _ => Err(MakeError::Unsupported(Unsupported::Segment(at))),
        },
        Run::Arc { foot, axis, u, .. } => {
            let rh = |q: Point2| {
                let v = place.point(q) - foot;
                (v.dot(u), v.dot(axis))
            };
            let axial = |h: f64| frame(foot + axis * h, axis, u);
            match (*s, arc2(s)) {
                (Segment::Line { start: a, end: b }, _) => {
                    let ((ra, ha), (rb, hb)) = (rh(a), rh(b));
                    // The outward normal of the line in the profile's plane.
                    let out = place.dir((b.y - a.y, a.x - b.x));
                    if (ha - hb).abs() <= zone {
                        let z = axis * out.dot(axis).signum();
                        return Ok(Surface::Plane(Plane::new(frame(
                            foot + axis * (0.5 * (ha + hb)),
                            z,
                            u,
                        )?)));
                    }
                    let s = sense(out.dot(u) > 0.0);
                    if (ra - rb).abs() <= zone {
                        return Ok(Surface::Cylinder(Cylinder::new(
                            axial(ha)?,
                            Length::from_mm(0.5 * (ra + rb)),
                            s,
                        )?));
                    }
                    // The frame at the wider end; the cone's height runs along the axis
                    // times the sense (as the revolve's).
                    let ((br, bh), (sr, sh)) = if ra >= rb {
                        ((ra, ha), (rb, hb))
                    } else {
                        ((rb, hb), (ra, ha))
                    };
                    let half_angle = fmath::atan((sr - br) / (s.sign() * (sh - bh)));
                    Ok(Surface::Cone(Cone::new(
                        axial(bh)?,
                        Length::from_mm(br),
                        half_angle,
                        s,
                    )?))
                }
                (_, Some(g)) => {
                    let (cr, ch) = rh(g.centre);
                    let r = g.radius;
                    if cr.abs() <= zone {
                        Ok(Surface::Sphere(Sphere::new(
                            axial(ch)?,
                            Length::from_mm(r),
                            g.sense,
                        )?))
                    } else if cr > r + zone {
                        Ok(Surface::Torus(Torus::new(
                            axial(ch)?,
                            Length::from_mm(cr),
                            Length::from_mm(r),
                            g.sense,
                        )?))
                    } else if (cr - r).abs() <= zone {
                        Ok(Surface::Torus(Torus::horn(
                            axial(ch)?,
                            Length::from_mm(0.5 * (cr + r)),
                            g.sense,
                        )?))
                    } else {
                        Err(MakeError::Unsupported(Unsupported::SpindleTorus { at }))
                    }
                }
                _ => Err(MakeError::Unsupported(Unsupported::Segment(at))),
            }
        }
    }
}

/// A profile arc's or circle's circle: counter-clockwise from `from` (the offset of its
/// counter-clockwise-first end from the centre, at angle `a0`) over `sweep`, the radius
/// the mean of its ends' distances; `sense` the segment's.
struct Arc2 {
    centre: Point2,
    radius: f64,
    from: (f64, f64),
    a0: f64,
    sweep: f64,
    sense: Sense,
}

fn arc2(s: &Segment) -> Option<Arc2> {
    match *s {
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let (first, last) = match sense {
                Sense::Forward => (start, end),
                Sense::Reversed => (end, start),
            };
            let u = (first.x - centre.x, first.y - centre.y);
            let w = (last.x - centre.x, last.y - centre.y);
            let radius = 0.5 * (fmath::hypot(u.0, u.1) + fmath::hypot(w.0, w.1));
            let mut sweep = fmath::atan2(u.0 * w.1 - u.1 * w.0, u.0 * w.0 + u.1 * w.1);
            if sweep <= 0.0 {
                sweep += TAU;
            }
            Some(Arc2 {
                centre,
                radius,
                from: u,
                a0: fmath::atan2(u.1, u.0),
                sweep,
                sense,
            })
        }
        Segment::Circle {
            centre,
            radius,
            sense,
        } => Some(Arc2 {
            centre,
            radius,
            from: (radius, 0.0),
            a0: 0.0,
            sweep: TAU,
            sense,
        }),
        _ => None,
    }
}

/// Whether the direction at angle `phi` lies strictly inside the counter-clockwise arc from
/// angle `a0` over `sweep`.
fn within(phi: f64, a0: f64, sweep: f64) -> bool {
    let off = (phi - a0).rem_euclid(TAU);
    off > 0.0 && off < sweep
}

/// Where each outer vertex that turns in place (`touch`) stands: one vertex for each run of
/// arc pieces `a..b` keeping it on their axes, by `(a, vertex)`. The pin grows the stitched
/// vertex to cover the turn's chord and leaves the walls where they are (#23517); here the
/// vertex is where the profile's paths into and out of the run meet, the lines through its
/// places at sections `a` and `b` along the path there, so the straight walls either side
/// meet on it exactly (the sharp corner the run's sliver stands in for). Its accuracy covers
/// its distance from each of its places across the run, with the pin's gap gain 1.1;
/// recorded only beyond the resolution. A run round the whole of a closed path keeps the
/// vertex at its place at the start. [`Refusal::TightArc`] when the two lines do not meet
/// within twice the run's own spread (a run turning the path back on itself).
fn turns(
    on_axis: &[Vec<bool>],
    runs: &[Run],
    sections: &[Place],
    outer: &[Segment],
    closed: bool,
    zone: f64,
) -> Result<Turns, MakeError> {
    let mut out = BTreeMap::new();
    if on_axis.is_empty() {
        return Ok(out);
    }
    let n = runs.len();
    let flag = |p: usize, j: usize| on_axis.get(p).and_then(|f| f.get(j)).copied() == Some(true);
    for (j, s) in outer.iter().enumerate() {
        if !(0..n).any(|p| flag(p, j)) {
            continue;
        }
        let q = s.start();
        let place = |k: usize| {
            sections
                .get(k % sections.len().max(1))
                .ok_or(MakeError::Defect(Defect::Interval))
        };
        for a in 0..n {
            let before = if a > 0 {
                Some(a - 1)
            } else if closed {
                Some(n - 1)
            } else {
                None
            };
            let whole = (0..n).all(|p| flag(p, j)) && closed;
            if !flag(a, j) || (!whole && before.is_some_and(|p| flag(p, j))) || (whole && a > 0) {
                continue;
            }
            let mut b = a;
            while b - a < n && flag(b % n, j) && (closed || b < n) {
                b += 1;
            }
            let at = place(a)?.point(q);
            let point = if whole {
                at
            } else {
                let (pa, pb) = (place(a)?, place(b)?);
                let to = pb.point(q);
                let (u, v) = (pa.ex.cross(pa.ey), pb.ex.cross(pb.ey));
                // The closest points of `at + s u` and `to + r v`, their midpoint.
                let w = at - to;
                let (uu, uv, vv, uw, vw) = (u.dot(u), u.dot(v), v.dot(v), u.dot(w), v.dot(w));
                let den = uu * vv - uv * uv;
                let s = (uv * vw - vv * uw) / den;
                let r = (uu * vw - uv * uw) / den;
                let (m1, m2) = (at + u * s, to + v * r);
                m1 + (m2 - m1) * 0.5
            };
            let mut spread = 0.0_f64;
            let mut size = 0.0_f64;
            for k in a..=b {
                let p = place(k)?.point(q);
                spread = spread.max((point - p).length());
                size = size.max((at - p).length());
            }
            if spread.is_nan() || spread > 2.0 * size + zone {
                let run = runs.get(a).copied().unwrap_or(Run::Line);
                let radius = match run {
                    Run::Arc { foot, u, .. } => (place(a)?.at - foot).dot(u),
                    Run::Line => 0.0,
                };
                return Err(MakeError::Refused(Refusal::TightArc {
                    piece: a,
                    radius,
                    reach: radius + spread,
                }));
            }
            let acc = 1.1 * spread;
            out.insert((a, j), (point, (acc > zone).then_some(acc)));
        }
    }
    Ok(out)
}

/// The outer loop's vertices within `near` of an arc piece's axis, the line `d . q =
/// radius` in the profile's plane (`d` towards the axis), by stored segment start; none when
/// the profile reaches the axis by no vertex. Such a vertex turns about the axis in place
/// (#23447, #23517): it sweeps no edge, and a line between two of them no face. The walls
/// are not moved. Only a vertex between two lines, or an arc whose circle touches the axis
/// there (a horn torus's pole, `split_touches`), may do so: none for an arc reaching that
/// close inside itself (its wall would pinch off its ends) or a hole.
fn touch(
    outer: &[Segment],
    holes: &[Lp],
    d: (f64, f64),
    radius: f64,
    near: f64,
) -> Option<Vec<bool>> {
    let inside = radius - near;
    if holes.iter().any(|h| reach(&h.segments, d) > inside) {
        return None;
    }
    let line = |s: &Segment| matches!(s, Segment::Line { .. });
    // an arc whose circle touches the axis at its end `q` (split there, `split_touches`)
    let tangent_at = |s: &Segment, q: Point2| {
        arc2(s).is_some_and(|g| {
            let t = touch_point(&g, d);
            fmath::hypot(t.x - q.x, t.y - q.y) <= near
        })
    };
    let m = outer.len();
    let mut flags = vec![false; m];
    for (j, here) in outer.iter().enumerate() {
        let before = outer.get((j + m - 1) % m)?;
        if !line(here)
            && reach(&[*here], d) > inside
            && !(tangent_at(here, here.start()) || tangent_at(here, here.end()))
        {
            return None;
        }
        let q = here.start();
        if d.0 * q.x + d.1 * q.y > inside {
            let ok = |s: &Segment| line(s) || tangent_at(s, q);
            if !ok(here) || !ok(before) {
                return None;
            }
            if let Some(f) = flags.get_mut(j) {
                *f = true;
            }
        }
    }
    flags.contains(&true).then_some(flags)
}

/// An arc piece's axis seen from the profile placed at its start.
#[derive(Debug, Clone, Copy)]
struct AxisReach {
    /// The piece's radius.
    radius: f64,
    /// The unit radial direction from the axis to the path at the start.
    u: Vec3,
    /// The unit direction towards the axis in the profile's coordinates: the axis is the
    /// line `toward . q = radius`.
    toward: (f64, f64),
    /// Within this of the axis a profile vertex turns about it in place (#23447, #23517):
    /// the larger of the resolution and the pin's corner band for this radius,
    /// `zone_for_size(radius) √2`.
    near: f64,
}

impl AxisReach {
    fn of(
        centre: Point3,
        axis: UnitVec3,
        start: Point3,
        place: &Place,
        zone: f64,
    ) -> Result<Self, MakeError> {
        let a = axis.as_vec();
        let d = start - centre;
        let radial = d - a * a.dot(d);
        let radius = radial.length();
        let u = radial
            .normalized()
            .ok_or(MakeError::Defect(Defect::PlaneFrame))?
            .as_vec();
        Ok(Self {
            radius,
            u,
            toward: place.coords(u * -1.0),
            near: zone.max(zone_for_size(radius).mm() * SQRT_2),
        })
    }
}

/// Where the circle of `g` reaches farthest along the unit `d`.
fn touch_point(g: &Arc2, d: (f64, f64)) -> Point2 {
    Point2::new(g.centre.x + g.radius * d.0, g.centre.y + g.radius * d.1)
}

/// Splits each arc or circle of the outer loop `lp` whose circle touches an arc piece's axis
/// (`axes`) inside itself, from the inside to within the piece's `near`, at the touch (the
/// pin's horn bend, `srf_adv::p6` `profile_end_is_fixed`): its two parts meet at a vertex
/// that turns about the axis in place ([`touch`]), each part's wall a horn torus closing to
/// it. A circle is split at the touch and a third of a turn on. Touches more than `near` apart on one
/// segment are left for [`touch`] to refuse ([`Refusal::TightArc`]); so is one within `near`
/// of an end, which is already a vertex.
fn split_touches(lp: &mut Lp, axes: &[AxisReach]) {
    let mut segments = Vec::with_capacity(lp.segments.len() + 2);
    let mut parts = Vec::with_capacity(lp.segments.len() + 2);
    for (j, s) in lp.segments.iter().enumerate() {
        let (j, whole) = lp.parts.get(j).copied().unwrap_or((j, Part::Whole));
        let split = arc2(s).filter(|_| whole == Part::Whole).and_then(|g| {
            let mut at: Option<Point2> = None;
            for a in axes {
                let len = fmath::hypot(a.toward.0, a.toward.1);
                if len.is_nan() || len <= 0.0 {
                    continue;
                }
                let d = (a.toward.0 / len, a.toward.1 / len);
                let far = d.0 * g.centre.x + d.1 * g.centre.y + g.radius;
                let phi = fmath::atan2(d.1, d.0);
                let off = (phi - g.a0).rem_euclid(TAU);
                // clear of both ends by more than `near` along the arc
                let margin = a.near / g.radius.max(f64::MIN_POSITIVE);
                let inside = g.sweep >= TAU || (off > margin && off < g.sweep - margin);
                if (far - a.radius).abs() > a.near || !inside {
                    continue;
                }
                let t = touch_point(&g, d);
                match at {
                    None => at = Some(t),
                    Some(q) if fmath::hypot(q.x - t.x, q.y - t.y) <= a.near => {}
                    Some(_) => return None,
                }
            }
            at
        });
        let Some(t) = split else {
            segments.push(*s);
            parts.push((j, whole));
            continue;
        };
        match *s {
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            } => {
                segments.push(Segment::Arc {
                    centre,
                    start,
                    end: t,
                    sense,
                });
                segments.push(Segment::Arc {
                    centre,
                    start: t,
                    end,
                    sense,
                });
            }
            Segment::Circle { centre, sense, .. } => {
                // the second split a third of a turn on, so neither part is a half turn
                // (whose sweep `arc2` could not tell from a whole one)
                let (c, s3) = (-0.5, 0.75_f64.sqrt());
                let (vx, vy) = (t.x - centre.x, t.y - centre.y);
                let o = Point2::new(centre.x + c * vx - s3 * vy, centre.y + s3 * vx + c * vy);
                segments.push(Segment::Arc {
                    centre,
                    start: t,
                    end: o,
                    sense,
                });
                segments.push(Segment::Arc {
                    centre,
                    start: o,
                    end: t,
                    sense,
                });
            }
            _ => {
                segments.push(*s);
                parts.push((j, whole));
                continue;
            }
        }
        parts.push((j, Part::First));
        parts.push((j, Part::Second));
    }
    lp.segments = segments;
    lp.parts = parts;
}

/// The most `d . q` over the points `q` of the loop `segments` (a region's outer loop
/// bounds it): at a vertex, or inside an arc where its normal is along `d`.
fn reach(segments: &[Segment], d: (f64, f64)) -> f64 {
    let len = fmath::hypot(d.0, d.1);
    let phi = fmath::atan2(d.1, d.0);
    let mut most = f64::MIN;
    for s in segments {
        let p = s.start();
        most = most.max(d.0 * p.x + d.1 * p.y);
        if let Some(g) = arc2(s)
            && len > 0.0
            && within(phi, g.a0, g.sweep)
        {
            most = most.max(d.0 * g.centre.x + d.1 * g.centre.y + g.radius * len);
        }
    }
    most
}

/// The farthest a point of the loop `segments` is from the profile's origin.
pub(super) fn farthest(segments: &[Segment]) -> f64 {
    let mut most = 0.0_f64;
    for s in segments {
        let p = s.start();
        most = most.max(fmath::hypot(p.x, p.y));
        if let Some(g) = arc2(s) {
            let c = fmath::hypot(g.centre.x, g.centre.y);
            if c == 0.0 || within(fmath::atan2(g.centre.y, g.centre.x), g.a0, g.sweep) {
                most = most.max(c + g.radius);
            }
        }
    }
    most
}

/// The body being written from a plan.
struct Build<'p, 'd> {
    plan: &'p Plan,
    asm: Assembly<'d>,
    /// By `(section, loop, segment)`: the vertex at the segment's start.
    vertices: BTreeMap<(usize, usize, usize), VertexId>,
    /// By `(section, loop, segment)`: the segment's edge, with the sense of a use along it.
    rims: BTreeMap<(usize, usize, usize), (EdgeId, Sense)>,
    /// By `(piece, loop, segment)`: the edge along the piece from the segment's start, with
    /// the sense of a use along the path.
    rails: BTreeMap<(usize, usize, usize), (EdgeId, Sense)>,
    /// By loop: the shells in front of and behind its walls.
    sides: Vec<[ShellId; 2]>,
}

impl<'p, 'd> Build<'p, 'd> {
    const fn new(plan: &'p Plan, asm: Assembly<'d>) -> Self {
        Self {
            plan,
            asm,
            vertices: BTreeMap::new(),
            rims: BTreeMap::new(),
            rails: BTreeMap::new(),
            sides: Vec::new(),
        }
    }

    fn segment(&self, l: usize, i: usize) -> Result<Segment, MakeError> {
        self.plan
            .loops
            .get(l)
            .and_then(|lp| lp.segments.get(i))
            .copied()
            .ok_or(MakeError::Defect(Defect::Interval))
    }

    fn count(&self, l: usize) -> usize {
        self.plan.loops.get(l).map_or(0, |lp| lp.segments.len())
    }

    fn section(&self, k: usize) -> Result<(usize, Place), MakeError> {
        let k = k % self.plan.sections.len().max(1);
        let place = self
            .plan
            .sections
            .get(k)
            .copied()
            .ok_or(MakeError::Defect(Defect::Interval))?;
        Ok((k, place))
    }

    /// Whether the outer loop's vertex `i` stays on arc piece `p`'s axis.
    fn on_axis(&self, p: usize, l: usize, i: usize) -> bool {
        let i = i % self.count(l).max(1);
        l == 0
            && self
                .plan
                .on_axis
                .get(p)
                .and_then(|f| f.get(i))
                .copied()
                .unwrap_or(false)
    }

    /// The first section, going back from `k`, that has what `same(piece)` says each arc
    /// piece passed over leaves where it was: a vertex or edge on its axis.
    fn first_section(&self, k: usize, same: impl Fn(usize) -> bool) -> usize {
        let n = self.plan.sections.len().max(1);
        let mut k = k % n;
        for _ in 0..n {
            let back = if k == 0 {
                if !self.plan.closed {
                    return k;
                }
                n - 1
            } else {
                k - 1
            };
            if back >= self.plan.runs.len() || !same(back) {
                return k;
            }
            k = back;
        }
        // every piece keeps it: a whole turn about one axis
        0
    }

    fn vertex(&mut self, k: usize, l: usize, i: usize) -> Result<VertexId, MakeError> {
        let i = i % self.count(l).max(1);
        let k = self.first_section(k, |p| self.on_axis(p, l, i));
        let (k, place) = self.section(k)?;
        if let Some(&v) = self.vertices.get(&(k, l, i)) {
            return Ok(v);
        }
        let turn = if l == 0 {
            self.plan.turns.get(&(k, i)).copied()
        } else {
            None
        };
        let v = match turn {
            Some((point, acc)) => self.asm.vertex_within(point, acc)?,
            None => self.asm.vertex(place.point(self.segment(l, i)?.start()))?,
        };
        self.vertices.insert((k, l, i), v);
        Ok(v)
    }

    /// Segment `i`'s edge in section `k`: a line, a circle in a station's section, an
    /// ellipse in a mitre's.
    fn rim(&mut self, k: usize, l: usize, i: usize) -> Result<(EdgeId, Sense), MakeError> {
        let k = self.first_section(k, |p| self.on_axis(p, l, i) && self.on_axis(p, l, i + 1));
        let (k, place) = self.section(k)?;
        if let Some(&e) = self.rims.get(&(k, l, i)) {
            return Ok(e);
        }
        let s = self.segment(l, i)?;
        let (va, vb) = (self.vertex(k, l, i)?, self.vertex(k, l, i + 1)?);
        let e = match arc2(&s) {
            // A line to a vertex turning in place ends at its merged place, which lies on
            // the line's walls either side (the walls' common line through the section).
            None => self.asm.line(va, vb)?,
            Some(g) => {
                let ends = match g.sense {
                    Sense::Forward => [va, vb],
                    Sense::Reversed => [vb, va],
                };
                let centre = place.point(g.centre);
                let curve = if place.rigid {
                    let frame = Frame::new(centre, place.ex.cross(place.ey), place.dir(g.from))
                        .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
                    let interval =
                        Extent1d::new(0.0, g.sweep).ok_or(MakeError::Defect(Defect::Interval))?;
                    (
                        Curve::Circle(Circle::new(
                            frame,
                            Length::from_mm(g.radius),
                            Sense::Forward,
                        )?),
                        interval,
                    )
                } else {
                    // The principal axes: the profile directions the placement keeps
                    // square, the eigenvectors of its Gram matrix.
                    let (g11, g12, g22) = (
                        place.ex.dot(place.ex),
                        place.ex.dot(place.ey),
                        place.ey.dot(place.ey),
                    );
                    let psi = 0.5 * fmath::atan2(2.0 * g12, g11 - g22);
                    let (c, s) = (fmath::cos(psi), fmath::sin(psi));
                    let (ax, ay) = (place.dir((c, s)), place.dir((-s, c)));
                    let frame = Frame::new(centre, ax.cross(ay), ax)
                        .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
                    let t0 = g.a0 - psi;
                    let interval = Extent1d::new(t0, t0 + g.sweep)
                        .ok_or(MakeError::Defect(Defect::Interval))?;
                    (
                        Curve::Ellipse(Ellipse::new(
                            frame,
                            Length::from_mm(g.radius * ax.length()),
                            Length::from_mm(g.radius * ay.length()),
                            Sense::Forward,
                        )?),
                        interval,
                    )
                };
                (self.asm.edge(curve.0, curve.1, ends)?, g.sense)
            }
        };
        self.rims.insert((k, l, i), e);
        Ok(e)
    }

    /// The edge along piece `p` from segment `i`'s start: a line, or a circle about an arc
    /// piece's axis.
    fn rail(&mut self, p: usize, l: usize, i: usize) -> Result<(EdgeId, Sense), MakeError> {
        let i = i % self.count(l).max(1);
        if let Some(&e) = self.rails.get(&(p, l, i)) {
            return Ok(e);
        }
        let (va, vb) = (self.vertex(p, l, i)?, self.vertex(p + 1, l, i)?);
        let run = self
            .plan
            .runs
            .get(p)
            .copied()
            .ok_or(MakeError::Defect(Defect::Interval))?;
        let e = match run {
            // A merged end lies on the rail's line: the line through it is the rail.
            Run::Line => self.asm.line(va, vb)?,
            Run::Arc {
                foot, axis, angle, ..
            } => {
                let (_, place) = self.section(p)?;
                let q = place.point(self.segment(l, i)?.start());
                let centre = foot + axis * (q - foot).dot(axis);
                let radial = q - centre;
                let frame = Frame::new(centre, axis, radial)
                    .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
                let circle = Circle::new(frame, Length::from_mm(radial.length()), Sense::Forward)?;
                let interval =
                    Extent1d::new(0.0, angle).ok_or(MakeError::Defect(Defect::Interval))?;
                (
                    self.asm.edge(Curve::Circle(circle), interval, [va, vb])?,
                    Sense::Forward,
                )
            }
        };
        self.rails.insert((p, l, i), e);
        Ok(e)
    }

    /// Every wall, in the record's order.
    fn walls(&mut self) -> Result<Vec<Vec<Vec<Wall>>>, MakeError> {
        for l in 0..self.plan.loops.len() {
            // A closed path's holes line hollows of their own; an open one's caps join them
            // to the outer loop's shell.
            let sides = if l == 0 || !self.plan.closed {
                self.asm.sides()?
            } else {
                self.asm.hollow()?
            };
            self.sides.push(sides);
        }
        let mut out = Vec::with_capacity(self.plan.runs.len());
        for p in 0..self.plan.runs.len() {
            let mut per_loop = Vec::with_capacity(self.plan.loops.len());
            for l in 0..self.plan.loops.len() {
                let n = self.count(l);
                let (given, turned) = self
                    .plan
                    .loops
                    .get(l)
                    .map(|lp| (lp.given, lp.turned))
                    .ok_or(MakeError::Defect(Defect::Interval))?;
                let mut faces = vec![None; given];
                let mut halves: BTreeMap<usize, [Option<FaceId>; 2]> = BTreeMap::new();
                for i in 0..n {
                    let face = self.wall(p, l, i)?;
                    let (at, part) = self
                        .plan
                        .loops
                        .get(l)
                        .and_then(|lp| Some((lp.at(i), lp.parts.get(i)?.1)))
                        .ok_or(MakeError::Defect(Defect::Interval))?;
                    if part == Part::Whole {
                        let slot = faces
                            .get_mut(at.segment)
                            .ok_or(MakeError::Defect(Defect::Interval))?;
                        *slot = Some(face);
                        continue;
                    }
                    // a split part's face: the given segment's start is the stored end of
                    // a turned loop
                    let Wall::Face(f) = face else {
                        return Err(MakeError::Defect(Defect::Interval));
                    };
                    let before = (part == Part::First) != turned;
                    let h = halves.entry(at.segment).or_insert([None, None]);
                    if let Some(slot) = h.get_mut(usize::from(!before)) {
                        *slot = Some(f);
                    }
                }
                for (j, h) in halves {
                    let [Some(before), Some(after)] = h else {
                        return Err(MakeError::Defect(Defect::Interval));
                    };
                    let slot = faces
                        .get_mut(j)
                        .ok_or(MakeError::Defect(Defect::Interval))?;
                    *slot = Some(Wall::Split { before, after });
                }
                per_loop.push(
                    faces
                        .into_iter()
                        .collect::<Option<Vec<_>>>()
                        .ok_or(MakeError::Defect(Defect::Interval))?,
                );
            }
            out.push(per_loop);
        }
        Ok(out)
    }

    /// The wall of segment `i` of loop `l` along piece `p`: seen from its front, along the
    /// segment in the piece's start section, along the piece from its end, back along the
    /// segment in the end section, back along the piece to its start.
    fn wall(&mut self, p: usize, l: usize, i: usize) -> Result<Wall, MakeError> {
        let surface = self
            .plan
            .surfaces
            .get(p)
            .and_then(|w| w.get(l))
            .and_then(|w| w.get(i))
            .cloned()
            .ok_or(MakeError::Defect(Defect::Interval))?;
        let Some(surface) = surface else {
            return Ok(Wall::OnAxis);
        };
        let sides = self
            .sides
            .get(l)
            .copied()
            .ok_or(MakeError::Defect(Defect::Interval))?;
        let whole = self.plan.sections.len() == 1;
        if whole && matches!(surface, Surface::Plane(_)) {
            // A whole turn's plane is an annulus: a ring per end, the wider first.
            let (_, place) = self.section(0)?;
            let s = self.segment(l, i)?;
            let Some(Run::Arc { foot, axis, .. }) = self.plan.runs.first().copied() else {
                return Err(MakeError::Defect(Defect::Interval));
            };
            let radius = |q: Point2| {
                let v = place.point(q) - foot;
                (v - axis * v.dot(axis)).length()
            };
            // a ring on the axis is a point: the plane is a disc
            let mut rings = Vec::with_capacity(2);
            if !self.on_axis(p, l, i + 1) {
                rings.push((radius(s.end()), vec![self.rail(p, l, i + 1)?]));
            }
            if !self.on_axis(p, l, i) {
                let (e, sense) = self.rail(p, l, i)?;
                rings.push((radius(s.start()), vec![(e, sense.reversed())]));
            }
            rings.sort_by(|a, b| b.0.total_cmp(&a.0));
            let loops: Vec<_> = rings.into_iter().map(|(_, u)| u).collect();
            return Ok(Wall::Face(self.asm.face_between(surface, &loops, sides)?));
        }
        // A vertex on an arc piece's axis has no rail: the wall closes to it. On a horn
        // torus that vertex is the surface's pole, which the face's loop passes by a
        // collapsed edge of its own (as the revolve's).
        let pole = matches!(surface, Surface::Torus(_));
        let mut uses = Vec::with_capacity(4);
        uses.push(self.rim(p, l, i)?);
        if !self.on_axis(p, l, i + 1) {
            uses.push(self.rail(p, l, i + 1)?);
        } else if pole {
            let v = self.vertex(p, l, i + 1)?;
            uses.push((self.asm.collapsed(v)?, Sense::Forward));
        }
        let (back, back_sense) = self.rim(p + 1, l, i)?;
        uses.push((back, back_sense.reversed()));
        if !self.on_axis(p, l, i) {
            let (down, down_sense) = self.rail(p, l, i)?;
            uses.push((down, down_sense.reversed()));
        } else if pole {
            let v = self.vertex(p, l, i)?;
            uses.push((self.asm.collapsed(v)?, Sense::Forward));
        }
        Ok(Wall::Face(self.asm.face_between(
            surface,
            &[uses],
            sides,
        )?))
    }

    /// An open path's cap at its start or its end: the section's loops, the outer one
    /// first, its front facing out of the path.
    fn cap(&mut self, end: bool) -> Result<FaceId, MakeError> {
        let k = if end { self.plan.runs.len() } else { 0 };
        let (_, place) = self.section(k)?;
        let [t_start, t_end] = self.plan.tangents;
        let normal = if end { t_end } else { t_start * -1.0 };
        let frame =
            Frame::new(place.at, normal, place.ex).ok_or(MakeError::Defect(Defect::PlaneFrame))?;
        let mut loops = Vec::with_capacity(self.plan.loops.len());
        for l in 0..self.plan.loops.len() {
            let mut uses = Vec::with_capacity(self.count(l));
            for i in 0..self.count(l) {
                uses.push(self.rim(k, l, i)?);
            }
            if !end {
                uses.reverse();
                for u in &mut uses {
                    u.1 = u.1.reversed();
                }
            }
            loops.push(uses);
        }
        self.asm.face(Surface::Plane(Plane::new(frame)), &loops)
    }
}
